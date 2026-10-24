#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# openFuelCell2
# Multi-region, multiphysics simulation of fuel cells and electrolyzers.
# Derived from openFuelCell.
# Based on OpenFOAM.
# Copyright (C) 2026 Forschungszentrum Jülich GmbH
# SPDX-License-Identifier: GPL-3.0-or-later

"""Create co-located parent/region partitions and processor-local region addressing."""
# Parallel preparation: partition only the parent natively; child meshes inherit its processor IDs.
# Example inside this case: python3 tools/partition_case.py --case .
# Read the method and rank count from system/decomposeParDict; --force forces regeneration.
# Outputs: processorN, partition IDs under constant, regional manual dictionaries and log.partition.
# Previous processor outputs and replaced files are saved under .partition-backups.
# Cell/point/patch indices normally start at 0; face addressing uses signed +/- (ID+1).
# RegionAddressing maps child to parent; ProcAddressing maps processor-local to serial indices.
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import time

from prepare_case import FOAM_FILE_BANNER, regions, ready, fingerprint


def labels(path):
    """Read an ASCII OpenFOAM labelList as integers, including 0() for empty local regions.

    path is a file Path. Check the declared length; binary labelList files are not supported.
    """
    text = path.read_text()
    # Native graph partitioning can leave a region empty on an individual rank;
    # OpenFOAM writes those valid lists as 0(), without a separating newline.
    match = re.search(r'\n\s*(\d+)\s*\((.*?)\)', text, re.S)
    if not match:
        raise RuntimeError(f'Cannot read ASCII label list {path}')
    result = [int(value) for value in match[2].split()]
    if len(result) != int(match[1]):
        raise RuntimeError(f'Invalid list length: {path}')
    return result


def partition_signature(case, names):
    """Fingerprint meshes, actual initial fields, the parent partition dictionary and tool versions.

    Unlike mesh caching, changing the parent simple/scotch configuration must invalidate partition caching.
    """
    signature = hashlib.sha256()
    signature.update(fingerprint(case, 'existing', None).encode())
    signature.update(Path(__file__).read_bytes())
    signature.update(Path(shutil.which('decomposeParID')).read_bytes())
    signature.update((case / 'system/decomposeParDict').read_bytes())
    for name in names:
        for path in sorted((case / 'constant' / name / 'polyMesh').rglob('*')):
            if path.is_file():
                signature.update(path.read_bytes())
    for path in sorted((case / '0').rglob('*')):
        if path.is_file():
            signature.update(path.read_bytes())
    return signature.hexdigest()


def write_labels(path, values):
    """Write integers as an ASCII labelList with a FoamFile header for the solver."""
    path.write_text(FOAM_FILE_BANNER + 'FoamFile\n{\n    version 2.0;\n    format ascii;\n'
                    '    class labelList;\n    object ' + path.name + ';\n}\n'
                    + str(len(values)) + '\n(\n'
                    + '\n'.join(map(str, values)) + '\n)\n', encoding='utf-8')


def write_decompose_dict(path, count):
    """Write a child manual decomposition dictionary with the project banner."""
    path.write_text(FOAM_FILE_BANNER
                    + 'FoamFile { version 2.0; format ascii; class dictionary; '
                    'object decomposeParDict; }\n'
                    f'numberOfSubdomains {count};\nmethod manual;\n'
                    'manualCoeffs { dataFile "cellID"; }\n', encoding='utf-8')


def patches(path):
    """Extract patch names, face counts and starting face indices in boundary-file order.

    Return dictionaries for non-nested patch blocks containing nFaces/startFace;
    skip the FoamFile header. These entries locate the parent patch containing a local face.
    """
    text = re.sub(r'/\*.*?\*/|//[^\n]*', '', path.read_text(), flags=re.S)
    result = []
    for name, body in re.findall(r'([^\s{}()]+)\s*\{([^{}]*)\}', text):
        count = re.search(r'\bnFaces\s+(\d+)\s*;', body)
        start = re.search(r'\bstartFace\s+(\d+)\s*;', body)
        if count and start:
            result.append({'name': name, 'nFaces': int(count[1]), 'startFace': int(start[1])})
    return result


def partition(case, force=False):
    """Prepare co-located partitions and local region maps; install outputs only after validation.

    case is a serially prepared case Path; force bypasses caching.
    Prepare only initial fields at time 0; do not copy later results or run the solver.
    """
    names = regions(case)
    if not ready(case, names):
        raise RuntimeError('Prepare the serial mesh first: make mesh')
    for command in ('decomposeParID', 'decomposePar'):
        if not shutil.which(command):
            raise RuntimeError(f'Missing command {command}; source OpenFOAM and build project utilities')
    signature = partition_signature(case, names)
    stamp = case / '.partition-prepared.json'
    # A cache hit also requires mesh addressing files and initial fields on every rank.
    if not force and stamp.is_file():
        record = json.loads(stamp.read_text())
        if record.get('signature') == signature:
            count = record['processors']
            if 'NPROCS' in os.environ and int(os.environ['NPROCS']) != count:
                raise RuntimeError(f'NPROCS must equal numberOfSubdomains={count}')
            if all((case / f'processor{rank}/constant' / (name or '') /
                    'polyMesh/cellProcAddressing').is_file()
                   and (case / f'processor{rank}/0').is_dir()
                   for rank in range(count) for name in [None] + names):
                print(f'Partition is up to date ({count} processors); use --force to rebuild')
                return
    logpath = case / 'log.partition'
    with tempfile.TemporaryDirectory(prefix='.partition-stage-', dir=case) as work:
        stage = Path(work)
        for name in ('system', 'constant', '0'):
            shutil.copytree(case / name, stage / name)
        # No existing solver times are copied; decompose exactly the initial fields.
        shutil.copy2(stage / 'system/controlDict.mesh', stage / 'system/controlDict')
        with logpath.open('w') as log:
            def run(*command):
                """Run and log a tool in staging; check=True stops preparation immediately on failure."""
                print('  ' + ' '.join(command), flush=True)
                log.write('\n$ ' + ' '.join(command) + '\n'); log.flush()
                return subprocess.run(command, cwd=stage, stdout=log,
                                      stderr=subprocess.STDOUT, check=True,
                                      env=dict(os.environ, PWD=str(stage)))

            count = int(subprocess.check_output(['foamDictionary', 'system/decomposeParDict',
                                                 '-entry', 'numberOfSubdomains', '-value'],
                                                cwd=stage, text=True))
            if count < 2:
                raise RuntimeError('Parallel preparation requires numberOfSubdomains >= 2')
            if 'NPROCS' in os.environ and int(os.environ['NPROCS']) != count:
                raise RuntimeError(f'NPROCS must equal numberOfSubdomains={count}')

            # Standard OpenFOAM computes and writes the parent partition once.
            # All child assignments inherit its IDs, regardless of chosen method.
            run('decomposePar', '-cellDist', '-time', '0', '-fileHandler', 'uncollated')
            # cellDecomposition is the authoritative serial parent-cell to processor assignment.
            # The project utility generates regional cellID lists through serial cellRegionAddressing.
            run('decomposeParID', '-allRegions', '-fromParent')
            for name in names:
                # Child regions use inherited IDs and never run independent simple/scotch partitioning.
                directory = stage / 'system' / name
                dictionary = directory / 'decomposeParDict'
                write_decompose_dict(dictionary, count)
            run('decomposePar', '-allRegions', '-time', '0', '-fileHandler', 'uncollated')

            serial_cells = {name: labels(stage / 'constant' / name / 'polyMesh/cellRegionAddressing')
                            for name in names}
            serial_faces = {name: labels(stage / 'constant' / name / 'polyMesh/faceRegionAddressing')
                            for name in names}
            serial_boundaries = {name: labels(stage / 'constant' / name / 'polyMesh/boundaryRegionAddressing')
                                 for name in names}
            serial_points = {name: labels(stage / 'constant' / name / 'polyMesh/pointRegionAddressing')
                             for name in names}
            assignments = labels(stage / 'constant/cellDecomposition')
            # serial_* stores serial child-to-parent maps. Compose these with ProcAddressing
            # to obtain rank-local child-to-parent maps without changing mesh or field ordering.
            checked, checked_faces = 0, 0
            for rank in range(count):
                proc = stage / f'processor{rank}'
                parent_mesh = proc / 'constant/polyMesh'
                parent_cells = labels(parent_mesh / 'cellProcAddressing')
                parent_faces = labels(parent_mesh / 'faceProcAddressing')
                parent_points = labels(parent_mesh / 'pointProcAddressing')
                parent_boundaries = labels(parent_mesh / 'boundaryProcAddressing')
                cell_lookup = {global_id: local for local, global_id in enumerate(parent_cells)}
                # Parent inverse maps convert serial to local indices; face maps also retain orientation.
                face_lookup = {abs(global_id)-1: (local, 1 if global_id > 0 else -1)
                               for local, global_id in enumerate(parent_faces)}
                point_lookup = {global_id: local for local, global_id in enumerate(parent_points)}
                boundary_lookup = {global_id: local for local, global_id in enumerate(parent_boundaries)
                                   if global_id >= 0}
                parent_patches = patches(parent_mesh / 'boundary')
                for name in names:
                    child = proc / 'constant' / name / 'polyMesh'
                    child_cells = labels(child / 'cellProcAddressing')
                    local_cells = []
                    for serial_id in child_cells:
                        # Local child cell -> serial child cell -> serial parent cell -> local parent cell.
                        # Both must belong to the same rank for coupling through the existing local cellMap.
                        global_id = serial_cells[name][serial_id]
                        if assignments[global_id] != rank or global_id not in cell_lookup:
                            raise RuntimeError(f'Nonlocal parent cell: rank {rank}, {name}')
                        local_cells.append(cell_lookup[global_id]); checked += 1
                    write_labels(child / 'cellRegionAddressing', local_cells)

                    local_faces = []
                    for serial_id in labels(child / 'faceProcAddressing'):
                        # The local-child to serial-parent face orientation is the product of both mapping signs.
                        global_face = (1 if serial_id > 0 else -1)*serial_faces[name][abs(serial_id)-1]
                        if abs(global_face)-1 not in face_lookup:
                            raise RuntimeError(f'Nonlocal parent face: rank {rank}, {name}')
                        local, parent_sign = face_lookup[abs(global_face)-1]
                        mapped = (1 if global_face > 0 else -1)*parent_sign*(local+1)
                        # Combine the parent local-face orientation to obtain its signed local face index.
                        # Map back through parent ProcAddressing to verify both the index and orientation.
                        if (1 if mapped > 0 else -1)*parent_faces[abs(mapped)-1] != global_face:
                            raise RuntimeError(f'Face orientation mismatch: rank {rank}, {name}')
                        local_faces.append(mapped); checked_faces += 1
                    write_labels(child / 'faceRegionAddressing', local_faces)

                    local_points = []
                    for serial_id in labels(child / 'pointProcAddressing'):
                        # Point indices have no orientation sign; compose serial and local inverse maps.
                        global_id = serial_points[name][serial_id]
                        if global_id not in point_lookup:
                            raise RuntimeError(f'Nonlocal parent point: rank {rank}, {name}')
                        local_points.append(point_lookup[global_id])
                    write_labels(child / 'pointRegionAddressing', local_points)

                    local_boundaries = []
                    child_patches = patches(child / 'boundary')
                    child_boundary_ids = labels(child / 'boundaryProcAddressing')
                    if len(child_patches) != len(child_boundary_ids):
                        raise RuntimeError(f'Boundary addressing size mismatch: rank {rank}, {name}')
                    for patch, serial_id in zip(child_patches, child_boundary_ids):
                        if serial_id >= 0:
                            # For existing boundaries, locate the serial parent patch, then its local parent patch.
                            # An internal region cut is not a parent boundary; mark it with -1.
                            parent_id = serial_boundaries[name][serial_id]
                            mapped = boundary_lookup[parent_id] if parent_id >= 0 else -1
                        else:
                            # A new processor patch has no serial child patch index;
                            # use its mapped parent-local faces to locate the corresponding parent processor patch.
                            # A newly created processor patch belongs to the parent
                            # processor patch containing its mapped local faces.
                            indices = set()
                            for face in local_faces[patch['startFace']:patch['startFace']+patch['nFaces']]:
                                face_id = abs(face)-1
                                matches = [index for index, parent_patch in enumerate(parent_patches)
                                           if parent_patch['startFace'] <= face_id <
                                           parent_patch['startFace']+parent_patch['nFaces']]
                                if len(matches) != 1:
                                    raise RuntimeError(f'Processor face is not on parent boundary: {name}')
                                indices.add(matches[0])
                            if len(indices) > 1:
                                raise RuntimeError(f'Processor patch spans multiple parent patches: {name}')
                            mapped = next(iter(indices)) if indices else -1
                        local_boundaries.append(mapped)
                    write_labels(child / 'boundaryRegionAddressing', local_boundaries)
            log.write(f'PASS: {checked} child cells have matching local parent cells; '
                      f'{checked_faces} faces have matching IDs and orientation\n')

        # Keep any existing processor output recoverable, including collated output.
        backup = case / '.partition-backups' / str(time.time_ns())
        moved, installed = [], []
        # Back up existing outputs before installation and restore on failure; preserve the parent dictionary.
        try:
            for path in case.iterdir():
                if path.is_dir() and re.fullmatch(r'processor\d+|processors\d+(?:_\d+-\d+)?', path.name):
                    backup.mkdir(parents=True, exist_ok=True)
                    shutil.move(str(path), str(backup / path.name)); moved.append(path.name)
            outputs = [f'processor{rank}' for rank in range(count)]
            outputs += ['constant/cellDecomposition', 'constant/cellID']
            outputs += [f'constant/{name}/cellID' for name in names]
            outputs += [f'system/{name}/decomposeParDict' for name in names]
            for name in outputs:
                if (case / name).exists():
                    saved = backup / name
                    saved.parent.mkdir(parents=True, exist_ok=True)
                    shutil.move(str(case / name), str(saved)); moved.append(name)
                shutil.move(str(stage / name), str(case / name)); installed.append(name)
        except Exception:
            for name in installed:
                path = case / name
                if path.is_dir():
                    shutil.rmtree(path)
                else:
                    path.unlink()
            for name in moved:
                shutil.move(str(backup / name), str(case / name))
            raise
        stamp.write_text(json.dumps({'signature': partition_signature(case, names),
                                     'processors': count, 'checkedCells': checked}, indent=2) + '\n')
        print(f'Prepared {count} processors; verified {checked} co-located region cells.')
        print(f'Run: mpirun -np {count} openFuelCell -parallel -fileHandler uncollated')
        if moved:
            print(f'Previous processor output saved in {backup}')


if __name__ == '__main__':
    # Called by make parallel, or directly with --case and --force.
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--case', type=Path, default=Path.cwd())
    parser.add_argument('--force', action='store_true')
    args = parser.parse_args()
    try:
        partition(args.case.resolve(), args.force)
    except (RuntimeError, OSError, ValueError, subprocess.CalledProcessError) as error:
        print(f'Partition preparation failed: {error}', file=sys.stderr)
        sys.exit(1)
