#!/usr/bin/env python3
# -*- coding: utf-8 -*-
# openFuelCell2
# Multi-region, multiphysics simulation of fuel cells and electrolyzers.
# Derived from openFuelCell.
# Based on OpenFOAM.
# Copyright (C) 2026 Forschungszentrum Jülich GmbH
# SPDX-License-Identifier: GPL-3.0-or-later

"""Prepare all tutorial region meshes without using solver output time directories."""
# Serial preparation: generate/import the parent mesh, renumber, split regions, restore fields, install outputs.
# Example inside this case: python3 tools/prepare_case.py --case .
# --mesh block runs blockMesh; existing reuses the parent mesh; unv imports the --unv file.
# Inputs: system, constant and 0.orig. Outputs: parent/region polyMesh, 0, log.mesh
# and .mesh-prepared.json. Previous meshes and initial fields are saved in .mesh-backups.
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


FOAM_FILE_BANNER = r"""/*---------------------------------------------------------------------------*\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Derived from openFuelCell.
    Based on OpenFOAM.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later
\*---------------------------------------------------------------------------*/
"""


def copy_inputs(source, target):
    """Copy case configuration into staging, using 0.orig as the initial-field template.

    source and target are Paths; exclude existing polyMesh and selected generated mapping files.
    Staging uses controlDict.mesh; the original case run controlDict is preserved.
    """
    shutil.copytree(source / 'system', target / 'system')
    shutil.copytree(source / 'constant', target / 'constant',
                    ignore=shutil.ignore_patterns('polyMesh', 'cellID', 'cellToRegion'))
    shutil.copytree(source / '0.orig', target / '0')
    control = source / 'system/controlDict.mesh'
    if control.is_file():
        shutil.copy2(control, target / 'system/controlDict')


def regions(case):
    """Read physical and electrical region names using foamDictionary.

    Let OpenFOAM parse the dictionary, then extract names from groups such as fluid (...).
    The returned list excludes the default parent mesh, region0.
    """
    result = subprocess.run(['foamDictionary', str(case / 'constant/regionProperties'),
                             '-entry', 'regions', '-value'], check=True,
                            capture_output=True, text=True)
    names = []
    for _, group in re.findall(r'(\w+)\s*\(([^()]*)\)', result.stdout):
        names.extend(group.split())
    if not names or any(not re.fullmatch(r'[A-Za-z0-9_]+', n) for n in names):
        raise RuntimeError('Cannot read region names from constant/regionProperties')
    return names


def fingerprint(case, mesh, unv):
    """Return a SHA256 fingerprint used to decide whether mesh preparation is needed.

    mesh selects the preparation mode; unv is an optional import file. Include the script,
    OpenFOAM version, configuration and templates; existing mode also includes parent mesh files.
    """
    digest = hashlib.sha256()
    digest.update(Path(__file__).read_bytes())
    digest.update((mesh + os.environ.get('WM_PROJECT_VERSION', '')).encode())
    for folder in ('system', 'constant', '0.orig'):
        for path in sorted((case / folder).rglob('*')):
            relative = path.relative_to(case)
            if not path.is_file() or 'polyMesh' in relative.parts:
                continue
            # Partition settings, generated IDs and run controls are not serial geometry inputs.
            # Switching simple/scotch or changing simulation duration therefore does not trigger remeshing.
            if path.name in ('cellID', 'cellDecomposition', 'cellToRegion', 'decomposeParDict') or relative == Path('system/controlDict'):
                continue
            digest.update(str(relative).encode())
            digest.update(path.read_bytes())
    if unv:
        digest.update(unv.read_bytes())
    if mesh == 'existing':
        for path in sorted((case / 'constant/polyMesh').rglob('*')):
            if path.is_file():
                digest.update(str(path.relative_to(case)).encode())
                digest.update(path.read_bytes())
    return digest.hexdigest()


def ready(case, names):
    """Return whether the parent mesh, declared region meshes and initial-field directories exist.

    This checks required files only; it does not replace checkMesh quality checks.
    The fuel-cell splitting workflow also requires regional cellRegionAddressing files.
    """
    for name in [None] + names:
        mesh = case / 'constant' / (name or '') / 'polyMesh'
        if not all((mesh / f).is_file() or (mesh / (f + '.gz')).is_file()
                   for f in ('points', 'faces', 'owner', 'neighbour', 'boundary')):
            return False
        if name and not (case / '0' / name).is_dir():
            return False
        if name and (case / 'system/topoSetDict.afei').exists():
            if not (mesh / 'cellRegionAddressing').exists():
                return False
    return (case / '0').is_dir()


def prepare(args):
    """Validate inputs, check caching, prepare staged meshes and install outputs with backups.

    args comes from command-line parsing below. Tool failures raise exceptions and return a nonzero exit code.
    If installation fails, remove newly installed outputs and restore the backed-up originals.
    """
    case = args.case.resolve()
    # Check directories and tools before modifying anything; templates and OpenFOAM must be available.
    for part in ('system', 'constant', '0.orig'):
        if not (case / part).is_dir():
            raise RuntimeError(f'Missing {case / part}')
    required = ['foamDictionary', 'splitMeshRegions']
    required += {'block': ['blockMesh', 'renumberMesh'],
                 'existing': [], 'unv': ['ideasUnvToFoam', 'renumberMesh']}[args.mesh]
    if (case / 'system/topoSetDict.afei').is_file():
        required.append('topoSet')
    for command in required:
        if not shutil.which(command):
            raise RuntimeError(f'{command} is unavailable; source OpenFOAM and build project tools first')
    unv = args.unv.resolve() if args.unv else None
    if args.mesh == 'unv' and (unv is None or not unv.is_file()):
        raise RuntimeError('--mesh unv requires --unv PATH')
    names = regions(case)
    signature = fingerprint(case, args.mesh, unv)
    stamp = case / '.mesh-prepared.json'
    # Skip only when fingerprints match and outputs exist; --force bypasses caching.
    if not args.force and stamp.is_file() and ready(case, names):
        if json.loads(stamp.read_text()).get('signature') == signature:
            print(f'{case.name}: mesh is up to date; use --force to rebuild')
            return

    # Build in a fresh local staging directory: output times and processors
    # from previous solver runs cannot affect splitMeshRegions.
    log = case / 'log.mesh'
    with tempfile.TemporaryDirectory(prefix='.mesh-stage-', dir=case) as work:
        # TemporaryDirectory cleans staging on normal exit or exception.
        # Generation operates on staged inputs before any existing case mesh is replaced.
        stage = Path(work)
        copy_inputs(case, stage)
        with log.open('w') as stream:
            def run(*command):
                """Run a staged command, merge its logs and stop on a nonzero exit code."""
                print('  ' + ' '.join(command), flush=True)
                stream.write('\n$ ' + ' '.join(command) + '\n')
                stream.flush()
                subprocess.run(command, cwd=stage, stdout=stream,
                               stderr=subprocess.STDOUT, check=True)

            if args.mesh == 'existing':
                shutil.copytree(case / 'constant/polyMesh', stage / 'constant/polyMesh')
            else:
                if args.mesh == 'block':
                    run('blockMesh')
                else:
                    run('ideasUnvToFoam', str(unv))
                run('renumberMesh', '-overwrite')

            master = stage / 'constant/polyMesh'
            if (stage / 'system/topoSetDict.afei').is_file():
                # Physical-field regions overlap spatially, so separate split passes are required:
                # afei selects fluid/solid regions, phiE electronic conductors and phiI ionic conductors.
                # Replace splitting cellZones for each pass, then restore the parent material zones.
                run('topoSet', '-dict', 'system/topoSetDict.zoneToSet', '-noZero', '-constant')
                original_zones = (master / 'cellZones').read_bytes()
                for suffix in ('afei', 'phiE', 'phiI'):
                    (master / 'cellZones').unlink(missing_ok=True)
                    run('topoSet', '-dict', f'system/topoSetDict.{suffix}', '-noZero', '-constant')
                    run('splitMeshRegions', '-cellZonesOnly', '-overwrite')
                (master / 'cellZones').write_bytes(original_zones)
                for name in names:
                    # Region-specific topoSetDict files create local catalyst-layer and other cellZones.
                    if (stage / 'system' / name / 'topoSetDict').is_file():
                        run('topoSet', '-region', name)
            else:
                run('splitMeshRegions', '-cellZonesOnly', '-overwrite')

        # Only install declared regions. phiE0/phiI0 helper regions remain
        # disposable staging output; no case configuration is deleted.
        shutil.rmtree(stage / '0')
        # splitMeshRegions may generate or modify fields; restore final initial fields from their templates.
        shutil.copytree(case / '0.orig', stage / '0')
        if not ready(stage, names):
            raise RuntimeError(f'Incomplete region meshes; see {log}')
        outputs = [Path('constant/polyMesh'), Path('0')]
        outputs += [Path('constant') / name / 'polyMesh' for name in names]
        for parent in [Path('constant')] + [Path('constant') / n for n in names]:
            for name in ('cellToRegion', 'cellID'):
                if (stage / parent / name).is_file():
                    outputs.append(parent / name)

        backup = case / '.mesh-backups' / (
            time.strftime('%Y%m%d-%H%M%S') + '-' + str(time.time_ns())
        )
        installed, moved = [], []
        # moved records recoverable originals; installed records newly installed outputs.
        try:
            for relative in outputs:
                destination = case / relative
                if destination.exists():
                    saved = backup / relative
                    saved.parent.mkdir(parents=True, exist_ok=True)
                    shutil.move(str(destination), str(saved))
                    moved.append(relative)
                destination.parent.mkdir(parents=True, exist_ok=True)
                shutil.move(str(stage / relative), str(destination))
                installed.append(relative)
        except Exception:
            # Roll back installation: remove only new outputs, then move originals back into place.
            for relative in reversed(installed):
                path = case / relative
                if path.is_dir():
                    shutil.rmtree(path)
                else:
                    path.unlink()
            for relative in moved:
                shutil.move(str(backup / relative), str(case / relative))
            raise
        # Preserve an existing run control dictionary; initialise only if absent.
        if not (case / 'system/controlDict').exists():
            shutil.copy2(case / 'system/controlDict.run', case / 'system/controlDict')
        stamp.write_text(json.dumps({'signature': fingerprint(case, args.mesh, unv),
                                     'regions': names, 'mesh': args.mesh}, indent=2) + '\n')
        print(f'{case.name}: prepared {len(names)} regions; log: {log}')
        if moved:
            print(f'Previous meshes and initial fields saved in {backup}')


if __name__ == '__main__':
    # --case selects the case; --mesh its mesh source; --unv the import file; --force forces rebuilding.
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--case', type=Path, default=Path.cwd())
    parser.add_argument('--mesh', choices=('block', 'existing', 'unv'), default='block')
    parser.add_argument('--unv', type=Path)
    parser.add_argument('--force', action='store_true')
    args = parser.parse_args()
    try:
        prepare(args)
    except (RuntimeError, OSError, ValueError, subprocess.CalledProcessError) as error:
        print(f'Mesh preparation failed: {error}', file=sys.stderr)
        sys.exit(1)
