# openFuelCell2
# Multi-region, multiphysics simulation of fuel cells and electrolyzers.
# Copyright (C) 2026 Forschungszentrum Jülich GmbH
# SPDX-License-Identifier: GPL-3.0-or-later

"""Case discovery and native dictionary editing for the optional workbench."""

import difflib
import hashlib
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile
import uuid


INPUTS = ('system', 'constant', '0.orig')
GENERATED = {'polyMesh', 'cellID', 'cellDecomposition', 'cellToRegion'}


def text(path):
    """Read bounded UTF-8 configuration, not binary meshes or large field output."""
    if path.stat().st_size > 2 * 1024 * 1024:
        raise ValueError('Configuration exceeds the 2 MiB editor limit')
    return path.read_text(encoding='utf-8')


def revision(content):
    return hashlib.sha256(content.encode('utf-8')).hexdigest()


def literal_regions(content):
    """Preview literal region groups only; this is not an OpenFOAM parser."""
    content = re.sub(r'/\*.*?\*/|//[^\n]*', '', content, flags=re.S)
    return [{'type': kind, 'name': name}
            for kind, names in re.findall(
                r'\b(fluid|solid|electric)\s*\(([^()]*)\)', content)
            for name in names.split()]


class Cases:
    """Keep shipped templates read-only and operate on explicit working copies."""

    def __init__(self, templates, workspace):
        self.roots = {'templates': Path(templates).resolve(),
                      'workspace': Path(workspace).resolve()}
        templates, workspace = self.roots.values()
        if (templates == workspace or templates in workspace.parents
                or workspace in templates.parents):
            raise ValueError('The workspace must not overlap the read-only templates')
        self.roots['workspace'].mkdir(parents=True, exist_ok=True)
        self.state = self.roots['workspace'] / '.workbench'

    def path(self, case_id, writable=False):
        group, relative = case_id.split('/', 1)
        root = self.roots[group]
        path = (root / relative).resolve()
        path.relative_to(root)
        if path == root or not (path / 'Makefile').is_file():
            raise ValueError('Select a case with a case-local Makefile')
        if writable and group != 'workspace':
            raise ValueError('Templates are read-only; create a working copy first')
        return path

    def list(self):
        result = []
        for group, root in self.roots.items():
            for makefile in sorted(list(root.glob('*/Makefile'))
                                   + list(root.glob('CHT/*/Makefile'))):
                relative = makefile.parent.relative_to(root).as_posix()
                if not relative.startswith('.'):
                    result.append({'id': group + '/' + relative,
                                   'name': relative, 'group': group})
        return result

    def config_path(self, case_id, relative, writable=False):
        case = self.path(case_id, writable)
        parts = Path(relative).parts
        if (not parts or parts[0] not in INPUTS
                or any(p.startswith('.') or p in GENERATED for p in parts[1:])):
            raise ValueError('Only system, constant and 0.orig inputs are editable')
        if (writable and parts[0] == 'system' and len(parts) > 2
                and parts[-1] == 'decomposeParDict'):
            raise ValueError('Sub-mesh partitions inherit the main system/decomposeParDict')
        path = (case / relative).resolve()
        path.relative_to(case)
        if not path.is_file():
            raise ValueError('Configuration file does not exist')
        return path

    def detail(self, case_id):
        case = self.path(case_id)
        files = []
        for folder in INPUTS:
            for path in sorted((case / folder).rglob('*')):
                relative = path.relative_to(case)
                if (path.is_file() and not path.is_symlink()
                        and not any(p.startswith('.') or p in GENERATED
                                    for p in relative.parts[1:])):
                    files.append(relative.as_posix())
        regions_file = case / 'constant/regionProperties'
        regions = literal_regions(text(regions_file)) if regions_file.is_file() else []
        mole_inputs = sorted(p.relative_to(case).as_posix()
                             for p in (case / '0.orig').glob('*/X.*'))
        existing_y = []
        for relative in mole_inputs:
            source = Path(relative)
            native = case / '0' / source.parent.name / source.name[2:]
            if native.is_file():
                existing_y.append(native.relative_to(case).as_posix())
        return {'id': case_id, 'path': str(case), 'files': files, 'regions': regions,
                'readonly': case_id.startswith('templates/'),
                'main_mesh_present': any((case / 'constant/polyMesh' / name).is_file()
                                         for name in ('points', 'points.gz')),
                'processors': sum(path.is_dir() for path in case.glob('processor[0-9]*')),
                'mole_inputs': mole_inputs, 'existing_y': existing_y,
                'residual_plot': (case / 'ResidualPlot').is_file()}

    def read(self, case_id, relative):
        content = text(self.config_path(case_id, relative))
        return {'text': content, 'revision': revision(content)}

    def clone(self, case_id, name):
        if not re.fullmatch(r'[A-Za-z0-9][A-Za-z0-9_-]{0,79}', name):
            raise ValueError('Use 1-80 letters, digits, underscores or hyphens')
        source = self.path(case_id)
        root = self.roots['workspace']
        destination = root / name
        if destination.exists():
            raise ValueError('The destination already exists; choose a new name')
        with tempfile.TemporaryDirectory(prefix='.clone-', dir=root) as temporary:
            stage = Path(temporary) / name
            stage.mkdir()
            for folder in (*INPUTS, 'tools'):
                if (source / folder).is_dir():
                    shutil.copytree(source / folder, stage / folder, symlinks=True,
                                    ignore=shutil.ignore_patterns(
                                        '.*', *GENERATED, '__pycache__', '*.pyc', '*~'))
            for filename in ('Makefile', 'ResidualPlot', 'README.md', 'salomeMesh.py'):
                if (source / filename).is_file():
                    shutil.copy2(source / filename, stage / filename)
            stage.rename(destination)
        return 'workspace/' + name

    def edit(self, case_id, relative, content, expected, save=False):
        path = self.config_path(case_id, relative, writable=True)
        original = text(path)
        if revision(original) != expected:
            raise ValueError('File changed outside the editor; reload before saving')
        if len(content.encode('utf-8')) > 2 * 1024 * 1024:
            raise ValueError('Configuration exceeds the 2 MiB editor limit')
        checker = shutil.which('foamDictionary')
        if save and not checker:
            raise ValueError('Load OpenFOAM before saving; foamDictionary is required')
        # Place the candidate beside the input so relative includes retain their base.
        with tempfile.NamedTemporaryFile(mode='w', encoding='utf-8',
                                         prefix='.workbench-', dir=path.parent,
                                         delete=False) as stream:
            stream.write(content)
            candidate = Path(stream.name)
        try:
            if checker:
                case = self.path(case_id)
                checked = subprocess.run(
                    [checker, '-disableFunctionEntries', '-keywords', str(candidate)],
                    cwd=case, env=dict(os.environ, PWD=str(case)),
                    capture_output=True, text=True, timeout=20)
                if checked.returncode:
                    raise ValueError(checked.stderr[-4000:] or checked.stdout[-4000:])
            result = {'diff': ''.join(difflib.unified_diff(
                original.splitlines(True), content.splitlines(True),
                fromfile=relative, tofile=relative)),
                'checked': bool(checker), 'revision': revision(original)}
            if save and original != content:
                if text(path) != original:
                    raise ValueError('File changed during syntax checking; reload before saving')
                backup = self.state / 'backups' / uuid.uuid4().hex / relative
                backup.parent.mkdir(parents=True)
                shutil.copy2(path, backup)
                # Retain permissions; replace only the explicitly selected text file.
                os.chmod(candidate, path.stat().st_mode & 0o777)
                candidate.replace(path)
                result.update(revision=revision(content), backup=str(backup))
            return result
        finally:
            candidate.unlink(missing_ok=True)
