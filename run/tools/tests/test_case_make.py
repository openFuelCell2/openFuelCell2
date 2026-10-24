# openFuelCell2
# Multi-region, multiphysics simulation of fuel cells and electrolyzers.
# Derived from openFuelCell.
# Based on OpenFOAM.
# Copyright (C) 2026 Forschungszentrum Jülich GmbH
# SPDX-License-Identifier: GPL-3.0-or-later

"""Exercise case-local Make workflows without meshing or running a CFD solver."""

from pathlib import Path
import os
import shutil
import subprocess
import tempfile
import unittest


TOOLS = Path(__file__).resolve().parents[1]
RUN = TOOLS.parent


class CaseMakeTests(unittest.TestCase):
    def setUp(self):
        self.workspace = tempfile.TemporaryDirectory(prefix='case-make-test-')
        self.addCleanup(self.workspace.cleanup)
        self.case = Path(self.workspace.name) / 'case'
        self.case.mkdir()
        shutil.copyfile(RUN / 'SOFC/Makefile', self.case / 'Makefile')
        shutil.copytree(RUN / 'SOFC/tools', self.case / 'tools',
                        ignore=shutil.ignore_patterns('__pycache__'))

    def make(self, *args, env=None):
        return subprocess.run(
            ['make', '--no-print-directory', '-C', str(self.case),
             *args],
            capture_output=True, text=True, env=env,
        )

    def test_all_tutorials_parse(self):
        cases = sorted(RUN.glob('*/Makefile')) + sorted(RUN.glob('CHT/*/Makefile'))
        self.assertGreater(len(cases), 0)
        for makefile in cases:
            with self.subTest(case=makefile.parent.name):
                result = subprocess.run(
                    ['make', '--no-print-directory', '-n', '-C', str(makefile.parent),
                     'mesh', 'preprocessing', 'parallel', 'srun', 'run',
                     'reconstruct', 'view', 'clean'],
                    capture_output=True, text=True,
                )
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertIn('--mesh existing', result.stdout)
                self.assertIn('partition_case.py', result.stdout)
                self.assertIn('foamToVTK -allRegions', result.stdout)
                self.assertIn('reconstructPar -allRegions', result.stdout)
                solver = ('chtMultiRegionSimpleFoam' if
                          makefile.parent.name == 'chtMultiRegionSimpleFoam' else
                          'openFuelCell')
                self.assertIn(f'{solver}  | tee log.run', result.stdout)

    def test_copied_tutorials_have_local_tools(self):
        cases = sorted(RUN.glob('*/Makefile')) + sorted(RUN.glob('CHT/*/Makefile'))
        for index, makefile in enumerate(cases):
            with self.subTest(case=makefile.parent.name):
                self.assertNotRegex(makefile.read_text(), r'(?m)^\s*-?include\s')
                copied = Path(self.workspace.name) / f'copied case {index}'
                copied.mkdir()
                shutil.copyfile(makefile, copied / 'Makefile')
                shutil.copytree(makefile.parent / 'tools', copied / 'tools',
                                ignore=shutil.ignore_patterns('__pycache__'))
                result = subprocess.run(
                    ['make', '--no-print-directory', '-C', str(copied), '-n',
                     'mesh', 'parallel', 'srun', 'reconstruct', 'view'],
                    capture_output=True, text=True)
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertIn(str(copied / 'tools/prepare_case.py'), result.stdout)
                self.assertIn(str(copied / 'tools/partition_case.py'), result.stdout)
                for helper in ('prepare_case.py', 'partition_case.py'):
                    result = subprocess.run(
                        ['python3', str(copied / 'tools' / helper), '--help'],
                        capture_output=True, text=True)
                    self.assertEqual(result.returncode, 0, result.stderr)

    def test_default_is_non_mutating_help(self):
        result = self.make()
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn('make preprocessing', result.stdout)
        self.assertFalse((self.case / 'log.run').exists())

    def test_serial_solver_failure_propagates_through_tee(self):
        self.assertNotEqual(self.make('srun', 'SOLVER=false').returncode, 0)

    def test_existing_mesh_target_passes_arguments(self):
        result = self.make('preprocessing', 'PYTHON=echo', 'MESH_ARGS=--force')
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn(f'--case {self.case} --mesh existing --force', result.stdout)

    def test_cleanup_refuses_non_case_directory(self):
        sentinel = self.case / 'salome.unv'
        sentinel.write_text('preserve')
        self.assertNotEqual(self.make('clean').returncode, 0)
        self.assertTrue(sentinel.exists())

    def test_cleanup_preserves_templates_physics_and_backups(self):
        # Model v2606's unset optional local, or opt in to an installed cleaner.
        foam = Path(self.workspace.name) / 'foam'
        functions = foam / 'bin/tools/CleanFunctions'
        functions.parent.mkdir(parents=True)
        functions.write_text('cleanCase() { local region; test -z "$region"; }\n')
        (self.case / 'system').mkdir()
        (self.case / 'system/controlDict').write_text('')
        for folder in ('0.orig', '0', 'constant/fuel/polyMesh',
                       'constant/polyMesh', '.mesh-backups/previous',
                       '.partition-backups/previous'):
            (self.case / folder).mkdir(parents=True, exist_ok=True)
        for file in ('constant/fuel/thermo', 'constant/fuel/regionProperties',
                     '0.orig/T', '.mesh-backups/previous/T',
                     '.partition-backups/previous/T', 'constant/fuel/cellID',
                     'constant/cellDecomposition', '.mesh-prepared.json',
                     '.partition-prepared.json', 'salome.unv'):
            (self.case / file).write_text('fixture')
        env = dict(os.environ, WM_PROJECT_DIR=os.environ.get(
            'OPENFOAM_CLEAN_TEST_DIR', str(foam)))
        env.pop('region', None)
        result = self.make('clean', env=env)
        self.assertEqual(result.returncode, 0, result.stderr)
        for file in ('constant/fuel/thermo', 'constant/fuel/regionProperties',
                     '0.orig/T', '.mesh-backups/previous/T',
                     '.partition-backups/previous/T'):
            self.assertTrue((self.case / file).exists(), file)
        for file in ('0', 'constant/polyMesh', 'constant/fuel/polyMesh',
                     'constant/fuel/cellID', 'constant/cellDecomposition',
                     '.mesh-prepared.json', '.partition-prepared.json', 'salome.unv'):
            self.assertFalse((self.case / file).exists(), file)

    def test_external_cleanup_failure_stops_local_deletion(self):
        foam = Path(self.workspace.name) / 'foam'
        functions = foam / 'bin/tools/CleanFunctions'
        functions.parent.mkdir(parents=True)
        functions.write_text('cleanCase() { return 23; }\n')
        for folder in ('0.orig', 'system', 'constant', '0'):
            (self.case / folder).mkdir()
        (self.case / 'system/controlDict').write_text('')
        env = dict(os.environ, WM_PROJECT_DIR=str(foam))
        self.assertNotEqual(self.make('clean', env=env).returncode, 0)
        self.assertTrue((self.case / '0').exists())


if __name__ == '__main__':
    unittest.main()
