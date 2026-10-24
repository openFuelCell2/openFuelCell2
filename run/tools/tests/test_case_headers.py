# openFuelCell2
# Multi-region, multiphysics simulation of fuel cells and electrolyzers.
# Derived from openFuelCell.
# Based on OpenFOAM.
# Copyright (C) 2026 Forschungszentrum Jülich GmbH
# SPDX-License-Identifier: GPL-3.0-or-later

"""Check tutorial banners and generated OpenFOAM files without running CFD."""

import ast
import os
from pathlib import Path
import sys
import tempfile
import unittest


TOOLS = Path(__file__).resolve().parents[1]
RUN = TOOLS.parent
sys.path.insert(0, str(TOOLS))
import prepare_case
import partition_case


def case_directories():
    """Discover case-local Makefiles, including the nested CHT tutorials."""
    return sorted(p.parent for p in RUN.glob('*/Makefile')) + sorted(
        p.parent for p in RUN.glob('CHT/*/Makefile'))


def input_files(case):
    """Visit maintained inputs, excluding generated meshes, IDs and editor files."""
    for folder in ('0.orig', 'constant', 'system'):
        for root, directories, files in os.walk(case / folder):
            directories[:] = sorted(d for d in directories
                                    if d != 'polyMesh' and not d.startswith('.'))
            for name in sorted(files):
                path = Path(root) / name
                if (not name.startswith('.') and not path.is_symlink()
                        and name not in ('cellID', 'cellDecomposition', 'cellToRegion')):
                    yield path


def script_files():
    """Find workflow scripts without visiting meshes, results or recovery data."""
    yield RUN / 'Makefile'
    for case in case_directories():
        for path in sorted(case.iterdir()):
            if path.is_file() and (path.suffix in ('.py', '.sh')
                                   or path.name in ('Makefile', 'ResidualPlot')):
                yield path
        yield from sorted((case / 'tools').glob('*.py'))
    yield from sorted(TOOLS.glob('*.py'))
    yield from sorted(TOOLS.glob('*.mk'))
    yield from sorted((TOOLS / 'tests').glob('*.py'))


class CaseHeaderTests(unittest.TestCase):
    def test_input_banners(self):
        checked = 0
        for case in case_directories():
            for path in input_files(case):
                text = path.read_text(encoding='utf-8')
                if 'FoamFile' not in text:
                    continue
                with self.subTest(path=path.relative_to(RUN)):
                    self.assertTrue(text.startswith(prepare_case.FOAM_FILE_BANNER))
                checked += 1
        self.assertGreater(checked, 0)

    def test_script_banners(self):
        banner = '\n'.join('# ' + line.strip() for line in
                           prepare_case.FOAM_FILE_BANNER.splitlines()[1:-1])
        for path in script_files():
            with self.subTest(path=path.relative_to(RUN)):
                text = path.read_text(encoding='utf-8')
                lines = text.splitlines(keepends=True)
                if lines and lines[0].startswith('#!'):
                    lines.pop(0)
                if lines and 'coding:' in lines[0]:
                    lines.pop(0)
                self.assertTrue(''.join(lines).startswith(banner + '\n\n'))
                if path.suffix == '.py':
                    ast.parse(text, filename=str(path))

    def test_bundled_helpers_match_shared_algorithm(self):
        for name in ('prepare_case.py', 'partition_case.py'):
            expected = ast.dump(ast.parse((TOOLS / name).read_text(encoding='utf-8')))
            for case in case_directories():
                path = case / 'tools' / name
                with self.subTest(path=path.relative_to(RUN)):
                    actual = ast.dump(ast.parse(path.read_text(encoding='utf-8')))
                    self.assertEqual(actual, expected)

    def test_label_writer_preserves_values(self):
        with tempfile.TemporaryDirectory(prefix='case-header-test-') as folder:
            path = Path(folder) / 'faceRegionAddressing'
            for values in ([], [0], [1, -2, 3]):
                with self.subTest(values=values):
                    partition_case.write_labels(path, values)
                    text = path.read_text(encoding='utf-8')
                    self.assertTrue(text.startswith(prepare_case.FOAM_FILE_BANNER))
                    self.assertIn('class labelList;', text)
                    self.assertIn('object faceRegionAddressing;', text)
                    self.assertEqual(partition_case.labels(path), values)

    def test_manual_dictionary_writer(self):
        with tempfile.TemporaryDirectory(prefix='case-header-test-') as folder:
            path = Path(folder) / 'decomposeParDict'
            partition_case.write_decompose_dict(path, 4)
            text = path.read_text(encoding='utf-8')
            self.assertTrue(text.startswith(prepare_case.FOAM_FILE_BANNER))
            self.assertIn('object decomposeParDict;', text)
            self.assertIn('numberOfSubdomains 4;', text)
            self.assertIn('method manual;', text)
            self.assertIn('manualCoeffs { dataFile "cellID"; }', text)


if __name__ == '__main__':
    unittest.main()
