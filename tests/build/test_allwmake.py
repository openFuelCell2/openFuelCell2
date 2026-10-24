#!/usr/bin/env python3
"""Check project build-driver failure propagation without compiling code."""

import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest


ROOT = Path(__file__).resolve().parents[2]
COMPONENTS = (
    'regionCourantNo', 'interfacialModels', 'interfacialCompositionModels',
    'derivedFvPatchFields', 'multiPhaseCompressibleTurbulenceModels',
    'fuelCellSystems', 'appSrc', 'decomposeParID', 'masterRegionToCell', 'topoSet',
)


class BuildDriverTests(unittest.TestCase):
    """Replace OpenFOAM commands with disposable deterministic fixtures."""

    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory(prefix='ofc-build-test-')
        self.addCleanup(self.temporary.cleanup)
        self.directory = Path(self.temporary.name)
        self.tree = self.directory / 'build tree'
        for relative in ('', 'libSrc', 'tools'):
            target = self.tree / relative / 'Allwmake'
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copy2(ROOT / 'src' / relative / 'Allwmake', target)
        for component in COMPONENTS:
            parent = ('tools' if component in COMPONENTS[-3:] else 'libSrc')
            path = self.tree / parent / component
            if component == 'appSrc':
                path = self.tree / component
            path.mkdir(parents=True, exist_ok=True)

        parser = self.directory / 'foam/wmake/scripts/AllwmakeParseArguments'
        parser.parent.mkdir(parents=True)
        parser.write_text('if [ -z "${WM_CONTINUE_ON_ERROR:-}" ]; then\n'
                          '    set -e\nfi\n')
        commands = self.directory / 'bin'
        commands.mkdir()
        mock = ('#!/usr/bin/env python3\n'
                'import json, os, pathlib, sys\n'
                'name = pathlib.Path(sys.argv[0]).name\n'
                'target = sys.argv[-1] if len(sys.argv) > 1 else pathlib.Path.cwd().name\n'
                'with open(os.environ["BUILD_TEST_LOG"], "a") as stream:\n'
                '    stream.write(json.dumps([name, target]) + "\\n")\n'
                'sys.exit(17 if name + ":" + target == os.environ.get("BUILD_TEST_FAIL") else 0)\n')
        for name in ('wmake', 'wmakeLnInclude'):
            path = commands / name
            path.write_text(mock)
            path.chmod(0o755)
        self.log = self.directory / 'commands.jsonl'
        self.environment = dict(os.environ, WM_PROJECT_DIR=str(parser.parents[2]),
                                PATH=str(commands) + os.pathsep + os.environ['PATH'],
                                BUILD_TEST_LOG=str(self.log), BUILD_TEST_FAIL='',
                                WM_CONTINUE_ON_ERROR='')

    def run_driver(self, fail='', keep_going=False):
        self.log.unlink(missing_ok=True)
        environment = dict(self.environment, BUILD_TEST_FAIL=fail,
                           WM_CONTINUE_ON_ERROR='true' if keep_going else '')
        result = subprocess.run(['sh', str(self.tree / 'Allwmake')],
                                env=environment, capture_output=True, text=True)
        calls = [json.loads(line) for line in self.log.read_text().splitlines()]
        return result, calls

    def test_successful_dependency_order(self):
        result, calls = self.run_driver()
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(calls[0], ['wmakeLnInclude', 'fuelCellSystems'])
        self.assertEqual([target for tool, target in calls if tool == 'wmake'],
                         list(COMPONENTS))

    def test_component_failures_stop_the_driver(self):
        failures = ['wmakeLnInclude:fuelCellSystems']
        failures += ['wmake:' + component for component in COMPONENTS]
        for keep_going in (False, True):
            for failure in failures:
                with self.subTest(failure=failure, keep_going=keep_going):
                    result, calls = self.run_driver(failure, keep_going)
                    self.assertEqual(result.returncode, 17, result.stderr)
                    self.assertEqual(':'.join(calls[-1]), failure)


if __name__ == '__main__':
    unittest.main()
