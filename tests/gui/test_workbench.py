# openFuelCell2
# Copyright (C) 2026 Forschungszentrum Jülich GmbH
# SPDX-License-Identifier: GPL-3.0-or-later

"""Exercise the workbench on disposable cases, without running a CFD solver."""

import json
import os
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import threading
import unittest
from unittest.mock import patch
from urllib.error import HTTPError
from urllib.request import Request, urlopen


ROOT = Path(__file__).resolve().parents[2]
TEMPLATE_NAMES = {
    path.parent.relative_to(ROOT / 'run').as_posix()
    for path in (ROOT / 'run').rglob('Makefile')
    if (path.parent / 'system/controlDict').is_file()
}
sys.path.insert(0, str(ROOT / 'gui'))
from case_io import Cases, literal_regions
from logs import parse_log, read_log
from workbench import Handler, Workbench, ThreadingHTTPServer, partial


class CaseTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix='ofc-gui-test-')
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.cases = Cases(ROOT / 'run', self.root / 'cases')
        self.case_id = self.cases.clone('templates/SOFC_X', 'SOFC_X-work')
        self.case = self.cases.path(self.case_id)
        # Keep editing fixtures independent of the shipped numerical defaults.
        solution = self.case / 'system/fvSolution'
        solution.write_text(re.sub(r'\bnCouplingIter\s+\d+;',
                                   'nCouplingIter    3;', solution.read_text()))

    def test_discovery_and_literal_regions(self):
        self.assertEqual({c['name'] for c in self.cases.list()
                          if c['group'] == 'templates'}, TEMPLATE_NAMES)
        detail = self.cases.detail(self.case_id)
        self.assertEqual(len(detail['regions']), 7)
        self.assertEqual(len(detail['mole_inputs']), 4)
        self.assertFalse(detail['main_mesh_present'])
        self.assertNotIn('constant/polyMesh/points', detail['files'])
        self.assertEqual(literal_regions('// fluid (wrong)\nfluid (fuel);'),
                         [{'type': 'fluid', 'name': 'fuel'}])

    def test_clone_excludes_results(self):
        (self.case / 'constant/polyMesh').mkdir()
        (self.case / 'constant/polyMesh/points').write_text('mesh')
        (self.case / '0').mkdir()
        (self.case / 'processor0').mkdir()
        second = self.cases.clone(self.case_id, 'second')
        copied = self.cases.path(second)
        self.assertFalse((copied / 'constant/polyMesh').exists())
        self.assertFalse((copied / '0').exists())
        self.assertFalse((copied / 'processor0').exists())
        self.assertTrue((copied / 'tools/partition_case.py').is_file())
        with self.assertRaises(ValueError):
            self.cases.clone(self.case_id, 'second')

    def test_template_and_path_protection(self):
        with self.assertRaises(ValueError):
            Cases(ROOT / 'run', ROOT / 'run')
        original = self.cases.read('templates/SOFC_X', 'system/fvSolution')
        with self.assertRaises(ValueError):
            self.cases.edit('templates/SOFC_X', 'system/fvSolution',
                            original['text'], original['revision'], save=True)
        for name in ('../Makefile', 'system/../../other', '/etc/passwd'):
            with self.subTest(name=name), self.assertRaises(ValueError):
                self.cases.config_path(self.case_id, name)
        outside = self.root / 'outside'
        outside.write_text('private')
        (self.case / 'system/linked').symlink_to(outside)
        with self.assertRaises(ValueError):
            self.cases.read(self.case_id, 'system/linked')
        with self.assertRaisesRegex(ValueError, 'inherit the main'):
            self.cases.config_path(self.case_id, 'system/fuel/decomposeParDict', writable=True)

    def test_preview_without_openfoam_and_stale_revision(self):
        original = self.cases.read(self.case_id, 'system/fvSolution')
        changed = original['text'].replace('nCouplingIter    3;', 'nCouplingIter    2;')
        with patch('case_io.shutil.which', return_value=None):
            result = self.cases.edit(self.case_id, 'system/fvSolution', changed,
                                     original['revision'])
            self.assertIn('+nCouplingIter    2;', result['diff'])
            self.assertFalse(result['checked'])
            with self.assertRaises(ValueError):
                self.cases.edit(self.case_id, 'system/fvSolution', changed,
                                original['revision'], save=True)
        self.assertEqual(self.cases.read(self.case_id, 'system/fvSolution'), original)
        with self.assertRaises(ValueError):
            self.cases.edit(self.case_id, 'system/fvSolution', changed, 'stale')
        self.assertFalse(list((self.case / 'system').glob('.workbench-*')))

    def test_save_backup_and_checker_failure(self):
        original = self.cases.read(self.case_id, 'system/fvSolution')
        changed = original['text'].replace('nCouplingIter    3;', 'nCouplingIter    2;')
        checked = subprocess.CompletedProcess([], 0, '', '')
        with patch('case_io.shutil.which', return_value='/mock/foamDictionary'), \
                patch('case_io.subprocess.run', return_value=checked):
            result = self.cases.edit(self.case_id, 'system/fvSolution', changed,
                                     original['revision'], save=True)
        self.assertEqual(Path(result['backup']).read_text(), original['text'])
        self.assertEqual(self.cases.read(self.case_id, 'system/fvSolution')['text'], changed)
        failed = subprocess.CompletedProcess([], 1, '', 'FOAM FATAL IO ERROR')
        with patch('case_io.shutil.which', return_value='/mock/foamDictionary'), \
                patch('case_io.subprocess.run', return_value=failed):
            with self.assertRaisesRegex(ValueError, 'FOAM FATAL'):
                self.cases.edit(self.case_id, 'system/fvSolution', 'invalid', result['revision'], save=True)
        self.assertEqual(self.cases.read(self.case_id, 'system/fvSolution')['text'], changed)

    def test_external_edit_during_syntax_check_is_preserved(self):
        original = self.cases.read(self.case_id, 'system/fvSolution')
        path = self.case / 'system/fvSolution'
        def check(*args, **kwargs):
            path.write_text('external edit\n')
            return subprocess.CompletedProcess([], 0, '', '')
        with patch('case_io.shutil.which', return_value='/mock/foamDictionary'), \
                patch('case_io.subprocess.run', side_effect=check):
            with self.assertRaisesRegex(ValueError, 'during syntax checking'):
                self.cases.edit(self.case_id, 'system/fvSolution', 'candidate\n',
                                original['revision'], save=True)
        self.assertEqual(path.read_text(), 'external edit\n')


class LogTests(unittest.TestCase):
    def test_context_and_all_coupling_samples(self):
        content = '''Time = 0.001
Electrochemical coupling iteration 1/2
Solve for region phiEC:
GAMG: Solving for phi, Initial residual = 1e-2, Final residual = 0
ibar: 8000 voltage: 0.8
Electrochemical coupling iteration 2/2
ibar: 8000 voltage: 0.81
Solve for single phase flow:
GAMG: Solving for p_rgh, Initial residual = 0.05, Final residual = 0
Solving for temperature:
GAMG: Solving for T, Initial residual = 0.1, Final residual = 0
Reaction current hydrogen in phiEA = -0.64 A
End
'''
        result = parse_log(content)
        self.assertEqual(len(result['controls']['phiEC']), 2)
        self.assertEqual(result['controls']['phiEC'][1]['coupling'], 2)
        self.assertIn('unscoped/p_rgh', result['residuals'])
        self.assertIn('main/T', result['residuals'])
        self.assertEqual(result['reactions'][0]['value'], -.64)
        self.assertTrue(result['end_marker'])
        self.assertNotIn('converged', result)

    def test_missing_log_and_bounded_tail(self):
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder) / 'log.run'
            self.assertEqual(read_log(path)['controls'], {})
            path.write_text('unused\n' * 310000 + 'Time = 0.5\nFOAM FATAL ERROR\n')
            result = read_log(path)
            self.assertTrue(result['truncated'])
            self.assertTrue(result['fatal'])
            self.assertEqual(result['last_time'], .5)


class RunnerTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix='ofc-gui-runner-')
        self.addCleanup(self.temp.cleanup)
        self.app = Workbench(ROOT / 'run', Path(self.temp.name) / 'cases')
        self.case_id = self.app.cases.clone('templates/SOFC_X', 'mock')
        self.case = self.app.cases.path(self.case_id)

    def tearDown(self):
        self.app.stop()
        if self.app.process:
            self.app.process.wait(timeout=5)

    def test_command_restrictions(self):
        for target in ('clean', 'mesh; touch injected', 'arbitrary'):
            with self.assertRaises(ValueError):
                self.app.launch(self.case_id, target, 'block')
        with self.assertRaises(ValueError):
            self.app.dispatch('/api/task', {'case': self.case_id, 'target': 'mesh'})
        with patch.dict(os.environ, {'WM_PROJECT_VERSION': ''}):
            with self.assertRaises(ValueError):
                self.app.launch(self.case_id, 'mesh', 'block')

    def test_task_logs_archive_and_failure_status(self):
        # A fixture Makefile replaces the solver; no OpenFOAM command is run.
        (self.case / 'Makefile').write_text('srun:\n\t@echo "Time = 0.001"\n\t@echo "ibar: 8000 voltage: 0.8"\n\t@false\n')
        (self.case / 'log.run').write_text('previous run')
        with patch.dict(os.environ, {'WM_PROJECT_VERSION': 'v2606'}):
            job = self.app.launch(self.case_id, 'srun', 'block')
        self.app.process.wait(timeout=5)
        self.assertEqual(self.app.status()['status'], 'failed')
        folder = Path(job['log']).parent
        self.assertEqual((folder / 'previous.log.run').read_text(), 'previous run')
        self.assertEqual(read_log(Path(job['log']))['controls']['unscoped'][0]['ibar'], 8000)
        self.assertTrue((folder / 'request.json').is_file())

    def test_active_task_blocks_saves_and_second_task(self):
        (self.case / 'Makefile').write_text('mesh:\n\t@sleep 20\n')
        with patch.dict(os.environ, {'WM_PROJECT_VERSION': 'v2606'}):
            self.app.launch(self.case_id, 'mesh', 'existing')
            with self.assertRaises(ValueError):
                self.app.launch(self.case_id, 'mesh', 'block')
        with self.assertRaisesRegex(ValueError, 'Stop the running task'):
            self.app.dispatch('/api/preview', {'case': self.case_id})
        self.assertIn('MESH_ARGS=--mesh existing', self.app.job['command'])
        self.app.stop()
        self.app.process.wait(timeout=5)
        self.assertEqual(self.app.status()['status'], 'terminated')


class HttpTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory(prefix='ofc-gui-http-')
        self.addCleanup(self.temp.cleanup)
        self.app = Workbench(ROOT / 'run', Path(self.temp.name) / 'cases')
        self.server = ThreadingHTTPServer(('127.0.0.1', 0), partial(Handler, app=self.app))
        self.thread = threading.Thread(target=self.server.serve_forever, daemon=True)
        self.thread.start()
        self.addCleanup(self.close)
        self.url = f'http://127.0.0.1:{self.server.server_port}'

    def close(self):
        self.server.shutdown()
        self.server.server_close()
        self.thread.join(timeout=2)

    def request(self, route, data=None, token=True, host=None):
        headers = {'Content-Type': 'application/json'}
        if token:
            headers['X-Workbench-Token'] = self.app.token
        if host:
            headers['Host'] = host
        body = json.dumps(data).encode() if data is not None else None
        return urlopen(Request(self.url + route, data=body, headers=headers), timeout=5)

    def test_assets_and_case_api(self):
        with self.request('/') as response:
            self.assertIn(self.app.token, response.read().decode())
            self.assertIn("frame-ancestors 'none'", response.headers['Content-Security-Policy'])
        with self.request('/app.js') as response:
            self.assertIn('application/javascript', response.headers['Content-Type'])
        with self.request('/api/cases') as response:
            self.assertEqual({case['name'] for case in json.load(response)['cases']},
                             TEMPLATE_NAMES)

    def test_session_and_host_guards(self):
        for route, data, token, host in (
                ('/api/cases', None, False, None),
                ('/api/clone', {'case': 'templates/SOFC_X', 'name': 'blocked'}, False, None),
                ('/', None, True, 'attacker.example')):
            with self.subTest(route=route), self.assertRaises(HTTPError) as error:
                self.request(route, data, token, host)
            self.assertEqual(error.exception.code, 403)

    def test_clone_and_invalid_payload(self):
        with self.request('/api/clone', {'case': 'templates/SOFC_X', 'name': 'http-work'}) as response:
            self.assertEqual(json.load(response)['id'], 'workspace/http-work')
        with self.assertRaises(HTTPError) as error:
            self.request('/api/clone', [])
        self.assertEqual(error.exception.code, 400)


if __name__ == '__main__':
    unittest.main()
