#!/usr/bin/env python3
# openFuelCell2
# Multi-region, multiphysics simulation of fuel cells and electrolyzers.
# Copyright (C) 2026 Forschungszentrum Jülich GmbH
# SPDX-License-Identifier: GPL-3.0-or-later

"""Run the optional loopback-only openFuelCell2 browser workbench."""

import argparse
from functools import partial
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import json
import os
from pathlib import Path
import secrets
import shutil
import signal
import subprocess
import threading
import time
from urllib.parse import parse_qs, urlsplit
import uuid
import webbrowser

from case_io import Cases
from logs import read_log


ROOT = Path(__file__).resolve().parents[1]
STATIC = Path(__file__).resolve().parent / 'static'
TARGETS = {'mesh', 'preprocessing', 'parallel', 'srun', 'run', 'reconstruct', 'view'}


def environment():
    """Report inherited paths, rather than switching OpenFOAM installations."""
    names = ('make', 'foamDictionary', 'openFuelCell', 'decomposeParID',
             'topoSet', 'decomposePar', 'mpirun', 'gnuplot', 'paraview')
    return {'version': os.environ.get('WM_PROJECT_VERSION', ''),
            'platform': os.environ.get('WM_OPTIONS', ''),
            'project': os.environ.get('WM_PROJECT_DIR', ''),
            'tools': {name: shutil.which(name) for name in names}}


class Workbench:
    """One managed task at a time; all mutations require an explicit request."""

    def __init__(self, templates, workspace):
        self.cases = Cases(templates, workspace)
        self.token = secrets.token_urlsafe(32)
        self.lock = threading.Lock()
        self.job = None
        self.process = None

    def running(self):
        return self.process is not None and self.process.poll() is None

    def status(self):
        if not self.job:
            return None
        result = dict(self.job)
        result['returncode'] = self.process.poll()
        result['status'] = ('stopping' if self.job.get('stopped') else 'running')
        if result['returncode'] is not None:
            result['status'] = ('terminated' if self.job.get('stopped') else
                                'completed' if result['returncode'] == 0 else 'failed')
        return result

    def launch(self, case_id, target, mesh_source):
        if target not in TARGETS or mesh_source not in ('block', 'existing'):
            raise ValueError('Unsupported task or mesh source')
        if self.running():
            raise ValueError('A task is already running')
        case = self.cases.path(case_id, writable=True)
        if os.environ.get('WM_PROJECT_VERSION') not in ('v2606', '2606'):
            raise ValueError('Load the supported OpenFOAM-v2606 environment first')
        command = ['make', '--no-print-directory', target]
        if target in ('mesh', 'parallel') and mesh_source == 'existing':
            command.append('MESH_ARGS=--mesh existing')
        job_id = uuid.uuid4().hex
        folder = self.cases.state / 'jobs' / job_id
        folder.mkdir(parents=True)
        # Case Makefiles overwrite log.run; retain the preceding solver log first.
        if target in ('srun', 'run') and (case / 'log.run').is_file():
            shutil.copy2(case / 'log.run', folder / 'previous.log.run')
        logfile = folder / 'output.log'
        with logfile.open('w', encoding='utf-8') as stream:
            process = subprocess.Popen(
                command, cwd=case, env=dict(os.environ, PWD=str(case)),
                stdout=stream, stderr=subprocess.STDOUT, start_new_session=True)
        self.process = process
        self.job = {'id': job_id, 'case': case_id, 'target': target,
                    'command': command, 'log': str(logfile), 'started': time.time()}
        (folder / 'request.json').write_text(json.dumps(
            {**self.job, 'environment': environment()}, indent=2) + '\n')
        return self.status()

    def stop(self):
        """Terminate only the process group started by this workbench."""
        if self.running():
            try:
                os.killpg(self.process.pid, signal.SIGTERM)
            except ProcessLookupError:
                pass
            self.job['stopped'] = True
        return self.status()

    def dispatch(self, route, data):
        """Serialize saves and task starts so running inputs cannot be edited."""
        case_id = data.get('case', '')
        with self.lock:
            if (route in ('/api/clone', '/api/preview', '/api/save')
                    and self.running() and self.job['case'] == case_id):
                raise ValueError('Stop the running task before editing or copying its inputs')
            if route == '/api/clone':
                return {'id': self.cases.clone(case_id, data['name'])}
            if route == '/api/task':
                if data.get('confirm') is not True:
                    raise ValueError('Confirm the task and its file effects first')
                return self.launch(case_id, data['target'], data.get('mesh_source', 'block'))
            if route == '/api/stop':
                if data.get('confirm') is not True:
                    raise ValueError('Confirm termination first')
                return self.stop()
            if route in ('/api/preview', '/api/save'):
                if route == '/api/save' and data.get('confirm') is not True:
                    raise ValueError('Review and confirm the diff before saving')
                return self.cases.edit(case_id, data['file'], data['text'],
                                       data['revision'], save=route == '/api/save')
        raise ValueError('Unknown operation')


class Handler(BaseHTTPRequestHandler):
    """Serve bundled assets and a same-origin, session-authenticated local API."""

    def __init__(self, *args, app, **kwargs):
        self.app = app
        super().__init__(*args, **kwargs)

    def send(self, status, body, content_type='application/json; charset=utf-8'):
        if not isinstance(body, bytes):
            body = json.dumps(body, allow_nan=False).encode('utf-8')
        self.send_response(status)
        self.send_header('Content-Type', content_type)
        self.send_header('Content-Length', str(len(body)))
        self.send_header('Cache-Control', 'no-store')
        self.send_header('X-Content-Type-Options', 'nosniff')
        self.send_header('Content-Security-Policy',
                         "default-src 'self'; script-src 'self'; style-src 'self'; "
                         "object-src 'none'; frame-ancestors 'none'; base-uri 'none'")
        self.end_headers()
        self.wfile.write(body)

    def authorized(self, api=False):
        host = self.headers.get('Host', '')
        port = self.server.server_port
        if host not in (f'127.0.0.1:{port}', f'localhost:{port}'):
            self.send(403, {'error': 'Use the loopback workbench address'})
            return False
        if api and not secrets.compare_digest(
                self.headers.get('X-Workbench-Token', ''), self.app.token):
            self.send(403, {'error': 'Invalid workbench session'})
            return False
        return True

    def do_GET(self):
        parsed = urlsplit(self.path)
        api = parsed.path.startswith('/api/')
        if not self.authorized(api):
            return
        try:
            query = {k: v[0] for k, v in parse_qs(parsed.query).items()}
            route = parsed.path
            if route == '/api/cases':
                result = {'cases': self.app.cases.list(), 'environment': environment(),
                          'workspace': str(self.app.cases.roots['workspace'])}
            elif route == '/api/case':
                result = self.app.cases.detail(query['case'])
            elif route == '/api/file':
                result = self.app.cases.read(query['case'], query['file'])
            elif route == '/api/status':
                case = self.app.cases.path(query['case'])
                with self.app.lock:
                    job = self.app.status()
                log = Path(job['log']) if job and job['case'] == query['case'] else case / 'log.run'
                result = {'job': job, 'log': read_log(log)}
            else:
                assets = {'/': ('index.html', 'text/html; charset=utf-8'),
                          '/app.js': ('app.js', 'application/javascript; charset=utf-8'),
                          '/style.css': ('style.css', 'text/css; charset=utf-8')}
                if route not in assets:
                    self.send(404, {'error': 'Not found'})
                    return
                name, mime = assets[route]
                body = (STATIC / name).read_bytes()
                if name == 'index.html':
                    body = body.replace(b'__SESSION_TOKEN__', self.app.token.encode())
                self.send(200, body, mime)
                return
            self.send(200, result)
        except (ValueError, KeyError, OSError, subprocess.SubprocessError) as error:
            self.send(400, {'error': str(error)})

    def do_POST(self):
        if not self.authorized(api=True):
            return
        try:
            size = int(self.headers.get('Content-Length', '0'))
            if not 0 < size <= 4 * 1024 * 1024:
                raise ValueError('Invalid request size')
            data = json.loads(self.rfile.read(size))
            if not isinstance(data, dict):
                raise ValueError('Expected a JSON object')
            result = self.app.dispatch(urlsplit(self.path).path, data)
            self.send(200, result)
        except (ValueError, KeyError, OSError, subprocess.SubprocessError) as error:
            self.send(400, {'error': str(error)})

    def log_message(self, format, *args):
        # API polling is intentionally quiet; errors are returned to the interface.
        pass


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--port', type=int, default=8765)
    parser.add_argument('--workspace', type=Path, default=ROOT / '.workbench/cases')
    parser.add_argument('--open', action='store_true', help='Open the local browser')
    args = parser.parse_args()
    app = Workbench(ROOT / 'run', args.workspace)
    server = ThreadingHTTPServer(('127.0.0.1', args.port), partial(Handler, app=app))
    url = f'http://127.0.0.1:{server.server_port}'
    print(f'openFuelCell2 Workbench: {url}', flush=True)
    print(f'Working cases: {app.cases.roots["workspace"]}', flush=True)
    print('Templates are read-only. Ctrl+C stops the server and its managed task.', flush=True)
    if args.open:
        webbrowser.open(url)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        app.stop()
        server.server_close()


if __name__ == '__main__':
    main()
