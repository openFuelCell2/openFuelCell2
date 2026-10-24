"""Shared case operations for the OpenFOAM regression entry points."""

import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess


ROOT = Path(__file__).resolve().parents[1]


def output_directory(parser, path):
    """Create a fresh result directory without overwriting an earlier run."""
    path = path.resolve()
    if path.exists():
        parser.error('Use a new output directory')
    path.mkdir(parents=True)
    return path


def write_summary(output, results):
    """Save and print the same JSON report."""
    text = json.dumps(results, indent=2)
    (output / 'summary.json').write_text(text + '\n')
    print(text)


def command(case, args, log=None):
    """Run in the case with a matching PWD for OpenFOAM path resolution."""
    env = dict(os.environ, PWD=str(case))
    if log:
        with (case / log).open('w') as stream:
            return subprocess.run(args, cwd=case, env=env, stdout=stream,
                                  stderr=subprocess.STDOUT).returncode
    return subprocess.run(args, cwd=case, env=env, check=True,
                          stdout=subprocess.DEVNULL).returncode


def set_entry(case, file, entry, value):
    """Change one setting without rounding unrelated transport coefficients."""
    command(case, ['foamDictionary', file, '-precision', '17',
                   '-entry', entry, '-set', value])


def prepare(output, tutorial, steps):
    """Copy configuration/templates only; never use tutorial results as inputs."""
    case = output / tutorial
    case.mkdir()
    for folder in ('constant', 'system', '0.orig', 'tools'):
        shutil.copytree(ROOT / 'run' / tutorial / folder, case / folder,
                        ignore=shutil.ignore_patterns('polyMesh', 'cellID',
                                                     'cellDecomposition', 'cellToRegion'))
    shutil.copyfile(ROOT / 'run' / tutorial / 'Makefile', case / 'Makefile')
    for key, value in {'startFrom': 'startTime', 'startTime': '0', 'deltaT': '0.001',
                       'endTime': str(steps * 0.001), 'writeControl': 'timeStep',
                       'writeInterval': str(steps)}.items():
        set_entry(case, 'system/controlDict', key, value)
    set_entry(case, 'system/fvSolution', 'nCouplingIter', '3')
    if command(case, ['make', 'mesh'], 'log.prepare'):
        raise RuntimeError(f'Mesh preparation failed: {case}')
    return case


def clone(source, output, name):
    """Retain prepared meshes/initial fields, but exclude simulation results."""
    case = output / name
    case.mkdir()
    for folder in ('constant', 'system', '0'):
        shutil.copytree(source / folder, case / folder)
    return case


def solve(case, failure=None, solver=('openFuelCell',)):
    """Run a serial or MPI command and check completion or its intended failure."""
    code = command(case, solver, 'log.run')
    text = (case / 'log.run').read_text()
    if failure:
        if code == 0 or failure not in text:
            raise RuntimeError(f'Expected failure {failure!r}: {case}')
        return {'expected_failure': failure}
    if code or not re.search(r'^End\s*$', text, re.M) or 'FOAM FATAL' in text:
        raise RuntimeError(f'Solver did not finish: {case}')
    history = [[float(i), float(v)] for i, v in
               re.findall(r'ibar:\s*(\S+)\s+voltage:\s*(\S+)', text)]
    if not all(math.isfinite(value) for row in history for value in row):
        raise RuntimeError(f'Nonfinite control history: {case}')
    return {'history': history, 'steps': len(re.findall(r'^Time = ', text, re.M))}


def scalar_values(path, entry='internalField'):
    """Read an ASCII scalar entry, retaining uniform values as a singleton."""
    text = path.read_text()
    if entry != 'internalField' and re.search(
            r'\b' + re.escape(entry) + r'\s+\$internalField\s*;', text):
        return scalar_values(path)
    match = re.search(r'\b' + re.escape(entry) + r'\s+uniform\s+([^;]+);', text)
    if match:
        value = float(match[1])
        if not math.isfinite(value):
            raise ValueError(f'Nonfinite scalar entry: {path}')
        return [value]
    match = re.search(r'\b' + re.escape(entry) +
                      r'\s+nonuniform\s+List<scalar>\s+(\d+)\s*\((.*?)\)', text, re.S)
    if not match:
        raise ValueError(f'Cannot read scalar entry {entry}: {path}')
    values = list(map(float, match[2].split()))
    if len(values) != int(match[1]) or not all(map(math.isfinite, values)):
        raise ValueError(f'Invalid scalar list: {path}')
    return values


def expand(values, size):
    """Expand a uniform singleton to match a nonuniform field."""
    return values * size if len(values) == 1 else values


def labels(path):
    """Read an ASCII region-addressing list, including an empty local mesh."""
    match = re.search(r'\n(\d+)\s*\(\s*([\d\s-]*)\)', path.read_text())
    if not match:
        raise ValueError(f'Cannot read label list: {path}')
    values = list(map(int, match[2].split()))
    if len(values) != int(match[1]):
        raise ValueError(f'Invalid label list: {path}')
    return values


def utilization_feed(case, patch, weight, electrons, utilization, fraction=1):
    """Check Faradaic feed using molecular weight [kg/kmol] and current [A]."""
    text = (case / 'log.run').read_text()
    matches = re.findall(
        rf'utilizationInletVelocity {re.escape(patch)}: current (\S+) A, '
        r'reactantMassFlow (\S+) kg/s, speed (\S+) m/s', text)
    if not matches:
        raise RuntimeError(f'Missing feed diagnostics for {patch}: {case}')
    for current, mass, speed in matches:
        expected = abs(float(current)) * fraction * weight * 1e-3 / (
            96485.33212 * electrons * utilization)
        # Native Faraday constants and printed diagnostics differ by a few ppm.
        if not math.isclose(float(mass), expected, rel_tol=5e-6) or float(speed) <= 0:
            raise RuntimeError(f'Incorrect Faradaic feed for {patch}: {case}')
    return dict(zip(('current_A', 'reactant_kg_s', 'speed_m_s'),
                    map(float, matches[-1])))
