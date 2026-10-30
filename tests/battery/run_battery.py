#!/usr/bin/env python3
"""Check isothermal battery conservation, rest, restart and coupled MPI mapping."""

import argparse
import math
from pathlib import Path
import re
import shutil
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from case_tools import (ROOT, clone, command, expand, labels, output_directory, scalar_values,
                        set_entry, solve, write_summary)


def records(case):
    """Read actual terminal/reaction currents and lithium inventories."""
    text = (case / 'log.run').read_text()
    rows = []
    for line in re.findall(r'^Battery: (.*)$', text, re.M):
        words = line.split()
        rows.append({words[i]: float(words[i + 1])
                     for i in range(0, len(words), 2)})
    if not rows:
        raise RuntimeError(f'No battery diagnostics: {case}')
    if not all(math.isfinite(value) for row in rows for value in row.values()):
        raise RuntimeError(f'Nonfinite battery diagnostics: {case}')
    return rows


def verify(case, rows, current):
    """Check actual charge closure, inventory and electrode Faraday balance."""
    for row in rows:
        if not math.isclose(row['Ipositive'], current, abs_tol=1e-10):
            raise RuntimeError(f'Incorrect terminal current: {case}')
        for residual in (row['Inegative'] + row['Ipositive'],
                         row['Inegative'] + row['Jnegative'],
                         row['Ipositive'] + row['Jpositive']):
            if abs(residual) > 1e-10:
                raise RuntimeError(f'Nonlinear charge imbalance: {case}')
    initial = rows[0]['lithium']
    relative = max(abs(row['lithium'] - initial) / initial for row in rows)
    if relative > 1e-8:
        raise RuntimeError(f'Lithium conservation failed: {case}')
    # SI reference value [C/mol]; the tolerance permits native constant precision.
    faraday = 96485.33212
    dt = 1
    first, last = rows[0], rows[-1]
    charge = current * dt * (len(rows) - 1)
    for electrode, sign in [('negative', -1), ('positive', 1)]:
        amount = last['lithium' + electrode.capitalize()] - first['lithium' + electrode.capitalize()]
        if abs(amount - sign * charge / faraday) > 1e-11:
            raise RuntimeError(f'Electrode Faraday balance failed: {case}')
    result = dict(last, relative_lithium_drift=relative)
    if (case / '0/salt/c.PF6').is_file():
        # The shipped slab has equal salt-cell volumes and a central separator.
        def inventory(time):
            mesh = case / 'constant/salt/polyMesh'
            size = len(labels(mesh / 'cellRegionAddressing'))
            values = expand(scalar_values(case / time / 'salt/c.PF6'), size)
            match = re.search(r'\bseparator\s*\{[^}]*cellLabels\s+List<label>\s+\d+\s*\((.*?)\)',
                              (mesh / 'cellZones').read_text(), re.S)
            separator = set(map(int, match[1].split()))
            return 1.8e-8 / size * sum(value * (0.5 if i in separator else 0.3)
                                       for i, value in enumerate(values))
        times = [p for p in case.iterdir() if p.is_dir()
                 and re.fullmatch(r'\d+(?:\.\d+)?', p.name)]
        final = max(times, key=lambda p: float(p.name)).name
        drift = abs(inventory(final) / inventory('0') - 1)
        if drift > 1e-7:
            raise RuntimeError(f'Nonreacting counter-ion inventory changed: {case}')
        result['counter_ion_relative_drift'] = drift
    return result


def set_current(case, value):
    """Apply equal/opposite signed collector current densities [A/m2]."""
    for region, sign in [('electronNegative', -1), ('electronPositive', 1)]:
        set_entry(case, 'constant/regionProperties',
                  f'electricControls/{region}/ibar', f'constant {sign * value}')


def run(case, current, solver=('openFuelCell',)):
    """Run production code and validate the final-state diagnostics."""
    solve(case, solver=solver)
    return verify(case, records(case), current)


def continue_case(base, output, name, start, end, current_density):
    """Restart from native saved fields, preserving all radial states."""
    case = clone(base, output, name)
    shutil.copytree(base / str(start), case / str(start))
    set_entry(case, 'system/controlDict', 'startFrom', 'latestTime')
    set_entry(case, 'system/controlDict', 'endTime', str(end))
    set_entry(case, 'system/controlDict', 'writeInterval', str(end - start))
    set_current(case, current_density)
    return case


parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--output', required=True, type=Path)
parser.add_argument('--steps', type=int, default=24)
parser.add_argument('--mpi', action='store_true')
parser.add_argument('--case', choices=('LIB_DFN', 'LIB_NP'), default='LIB_DFN')
args = parser.parse_args()
if args.steps < 4 or args.steps % 2:
    parser.error('--steps must be an even integer >= 4')
output = output_directory(parser, args.output)
base = output / 'discharge'
base.mkdir()
source = ROOT / 'run' / args.case
current_density = 10 if args.case == 'LIB_DFN' else 0.1
current = current_density * 1e-4
for folder in ('constant', 'system', '0.orig', 'tools'):
    shutil.copytree(source / folder, base / folder,
                    ignore=shutil.ignore_patterns('polyMesh', 'cellID',
                                                 'cellDecomposition', 'cellToRegion'))
shutil.copyfile(source / 'Makefile', base / 'Makefile')
set_entry(base, 'system/controlDict', 'endTime', str(args.steps))
set_entry(base, 'system/controlDict', 'writeInterval', str(args.steps // 2))
if command(base, ['make', 'mesh'], 'log.prepare'):
    raise RuntimeError(f'Mesh preparation failed: {base}')
results = {'discharge': run(base, current)}
if results['discharge']['voltage'] >= records(base)[0]['voltage']:
    raise RuntimeError('Discharge voltage must decrease in this illustrative case')

open_circuit = clone(base, output, 'open-circuit')
set_current(open_circuit, 0)
set_entry(open_circuit, 'system/controlDict', 'endTime', '4')
set_entry(open_circuit, 'system/controlDict', 'writeInterval', '4')
results['open_circuit'] = run(open_circuit, 0)
if abs(results['open_circuit']['voltage'] - 4.01) > 1e-8:
    raise RuntimeError('Uniform initial state must recover Upositive - Unegative')

restart = continue_case(base, output, 'restart', args.steps // 2, args.steps, current_density)
results['restart'] = run(restart, current)
for key in ('voltage', 'lithiumNegative', 'lithiumPositive', 'lithiumElectrolyte'):
    if abs(results['restart'][key] - results['discharge'][key]) > 1e-8:
        raise RuntimeError(f'Restart mismatch: {key}')
for region in ('electronNegative', 'electronPositive'):
    for radial in range(12):
        relative = Path(str(args.steps)) / region / f'cs{radial}'
        before = scalar_values(base / relative)
        after = scalar_values(restart / relative)
        if max(abs(a - b) for a, b in zip(before, after)) > 1e-5:
            raise RuntimeError(f'Radial restart mismatch: {relative}')

rest = continue_case(base, output, 'rest', args.steps, 2 * args.steps, 0)
results['rest'] = run(rest, 0)
if results['rest']['voltage'] <= results['discharge']['voltage']:
    raise RuntimeError('Voltage must recover after switching to rest')
charge = continue_case(rest, output, 'charge', 2 * args.steps, 3 * args.steps, -current_density)
results['charge'] = run(charge, -current)
if results['charge']['voltage'] <= results['rest']['voltage']:
    raise RuntimeError('Charging voltage must exceed the rest voltage')

# Mismatched terminal currents must not be absorbed by the ionic gauge cell.
invalid = clone(base, output, 'unbalanced')
set_entry(invalid, 'constant/regionProperties',
          'electricControls/electronPositive/ibar', f'constant {1.1*current_density}')
solve(invalid, failure='Battery charge balance did not converge')
results['unbalanced'] = {'expected_failure': 'Battery charge balance did not converge'}

if args.mpi:
    parallel = clone(base, output, 'parallel')
    helper = ROOT / 'run/tools/partition_case.py'
    if command(parallel, ['python3', str(helper), '--case', str(parallel)], 'log.partition'):
        raise RuntimeError(f'Coupled partition failed: {parallel}')
    results['parallel'] = run(parallel, current,
                              ('mpirun', '-np', '2', 'openFuelCell', '-parallel',
                               '-fileHandler', 'uncollated'))
    if abs(results['parallel']['voltage'] - results['discharge']['voltage']) > 1e-7:
        raise RuntimeError('Serial/MPI voltage mismatch')
    if args.case == 'LIB_NP':
        if command(parallel, ['reconstructPar', '-allRegions', '-time', str(args.steps)],
                   'log.reconstruct'):
            raise RuntimeError('Native ion-field reconstruction failed')
        for name, tolerance in [('c.Li', 1e-7), ('c.PF6', 1e-7),
                                ('iPhi', 1e-12), ('nPhi.Li', 1e-17), ('nPhi.PF6', 1e-17)]:
            relative = Path(str(args.steps)) / 'salt' / name
            before = scalar_values(base / relative)
            after = scalar_values(parallel / relative)
            if max(abs(a-b) for a, b in zip(before, after)) > tolerance:
                raise RuntimeError(f'Native ion flux/field reconstruction mismatch: {name}')
        results['parallel'] = verify(parallel, records(parallel), current)
        results['parallel']['native_reconstruction'] = 'passed'
write_summary(output, results)
