#!/usr/bin/env python3
"""Run simple battery profiles and a dilute binary/NP reference comparison."""

import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
from time import perf_counter

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from case_tools import (ROOT, command, expand, output_directory,
                        scalar_values, set_entry, write_summary)


STEPS = 240
F_REF = 96485.33212
R_REF = 8.31446261815324
D_PLUS, D_MINUS = 1.5e-10, 2.5e-10
KAPPA_REF = F_REF**2 * (D_PLUS + D_MINUS) * 10 / (R_REF * 298.15)


def current(case, density):
    """Set equal/opposite outward collector current densities [A/m2]."""
    for region, sign in [('electronNegative', -1), ('electronPositive', 1)]:
        set_entry(case, 'constant/regionProperties',
                  f'electricControls/{region}/ibar', f'constant {sign*density}')


def prepare(output, name, template, matched):
    """Copy only inputs; preserve the original tutorial and its results."""
    case = output / name
    case.mkdir()
    for folder in ('constant', 'system', '0.orig', 'tools'):
        shutil.copytree(ROOT / 'run' / template / folder, case / folder,
                        ignore=shutil.ignore_patterns('polyMesh', 'cellID',
                                                     'cellDecomposition', 'cellToRegion'))
    for filename in ('Makefile', 'ResidualPlot'):
        shutil.copy2(ROOT / 'run' / template / filename, case / filename)
    if matched:
        for entry, value in [('D', 2*D_PLUS*D_MINUS/(D_PLUS+D_MINUS)),
                             ('kappa', KAPPA_REF),
                             ('transferenceNumber', D_PLUS/(D_PLUS+D_MINUS))]:
            set_entry(case, 'constant/salt/regionProperties', entry, format(value, '.17g'))
        set_entry(case, '0.orig/salt/ce', 'internalField', 'uniform 10')
        for electrode in ('negative', 'positive'):
            set_entry(case, 'constant/cellProperties', f'battery/{electrode}/ceRef', '10')
        set_entry(case, 'system/fvSolution', 'nCouplingIter', '1000')
        current(case, 0.1)
    for entry, value in [('startFrom', 'startTime'), ('startTime', '0'),
                         ('endTime', str(STEPS)), ('deltaT', '1'),
                         ('writeControl', 'timeStep'), ('writeInterval', '120')]:
        set_entry(case, 'system/controlDict', entry, value)
    if command(case, ['make', 'mesh'], 'log.prepare'):
        raise RuntimeError(f'Mesh preparation failed: {case}')
    return case


def run_stage(case, stage, end, density, c0):
    """Measure the solver process separately from preparation/postprocessing."""
    current(case, density)
    set_entry(case, 'system/controlDict', 'endTime', str(end))
    if stage != 'discharge':
        set_entry(case, 'system/controlDict', 'startFrom', 'latestTime')
    started = perf_counter()
    code = command(case, ['openFuelCell'], f'log.{stage}')
    wall = perf_counter() - started
    text = (case / f'log.{stage}').read_text()
    if code or not re.search(r'^End\s*$', text, re.M):
        raise RuntimeError(f'Solver failed: {case}/log.{stage}')
    rows = []
    time = 0
    for line in text.splitlines():
        if line.startswith('Time = '):
            time = float(line.split()[2])
        elif line.startswith('Battery: '):
            words = line.split()[1:]
            values = {words[i]: float(words[i+1]) for i in range(0, len(words), 2)}
            rows.append(dict(values, time=time))
    if len(rows) != STEPS or not all(math.isfinite(v) for row in rows for v in row.values()):
        raise RuntimeError(f'Incomplete/nonfinite battery profile: {case}')
    mismatch = max(max(abs(r['Inegative']+r['Jnegative']),
                       abs(r['Ipositive']+r['Jpositive']),
                       abs(r['Inegative']+r['Ipositive'])) for r in rows)
    target_error = max(abs(r['Ipositive']-density*1e-4) for r in rows)
    # Initial inventories of the shipped 80/20/80 um slab exclude collectors.
    initial_li = 0.6*8e-9*(24000+15000) + c0*5.8e-9
    lithium_error = max(abs(r['lithium']/initial_li-1) for r in rows)
    balance = max(r['balance'] for r in rows)
    if max(mismatch, target_error) > 1e-10 or lithium_error > 1e-8 or balance >= 1e-9:
        raise RuntimeError(f'Current/inventory checks failed: {case}/{stage}')
    # Native coordinates avoid assuming region cell numbering follows x.
    if command(case, ['postProcess', '-region', 'salt', '-time', str(end),
                      '-func', 'writeCellCentres'], f'log.centres.{stage}'):
        raise RuntimeError(f'Cannot export cell centres: {case}')
    time_dir = case / str(end)
    x = scalar_values(time_dir / 'salt/Cx')
    field = 'c.Li' if (time_dir / 'salt/c.Li').is_file() else 'ce'
    concentration = expand(scalar_values(time_dir / 'salt' / field), len(x))
    temperature = scalar_values(time_dir / 'T')
    if min(concentration) <= 0 or max(abs(t-298.15) for t in temperature) > 1e-10:
        raise RuntimeError(f'Invalid concentration/temperature: {case}')
    result = {
        'end_time_s': end, 'current_A': density*1e-4,
        'voltage_V': rows[-1]['voltage'],
        'concentration_min_mol_m3': min(concentration),
        'concentration_max_mol_m3': max(concentration),
        'max_charge_mismatch_A': mismatch, 'max_local_balance_normalized': balance,
        'max_total_lithium_relative_error': lithium_error,
        'mean_corrections': sum(r['iterations'] for r in rows)/STEPS,
        'max_corrections': max(r['iterations'] for r in rows),
        'solver_wall_s': wall, 'wall_s_per_step': wall/STEPS,
        'solver_cpu_s': float(re.findall(r'^ExecutionTime = (\S+)', text, re.M)[-1])
    }
    if field == 'c.Li':
        counter = expand(scalar_values(time_dir / 'salt/c.PF6'), len(x))
        volume = 1.8e-8/len(x)
        amount = volume*sum(c*(0.5 if 9e-5 < pos < 1.1e-4 else 0.3)
                            for pos, c in zip(x, counter))
        result['counter_ion_relative_error'] = abs(amount/(c0*5.8e-9)-1)
        result['electroneutrality_max_mol_m3'] = max(abs(a-b) for a, b in zip(concentration, counter))
        if result['counter_ion_relative_error'] > 1e-7:
            raise RuntimeError(f'Counter-ion inventory failed: {case}')
    return result, rows, sorted(zip(x, concentration))


parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--output', type=Path, required=True)
args = parser.parse_args()
output = output_directory(parser, args.output)
environment = {key: os.environ.get(key, '') for key in
               ('WM_PROJECT_VERSION', 'WM_OPTIONS', 'FOAM_USER_APPBIN', 'FOAM_USER_LIBBIN')}
environment['compiler'] = subprocess.check_output(['g++', '--version'], text=True).splitlines()[0]
for tool in ('openFuelCell', 'decomposeParID', 'topoSet'):
    environment[tool] = shutil.which(tool)
for name, path in [('application', Path(environment['openFuelCell'])),
                   ('library', Path(environment['FOAM_USER_LIBBIN']) / 'libfuelCellSystem.so')]:
    environment[name+'_sha256'] = hashlib.sha256(path.read_bytes()).hexdigest()
(output/'environment.json').write_text(json.dumps(environment, indent=2)+'\n')
results = {'reference_matching': {'D_m2_s': 2*D_PLUS*D_MINUS/(D_PLUS+D_MINUS),
                                't_plus': D_PLUS/(D_PLUS+D_MINUS),
                                'kappa_ref_S_m': KAPPA_REF,
                                'F_ref_C_mol': F_REF, 'R_ref_J_mol_K': R_REF}}
curves = []
profiles = []
for name, template, density, c0, matched in [
        ('LIB_DFN', 'LIB_DFN', 10, 1000, False),
        ('LIB_NP', 'LIB_NP', 0.1, 10, False),
        ('DFN_dilute_reference', 'LIB_DFN', 0.1, 10, True)]:
    case = prepare(output, name, template, matched)
    results[name] = {}
    for stage, end, applied in [('discharge', 240, density), ('rest', 480, 0),
                                ('charge', 720, -density)]:
        result, rows, profile = run_stage(case, stage, end, applied, c0)
        results[name][stage] = result
        curves.extend(dict(case=name, stage=stage, **row) for row in rows)
        profiles.extend({'case': name, 'stage': stage, 'x_um': pos*1e6,
                         'concentration_mol_m3': c, 'c_over_c0': c/c0}
                        for pos, c in profile)
    with (case/'log.run').open('w') as combined:
        for stage in ('discharge', 'rest', 'charge'):
            combined.write((case/f'log.{stage}').read_text())
np_curve = {row['time']: row['voltage'] for row in curves if row['case'] == 'LIB_NP'}
reference = {row['time']: row['voltage'] for row in curves
             if row['case'] == 'DFN_dilute_reference'}
comparison = [{'time_s': time, 'NP_voltage_V': value,
               'binary_voltage_V': reference[time],
               'difference_uV': 1e6*(value-reference[time])}
              for time, value in np_curve.items()]
for filename, data in [('curves.csv', curves), ('profiles.csv', profiles),
                       ('matched_comparison.csv', comparison)]:
    with (output/filename).open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fieldnames=list(data[0]))
        writer.writeheader()
        writer.writerows(data)
write_summary(output, results)
