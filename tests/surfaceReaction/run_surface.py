#!/usr/bin/env python3
"""Exercise independent face electrochemistry using disposable SOFC copies."""

import argparse
import math
from pathlib import Path
import re
import shutil
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from case_tools import (clone, command, expand, output_directory, prepare,
                        scalar_values, set_entry, solve, write_summary)


def state(case, time):
    """Read scalar diagnostics written by the model, not rounded log output."""
    path = case / time / 'surfaceReactionState'
    if not path.exists():
        # reconstructPar reconstructs fields, not the globally reduced dictionary.
        path = case / 'processor0' / time / 'surfaceReactionState'
    text = path.read_text()
    return {key: float(value) for key, value in re.findall(
        r'^\s*(voltage|ibar|current|area|heat|mappedHeat)\s+([^;]+);', text, re.M)}


def patch_flux(path, patch):
    """Read the one scalar-list entry on a known, uncoupled ASCII patch."""
    text = path.read_text()
    block = re.search(r'\b' + re.escape(patch) + r'\s*\{([^{}]*)\}', text, re.S)
    if not block:
        raise RuntimeError(f'Missing patch {patch}: {path}')
    values = re.search(r'value\s+nonuniform\s+List<scalar>\s+(\d+)\s*\((.*?)\)',
                       block[1], re.S)
    if not values:
        raise RuntimeError(f'Expected a nonuniform face mass rate: {path}')
    result = list(map(float, values[2].split()))
    if len(result) != int(values[1]):
        raise RuntimeError(f'Incorrect face count: {path}')
    return result


def check(case, time, target=None):
    """Check actual Faraday rates, side-to-side current and heat mapping."""
    result = state(case, time)
    if target is not None and abs(result['ibar'] - target) > 2e-6:
        raise RuntimeError(f'Incorrect surface current: {result}')
    if abs(result['heat'] - result['mappedHeat']) > 1e-11:
        raise RuntimeError(f'Heat mapping is not conservative: {result}')
    currents = {}
    for region, patch, specie, factor, weight in (
            ('fuel', 'fuel_to_electrolyte', 'H2', -2, 2.01594),
            ('air', 'air_to_electrolyte', 'O2', -4, 31.9988)):
        mass = sum(patch_flux(case / time / region / ('surfaceMassFlux.' + specie),
                              patch))
        currents[region] = mass * factor * 96485.33212 / (weight * 1e-3)
        if not math.isclose(currents[region], result['current'], rel_tol=5e-6,
                            abs_tol=1e-10):
            raise RuntimeError(f'Faraday mismatch in {region}: {currents}')
    result['faraday_current_A'] = currents
    bounds = {}
    for region, species in (('fuel', ('H2', 'H2O')), ('air', ('O2', 'N2'))):
        values = [scalar_values(case / time / region / specie) for specie in species]
        size = max(map(len, values))
        values = [expand(v, size) for v in values]
        closure = max(abs(sum(row) - 1) for row in zip(*values))
        extrema = [min(map(min, values)), max(map(max, values))]
        bounds[region] = {'range': extrema, 'written_closure_error': closure}
        if extrema[0] < -1e-10 or extrema[1] > 1 + 1e-10 or closure > 1e-10:
            raise RuntimeError(f'Incorrect species closure in {region}: {bounds[region]}')
    result['species'] = bounds
    log = (case / 'log.run').read_text()
    if re.search(r'Solving for (phi|lambda)\b', log):
        raise RuntimeError('Surface mode unexpectedly solved electric fields')
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--steps', type=int, default=3)
    parser.add_argument('--mpi', action='store_true')
    args = parser.parse_args()
    output = output_directory(parser, args.output)
    base = prepare(output, 'SOFC_surface', args.steps)
    set_entry(base, 'system/controlDict', 'writeInterval', '1')
    set_entry(base, 'system/controlDict', 'writePrecision', '14')
    if command(base, ['Test-surfaceReactionFields'], 'log.fields.initial'):
        raise RuntimeError(f'Native boundary conservation check failed: {base}')
    solve(base)
    final_time = f'{args.steps * 0.001:g}'
    results = {'galvanostatic': check(base, final_time, 8000)}

    potential = clone(base, output, 'potentiostatic')
    voltage = state(base, '0.001')['voltage']
    set_entry(potential, 'constant/regionProperties', 'surfaceControls/cell1',
              '{ mode potentiostatic; voltage constant ' + repr(voltage) + '; }')
    solve(potential)
    results['potentiostatic'] = check(potential, final_time)
    if abs(state(potential, '0.001')['ibar'] - 8000) > 1e-5:
        raise RuntimeError('Uniform-state constant-voltage/current closures disagree')

    reverse = clone(base, output, 'reverse')
    set_entry(reverse, 'constant/regionProperties', 'surfaceControls/cell1/ibar',
              'constant -8000')
    solve(reverse)
    results['reverse'] = check(reverse, final_time, -8000)

    # Re-evaluate the native Robin condition with nonuniform compositions and
    # nonzero DGM corrections, without changing the saved simulation fields.
    set_entry(base, 'system/controlDict', 'startFrom', 'latestTime')
    if command(base, ['Test-surfaceReactionFields'], 'log.fields.nonuniform'):
        raise RuntimeError(f'Nonuniform boundary conservation check failed: {base}')

    restart = clone(base, output, 'restart')
    shutil.copytree(base / final_time, restart / final_time)
    next_time = f'{(args.steps + 1) * 0.001:g}'
    set_entry(restart, 'system/controlDict', 'endTime', next_time)
    solve(restart)
    results['restart'] = check(restart, next_time, 8000)
    uninterrupted = clone(base, output, 'uninterrupted')
    set_entry(uninterrupted, 'system/controlDict', 'startFrom', 'startTime')
    set_entry(uninterrupted, 'system/controlDict', 'endTime', next_time)
    solve(uninterrupted)
    difference = abs(state(restart, next_time)['voltage']
                     - state(uninterrupted, next_time)['voltage'])
    results['restart']['voltage_difference_V'] = difference
    if difference > 1e-7:
        raise RuntimeError(f'Restart voltage differs from uninterrupted run: {difference}')

    invalid = clone(base, output, 'invalid-mapping')
    set_entry(invalid, 'system/controlDict', 'startFrom', 'startTime')
    set_entry(invalid, 'constant/cellProperties',
              'surfaceElectroChemistry/offset', '(0.001 0 0.00002)')
    results['invalid_mapping'] = solve(
        invalid, failure='translated conformal, one-to-one')

    if args.mpi:
        parallel = clone(base, output, 'mpi')
        shutil.copytree(base / '0.orig', parallel / '0.orig')
        shutil.copytree(base / 'tools', parallel / 'tools')
        shutil.copy2(base / 'Makefile', parallel / 'Makefile')
        set_entry(parallel, 'system/controlDict', 'startFrom', 'startTime')
        # Split through the thickness: paired reaction faces then live on
        # different ranks, so this exercises real distributed face mapping.
        set_entry(parallel, 'system/decomposeParDict', 'numberOfSubdomains', '2')
        set_entry(parallel, 'system/decomposeParDict', 'simpleCoeffs/n', '(1 1 2)')
        if command(parallel, ['make', 'parallel'], 'log.prepare.parallel'):
            raise RuntimeError(f'Coupled partitioning failed: {parallel}')
        if command(parallel, ['mpirun', '-np', '2', 'Test-surfaceReactionFields',
                               '-parallel'], 'log.fields.parallel'):
            raise RuntimeError(f'Parallel boundary conservation failed: {parallel}')
        solve(parallel, solver=('mpirun', '-np', '2', 'openFuelCell', '-parallel'))
        if command(parallel, ['make', 'reconstruct'], 'log.reconstruct'):
            raise RuntimeError(f'Reconstruction failed: {parallel}')
        results['mpi'] = check(parallel, final_time, 8000)
        results['mpi']['first_step_voltage_difference_V'] = abs(
            state(parallel, '0.001')['voltage'] - state(base, '0.001')['voltage'])
        if results['mpi']['first_step_voltage_difference_V'] > 1e-8:
            raise RuntimeError('Serial/MPI uniform-state currents disagree')

    write_summary(output, results)


if __name__ == '__main__':
    main()
