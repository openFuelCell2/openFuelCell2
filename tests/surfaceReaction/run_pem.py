#!/usr/bin/env python3
"""Check PEM surface reactions, phase fluxes and conservative membrane water."""

import argparse
from pathlib import Path
import re
import shutil
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from case_tools import (clone, command, expand, output_directory, prepare,
                        scalar_values, set_entry, solve, write_summary)


def read_state(case, time):
    """Read model diagnostics, including globally reduced MPI scalars."""
    path = case / time / 'surfaceReactionState'
    if not path.exists():
        path = case / 'processor0' / time / 'surfaceReactionState'
    return {key: float(value) for key, value in re.findall(
        r'^\s*(\w+)\s+([-+\d.eE]+);', path.read_text(), re.M)}


def check(case, time):
    """Assert the solved water budget, phase fluxes and physical inventories."""
    result = read_state(case, time)
    if abs(result['ibar'] - 8000) > 2e-6:
        raise RuntimeError(f'Incorrect current: {result}')
    if abs(result['waterBalance']) > 5e-12:
        raise RuntimeError(f'Membrane water does not balance: {result}')
    if result['interfaceWaterError'] > 1e-12:
        raise RuntimeError(f'Incorrect membrane boundary exchange: {result}')
    if result['phaseFluxError'] > 1e-12:
        raise RuntimeError(f'Native flow overwrote a phase mass flux: {result}')
    if abs(result['mappedHeat'] - result['reactionHeat']
           - result['sorptionHeat']) > 1e-10:
        raise RuntimeError(f'Heat mapping mismatch: {result}')
    values = scalar_values(case / time / 'electrolyte/lambda')
    result['lambda_range'] = [min(values), max(values)]
    if min(values) <= 0:
        raise RuntimeError('Nonpositive membrane water content')
    gas = scalar_values(case / time / 'air/alpha.air')
    liquid = scalar_values(case / time / 'air/alpha.water')
    size = max(len(gas), len(liquid))
    gas, liquid = expand(gas, size), expand(liquid, size)
    error = max(abs(a + b - 1) for a, b in zip(gas, liquid))
    if min(gas + liquid) < -1e-12 or max(gas + liquid) > 1 + 1e-12 or error > 1e-10:
        raise RuntimeError('Unbounded or noncomplementary phase fractions')
    if max(liquid) <= 0:
        raise RuntimeError('No liquid formed from the initially dry cathode')
    result['liquid_range'] = [min(liquid), max(liquid)]
    log = (case / 'log.run').read_text()
    if re.search(r'Solving for phi\b', log):
        raise RuntimeError('Unexpected potential equation')
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', required=True, type=Path)
    parser.add_argument('--mpi', action='store_true')
    args = parser.parse_args()
    output = output_directory(parser, args.output)
    base = prepare(output, 'PEMFC_surface', 3)
    # Physical Euler storage is required for these transient budget checks.
    for region in ('', 'fuel/', 'air/', 'electrolyte/'):
        set_entry(base, 'system/' + region + 'fvSchemes',
                  'ddtSchemes', '{ default Euler; }')
    for key, value in {'deltaT': '1e-5', 'endTime': '3e-5',
                       'writeInterval': '1', 'writePrecision': '14'}.items():
        set_entry(base, 'system/controlDict', key, value)
    if command(base, ['Test-surfaceReactionFields'], 'log.boundary.check'):
        raise RuntimeError('Native PEM species/velocity boundary checks failed')
    solve(base)
    results = {'serial': check(base, '3e-05')}

    # A uniform hydration change must affect the integrated membrane resistance.
    for name, initial in (('dry', 4), ('wet', 14)):
        variant = clone(base, output, name)
        set_entry(variant, '0/electrolyte/lambda', 'internalField',
                  'uniform ' + str(initial))
        for patch in ('electrolyte_to_fuel', 'electrolyte_to_air'):
            set_entry(variant, '0/electrolyte/lambda',
                      'boundaryField/' + patch + '/value', 'uniform ' + str(initial))
        set_entry(variant, 'system/controlDict', 'endTime', '1e-5')
        solve(variant)
        results[name] = check(variant, '1e-05')
    if results['wet']['membraneResistance'] >= results['dry']['membraneResistance']:
        raise RuntimeError('Membrane resistance does not respond to hydration')
    expected_shift = 8000 * (results['dry']['membraneResistance']
                             - results['wet']['membraneResistance'])
    if abs(results['wet']['voltage'] - results['dry']['voltage'] - expected_shift) > 1e-8:
        raise RuntimeError('Hydration voltage shift does not match integrated ASR')

    sealed = clone(base, output, 'sealed')
    for key in ('gasRate', 'liquidRate'):
        set_entry(sealed, 'constant/cellProperties',
                  'surfaceElectroChemistry/membrane/transfer/' + key, '0')
    solve(sealed)
    results['sealed'] = check(sealed, '3e-05')
    initial_water = 1964 * 8e-5 * 2e-5 * 8
    if abs(results['sealed']['membraneWater'] - initial_water) > 1e-14:
        raise RuntimeError('A sealed membrane gained or lost water')

    # Restart preserves membrane water and mixed-boundary state.
    restart = clone(base, output, 'restart')
    shutil.copytree(base / '3e-05', restart / '3e-05')
    set_entry(restart, 'system/controlDict', 'startFrom', 'latestTime')
    set_entry(restart, 'system/controlDict', 'endTime', '4e-5')
    solve(restart)
    results['restart'] = check(restart, '4e-05')

    if args.mpi:
        parallel = clone(base, output, 'mpi')
        shutil.copytree(base / '0.orig', parallel / '0.orig')
        shutil.copytree(base / 'tools', parallel / 'tools')
        shutil.copy2(base / 'Makefile', parallel / 'Makefile')
        set_entry(parallel, 'system/decomposeParDict', 'numberOfSubdomains', '2')
        set_entry(parallel, 'system/decomposeParDict', 'simpleCoeffs/n', '(1 1 2)')
        if command(parallel, ['make', 'parallel'], 'log.partition.check'):
            raise RuntimeError(f'Partitioning failed: {parallel}')
        solve(parallel, solver=('mpirun', '-np', '2', 'openFuelCell', '-parallel'))
        if command(parallel, ['make', 'reconstruct'], 'log.reconstruct'):
            raise RuntimeError(f'Reconstruction failed: {parallel}')
        results['mpi'] = check(parallel, '3e-05')
        delta = abs(read_state(parallel, '1e-05')['voltage']
                    - read_state(base, '1e-05')['voltage'])
        results['mpi']['initial_voltage_difference_V'] = delta
        if delta > 1e-8:
            raise RuntimeError('Initial serial/MPI membrane resistance differs')

    write_summary(output, results)


if __name__ == '__main__':
    main()
