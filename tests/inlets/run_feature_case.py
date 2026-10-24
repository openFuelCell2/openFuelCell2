#!/usr/bin/env python3
"""Check the shipped SOFC_X tutorial on disposable serial/MPI copies."""

import argparse
import math
from pathlib import Path
import re
import sys

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from case_tools import (
    ROOT, clone, command, expand, labels, output_directory, prepare,
    scalar_values, solve, utilization_feed, write_summary,
)


def inspect(case, initial, output_time=None):
    """Check Y conversion, both feeds and native solid-thermo mapping."""
    expected = {}
    weights = {'H2': 2.01594, 'H2O': 18.0153, 'O2': 31.9988, 'N2': 28.0134}
    for region, fractions in (('fuel', {'H2': .9, 'H2O': .1}),
                              ('air', {'O2': .21, 'N2': .79})):
        total = sum(x * weights[species] for species, x in fractions.items())
        for species, x in fractions.items():
            expected[species] = x * weights[species] / total
            values = scalar_values(initial / region / species)
            if any(not math.isclose(v, expected[species], abs_tol=2e-6) for v in values):
                raise RuntimeError(f'Incorrect generated Y for {region}/{species}')
    text = (case / 'log.run').read_text()
    feeds = {}
    for patch, species, electrons, utilization in (
            ('fuelInlet', 'H2', 2, .8), ('airInlet', 'O2', 4, .25)):
        feeds[patch] = utilization_feed(
            case, patch, weights[species], electrons, utilization)
    if len(re.findall(r'dustyGas zone \S+: formulation general', text)) < 6:
        raise RuntimeError('Expected general DGM in all six porous zones')
    if output_time:
        mapping = labels(case / 'constant/interconnect/polyMesh/cellRegionAddressing')
        # Native interconnect thermo: rho=2700 kg/m3, Cp=1980 J/(kg K), k=20 W/(m K).
        for name, value in (('rhoCp', 2700 * 1980), ('k', 20)):
            field = scalar_values(case / output_time / name)
            if any(not math.isclose(field[cell], value, rel_tol=1e-6) for cell in mapping):
                raise RuntimeError(f'Main-mesh interconnect {name} mapping failed')
    return {'generated_Y': expected, 'feeds': feeds}


def species_bounds(time_directory):
    """Check transported species, not only the generated initial composition."""
    bounds = {}
    for region, species in (('fuel', ('H2', 'H2O')), ('air', ('O2', 'N2'))):
        fields = [scalar_values(time_directory / region / name) for name in species]
        size = max(map(len, fields))
        fields = [expand(values, size) for values in fields]
        if any(len(values) != size for values in fields):
            raise RuntimeError(f'Inconsistent species field sizes in {region}')
        for name, values in zip(species, fields):
            if min(values) < -1e-8 or max(values) > 1 + 1e-8:
                raise RuntimeError(f'Unbounded final species {region}/{name}')
            bounds[name] = [min(values), max(values)]
        if any(abs(sum(values) - 1) > 2e-6 for values in zip(*fields)):
            raise RuntimeError(f'Final species closure failed in {region}')
    return bounds


def dgm_flux_check(time_directory, require_active=False):
    """Check internal-face correction closure in kg/s, including the inert gas."""
    report = {}
    for region, species in (('fuel', ('H2', 'H2O')), ('air', ('O2', 'N2'))):
        fields = [scalar_values(time_directory / region / f'dgmCorrection.{name}')
                  for name in species]
        size = max(map(len, fields))
        fields = [expand(values, size) for values in fields]
        if any(len(values) != size for values in fields):
            raise RuntimeError(f'Inconsistent DGM correction sizes in {region}')
        scale = max((abs(value) for values in fields for value in values), default=0)
        error = max((abs(sum(values)) for values in zip(*fields)), default=0)
        if error > max(1e-20, scale * 1e-5) or (require_active and scale == 0):
            raise RuntimeError(f'Inactive or nonconservative DGM corrections in {region}')
        report[region] = {'correction_sum_error_kg_s': error,
                          'correction_max_kg_s': scale}
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', required=True, type=Path)
    parser.add_argument('--steps', type=int, default=10)
    parser.add_argument('--mpi', action='store_true', help='Also check the configured two-rank case')
    args = parser.parse_args()
    if args.steps < 1:
        parser.error('--steps must be positive')
    output = output_directory(parser, args.output)
    serial = prepare(output, 'SOFC_X', args.steps)
    # Clone before serial startup writes Y; MPI must also exercise X fallback.
    parallel = clone(serial, output, 'SOFC_X_mpi') if args.mpi else None
    results = {'serial': solve(serial)}
    time = f'{args.steps * .001:g}'
    results['serial'].update(inspect(serial, serial / '0', time))
    results['serial']['final_species_bounds'] = species_bounds(serial / time)
    results['serial']['dgm_fluxes'] = dgm_flux_check(serial / time, require_active=True)
    if parallel:
        if command(parallel, ['python3', str(ROOT / 'run/tools/partition_case.py'),
                              '--case', str(parallel)], 'log.partition'):
            raise RuntimeError('Inherited-main-mesh decomposition failed')
        parallel_result = solve(
            parallel, solver=['mpirun', '--allow-run-as-root', '-np', '2',
                              'openFuelCell', '-parallel'])
        results['mpi'] = {'ranks': 2, 'steps': parallel_result['steps']}
        for rank in range(2):
            results['mpi'][f'processor{rank}'] = inspect(
                parallel, parallel / f'processor{rank}/0')
            results['mpi'][f'processor{rank}']['final_species_bounds'] = species_bounds(
                parallel / f'processor{rank}' / time)
            results['mpi'][f'processor{rank}']['dgm_fluxes'] = dgm_flux_check(
                parallel / f'processor{rank}' / time)
        if results['mpi']['steps'] != args.steps:
            raise RuntimeError('MPI run did not complete the requested steps')
    if results['serial']['steps'] != args.steps:
        raise RuntimeError('Serial run did not complete the requested steps')
    write_summary(output, results)


if __name__ == '__main__':
    main()
