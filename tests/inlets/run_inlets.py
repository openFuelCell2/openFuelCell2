#!/usr/bin/env python3
"""Test X-file input and utilization velocity on disposable SOFC copies."""

import argparse
from pathlib import Path
import re
import shutil
import sys

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from case_tools import (
    clone, expand, output_directory, prepare, scalar_values, set_entry, solve,
    utilization_feed, write_summary,
)


def x_input(case, mixed=False):
    """Replace missing mass files with equivalent uniform binary X inputs."""
    weights = {'H2': 2.01594, 'H2O': 18.0153}
    fractions = {'H2': 0.9, 'H2O': 0.1}
    denominator = sum(fractions[s] / weights[s] for s in weights)
    for species in weights:
        field = case / f'0/fuel/{species}'
        target = field.with_name('X.' + species)
        shutil.copyfile(field, target)
        x = fractions[species] / weights[species] / denominator
        for entry in ('internalField', 'boundaryField/fuelInlet/value',
                      'boundaryField/fuelOutlet/value', 'boundaryField/fuelOutlet/inletValue'):
            set_entry(case, str(target.relative_to(case)), entry, f'uniform {x:.17g}')
        if not mixed or species == 'H2O':
            field.unlink()


def verify_mass_input(case):
    """Check converted internal fractions and the separately stored inflow value."""
    for species, expected in (('H2', .9), ('H2O', .1)):
        values = scalar_values(case / f'0/fuel/{species}')
        inflow = scalar_values(case / f'0/fuel/{species}', 'inletValue')
        if any(abs(v - expected) > 2e-6 for v in values + inflow):
            raise RuntimeError(f'Incorrect X-to-Y conversion: {case}/{species}')


def utilization(case, automatic=True, fraction=1):
    reference = 'electricRegion phiEC;' if automatic else 'current constant 1;'
    set_entry(case, '0/fuel/U', 'boundaryField/fuelInlet',
              '{ type utilizationInletVelocity; species H2; utilization 0.8; '
              f'electronNumber 2; currentFraction {fraction}; {reference} '
              'value uniform (0 0 0); }')


def chemistry_x_check(output):
    """Compare four-species X/Y inputs with native water-gas-shift chemistry."""
    baseline = prepare(output, 'SOFC_CO_H2', 1)
    case = clone(baseline, output, 'SOFC_CO_H2_X')
    species = ('H2', 'H2O', 'CO', 'CO2')
    # The native foamChemistryThermoFile supplies the molecular weights.
    data = (case / 'constant/fuel/thermo').read_text()
    weights = {s: float(re.search(r'\b' + s +
               r'\s*\{\s*specie\s*\{\s*molWeight\s+([^;]+);', data)[1]) for s in species}
    expected = {s: scalar_values(case / f'0/fuel/{s}')[0] for s in species}
    molar_sum = sum(expected[s] / weights[s] for s in species)
    for name in species:
        source = case / f'0/fuel/{name}'
        target = source.with_name('X.' + name)
        shutil.copyfile(source, target)
        x = expected[name] / weights[name] / molar_sum
        for entry in ('internalField', 'boundaryField/fuelInlet/value',
                      'boundaryField/fuelOutlet/value', 'boundaryField/fuelOutlet/inletValue'):
            set_entry(case, str(target.relative_to(case)), entry, f'uniform {x:.17g}')
        source.unlink()
    results = {'Y': solve(baseline), 'X': solve(case)}
    for name in species:
        if any(abs(value - expected[name]) > 1e-14
               for value in scalar_values(case / f'0/fuel/{name}')):
            raise RuntimeError(f'Wrong native-chemistry X conversion for {name}')
    if len(results['X']['history']) != len(results['Y']['history']) or any(
            abs(new[0] - old[0]) > .01 or abs(new[1] - old[1]) > 5e-6
            for new, old in zip(results['X']['history'], results['Y']['history'])):
        raise RuntimeError('Native-chemistry Y/X control histories differ')
    text = (case / 'log.run').read_text()
    for model in ('electroChemicalReaction', 'zoneCombustion', 'laminar'):
        if f'Selecting combustion model {model}' not in text:
            raise RuntimeError(f'Missing reaction model: {model}')
    fields = [scalar_values(case / f'0.001/fuel/{name}') for name in species]
    size = max(map(len, fields))
    fields = [expand(values, size) for values in fields]
    if not size or any(len(values) != size for values in fields) or any(
            value < 0 or value > 1 for values in fields for value in values) or any(
            abs(sum(values) - 1) > 1e-5 for values in zip(*fields)):
        raise RuntimeError('Native-chemistry species bounds/closure failed')
    return results


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    output = output_directory(parser, args.output)
    baseline = prepare(output, 'SOFC', 1)
    # Isolate composition input from damped kinetic iteration history.
    for region in ('fuel', 'air'):
        set_entry(baseline, f'constant/{region}/electroChemicalProperties',
                  'activationOverpotentialModel/relax', '1')
    set_entry(baseline, 'system/controlDict', 'writePrecision', '17')
    cases = {name: clone(baseline, output, name) for name in
             ('X_input', 'mixed_input', 'Y_precedence', 'utilization_auto',
              'utilization_explicit', 'bad_X', 'bad_utilization', 'X_backflow',
              'zero_X_gradient', 'nonzero_X_gradient', 'unsupported_X_patch')}
    results = {'baseline': solve(baseline)}

    for name in ('X_input', 'mixed_input', 'Y_precedence', 'bad_X'):
        case = cases[name]
        x_input(case, mixed=name == 'mixed_input')
        if name == 'Y_precedence':
            for species in ('H2', 'H2O'):
                shutil.copyfile(baseline / f'0/fuel/{species}', case / f'0/fuel/{species}')
            set_entry(case, '0/fuel/X.H2', 'internalField', 'uniform -1')
        if name == 'bad_X':
            set_entry(case, '0/fuel/X.H2', 'internalField', 'uniform -1')
            results[name] = solve(case, 'Invalid Y/X fraction')
            if (case / '0/fuel/H2').exists() or (case / '0/fuel/H2O').exists():
                raise RuntimeError('Failed conversion wrote partial Y inputs')
            continue
        results[name] = solve(case)
        verify_mass_input(case)
        if name == 'mixed_input' and (case / '0/fuel/H2').read_bytes() != (baseline / '0/fuel/H2').read_bytes():
            raise RuntimeError('Conversion overwrote an existing Y input')
        result = results[name]
        reference = results['baseline']
        if result['steps'] != reference['steps']:
            raise RuntimeError(f'Y/X time-step counts differ: {name}')
        if len(result['history']) != len(reference['history']):
            raise RuntimeError(f'Y/X control-history lengths differ: {name}')
        # Input roundoff can change the iterative solver's stopping iteration.
        if any(abs(new[0] - old[0]) > .01 or abs(new[1] - old[1]) > 5e-6
               for new, old in zip(result['history'], reference['history'])):
            raise RuntimeError(f'Y/X histories differ beyond input rounding: {name}')

    # Inflow values may differ from current patch values and need their own conversion.
    case = cases['X_backflow']
    x_input(case)
    weights = {'H2': 2.01594, 'H2O': 18.0153}
    inflow = {'H2': .8, 'H2O': .2}
    denominator = sum(inflow[s] / weights[s] for s in weights)
    for species in weights:
        set_entry(case, f'0/fuel/X.{species}', 'boundaryField/fuelOutlet/inletValue',
                  f'uniform {inflow[species] / weights[species] / denominator:.17g}')
    results[case.name] = solve(case)
    for species, expected in inflow.items():
        if any(abs(value - expected) > 2e-6 for value in
               scalar_values(case / f'0/fuel/{species}', 'inletValue')):
            raise RuntimeError('X inflow conversion reused the current patch composition')

    for name, patch, failure in (
            ('zero_X_gradient', '{ type fixedGradient; gradient uniform 0; }', None),
            ('nonzero_X_gradient', '{ type fixedGradient; gradient uniform 1; }',
             'Nonzero X gradients require coupled conversion'),
            ('unsupported_X_patch', '{ type calculated; value uniform 0.9; }',
             'is not supported for conversion')):
        case = cases[name]
        x_input(case)
        set_entry(case, '0/fuel/X.H2', 'boundaryField/fuelInlet', patch)
        results[name] = solve(case, failure)
        if failure:
            if any((case / f'0/fuel/{s}').exists() for s in weights):
                raise RuntimeError('Rejected X boundary wrote partial Y inputs')
        else:
            verify_mass_input(case)

    for name in ('utilization_auto', 'utilization_explicit'):
        case = cases[name]
        fraction = .5 if name == 'utilization_explicit' else 1
        utilization(case, automatic=name == 'utilization_auto', fraction=fraction)
        results[name] = solve(case)
        results[name]['utilization'] = list(utilization_feed(
            case, 'fuelInlet', 2.01594, 2, .8, fraction).values())

    case = cases['bad_utilization']
    utilization(case)
    set_entry(case, '0/fuel/U', 'boundaryField/fuelInlet/utilization', '0')
    results[case.name] = solve(case, 'Require 0 < utilization <= 1')

    # Converted Y files are authoritative on restart; X inputs need not remain.
    restart = clone(cases['X_input'], output, 'restart_without_X')
    shutil.copytree(cases['X_input'] / '0.001', restart / '0.001')
    for folder in ('0', '0.001'):
        for path in (restart / folder / 'fuel').glob('X.*'):
            path.unlink()
    set_entry(restart, 'system/controlDict', 'startFrom', 'latestTime')
    set_entry(restart, 'system/controlDict', 'endTime', '.002')
    results[restart.name] = solve(restart)

    results['chemistry_X'] = chemistry_x_check(output)

    write_summary(output, results)


if __name__ == '__main__':
    main()
