#!/usr/bin/env python3
"""Check Nernst pressure conventions on disposable SOFC copies with v2606."""

import argparse
import math
from pathlib import Path
import re
import sys

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from case_tools import (
    clone, output_directory, prepare, set_entry, solve, write_summary,
)


def first_potentials(case):
    """Read uniform initial-state potentials before the first flow solve."""
    values = {}
    for region, minimum, mean, maximum in re.findall(
            r'^Nernst (\S+): min = (\S+), mean = (\S+), max = (\S+)',
            (case / 'log.run').read_text(), re.M):
        if region not in values:
            if abs(float(maximum) - float(minimum)) > 2e-6:
                raise RuntimeError(f'Nonuniform initial Nernst field: {case}/{region}')
            values[region] = float(mean)
    if set(values) != {'air', 'fuel'}:
        raise RuntimeError(f'Missing initial potentials: {case}')
    return values


def pressurize(case, pressure):
    """Set the initial absolute pressure and matching outlet pressure."""
    for region in ('air', 'fuel'):
        for field in ('p', 'p_rgh'):
            set_entry(case, f'0/{region}/{field}', 'internalField', f'uniform {pressure}')
            # g=0 in this prototype: absolute and hydrostatic pressures agree.
            set_entry(case, f'0/{region}/{field}',
                      f'boundaryField/{region}Outlet/value', f'uniform {pressure}')


def fixed_reference(case, reference=1e5):
    """Select prescribed E0 with an explicit model-local reference pressure."""
    for region, voltage in (('air', 0.0), ('fuel', -1.15)):
        name = f'constant/{region}/electroChemicalProperties'
        set_entry(case, name, 'activationOverpotentialModel/nernstModel/type', 'fixedValue')
        set_entry(case, name, 'activationOverpotentialModel/nernstModel/E0', str(voltage))
        if reference is not None:
            set_entry(case, name, 'activationOverpotentialModel/nernstModel/pRef',
                      str(reference))


def main():
    """Check both pressure paths and validate the fixedValue-only pRef."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    output = output_directory(parser, args.output)
    standard = prepare(output, 'SOFC', 1)
    for path in standard.glob('constant/*/electroChemicalProperties'):
        if re.search(r'\bpRef\b', path.read_text()):
            raise RuntimeError(f'Unexpected Nernst pRef setting: {path}')

    # Clone before solving so pressure variants start from identical fields.
    high = clone(standard, output, 'standard_double_pressure')
    fixed = clone(standard, output, 'fixedValue')
    fixed_high = clone(standard, output, 'fixedValue_double_pressure')
    fixed_reference_high = clone(standard, output, 'fixedValue_double_reference')
    fixed_both_high = clone(standard, output, 'fixedValue_double_pressure_reference')
    pressurize(high, 2e5)
    fixed_reference(fixed)
    fixed_reference(fixed_high)
    pressurize(fixed_high, 2e5)
    fixed_reference(fixed_reference_high, 2e5)
    fixed_reference(fixed_both_high, '[1 -1 -2 0 0 0 0] 200000')
    pressurize(fixed_both_high, 2e5)

    results = {}
    for case in (standard, high, fixed, fixed_high,
                 fixed_reference_high, fixed_both_high):
        results[case.name] = solve(case)
        results[case.name]['first_potentials_V'] = first_potentials(case)

    # For standard, delta E = R*T*sum(nu)*log(p2/p1)/(n_e*F).
    # SOFC air has nu(O2)=-0.5, n_e=-2; fuel has sum(nu)=0.
    expected = 8.31446261815324 * 973.15 * math.log(2) / (4 * 96485.33212)
    low_values = results['SOFC']['first_potentials_V']
    high_values = results[high.name]['first_potentials_V']
    observed = high_values['air'] - low_values['air']
    if not math.isclose(observed, expected, abs_tol=2e-6):
        raise RuntimeError(f'Incorrect standard pressure correction: {observed} vs {expected}')
    if abs(high_values['fuel'] - low_values['fuel']) > 2e-6:
        raise RuntimeError('Equimolar fuel reaction acquired a pressure correction')
    fixed_low = results[fixed.name]['first_potentials_V']
    for case, air_shift in ((fixed_high, expected),
                            (fixed_reference_high, -expected),
                            (fixed_both_high, 0)):
        values = results[case.name]['first_potentials_V']
        if not math.isclose(values['air'] - fixed_low['air'], air_shift, abs_tol=2e-6):
            raise RuntimeError(f'Incorrect fixedValue activity correction: {case}')
        if abs(values['fuel'] - fixed_low['fuel']) > 2e-6:
            raise RuntimeError('Equimolar fixedValue fuel pressure did not cancel')

    # Invalid references must fail during construction, not produce NaN fields.
    for name, reference, diagnostic in (
            ('missing_reference', None, "Entry 'pRef' not found"),
            ('zero_reference', 0, 'pRef must be greater than zero'),
            ('negative_reference', -1, 'pRef must be greater than zero')):
        case = clone(standard, output, name)
        fixed_reference(case, reference)
        results[name] = solve(case, diagnostic)

    wrong_dimensions = clone(standard, output, 'wrong_reference_units')
    fixed_reference(wrong_dimensions)
    set_entry(wrong_dimensions, 'constant/air/electroChemicalProperties',
              'activationOverpotentialModel/nernstModel/pRef',
              '[0 1 0 0 0 0 0] 100000')
    results[wrong_dimensions.name] = solve(
        wrong_dimensions, 'provided do not match the expected dimensions')
    results['standard_pressure_shift_V'] = {'expected': expected, 'observed': observed}
    results['fixedValue_pressure_shift_V'] = {
        'expected': expected,
        'observed': results[fixed_high.name]['first_potentials_V']['air'] - fixed_low['air'],
    }
    write_summary(output, results)


if __name__ == '__main__':
    main()
