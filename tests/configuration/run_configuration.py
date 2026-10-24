#!/usr/bin/env python3
"""Exercise main-mesh controls and reaction dictionaries in disposable v2606 cases.

Load OpenFOAM and put the newly built solver and project tools/libraries first
on PATH/LD_LIBRARY_PATH. Existing output directories are never overwritten.
"""

import argparse
from pathlib import Path
import re
import sys

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from case_tools import (
    clone, command, output_directory, prepare, set_entry, solve, write_summary,
)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', required=True, type=Path)
    parser.add_argument('--steps', type=int, default=3)
    args = parser.parse_args()
    if args.steps < 1:
        parser.error('--steps must be positive')
    output = output_directory(parser, args.output)
    results = {}
    baseline = prepare(output, 'SOFC', args.steps)
    results['SOFC'] = solve(baseline)

    # Coupling belongs to the main fvSolution and defaults to three corrections.
    for count in (1, 2, None):
        case = clone(baseline, output, f'SOFC_coupling_{count or "default"}')
        if count is None:
            command(case, ['foamDictionary', 'system/fvSolution',
                           '-entry', 'nCouplingIter', '-remove'])
        else:
            set_entry(case, 'system/fvSolution', 'nCouplingIter', str(count))
        results[case.name] = solve(case)
        iterations = re.findall(r'Electrochemical coupling iteration (\d+)/(\d+)',
                                (case / 'log.run').read_text())
        expected = [(str(i), str(count or 3))
                    for i in range(1, (count or 3) + 1)] * args.steps
        if iterations != expected:
            raise RuntimeError(f'Unexpected coupling iteration sequence: {case}')

    # The shipped default and an omitted formulation select general DGM.
    for region in ('fuel', 'air'):
        if not list((baseline / f'{args.steps * .001:g}' / region).glob('dgmCorrection.*')):
            raise RuntimeError(f'Missing default DGM corrections: {region}')
    zones = {'fuel': ('anode', 'mpl', 'acl'), 'air': ('cathode', 'mpl', 'ccl')}
    default_dgm = clone(baseline, output, 'SOFC_default_dgm')
    for region, names in zones.items():
        for zone in names:
            command(default_dgm, ['foamDictionary', f'constant/{region}/diffusivityModel',
                                  '-precision', '17', '-entry',
                                  f'{zone}/dustyGasCoeffs/formulation', '-remove'])
    results[default_dgm.name] = solve(default_dgm)
    if results['SOFC'] != results[default_dgm.name]:
        raise RuntimeError('Omitted formulation differs from explicit general DGM')
    text = (default_dgm / 'log.run').read_text()
    if len(re.findall(r'dustyGas zone \S+: formulation general', text)) != 6:
        raise RuntimeError('Omitted formulation did not select general in all zones')
    for region, species in (('fuel', ('H2', 'H2O')), ('air', ('O2', 'N2'))):
        for name in species:
            for field in (name, f'dgmCorrection.{name}', f'diffSp.{name}'):
                relative = Path(f'{args.steps * .001:g}') / region / field
                if (baseline / relative).read_bytes() != (default_dgm / relative).read_bytes():
                    raise RuntimeError(f'Omitted/explicit general field mismatch: {relative}')
    # Wilke remains an explicit scalar specialization with no coupled fields.
    wilke = clone(baseline, output, 'SOFC_wilke')
    for region, names in zones.items():
        for zone in names:
            set_entry(wilke, f'constant/{region}/diffusivityModel',
                      f'{zone}/dustyGasCoeffs/formulation', 'wilke')
    results[wilke.name] = solve(wilke)
    for region in zones:
        if list((wilke / f'{args.steps * .001:g}' / region).glob('dgmCorrection.*')):
            raise RuntimeError(f'Unexpected DGM corrections for Wilke transport: {region}')
    mixed = clone(wilke, output, 'SOFC_mixed_diffusion')
    for region, zone in (('fuel', 'acl'), ('air', 'ccl')):
        set_entry(mixed, f'constant/{region}/diffusivityModel',
                  f'{zone}/dustyGasCoeffs/formulation', 'general')
    results[mixed.name] = solve(mixed)
    for region in zones:
        if not list((mixed / f'{args.steps * .001:g}' / region).glob('dgmCorrection.*')):
            raise RuntimeError(f'Missing corrections in mixed-formulation region: {region}')
    solid = clone(baseline, output, 'SOFC_optional_solid_files')
    for region in ('interconnect', 'electrolyte'):
        (solid / f'constant/{region}/regionProperties').unlink()
    results[solid.name] = solve(solid)
    if results['SOFC'] != results[solid.name]:
        raise RuntimeError('Omitting unused solid settings changed the current/voltage history')

    voltage = clone(baseline, output, 'SOFC_potentiostatic')
    set_entry(voltage, 'constant/regionProperties', 'electricControls/phiEC',
              '{ mode potentiostatic; patchName interconnect0; voltage constant 0.8; }')
    results[voltage.name] = solve(voltage)
    if not results[voltage.name]['history'] or any(
            abs(row[1] - 0.8) > 1e-10 for row in results[voltage.name]['history']):
        raise RuntimeError('Potentiostatic control did not apply the requested voltage')

    failures = [
        ('bad_coupling_count', 'system/fvSolution', 'nCouplingIter',
         '0', 'nCouplingIter must be at least 1'),
        ('unknown_region', 'constant/regionProperties', 'electricControls',
         '{ typoRegion { mode galvanostatic; } }', 'must name a declared electric region'),
        ('bad_mode', 'constant/regionProperties', 'electricControls/phiEC/mode',
         'invalidMode', 'Unknown electric control mode'),
        ('bad_step', 'constant/regionProperties', 'electricControls/phiEC/maxPhiStep',
         '0', 'maxPhiStep must be greater than zero'),
        ('bad_diffusion_form', 'constant/fuel/diffusivityModel',
         'acl/dustyGasCoeffs/formulation', 'invalid', 'formulation must be general or wilke'),
        ('bad_dgm_porosity', 'constant/fuel/diffusivityModel',
         'acl/dustyGasCoeffs/porosity', '0', "Entry 'porosity'"),
        ('bad_dgm_tortuosity', 'constant/fuel/diffusivityModel',
         'acl/dustyGasCoeffs/tortuosity', '0.5', "Entry 'tortuosity'"),
        ('bad_dgm_diameter', 'constant/fuel/diffusivityModel',
         'acl/dustyGasCoeffs/dPore', 'dPore [0 1 0 0 0 0 0] 0',
         'dPore must be positive'),
    ]
    for name, file, entry, value, diagnostic in failures:
        case = clone(baseline, output, name)
        set_entry(case, file, entry, value)
        results[name] = solve(case, diagnostic)

    missing = clone(baseline, output, 'missing_required_fluid_settings')
    (missing / 'constant/fuel/regionProperties').unlink()
    results[missing.name] = solve(missing, "Entry 'type'")

    missing_sigma = clone(baseline, output, 'missing_required_sigma')
    (missing_sigma / 'constant/phiEC/regionProperties').unlink()
    results[missing_sigma.name] = solve(missing_sigma, "Entry 'sigma'")

    chemistry = prepare(output, 'SOFC_CO_H2', args.steps)
    results[chemistry.name] = solve(chemistry)
    text = (chemistry / 'log.run').read_text()
    for model in ('electroChemicalReaction', 'zoneCombustion', 'laminar'):
        if f'Selecting combustion model {model}' not in text:
            raise RuntimeError(f'Expected model {model} was not selected')

    resolved = clone(chemistry, output, 'SOFC_CO_H2_resolved')
    for region in ('phiEA', 'phiI'):
        set_entry(resolved, f'constant/{region}/regionProperties',
                  'reactionResolvedCurrent', 'true')
    results[resolved.name] = solve(resolved)
    for region in ('phiEA', 'phiI'):
        time = resolved / f'{args.steps * .001:g}' / region
        for source in time.glob('J.*'):
            if not (time / ('i.' + source.name[2:])).is_file():
                raise RuntimeError(f'Missing reaction-resolved current for {source}')
        if not list(time.glob('i.hydrogenOxidation*')) or \
                not list(time.glob('i.carbonMonoxideOxidation*')) or \
                not (time / 'i.unassigned').is_file():
            raise RuntimeError(f'Incomplete reaction-current decomposition in {region}')

    # Four-species general DGM shares the normal electrochemical/chemical path.
    chemistry_dgm = clone(chemistry, output, 'SOFC_CO_H2_dgm')
    for zone, porosity, tortuosity in (('anode', .7, 1.15), ('mpl', .4, 1.6),
                                       ('acl', .3, 1.8)):
        set_entry(chemistry_dgm, 'constant/fuel/diffusivityModel', zone,
                  '{ type dustyGas; dustyGasCoeffs { '
                  f'porosity {porosity}; tortuosity {tortuosity}; '
                  'dPore dPore [0 1 0 0 0 0 0] 1.333333e-6; } }')
    results[chemistry_dgm.name] = solve(chemistry_dgm)
    for name in ('H2', 'H2O', 'CO', 'CO2'):
        field = chemistry_dgm / f'{args.steps * .001:g}/fuel/dgmCorrection.{name}'
        if not field.is_file():
            raise RuntimeError(f'Missing four-species DGM correction: {field}')

    wrong = clone(chemistry, output, 'electrochemistry_in_native_file')
    set_entry(wrong, 'constant/fuel/combustionProperties',
              'combustionModel', 'electroChemicalReaction')
    results[wrong.name] = solve(wrong, 'combustionProperties is reserved')

    native = clone(chemistry, output, 'native_chemistry_only')
    for path in (native / 'constant').glob('*/electroChemicalProperties*'):
        path.unlink()
    set_entry(native, 'constant/regionProperties', 'electricControls', '{}')
    results[native.name] = solve(native)
    text = (native / 'log.run').read_text()
    if 'Selecting combustion model zoneCombustion' not in text or \
            'Selecting combustion model electroChemicalReaction' in text:
        raise RuntimeError('Native-only reaction selection failed')

    for name, result in results.items():
        if 'steps' in result and result['steps'] != args.steps:
            raise RuntimeError(f'Unexpected time-step count: {name}')
    if not results['SOFC']['history'] or not results['SOFC_CO_H2']['history']:
        raise RuntimeError('Missing galvanostatic diagnostics')

    write_summary(output, results)


if __name__ == '__main__':
    main()
