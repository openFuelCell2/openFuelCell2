#!/usr/bin/env python3
"""Verify production Nernst-Planck fluxes against analytic and closed-cell tests."""

import argparse
import json
import math
from pathlib import Path
import re
import shutil
import sys
from textwrap import dedent

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from case_tools import command, labels, output_directory, write_summary


FOAM_FILE_BANNER = """\
/*---------------------------------------------------------------------------*\\
    openFuelCell2
    Multi-region, multiphysics simulation of fuel cells and electrolyzers.
    Derived from openFuelCell.
    Based on OpenFOAM.
    Copyright (C) 2026 Forschungszentrum Jülich GmbH
    SPDX-License-Identifier: GPL-3.0-or-later
\\*---------------------------------------------------------------------------*/
"""


def write(path, body, kind='dictionary'):
    """Write a native input into a disposable analytic test case."""
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(FOAM_FILE_BANNER + f"""\
FoamFile
{{
    version         2.0;
    format          ascii;
    class           {kind};
    object          {path.name};
}}
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //

""" + dedent(body).strip() + '\n\n'
        + '// ************************************************************************* //\n')


def field(case, name, values, left, right, fixed=True):
    """Use prescribed reservoirs or sealed zero-gradient boundary data."""
    data = '\n'.join(str(value) for value in values)
    boundary = """\
    walls
    {
        type            zeroGradient;
    }
"""
    for patch, value in [('left', left), ('right', right)]:
        condition = (f'type            fixedValue;\n'
                     f'        value           uniform {value};'
                     if fixed else 'type            zeroGradient;')
        boundary += f"""
    {patch}
    {{
        {condition}
    }}
"""
    dims = '[1 2 -3 0 0 -1 0]' if name == 'phi' else '[0 -3 0 0 1 0 0]'
    write(case/'0/salt'/name, f"""\
dimensions      {dims};

internalField   nonuniform List<scalar>
{len(values)}
(
{data}
);

boundaryField
{{
{boundary.rstrip()}
}}
""", 'volScalarField')


def prepare(output, mode, n):
    """Create a uniform 1D slab and identity main/sub-mesh addressing."""
    case = output / f'{mode}-{n}'
    case.mkdir()
    length = 1e-4
    write(case/'system/controlDict', """
        application     Test-ionTransport;

        startFrom       startTime;
        startTime       0;
        stopAt          endTime;
        endTime         1;
        deltaT          0.01;

        writeControl    timeStep;
        writeInterval   100;
        writeFormat     ascii;
        writePrecision  17;
    """)
    write(case/'system/ionTest', f"""
        mode            {mode};
        length          {length};
    """)
    write(case/'constant/regionProperties', """
        regions
        (
            nernstPlanckElectrolyte (salt)
        );
    """)
    write(case/'system/blockMeshDict', f"""
        vertices
        (
            (0         0    0)
            ({length}  0    0)
            ({length}  .01  0)
            (0         .01  0)
            (0         0    .01)
            ({length}  0    .01)
            ({length}  .01  .01)
            (0         .01  .01)
        );

        blocks
        (
            hex (0 1 2 3 4 5 6 7) all ({n} 1 1) simpleGrading (1 1 1)
        );

        edges ();

        boundary
        (
            left
            {{
                type            patch;
                faces
                (
                    (0 4 7 3)
                );
            }}
            right
            {{
                type            patch;
                faces
                (
                    (1 2 6 5)
                );
            }}
        );

        defaultPatch
        {{
            name            walls;
            type            wall;
        }}

        mergePatchPairs ();
    """)
    if command(case, ['blockMesh'], 'log.mesh'):
        raise RuntimeError(f'Cannot generate mesh: {case}')
    mesh = case/'constant/salt/polyMesh'
    shutil.copytree(case/'constant/polyMesh', mesh)
    owner = labels(mesh/'owner')
    for name, values in [('cellRegionAddressing', range(n)),
                         ('faceRegionAddressing', range(1, len(owner)+1)),
                         ('boundaryRegionAddressing', range(3))]:
        values = list(values)
        write(mesh/name, str(len(values))+'\n(\n'+'\n'.join(map(str, values))+'\n)', 'labelList')
    minus = 1e-9 if mode == 'diffusion' else 2e-9
    extra = """
    Na
    {
        z               1;
        D               5e-10;
    }
""" if mode == 'multi' else ''
    write(case/'constant/salt/regionProperties', f"""\
reactingIon     Li;
dependentIon    A;
cRef            1;

ions
{{
    Li
    {{
        z               1;
        D               1e-9;
    }}

    A
    {{
        z               -1;
        D               {minus};
    }}
{extra}}}

zones
{{
    all
    {{
        porosity        1;
        bruggeman       1;
    }}
}}
""")
    schemes = """
        ddtSchemes
        {
            default         Euler;
        }

        gradSchemes
        {
            default         Gauss linear;
        }

        divSchemes
        {
            default                 none;
            div(ionMigration,c)     Gauss upwind;
        }

        laplacianSchemes
        {
            default         Gauss harmonic corrected;
        }

        interpolationSchemes
        {
            default         harmonic;
        }

        snGradSchemes
        {
            default         corrected;
        }

        fluxRequired
        {
            default         no;
        }
    """
    solutions = """
        solvers
        {
            phi
            {
                solver          PCG;
                preconditioner  DIC;
                tolerance       1e-12;
                relTol          0;
                maxIter         2000;
            }

            "c.*"
            {
                solver          PBiCGStab;
                preconditioner  DILU;
                tolerance       1e-12;
                relTol          0;
                maxIter         2000;
            }
        }
    """
    for region in ['system', 'system/salt']:
        write(case/region/'fvSchemes', schemes)
        write(case/region/'fvSolution', solutions)
    x = [(i+0.5)/n for i in range(n)]
    phi_right = (2e-9-1e-9)/(2e-9+1e-9)*8.31446261815324*298.15/96485.33212*math.log(2)
    phi = [0.001*t if mode == 'migration' else 0 for t in x]
    fixed = mode in ('migration', 'junction')
    field(case, 'phi', phi, 0, 0.001 if mode == 'migration' else phi_right, fixed)
    c = [1+t if mode == 'junction' else 1+0.1*math.cos(math.pi*t)
         if mode == 'diffusion' else 1 for t in x]
    if mode == 'multi':
        c = [0.6+0.1*math.cos(math.pi*t) for t in x]
        field(case, 'c.Na', [1-value for value in c], .4, .4, False)
    field(case, 'c.Li', c, 1, 2 if mode == 'junction' else 1, fixed)
    field(case, 'c.A', c if mode != 'multi' else [1]*n,
          1, 2 if mode == 'junction' else 1, fixed)
    write(case/'0/salt/T', """
        dimensions      [0 0 0 1 0 0 0];

        internalField   uniform 298.15;

        boundaryField
        {
            ".*"
            {
                type            zeroGradient;
            }
        }
    """, 'volScalarField')
    return case


parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--output', required=True, type=Path)
args = parser.parse_args()
output = output_directory(parser, args.output)
results = {}
for mode, n in [('migration', 40), ('junction', 20), ('junction', 40),
                ('junction', 80), ('diffusion', 40), ('multi', 40)]:
    case = prepare(output, mode, n)
    if command(case, ['Test-ionTransport'], 'log.run'):
        raise RuntimeError(f'Ion test failed: {case}/log.run')
    match = re.search(r'^IonResult (.*)$', (case/'log.run').read_text(), re.M)
    values = match[1].split()
    result = {values[i]: float(values[i+1]) for i in range(0, len(values), 2)}
    if not all(math.isfinite(value) for value in result.values()):
        raise RuntimeError(f'Nonfinite ion result: {case}')
    results[case.name] = result
for coarse, fine in [('junction-20', 'junction-40'), ('junction-40', 'junction-80')]:
    for metric in ['junctionError', 'leakage', 'reactionReferenceError']:
        if results[fine][metric] >= 0.65*results[coarse][metric]:
            raise RuntimeError(f'Junction refinement did not reduce {metric}')
write_summary(output, results)
