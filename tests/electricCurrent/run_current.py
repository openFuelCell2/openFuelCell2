#!/usr/bin/env python3
"""Check production current reconstruction against an analytic series resistor."""

import argparse
from pathlib import Path
import shutil
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from case_tools import command, labels, output_directory


def write(path, name, body, kind='dictionary'):
    """Write a native test dictionary or field into the disposable case."""
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text('FoamFile\n{\nversion 2.0; format ascii; class '
                    + kind + '; object ' + name + ';\n}\n' + body + '\n')


parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--output', required=True, type=Path)
args = parser.parse_args()
case = output_directory(parser, args.output)
write(case/'system/controlDict', 'controlDict',
      'application Test-electricCurrent; startFrom startTime; startTime 0; '
      'stopAt endTime; endTime 1; deltaT 1; writeControl timeStep; writeInterval 1;')
write(case/'constant/regionProperties', 'regionProperties',
      'regions (electric (conductor));')
write(case/'system/blockMeshDict', 'blockMeshDict', '''
vertices
(
    (0 0 0) (.5 0 0) (1 0 0) (0 1 0) (.5 1 0) (1 1 0)
    (0 0 1) (.5 0 1) (1 0 1) (0 1 1) (.5 1 1) (1 1 1)
);
blocks
(
    hex (0 1 4 3 6 7 10 9) left (10 2 2) simpleGrading (1 1 1)
    hex (1 2 5 4 7 8 11 10) right (10 2 2) simpleGrading (1 1 1)
);
edges ();
boundary
(
    left { type patch; faces ((0 6 9 3)); }
    right { type patch; faces ((2 5 11 8)); }
    sides
    {
        type wall;
        faces
        (
            (0 1 7 6) (1 2 8 7) (3 9 10 4) (4 10 11 5)
            (0 3 4 1) (1 4 5 2) (6 7 10 9) (7 8 11 10)
        );
    }
);
mergePatchPairs ();
''')
command(case, ['blockMesh'], 'log.mesh')
mesh = case/'constant/conductor/polyMesh'
shutil.copytree(case/'constant/polyMesh', mesh)
owner = labels(mesh/'owner')
for name, sequence in (
        ('cellRegionAddressing', range(max(owner)+1)),
        ('faceRegionAddressing', range(1, len(owner)+1)),
        ('boundaryRegionAddressing', range(3))):
    data = list(sequence)
    write(mesh/name, name, str(len(data))+'\n(\n'
          +'\n'.join(map(str, data))+'\n)', 'labelList')
write(case/'constant/conductor/regionProperties', 'regionProperties', '''
sigma
{
    left { sigmaModel constantSigma; constantSigmaCoeffs { cellZone left; sigma 1; } }
    right { sigmaModel constantSigma; constantSigmaCoeffs { cellZone right; sigma 10; } }
}
''')
write(case/'0/conductor/phi', 'phi', '''
dimensions [1 2 -3 0 0 -1 0];
internalField uniform 0;
boundaryField
{
    left { type fixedValue; value uniform 0; }
    right { type fixedValue; value uniform 1; }
    sides { type zeroGradient; }
}
''', 'volScalarField')
write(case/'system/conductor/fvSchemes', 'fvSchemes', '''
ddtSchemes { default steadyState; }
gradSchemes { default Gauss linear; }
divSchemes { default none; }
laplacianSchemes { default Gauss harmonic corrected; }
interpolationSchemes { default linear; }
snGradSchemes { default corrected; }
''')
write(case/'system/conductor/fvSolution', 'fvSolution', '''
solvers { phi { solver PCG; preconditioner DIC; tolerance 1e-12; relTol 0; } }
''')
for name in ('fvSchemes', 'fvSolution'):
    shutil.copyfile(case/'system/conductor'/name, case/'system'/name)
if command(case, ['Test-electricCurrent'], 'log.check'):
    raise RuntimeError(f'Series-conductor check failed: {case}/log.check')
print((case/'log.check').read_text())
