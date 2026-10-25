#!/usr/bin/env python3
"""Check updated-mixture kinetics and thermal-source assembly on a SOFC copy."""

import argparse
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from case_tools import command, output_directory, prepare, set_entry

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--output', type=Path, required=True)
args = parser.parse_args()
output = output_directory(parser, args.output)
case = prepare(output, 'SOFC', 1)
# Avoid agglomeration sensitivity in the manufactured conduction problem.
set_entry(case, 'system/fvSolution', 'solvers/T',
          '{ solver PBiCGStab; preconditioner DILU; tolerance 1e-12; '
          'relTol 0; maxIter 5000; }')
if command(case, ['Test-thermoCoupling'], 'log.check'):
    raise RuntimeError(f'Thermodynamic coupling check failed: {case}/log.check')
print((case/'log.check').read_text())
