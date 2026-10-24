# SOFC_X validation

The dated results below are historical. They include an earlier zonal thermal
configuration and do not describe the current case. Current thermophysical
properties are provided by native regional dictionaries; see the latest
verification in [tests/VALIDATION.md](../../tests/VALIDATION.md).

## Historical verification — 2026-10-20

## Environment and command

The new tutorial was checked on disposable copies using OpenFOAM-v2606
`_481094f-20260618`, GCC 15.2.0, `linux64GccDPInt32Opt` (double precision,
32-bit labels). The local Apptainer image was `/private/OpenFOAM/of2606`;
OpenFOAM was loaded from `/usr/lib/openfoam/openfoam2606/etc/bashrc`.

Executables `openFuelCell`, `decomposeParID` and project `topoSet` came from
the checkout's `.validation/platforms/linux64GccDPInt32Opt/bin`. Linked
`libfuelCellSystem.so` and `libfuelCellEulerianFvPatchFields.so` came from its
matching `lib` directory. This was a case-configuration check using the existing
v2606 build, with no solver source changes or new compilation in this task.

```bash
python3 tests/inlets/run_feature_case.py --output /tmp/openfuelcell-sofc-features-20261020 --mpi
```

The output directory contains serial and MPI cases, logs and `summary.json`.
The temporary path is local evidence; reruns must select a new path. The helper
retained ten steps, deltaT 0.001 and three electric corrections, writing only
the final step for the check instead of the tutorial's every-step output.
Final species checks were also applied directly to these saved results.

## Observations

| Check | Serial | Two-rank MPI |
| --- | --- | --- |
| Completed solver steps | 10, clean End | 10, clean End |
| Last printed collector voltage | 0.8593814 V | 0.8591652 V |
| Prescribed collector current | 0.64 A | 0.64 A |
| H2 supply at utilization 0.8 | 8.357479e-9 kg/s | 8.357479e-9 kg/s |
| O2 supply at utilization 0.25 | 2.122518e-7 kg/s | 2.122518e-7 kg/s |
| Last fuel-inlet speed | 0.3726421 m/s | 0.3726419 m/s |
| Last air-inlet speed | 2.552033 m/s | 2.552023 m/s |
| Initial X-to-Y conversion | All four species passed | Both processor-local copies passed |
| Final species bounds and sum(Y)=1 | Passed | Passed on both ranks |

All six porous zones selected general DGM. The interconnect's main-mesh-mapped
rhoCp and conductivity were checked against 4e6 J/(m3 K) and 12 W/(m K).
The combined case also loaded porous-skeleton thermal overrides on both feeds.
Independent coefficient-mixing checks are maintained in
[the inlet/material regression suite](../../tests/inlets/README.md), with current
results in [the test validation record](../../tests/VALIDATION.md).

The two-rank main-mesh-based decomposition validated 104,000 sub-mesh cells and
332,400 faces for matching local main IDs and face orientation. Serial and
MPI histories are not identical: the last printed voltages differed by
0.0002162 V after these ten steps. No strict serial/MPI convergence-equivalence
claim is made from this short run.

Recorded serial final mass-fraction ranges were H2 [0.09874863, 0.4702912],
H2O [0.5297088, 0.9012514], O2 [0.1244389, 0.2330253] and
N2 [0.7669747, 0.8755611]. Serial main temperature ranged from 906.2163 K
to 996.3813 K at the final step.

## Limits

These are startup/configuration and short numerical checks. Local time
stepping is enabled; the nominal time label is not a physical transient.
The case has not been validated for steady-state nonlinear charge balance,
measured outlet utilization or predictive thermal performance. Parameters
are illustrative. This case does not test mixture phase change or native
ordinary chemistry; use SOFC_CO_H2 for the latter configuration.

Shared Make recipe tests passed for the added case, and case-insensitive
path/include collision checks passed. No existing populated tutorial was
meshed, partitioned or cleaned during this verification.

## Sub-mesh-only regional settings verification

The configuration tested in this historical check used interconnect `thermalZones` in
`constant/interconnect/regionProperties`; the main contains region
declarations and electric controls only. The library and application were
rebuilt in the same v2606/GCC environment and validation bin/lib paths recorded
above. No other feature settings were changed.

```bash
python3 tests/inlets/run_feature_case.py --output /tmp/openfuelcell-sofc-features-child-settings-20261020 --mpi
```

Both serial and two-rank MPI runs completed all ten steps. Generated Y inputs,
both Faradaic feeds, six general DGM selections, final species bounds/closure
and actual main-mesh-mapped interconnect rhoCp/k passed their checks. The complete
serial printed current/voltage history matched the original run exactly;
its final printed voltage remained 0.8593814 V. Logs and `summary.json` are
in the output directory above. This record validates that historical sub-mesh-file
configuration, with the same short-run and calibration limits stated above.
