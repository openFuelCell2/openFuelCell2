# Regression tests

Tests reuse the tutorial templates under `run/`; no duplicate mesh or complete
simulation case is stored here. Run commands from the repository root. Test
scripts, model-specific guides and one [validation record](VALIDATION.md) are
maintained here; generated cases, logs and JSON summaries belong outside the
checkout.

## Select the necessary checks

| Area | Entry point | Purpose |
| --- | --- | --- |
| Source paths | `check_case_paths.py` | Case-insensitive paths and flattened include collisions |
| Build drivers | `build/test_allwmake.py` | Dependency order and failure propagation using mock commands; no compilation |
| Source style | `style/check_sources.py`, `style/test_style.py` | Header metadata, layout audit and formatter regressions |
| DGM kernel | `dustyGas/test_kernel.C` | OpenFOAM transport identities and binary/ternary limits |
| Configuration | `configuration/run_configuration.py` | Electric controls, optional files, native/electrochemical reactions and DGM/Wilke selection |
| Composition/inlet behavior | `inlets/run_inlets.py` | X/Y conversion, four-species chemistry equivalence, utilization, restart and invalid inputs |
| Serial/MPI integration | `inlets/run_feature_case.py` | Shipped SOFC_X, coupled partitioning, both feeds, species bounds and DGM correction closure |
| Nernst pressure | `nernst/run_pressure.py` | Standard thermodynamic pressure dependence and fixedValue reference activities |

Keep focused failure cases: they guard against silently accepting invalid
physical or dictionary inputs. Detailed interfaces are documented in the
[configuration](configuration/README.md), [composition/inlet](inlets/README.md),
[DGM](dustyGas/README.md), [Nernst](nernst/README.md) and
[style](style/README.md) guides. `style/format_sources.py` is an optional
maintenance tool, not another simulation test.

The four OpenFOAM entry points import shared operations directly from
`case_tools.py`: case copies, dictionary edits, serial/MPI completion checks,
ASCII fields, Faradaic feed checks and JSON reports. They do not import another
test runner. This module is internal test support, not a separate CLI or a
general OpenFOAM parser. Numerical checks remain in their owning test scripts.

## Lightweight checks

These checks need only Python's standard library:

```bash
python3 -B tests/check_case_paths.py
python3 -B tests/check_case_paths.py --self-test
python3 -B tests/style/check_sources.py
python3 -B -m unittest discover -s tests/style -p 'test_*.py' -v
python3 -B -m unittest discover -s tests/build -p 'test_*.py' -v
```

Formatter-specific unit tests skip if optional developer dependencies are not
available; see the style guide. Mesh-tool unit tests stay with their production
scripts in `run/tools/tests/`:

```bash
python3 -B -m unittest discover -s run/tools/tests -p 'test_*.py' -v
```

## OpenFOAM regression checks

Load OpenFOAM-v2606 and put the matching, freshly built project executables and
libraries first on `PATH` and `LD_LIBRARY_PATH`. Confirm `WM_PROJECT_VERSION`,
`WM_OPTIONS`, `command -v openFuelCell` and `command -v decomposeParID` before
running. See the root README for building. MPI integration also requires mpirun.

The DGM kernel uses OpenFOAM fields and matrix solvers; build its focused test
against the newly built project library:

```bash
wmake tests/dustyGas
Test-dustyGas
```

```bash
python3 -B tests/configuration/run_configuration.py --output /tmp/ofc-config --steps 3
python3 -B tests/inlets/run_inlets.py --output /tmp/ofc-inlets
python3 -B tests/inlets/run_feature_case.py --output /tmp/ofc-features --steps 3 --mpi
python3 -B tests/nernst/run_pressure.py --output /tmp/ofc-pressure
```

Use a different, nonexistent output directory for every invocation. Scripts
copy configuration and initial templates, prepare meshes and keep logs plus
`summary.json` in that directory. They never clean or overwrite populated
tutorials. The inlet suite includes the native-chemistry X/Y comparison; the
feature runner is the single serial/MPI combined-feature entry point.

Run lightweight checks for source changes and the relevant solver suites for
affected interfaces. Run all four solver suites for cross-cutting model changes.
Short runs establish startup and numerical regression behavior, not steady-state
convergence, performance improvement or physical validation. Printed galvanostatic
`ibar` agreement alone does not prove nonlinear charge balance. Mixture/phase-change
model completeness is outside this suite's scope.
