# Regression validation

Date: 2026-10-20. Commands and coverage are indexed in [README.md](README.md).
This record retains dated checks, not a physical validation or steady-state
convergence result. Earlier sections include configurations and features no
longer present; use the latest applicable entry for the current checkout.

A fresh OpenFOAM-v2606 build passed on 2026-10-24; see the
[fresh-build entry](#fresh-v2606-build). The subsequent coupling-setting change
passed a targeted solver rebuild and disposable configuration regression; see
[the fvSolution entry](#coupling-count-in-main-fvsolution). The later
[wall-boiling removal](#wall-boiling-removal-and-upstream-declarations) passed
another isolated full build and kernel checks. These checks do not establish
convergence or physical validation.

## Environment and artifacts

Native solver checks used OpenFOAM-v2606 `_481094f-20260618`, GCC 15.2.0,
`linux64GccDPInt32Opt` (double precision, 32-bit labels), in the local
`/private/OpenFOAM/of2606` Apptainer image. The environment was sourced from
`/usr/lib/openfoam/openfoam2606/etc/bashrc`.

Project executables and libraries were selected explicitly from this checkout's
`.validation/platforms/linux64GccDPInt32Opt/{bin,lib}` directories, with these
directories first on PATH/LD_LIBRARY_PATH. Solver/model sources were unchanged
by the test consolidation; existing matching artifacts were reused. This run
does not claim a new full source build.

All generated meshes, processor directories, logs and JSON summaries are in
`/tmp/openfuelcell-test-cleanup-J5jRQ5/`, outside the repository. Populated
tutorials were not cleaned or overwritten. Output directories are ephemeral;
rerun the commands to reproduce the checks rather than relying on their continued
availability.

## Lightweight checks

| Check | Result |
| --- | --- |
| Case-insensitive paths and library include collisions | Passed |
| Path-checker self-tests | 4 passed |
| Source audit | 543 C++ files, zero findings |
| Style/formatter unit tests | 15 passed, none skipped |
| Case Makefile/header/tool unit tests | 13 passed |
| Python syntax | All 8 retained Python files parsed |
| Standalone DGM kernel | Passed |

The standalone kernel was compiled with host GCC 11.5.0 using C++17, `-O2`,
`-Wall -Wextra -pedantic`. It covers analytic binary transport, ternary residuals,
mass-average conservation, species permutation, pressure diffusion, trace/pure
limits and invalid inputs. Formatter tests used clang-format 20.1.8,
tree-sitter 0.23.2 and tree-sitter-cpp 0.23.4 from a temporary developer-tool
installation; these are not runtime dependencies for cases.

## Solver checks

The exact invocations from the repository root, after loading the environment,
were:

```bash
python3 -B tests/inlets/run_inlets.py \
    --output /tmp/openfuelcell-test-cleanup-J5jRQ5/inlets
python3 -B tests/inlets/run_feature_case.py \
    --output /tmp/openfuelcell-test-cleanup-J5jRQ5/features --steps 3 --mpi
python3 -B tests/nernst/run_pressure.py \
    --output /tmp/openfuelcell-test-cleanup-J5jRQ5/pressure
python3 -B tests/configuration/run_configuration.py \
    --output /tmp/openfuelcell-test-cleanup-J5jRQ5/configuration --steps 3
```

| Suite | Result |
| --- | --- |
| Input/material behavior | 8 SOFC successes, 4 intended input failures, 2 successful SOFC_CO_H2 Y/X runs |
| SOFC_X | Serial and two-rank MPI each completed 3 steps |
| Nernst pressure | 6 valid one-step variants and 4 intended reference-input failures |
| Configuration | 5 valid three-step variants and 8 intended configuration failures |

Configuration checks covered galvanostatic/potentiostatic control, identical
histories when unused solid dictionaries are omitted, required sub-mesh settings,
combined/native-only reaction selection and explicit invalid-input diagnostics.
The shipped SOFC scalar Wilke formulation completed without writing coupled DGM
correction fields.

The inlet suite verified complete/mixed X input, existing-Y precedence, converted
inletOutlet values, Faradaic feed sizing with automatic/explicit current, actual
mapped solid/porous thermal coefficients and restart without X inputs. The
four-species native-chemistry comparison checked generated Y, current/voltage
histories, reaction-model selection and final species bounds/closure.

SOFC_X verified both feed boundaries and processor-local conversion,
all six general-DGM zones, mapped interconnect properties in serial and final
species bounds/closure in serial and on both ranks. Internal-face DGM correction
sums were zero in the written fields in both regions and on both MPI ranks.
Serial maximum correction magnitudes were 2.161296e-10 kg/s in fuel and
3.749044e-11 kg/s in air, confirming that the closure check was not vacuous.

Doubling absolute pressure from 100000 to 200000 Pa gave initial air-potential
shifts of 0.01453170 V for standard and 0.01453174 V for fixedValue, compared
with 0.0145317576 V analytically. Equimolar fuel pressure terms cancelled.
Doubling fixedValue pRef alone reversed the air shift; doubling p and pRef
together, with explicit pressure dimensions, left it unchanged. Missing,
nonpositive and dimensionally invalid references were rejected as intended.

## Dissolved-water reference treatment

The restored `standardDWModel.C` implementation matches commit `052c4c08`
token-for-token, excluding comments and layout. A before/after snapshot of all
543 C++ inputs confirmed that this was the only implementation change; the
source-style audit passed with zero findings.

Using the v2606 environment and project artifact directories above,
`wmake -j 4 libso src/libSrc/fuelCellSystems` passed. Disposable single-phase
hydrogenPump copies then completed one step with three coupling iterations in
serial and with two MPI ranks. Both logs show lambda equation solves and clean
`End`; written lambda fields were finite. Serial lambda ranged from 1.475558 to
1.523635, starting from uniform 1.5. MPI partitions inherited main-mesh IDs.
Logs and the summary are in `/tmp/openfuelcell-dissolved-restore-bxRD4M/`.

The broader solver suites above preceded this targeted restoration; they are
not a post-restoration full regression. This check establishes build/startup
behavior, not convergence or a physical membrane-water balance.

## Unit lambda equation relaxation — 2026-10-21

The active `relaxationFactors/lambda` entries in
`run/{hydrogenPump,PEMFC,PEMEC}/system/phiI/fvSolution` are 1. This is equation
relaxation, separate from the unchanged `dissolved/standardCoeffs/relax`
sorption-feedback parameter. Tutorials selecting the no-op dissolved model were
not changed. Solver sources were unchanged; the matching v2606 library built
for the dissolved-water restoration above was reused.

Matched disposable copies used deltaT=0.001, endTime=0.01, three coupling
iterations and identical initial fields, meshes and other controls. Each serial
baseline retained its prior equation relaxation (0.99 for hydrogenPump/PEMFC,
0.9 for PEMEC). New-setting runs used 1 in serial and with two MPI ranks;
coupled partitions inherited main-mesh processor IDs. From the repository root,
with the v2606 environment and artifact paths above:

```bash
python3 -B /tmp/openfuelcell-lambda-unity-X0rgE5/run_checks.py
```

The temporary driver, complete logs, `summary.json` and the stricter
temperature-residual assessment in `assessment.json` are in
`/tmp/openfuelcell-lambda-unity-X0rgE5/`. Reproduction requires a fresh output
location; the temporary driver refuses to reuse existing case directories.

| Case | Previous relaxation, serial | Relaxation 1, serial | Relaxation 1, two ranks |
| --- | --- | --- | --- |
| hydrogenPump | Passed 10 steps | Passed 10 steps | Passed 10 steps |
| PEMEC | Passed 10 steps | Passed 10 steps | Passed 10 steps |
| PEMFC | Failed in step 2 | Failed in step 2 | Completed 10 steps, initial energy-solve warning |

For hydrogenPump and PEMEC, every completed run performed 30 lambda solves,
with final linear residuals below 1e-11. Written lambda, dmdt, diffusivity and
main temperature fields were finite; lambda, diffusivity and temperature were
positive. Final serial lambda ranges with relaxation 1 were [1.370972, 1.610000]
and [14.85901, 21.49247], respectively. Last printed serial voltages changed from
0.4333152 to 0.4333209 V for hydrogenPump and from 1.733143 to 1.733268 V for
PEMEC. These are short-run comparisons, not convergence or speedup measurements.

PEMFC did not pass full validation. Both serial settings exhausted 100 main
temperature iterations in step 1, with final residuals 557.9316 (0.99) and
676.0314 (1). Their resulting minimum temperatures were -12905.6 K and
-15716.79 K, followed by a floating-point exception in `lambdaSigma::correct`
during step 2. Thus serial failure is not specific to the new relaxation.
The two-rank new-setting run reached `End` with finite positive written fields,
but its first main-temperature solve also exhausted 100 iterations, with final
residual 1.00001 against tolerance 1e-10. It is recorded as completed with an
energy warning, not an unqualified pass. No temperature-solver settings or
model equations were altered to hide these failures.

## PEMFC air pressure/velocity relaxation — 2026-10-21

`run/PEMFC/system/air/fvSolution` configures pressure as a field relaxation
and velocities as equation relaxations:

```foam
relaxationFactors
{
    fields
    {
        default 1;
        p_rgh 0.3;
    }
    equations
    {
        default 1;
        "U.*" 0.7;
        "(O2).*" 0.99;
        "(H2O).*" 0.999;
    }
}
```

Lambda equation relaxation remains 1. No solver source, thermal setting or
other tutorial was changed. With the same v2606 environment/artifacts above,
fresh disposable cases used deltaT=0.001, endTime=0.01 and three coupling
iterations. The serial baseline retained pressure/velocity relaxation 1; the
new configuration was checked in serial and on two inherited MPI partitions:

```bash
python3 -B /tmp/openfuelcell-pemfc-air-relax-5xsNWl/run_checks.py \
    /tmp/openfuelcell-pemfc-air-fields-ZsWEhI
```

Logs and `summary.json` are in the latter temporary directory. The baseline and
new serial run both failed in step 2 after the first main-temperature solve
exhausted 100 iterations. Final temperature residuals were 676.0314 and
577.5381, respectively; both produced negative temperatures before a
`lambdaSigma::correct` floating-point exception. The new two-rank run completed
10 steps with positive finite written fields, but its first temperature solve
still ended at residual 1.00001 after 100 iterations. It is not a complete pass.

There is an implementation limitation: this case selects `faceMomentum on`.
The active `twoPhaseSystem/pUf/pEqn.H` calls matrix `pEqn.relax()`, not field
`p_rgh_.relax()`. Thus the requested `fields/p_rgh` entry is configured but is
not applied by this branch. The alternate `pU/pEqn.H` does call field relaxation.
No source change was made here to alter either pressure algorithm; these results
must not be presented as validation of effective pressure-field relaxation 0.3
in the face-momentum branch.

## PEMFC alpha localEuler and temperature iteration limit — 2026-10-21

The air-side alpha time schemes in `run/PEMFC/system/air/fvSchemes` are
`localEuler`. The default is also localEuler because native MULES and the
project's local-time-step allocation test the default scheme. A catch-all
`"ddt\(.*\)" steadyState` rule preserves non-alpha time derivatives, with exact
`ddt(alpha.air)` and `ddt(alpha.water)` entries taking precedence. Native
dictionary queries confirmed localEuler for both alpha entries and steadyState
for velocity and species derivatives. Fuel remains single-phase and unchanged.
The existing regional LTS limits, pressure/velocity relaxation and lambda
settings were preserved. Main `system/fvSolution` sets `solvers/T/maxIter 200`;
no solver source or temperature tolerance was changed.

With the v2606 environment and artifact paths above, fresh ten-step serial and
two-rank copies were checked using:

```bash
python3 -B /tmp/openfuelcell-pemfc-alpha-lts-38CYIO/run_checks.py \
    /tmp/openfuelcell-pemfc-T200-MHJ2Q8
```

Logs and `summary.json` are in the latter directory. The serial comparison
used maxIter 100 with otherwise identical alpha-localEuler inputs. Both logs
confirmed `Using LTS` and local flow time scales. The maxIter-100 serial run
failed during step 2 after a first main-temperature residual of 54767.82 and
negative temperatures. With maxIter 200, the first temperature solve still
exhausted its limit at residual 549.9771 and minimum temperature -12688.04 K;
the run then failed during step 2. Increasing the limit did not resolve serial
temperature divergence.

The maxIter-200 two-rank run completed ten steps, writing positive finite
temperature, lambda and rDeltaT fields. Final gas alpha ranged from 0.9946904
to 1 and water alpha from 0 to 0.005309623; maximum complementary-phase closure
error was approximately 5e-8. Written rDeltaT ranged from 199.8053 to 1777.147
1/s across both ranks, confirming active local time stepping. Its first main
temperature solve nevertheless exhausted 200 iterations at residual 1.00001
against tolerance 1e-10. Completion and bounded phase fractions therefore do
not constitute a full pass or converged operating point. The five case-header
checks also passed; no populated tutorial was remeshed or cleaned.

## PEMFC temperature equation relaxation 0.99995 — 2026-10-21

The main temperature equation uses `relaxationFactors/T 0.99995` in
`run/PEMFC/system/fvSolution`, with maxIter 200 and tolerance 1e-10 unchanged.
Air alpha retains localEuler, non-alpha time derivatives retain steadyState,
lambda equation relaxation remains 1 and air pressure/velocity entries remain
0.3 in fields and 0.7 in equations. Solver sources were unchanged.

Fresh disposable copies used the same v2606 environment/artifact directories,
deltaT=0.001, endTime=0.01 and three coupling iterations. A matched serial
baseline omitted T relaxation; the requested configuration was tested in serial
and on two inherited MPI partitions:

```bash
python3 -B /tmp/openfuelcell-pemfc-Trelax-oH81sr/run_checks.py
```

Logs and `summary.json` are in `/tmp/openfuelcell-pemfc-Trelax-oH81sr/`.
The unrelaxed baseline again failed in step 2 after its first temperature solve
exhausted 200 iterations at residual 549.9771. With T relaxation 0.99995, both
serial and two-rank runs completed all ten steps with clean `End` and no main
temperature convergence warnings:

| Check | Serial | Two ranks |
| --- | --- | --- |
| Largest final T linear residual | 7.381179e-11 | 8.699798e-11 |
| Maximum T linear iterations in one step | 7 | 7 |
| Final T range [K] | 353.1628–359.6481 | 353.1628–359.6531 |
| Final lambda range | 7.175688–10.88154 | 7.176173–10.88079 |
| Final water-alpha range | 0–0.005134814 | 0–0.005130605 |
| Maximum alpha closure error | 5e-8 | 5e-8 |
| Last printed collector voltage [V] | 0.5186284 | 0.5185464 |

All inspected final fields were finite, lambda/T/rDeltaT were positive and both
phase fractions were bounded with complementary closure on each rank. The five
case-header checks passed. These results establish short-run startup behavior
for the current settings, not steady-state convergence, nonlinear charge balance,
serial/MPI convergence equivalence or physical calibration. Pressure-field
relaxation in the face-momentum branch retains the implementation limitation
documented above; no source change was made for it.

## Shared main-temperature settings outside CHT — 2026-10-21

All nine non-CHT tutorials have the same main `system/fvSolution` as PEMFC:
PBiCGStab with GAMG preconditioning/DILU smoothing, preconditioner tolerance
1e-12, T tolerance 1e-10, both relative tolerances 0, maxIter 200 and T equation
relaxation 0.99995. Only differing iteration limits and T relaxation entries
needed edits in the other eight tutorials. Both CHT dictionaries were checked
against a pre-edit archive and were unchanged. No sub-mesh, physical-model or
solver-source settings were altered.

With the v2606 environment, GCC 15.2.0 and matching project artifact paths
recorded above, every non-CHT case was freshly prepared outside the checkout.
Each was run for ten steps (deltaT=0.001, three coupling iterations) in serial
and on two MPI ranks inheriting the main-mesh partition. At most two independent
case checks ran concurrently. The driver discovers cases through `make list`
and excludes CHT:

```bash
python3 -B /tmp/openfuelcell-all-T-settings-r5CmBg/run_checks.py
```

Complete cases, logs and `summary.json` are in
`/tmp/openfuelcell-all-T-settings-r5CmBg/`. All 18 runs reached `End`, but only
16 passed the temperature/field checks. A small T linear residual did not make
the two hydrogenPump runs acceptable.

| Case | Serial / two-rank outcome | Largest final T linear residual | Maximum T linear iterations | Final T range across both modes [K] |
| --- | --- | --- | --- | --- |
| HTPEMEC | Passed / passed | 8.079937e-11 | 7 | 443.1531–446.2740 |
| HTPEMFC | Passed / passed | 9.575972e-11 | 8 | 434.1587–440.3700 |
| PEMEC | Passed / passed | 9.805514e-11 | 7 | 313.1535–315.2103 |
| PEMFC | Passed / passed | 8.699798e-11 | 7 | 353.1628–359.6531 |
| SOEC | Passed / passed | 9.803681e-11 | 15 | 964.4068–968.8822 |
| SOFC | Passed / passed | 9.859573e-11 | 15 | 914.6350–985.0563 |
| SOFC_CO_H2 | Passed / passed | 9.983188e-11 | 15 | 879.3365–980.2443 |
| SOFC_X | Passed / passed | 9.881105e-11 | 14 | 903.1720–983.8847 |
| hydrogenPump | Nonphysical / nonphysical | 8.925602e-11 | 7 | 363.8086–809286.2 |

Successful checks required ten completed steps, ten converged main-temperature
solves, finite positive printed temperature histories and final temperature
fields, and finite control histories. Positive lambda was checked where the
standard dissolved-water model is active; two-phase regions additionally needed
bounded complementary phase fractions on every rank. These are short numerical
checks, not steady-state or physical validation.

### hydrogenPump diagnostic

At T relaxation 0.99995, serial temperature became negative in steps 5 and 6
(minimum -7671.723 K). The MPI run also developed negative temperatures and a
printed peak near 1.37e6 K. Its printed current later deviated strongly from
the target. Both runs are classified as completed with warnings, not passed,
despite converged T matrices and finite positive final fields.

A matched diagnostic changed only T relaxation back to its original 0.999 on
disposable copies, retaining maxIter 200 and every other current setting.
Serial and two-rank runs then both passed ten steps. Final temperatures were
343.2732–578.8724 K in serial and 343.2734–578.8739 K across the MPI ranks, with
largest T residuals 9.389574e-11 and 9.573292e-11. Logs are under
`hydrogenPump/T0999_baseline` and `hydrogenPump/T0999_mpi`; the diagnostic summary
is `hydrogenPump-old-relaxation.json` in the validation directory above.
At the time of this diagnostic, the repository retained the requested unified
value 0.99995 pending a separate decision. The common setting was not validated
for hydrogenPump; the subsequent adoption of an exception is recorded below.

The 13 case-tool unit tests and case-insensitive path checks passed. All nine
non-CHT main dictionaries were verified byte-identical to PEMFC. Original
tutorial meshes/results were not cleaned or overwritten; the checks used
existing matching binaries because no C++ source changed.

## hydrogenPump T relaxation 0.9999 trial — 2026-10-21

A disposable trial changed only main T relaxation to 0.9999, retaining maxIter
200, tolerance 1e-10, deltaT=0.001 and three coupling iterations. The same
v2606 environment and matching binaries above were used. Serial and two-rank
cases were prepared from templates with inherited MPI mappings:

```bash
python3 -B /tmp/openfuelcell-hydrogenPump-T09999-wmPMdl/run_checks.py
```

Both runs failed before the intended ten steps. Serial reached step 8 after
printing a temperature maximum of 974470.6 K in step 6 and a minimum of
-1680.284 K in step 7. The two-rank run failed during step 9, having printed a
temperature maximum of 790379.3 K in step 6. Small T linear residuals did not
prevent coupled thermal instability. Logs and `summary.json` remain in the
temporary directory above.

The trial does not support adopting 0.9999. The matched 0.999 diagnostic above
remains the short-run stable reference. No tutorial dictionary was changed by
this trial; the repository hydrogenPump setting was still 0.99995 at that point.

## hydrogenPump T relaxation 0.999 adoption — 2026-10-21

Following approval, `run/hydrogenPump/system/fvSolution` now uses T equation
relaxation 0.999, retaining maxIter 200. Other non-CHT tutorials retain 0.99995;
CHT settings are unchanged. This adopts the exact configuration of the matched
ten-step serial and two-rank diagnostic above. No new simulation is claimed
for this configuration/documentation update.

Native v2606 `foamDictionary` on `linux64GccDPInt32Opt` confirmed
`relaxationFactors/T = 0.999` and `solvers/T/maxIter = 200`. The five case-header
unit tests and whitespace checks on the affected tracked files passed.

## DGM-first transport refactor — 2026-10-23

`dustyGas` now defaults to `general` when `formulation` is omitted. Explicit
`wilke` retains the scalar approximation. SOFC's six porous zones select
general DGM. A shared `openFuelCellDGM::resistanceSystem` caches Fuller pair
factors and supplies both the coupled solve and scalar coefficients; zone-first
dispatch updates all DGM species in one cell traversal. Existing configuration
names, legacy model types, per-species calls, phase call order and correction
field names remain available. Client rebuilding is required; binary ABI
compatibility is not claimed.

The Apptainer environment was `/private/OpenFOAM/of2606`, with
`/usr/lib/openfoam/openfoam2606`, GCC 15.2.0 and `linux64GccDPInt32Opt`
(double precision, 32-bit labels). The rebuilt artifacts were
`.validation/platforms/linux64GccDPInt32Opt/bin/openFuelCell` and
`.validation/platforms/linux64GccDPInt32Opt/lib/libfuelCellSystem.so`, with the
matching project tools/libraries first in the search paths. Both the library
and application built successfully, including a final rebuild after formatting.

All case work used fresh copies under
`/tmp/openfuelcell-dgm-refactor-n5Tq5f/`; the pre-edit source archive and library
were retained there. Verification commands, with that environment loaded:

```bash
wmake -j 4 libso src/libSrc/fuelCellSystems
wmake src/appSrc
python3 -B tests/configuration/run_configuration.py \
    --output /tmp/openfuelcell-dgm-refactor-n5Tq5f/configuration --steps 3
python3 -B tests/inlets/run_feature_case.py \
    --output /tmp/openfuelcell-dgm-refactor-n5Tq5f/ten-step --steps 10 --mpi
```

Results:

- All 18 configuration checks passed: nine successful runs and nine expected
  configuration failures. Omitted and explicit `general` produced identical
  printed control histories and byte-identical final species, scalar diffusion
  and correction fields. Explicit Wilke wrote no coupled corrections, mixed
  general/Wilke zones ran, and invalid formulation selection was rejected.
  Dictionary edits use 17-digit precision to avoid rounding pore parameters.
- A four-species SOFC_CO_H2 DGM copy ran alongside chemical/electrochemical
  reactions. An additional internal-field check found species in [0,1], maximum
  sum(Y) error 1.4e-7 and correction-sum error 7.1e-17 kg/s against a maximum
  correction of 1.847435e-10 kg/s. The unmodified legacy porousFSG chemistry
  case retained identical printed control histories and final species fields
  to the pre-edit run.
- Matched three-step SOFC_X runs using the preserved old library and new
  library passed in serial and on two MPI ranks. Their nine printed current/
  voltage samples per run were identical. Final internal-field differences
  were at most 1e-4 K for T, 5.8e-6 for species mass fractions and about 1e-6 V
  for potentials; this is numerical agreement, not bitwise field equivalence.
  Explicit Wilke also retained the old printed control history, with final
  species differences at most 3.8e-6.
- Fresh ten-step SOFC_X runs passed in serial and on two ranks with
  inherited main-mesh decomposition. Species bounds/closure, inlet conversion,
  feed and DGM correction checks passed. Final main T was 903.1720–983.8386 K
  in serial and 903.1773–983.8847 K across MPI ranks. Internal-face correction
  closure error was at most 1e-21 kg/s in serial and zero at output precision
  on both ranks. The complete runs reached `End`; all printed T histories
  remained positive.
- Standalone analytic/reuse/invalid-input kernel tests passed, also with
  address and undefined-behavior sanitizers using the container compiler.
  An extra comparison against the archived pre-edit kernel passed 2,000
  deterministic states with 1–8 species, using an absolute/relative tolerance
  of 1e-14 + 1e-11*max(abs(old),abs(new)). The comparison source and executable
  are retained beside the logs. The host sanitizer link was unavailable, so
  sanitizer evidence is from the container only.
- Source audit: 543 C++ files, zero findings. All 15 style unit tests, five
  case-header tests, the 1,564-file path/case-collision check and affected-file
  whitespace checks passed. The eight edited source files pass the pinned
  formatter check. No original tutorial meshes/results were overwritten.

These checks establish source/configuration compatibility and short numerical
regression behavior, not a transport speedup, steady-state convergence or full
nonlinear charge/species/heat conservation. No performance claim is made from
the concurrent short runs.

## Native OpenFOAM DGM simplification — 2026-10-23

The internal STL resistance-state class, duplicated state/cache members and
hand-written Gaussian elimination were removed. `Foam::dustyGasDiffusion`
provides stateless coefficient assembly and coupled flux evaluation using
`scalarField`, `scalarSquareMatrix` and OpenFOAM `LUsolve`. Internal/boundary
faces use one assembly loop. The scalar/full DGM split, mass-average projection,
zone masks, external model methods, dictionaries and output names remain
unchanged. The base/list constructors now share initialization and the list no
longer retains a redundant startup dictionary copy. DGM implementation tokens
fell from 6,368 to 3,557, excluding comments and legal notices.

The kernel now uses the selected OpenFOAM `constant::physicoChemical::R`, not
the previous hard-coded value. Analytic tests use that same configured constant;
their tolerance was not weakened. The focused test is now built with
`wmake tests/dustyGas` and run as `Test-dustyGas`, not with a standalone compiler.
`fuelCellSystem/Make/options` explicitly declares its existing project-library
dependencies so a focused client does not need the application's link list.

Environment: Apptainer `/private/OpenFOAM/of2606`, OpenFOAM-v2606 at
`/usr/lib/openfoam/openfoam2606`, GCC 15.2.0, `linux64GccDPInt32Opt`. Rebuilt
artifacts use `.validation/platforms/linux64GccDPInt32Opt/bin` and `lib`, first
on PATH/LD_LIBRARY_PATH. The library, application and focused test built
successfully. Source backups, baseline library, build logs and disposable cases
are retained in `/tmp/openfuelcell-dgm-native-w3Zfri/`.

```bash
wmake -j 4 libso src/libSrc/fuelCellSystems
wmake src/appSrc
wmake tests/dustyGas
Test-dustyGas
python3 -B tests/inlets/run_feature_case.py \
    --output /tmp/openfuelcell-dgm-native-w3Zfri/features --steps 10 --mpi
python3 -B tests/configuration/run_configuration.py \
    --output /tmp/openfuelcell-dgm-native-w3Zfri/configuration --steps 3
```

All 18 configuration checks passed (nine completed runs, nine expected
failures), including default/explicit general equivalence, Wilke, mixed zones
and ordinary/electrochemical reactions. The native analytic kernel checks
passed. Ten-step serial/two-rank SOFC_X checks passed with main-mesh
partition inheritance, bounded/closed species, correct feeds and conservative
internal-face DGM corrections. Printed temperature histories remained positive.
Final main T was 903.1720–983.8386 K in serial and 903.1773–983.8847 K across
MPI ranks. An additional four-species check found sum(Y) error <= 1.4e-7 and
correction-sum error <= 5e-17 kg/s against a maximum correction of 1.847436e-10
kg/s.

Compared with the immediately preceding ten-step DGM implementation in
`/tmp/openfuelcell-dgm-refactor-n5Tq5f/ten-step`, all 30 printed current samples
per run agreed. Serial voltage samples agreed; maximum MPI voltage difference
was 2e-7 V. Maximum final internal-field differences were 1e-4 K for T,
3.7e-6 for species mass fractions and about 1e-6 V for potentials. This is
numerical agreement, not bitwise identity or a nonlinear balance assessment.

The 544-file source audit had zero findings. All 15 style and five case-header
unit tests, the 1,567-file naming check, the ten-file pinned formatter check and
affected-file whitespace checks passed. A pre-edit token snapshot confirmed
that functional changes outside DGM are confined to the intended base/list
constructor and storage changes; the other inherited diffusion models changed
only in their headers.

Original copyright/license/warranty notices were restored from HEAD for 17
inherited diffusion files, with a separate dated openFuelCell2 modification
notice. New DGM files retain compact project/SPDX headers. LICENSE clarifies
that the 2026 organization notice applies to its own contributions/modifications
and does not assert sole ownership of inherited code; its GPL body is unchanged
from the pre-edit checkout. This is a scoped provenance correction, not a
repository-wide legal/ownership audit or confirmation of employment agreements.
Original tutorial meshes and results were not modified.

## Native conventions across changed C++ sources — 2026-10-23

All 544 real source files were scanned, excluding generated includes/build
output. The pre-edit snapshot is
`/tmp/openfuelcell-native-review-HtoF1u/source-before.json`; backups, build logs,
matched-run comparison and retained suite summaries are beside it. Twelve source
files received non-formatting changes, plus the focused kernel test. Other
solver/model tokens are unchanged from that working-tree snapshot.

The cleanup uses OpenFOAM math, scalar/label types, diagnostics, `isA`/`refCast`
and `dynamicCast` (the latter handles fvMesh's ambiguous inherited type
information). Reaction assembly uses `lookupObjectRef`, fixed-size temporary
storage and shared immutable name lists. An unused gas-constant definition was
removed. Y/X conversion reuses a local scalar buffer and determines inletOutlet
presence once per patch, without changing precedence, conversion formulae or
write-after-validation behavior. Required `<cmath>` dependencies are explicit.

The only remaining standard-library calls in `src` are 35 `std::isfinite`
predicates; v2606 has no equivalent scalar finite-value predicate. The kernel
test retains two `std::numeric_limits<scalar>` calls to construct NaN/Inf, with
OpenFOAM math and output elsewhere. Its comparison rejects NaN rather than
allowing an unordered comparison to pass. No wrapper was added merely to hide
standard-library names. Configuration names and public model interfaces remain
unchanged; dissolved-water, charge-source and mesh-mapping algorithms were not
rewritten.

Verification used Apptainer `/private/OpenFOAM/of2606`, OpenFOAM-v2606 at
`/usr/lib/openfoam/openfoam2606`, GCC 15.2.0 and `linux64GccDPInt32Opt`, with
`.validation/platforms/linux64GccDPInt32Opt/bin` and `lib` first in the search
paths. `./src/Allwmake -j 4`, `wmake tests/dustyGas` and `Test-dustyGas` passed.
The full 544-file pinned formatter check, source audit, 15 style unit tests,
13 case-tool tests, 1,567-file path check and four path-check self-tests passed.

Disposable suites were run under `/dev/shm/openfuelcell-native-review-Pedpzl/`
to avoid filling the disk without deleting previous results. This location is
volatile; copies of each `summary.json` and suite console logs are retained
under `/tmp/openfuelcell-native-review-HtoF1u/`.

```bash
python3 -B tests/inlets/run_inlets.py \
    --output /dev/shm/openfuelcell-native-review-Pedpzl/inlets
python3 -B tests/configuration/run_configuration.py \
    --output /dev/shm/openfuelcell-native-review-Pedpzl/configuration --steps 3
python3 -B tests/nernst/run_pressure.py \
    --output /dev/shm/openfuelcell-native-review-Pedpzl/pressure
python3 -B tests/inlets/run_feature_case.py \
    --output /dev/shm/openfuelcell-native-review-Pedpzl/features --steps 10 --mpi
```

All four suites passed: 13 input/material report entries, 18 configuration
checks, 12 pressure report entries (including analytic comparisons and expected
failures), and ten-step serial/two-rank integration. The integration checks
covered generated Y, feeds, species bounds/closure and DGM correction closure.
A matched comparison with `/tmp/openfuelcell-dgm-native-w3Zfri/features` found
identical 30-sample printed control histories in each mode and zero difference
at output precision in final main T, species, potentials and sampled charge
source/Jacobian fields on the serial mesh and both MPI ranks. Existing case
meshes/results were not changed. These are regression results, not steady-state
convergence, complete nonlinear conservation or a measured performance gain.

## Redundant branch cleanup — 2026-10-23

Eight solver/model source files were simplified against the current working-tree
snapshot `/tmp/openfuelcell-branches-5tdRC5/source-before.json`, not against HEAD.
The source backup, reviewed diff, captured baseline library, build logs and
retained test summaries are in the same directory. Public model interfaces,
dictionary keys, equations and the dissolved-water solver remain unchanged.

The cleanup moves invariant decisions out of cell/face loops: DGM species
selection uses loop bounds, correction fields are allocated together on first
use, and native non-owning field views select internal/patch storage once per
patch. X conversion uses a shared supported-type list and a per-patch inletOutlet
species list, with independent current-value and inflow-value passes. Thermal
mode selection happens once per zone, after collective overlap validation.
Charge assembly validates/reuses one map per target region for its three fields;
water-zone deduplication uses the result of HashSet insertion. Native object
lookup replaces a redundant existence probe, and the already computed reaction
integral replaces a second identical global sum. Legacy diffusion dispatch
retains callback precedence with flatter early-exit branches. The eight files
contain 126 explicit `if` statements instead of 131; this static count does not
measure the eliminated per-cell/per-face execution frequency or performance.
Finite-value, dimensional, composition-closure and configuration checks remain.

Verification used Apptainer `/private/OpenFOAM/of2606`, OpenFOAM-v2606 at
`/usr/lib/openfoam/openfoam2606`, GCC 15.2.0 and `linux64GccDPInt32Opt`.
The selected application and library directories were
`.validation/platforms/linux64GccDPInt32Opt/bin` and `lib`. Targeted `wmake`
builds of fuelCellSystems, appSrc and tests/dustyGas passed, as did
`Test-dustyGas`. The pinned formatter and source audit checked 544 real C++
files without findings; 15 style tests, 13 case-tool tests, the 1,567-file
path check and four path-check self-tests passed.

Disposable cases are under `/dev/shm/openfuelcell-branches-l38rON` (volatile);
nonvolatile summary copies and console logs are retained in the snapshot
directory. All three suites passed:

```bash
python3 -B tests/inlets/run_inlets.py \
    --output /dev/shm/openfuelcell-branches-l38rON/inlets
python3 -B tests/configuration/run_configuration.py \
    --output /dev/shm/openfuelcell-branches-l38rON/configuration --steps 3
python3 -B tests/inlets/run_feature_case.py \
    --output /dev/shm/openfuelcell-branches-l38rON/features --steps 10 --mpi
```

The input/material suite has 17 report entries, including new independent
backflow composition, zero/nonzero X gradient and unsupported X patch checks.
Rejected X boundaries wrote no partial Y files. The configuration suite has
19 checks, including two fuel pathways' resolved current outputs on phiEA/phiI.
The ten-step serial/two-rank integration retained species bounds/closure,
reactant feeds and DGM correction closure.

Matched fresh copies were also run with the captured pre-cleanup
`libfuelCellSystem.so` first in LD_LIBRARY_PATH; `ldd` confirmed its selection.
`matched-summary.json` records identical printed control histories: 30 samples
each for serial and MPI, and nine for the three-step resolved-current case.
All final written field files were byte-identical: 86 serial, 172 across both
MPI ranks and 106 resolved-current fields. Existing tutorial results were not
modified. This is behavioral regression evidence, not a measured speedup or a
steady-state/nonlinear-conservation claim.

## Current source-only simplification — build deferred

At the user's request, compilation and case execution were stopped. This stage
only restructures existing source and removes redundant code; no new model,
configuration file, runtime option or generic validation layer was introduced.

- DGM coefficient/flux functions now return void and directly implement the
  transport equations. Their callers no longer propagate validation status.
  Public diffusivityModel interfaces and general/Wilke settings are unchanged.
- Explicit NaN/Inf checks, temporary species-data caches, duplicate array checks
  and repeated intermediate-result checks were removed. The kernel relies on
  the physical input conventions documented in its header.
- Electrochemical correction delegates non-water and shared-zone water assembly
  to private methods while retaining charge/species/chemistry update order.
- Composition input separates reading, boundary compatibility and conversion
  within the existing file. The utilization inlet separates prescribed current
  from the Faradaic feed calculation.
- Reaction assembly uses existing region maps directly. Duplicate mapping
  storage/bounds probes, species existence probes and inlet-field reductions
  were removed. Missing dictionary entries use native OpenFOAM diagnostics.
- Obsolete-filename/control migration branches were removed. The zonal thermal
  override and its temporary module remain deleted; native regional thermo and
  the existing porous conductivity path remain in use.

The pre-edit source snapshot and backup for this stage are under
`/tmp/openfuelcell-source-only-TYTTSh`. The pinned formatter, source audit and
whitespace review were applied; these are static checks only. Existing
`.validation` binaries predate this refactor and must not be treated as a build
of the current source. Test callers and configuration expectations were updated
but not executed. No compilation, startup, convergence or performance claim is
made for this source-only revision.

## Release-review cleanup — source only, 2026-10-24

This follow-up does not compile or execute the solver. Current binaries remain
older than the source and must not be used as evidence for these changes.

- Inherited license banners were recovered from Git without replacing current
  class descriptions. The 2026 Jülich notice identifies project modifications.
- Project Allwmake drivers explicitly propagate component failures. Inspection
  of the installed v2606 parser confirmed that it already enables errexit by
  default; the earlier blanket claim that default builds hide failures was too
  broad. Explicit project checks also stop when native keep-going mode disables
  errexit. Native recursion/logging behavior is not replaced.
- Kinetic models use lookupObjectRef for writable registered charge fields.
  Unused ChangJaffe molecular-weight data and unused Constant/Tafel current
  accumulators were removed. The model-list overlap check remains authoritative;
  its duplicate in DGM face-transport construction was removed.
- Current-density units and partial thermal-derivative comments were corrected.
  Potential/species/heat equations, dissolved-water solving, runtime selectors
  and dictionary interfaces were not changed.
- The formatter now follows v2606 class-member indentation, aligns split
  constructor names and diagnostic streams, and protects multiline literals.
  The utilization boundary uses fully qualified member definitions; registration
  stays in namespace Foam.

Static checks use Python 3 and optional clang-format 20.1.8/tree-sitter tools,
not an OpenFOAM compiler environment:

```bash
python3 -B -m unittest discover -s tests/build -p 'test_*.py' -v
python3 -B -m unittest discover -s tests/style -p 'test_*.py' -v
python3 -B tests/style/check_sources.py
python3 -B tests/check_case_paths.py
git diff --check
```

Build-driver fixtures pass both tests, including 22 injected stage-failure
scenarios. They use fake wmake commands and a fake argument parser in temporary
trees, not real compilation. All 20 style/token unit tests pass when the pinned
formatter dependencies are available. Real-source audits cover 544 C++ files.
Formatting snapshots under `/tmp/openfuelcell-release-cleanup-QiEh2G` distinguish
the deliberate cleanup from whitespace-only changes; formatting itself preserves
the source token sequence and preprocessor directive boundaries.

Fresh v2606 compilation and affected runtime regressions remain required before
release; neither build success nor numerical equivalence is claimed here.

## Test-script cleanup — 2026-10-24

The four OpenFOAM CLI entry points retain their commands and test scenarios.
They now import `tests/case_tools.py` directly instead of importing another
runner. Case copying, command execution, ASCII field readers, feed checks and
JSON reports are shared. Serial and MPI solver logs use the same completion
check. Label-list length errors no longer depend on Python assertions, and
Y/X history comparison rejects unequal history lengths before using zip.

Verification is limited to Python syntax, CLI help/imports, lightweight test
suites and disposable synthetic fields/logs. No meshes were prepared and no
OpenFOAM solver or compiler was invoked. This cleanup does not establish new
startup, convergence or numerical-equivalence evidence. Pre-edit scripts are
backed up in `/tmp/openfuelcell-tests-cleanup-JITHbF/tests-before.tgz`.

## Fresh v2606 build

Date: 2026-10-24. The supported standard build completed successfully from an
isolated copy of the current working tree, including untracked source files.
All 544 real C++ inputs were compared byte-for-byte with the working tree before
and after building. No solver/model source was edited during this check.

Environment:

- OpenFOAM-v2606, build `_481094f-20260618`, sourced from
  `/usr/lib/openfoam/openfoam2606/etc/bashrc` inside `/private/OpenFOAM/of2606`.
- GCC 15.2.0, `linux64GccDPInt32Opt`, C++17, double precision, 32-bit labels.
- Four compilation workers through `./src/Allwmake -j 4`.

The source copy and all new artifacts are under:

```text
.validation/compile-v2606-B7ToR9/
    source/src/                  isolated source/build tree
    source/tests/dustyGas/       focused kernel test
    bin/                        newly built executables
    lib/                        newly built project libraries
    build.log                   successful full-project build
    kernel.log                  successful DGM kernel execution
    help.*.log                  executable help-entry checks
    linkage.*.log               executable/core dependency checks
    linkage-check.log           successful final relocation-check status
    source-snapshot.json        exact input-source snapshot
```

Generated lnInclude directories and platform objects were excluded when copying
the source. The object directories therefore started empty; no previous object
or project-library build was reused. `FOAM_USER_APPBIN` and `FOAM_USER_LIBBIN`
pointed to this directory's bin/lib, which were first on PATH/LD_LIBRARY_PATH.
The older `.validation/platforms` artifacts and populated cases were not changed.

Results:

- Standard build exit status 0; 240 translation units compiled, producing all
  seven project libraries and `openFuelCell`, `decomposeParID` and `topoSet`.
- One compiler warning: unused `g` from the native
  `finiteVolume/lnInclude/readGravitationalAcceleration.H` included by the solver.
  There were no compiler or linker errors. A separate shell locale warning is
  environmental, not a compiler diagnostic.
- `wmake tests/dustyGas` and the newly linked `Test-dustyGas` passed. The kernel
  reports analytic binary, ternary residual, mass-conservation, permutation,
  pressure, trace and repeated-call checks.
- All three standard executables returned successfully from `-help`. Their
  paths resolved to the new bin directory; the version/build identifier was
  read from the newly built solver's help output.
- `ldd -r` on all four executables and `libfuelCellSystem.so` found no missing
  libraries or unresolved symbols in their complete dependency closures.

A separate standalone-library probe (`linkage.log`) reports cross-library
references when the interfacial models, interfacial composition models or patch
fields library is loaded without the core. The core exports the referenced
phase/phase-pair methods; the complete program/core checks above pass. This is
not evidence that every auxiliary library can be independently loaded. Library
dependency restructuring was outside this compile-test request.

This establishes fresh compilation, linking, help-entry execution and the
focused kernel regression only. No CFD startup, MPI case, nonlinear charge
balance, convergence or physical-validation claim is made.

## Coupling count in main fvSolution

Date: 2026-10-24. `nCouplingIter` is read once at startup from the top level of
the main `system/fvSolution`, with default 3 and minimum 1. The solver no longer
reads it from `controlDict`. Tutorial configuration and regression preparation
use the same interface. SOFC retains its explicit count of 1; other openFuelCell
tutorials explicitly set 3. The stock CHT solver's dictionary is unchanged.
The project name at the start of LICENSE is now `openFuelCell2`.

Environment: OpenFOAM-v2606 `_481094f-20260618`, GCC 15.2.0,
`linux64GccDPInt32Opt`, inside `/private/OpenFOAM/of2606`, using the same
`/usr/lib/openfoam/openfoam2606/etc/bashrc` as the full build above.

Artifacts are in `.validation/coupling-fvSolution-rMMFPu/`:

- `source/src/appSrc/`: isolated application source and fresh objects.
- `bin/openFuelCell`: solver rebuilt with `wmake -j 4`; build exit status 0.
- `build.log`, `help.log`: successful compilation/link and help-entry check.
- `configuration/`: disposable SOFC/SOFC_CO_H2 inputs, meshes and run logs.
- `configuration/summary.json`, `configuration.log`: complete regression results.

The seven project libraries and the project mesh tools were reused from
`.validation/compile-v2606-B7ToR9/{lib,bin}`. A recursive source comparison,
excluding generated lnInclude and platform directories, confirmed that the
library inputs still match that full build. The new solver directory was first
on PATH and the reused matching library directory first on LD_LIBRARY_PATH.
The existing populated tutorials and earlier build artifacts were not changed.

Command, with that environment selected:

```bash
python3 -B tests/configuration/run_configuration.py \
    --output .validation/coupling-fvSolution-rMMFPu/configuration --steps 3
```

Results:

- Exit status 0; 24 scenarios passed: 13 normal cases completed three steps each,
  and 11 invalid configurations failed with their expected diagnostics.
- Explicit counts 1 and 2 produced exactly the corresponding iteration sequence
  on every step. Omitting the main entry produced iterations 1/3, 2/3 and 3/3
  on each step. Zero failed with `nCouplingIter must be at least 1`, identifying
  `system/fvSolution` as the input file.
- The existing default/general/Wilke DGM, electric control, optional solid,
  native chemistry and multi-reaction configuration checks also passed.
- All ten openFuelCell tutorial main fvSolution files contain their intended
  counts; no maintained tutorial controlDict or controlDict.run contains the key.
- Source audit: 544 C++ files, zero findings; path audit: 1568 files, no collisions.
  Ten style unit tests passed; optional formatter tests were skipped because
  clang-format was unavailable. Five case-header and two build-driver tests
  passed. Changed Python files parsed successfully and `git diff --check` passed.

The targeted build retains the previously recorded native unused-`g` warning.
This check did not rebuild unchanged libraries, run MPI, or establish nonlinear
charge balance, steady-state convergence or physical validation.

## Wall-boiling removal and upstream declarations

Date: 2026-10-24. The two wall-boiling patch types and their dedicated submodels
were removed from `derivedFvPatchFields`. Their population-balance nucleation and
IATE wall-boiling sources were also removed because they directly depended on
the deleted patch class. Both compilation lists were updated. Generic
phase-change and Jayatilleke wall functions remain available.

All 128 interfacialModels declarations match their original Git versions;
their current class documentation and code bodies were verified unchanged.
The restored-header policy is recorded in `tests/style/README.md`.

A complete isolated build used OpenFOAM-v2606 `_481094f-20260618`, GCC 15.2.0,
`linux64GccDPInt32Opt`, inside `/private/OpenFOAM/of2606`. The environment was
sourced from `/usr/lib/openfoam/openfoam2606/etc/bashrc`. Source copies and all
artifacts are under `.validation/boiling-removal-t6ZGeg/`, with its bin/lib
directories first on PATH/LD_LIBRARY_PATH. No previous project artifacts were
used; the new object directories started empty.

The first build exposed an unnecessary `linear.H` include in DGM transport:
after deleting the boiling partitioning model, it selected a native equation of
state instead of the already available finite-volume interpolation interface.
Removing that redundant include fixed the collision without changing transport
equations. The build then resumed in the same isolated directory.

Commands in the isolated source copy:

```bash
./src/Allwmake -j 4
wmake tests/dustyGas
Test-dustyGas
```

Results:

- Full build exit status 0: 202 project translation units, seven libraries and
  all three standard executables. The focused DGM executable also built and
  passed its analytic, conservation, permutation, pressure, trace and repeat-call
  checks.
- All three standard executables passed `-help`; their complete `ldd -r`
  dependency checks contained no missing libraries or unresolved symbols.
- Removed boiling patch and source-model symbols are absent from the new
  project patch/core libraries. All literal C++ compilation-list paths exist.
- The copied source tree matches the working source, excluding generated
  lnInclude/platform directories. All 478 real C++ inputs passed the source
  audit; all 1501 maintained paths passed collision checks after excluding the
  local Vim recovery file. Ten style unit tests,
  two build-driver tests and eight case-Make tests passed. Optional formatter
  tests were skipped because clang-format was unavailable.
- The successful build log has no errors and retains the native unused-`g`
  warning. `git diff --check` passed.

`build.initial.log` records the include collision; `build.log` records the
successful resumed build. Kernel, help and dependency logs are retained beside
them. The pre-deletion working versions of all 66 removed files are recoverable
from `boiling-sources.tar.gz` and `dependent-sources.tar.gz` in that directory.
Existing tutorial results were not changed. No CFD case or MPI run was performed
for this removal; compilation and kernel checks do not establish convergence or
physical validation.

## Optional browser workbench

Scope: local-only workbench, outside the tracked project distribution.

Date: 2026-10-24. Added the optional standard-library backend and bundled
HTML/CSS/JavaScript interface under `gui/`. Solver sources, tutorial inputs and
Make recipes were not modified. Workspace cases and GUI state are separate
from the shipped read-only templates.

Checks:

- Python 3.9.25: all 14 `tests/gui/test_workbench.py` tests passed, covering
  disposable copies, input/path protection, native-check fixtures, backups,
  external-edit conflicts, scoped log histories, allowed tasks, process-group
  termination and failure propagation. Three tests use ephemeral loopback HTTP
  servers; socket creation required a sandbox permission override.
- Headless Chromium rendered the overview and exercised all seven navigation
  pages, read-only input viewing, the working-copy dialog, source editing and
  diff preview. Saving remained disabled without OpenFOAM. No JavaScript runtime
  exceptions were observed. Only a disposable SOFC_X copy was changed in memory;
  its input file remained unchanged on disk.
- In the existing OpenFOAM-v2606 Apptainer environment, a separate disposable
  SOFC_X copy passed actual `foamDictionary` validation and saving. Changing
  `nCouplingIter` from 3 to 2 retained the exact expected text and original backup.
  A malformed dictionary was rejected without changing the saved input.
- The 478-file C++ audit remains clean; 1509 repository paths have no
  case-insensitive collisions. Case-header checks passed. No C++ rebuild or
  CFD/MPI simulation was needed or performed for the GUI change.

Browser artifacts, interaction harness and native-save fixtures are under
`.validation/gui-preview-AY5YxH/`; screenshots are `overview.png` and
`numerics.png`. They are local verification artifacts, not GUI dependencies.
The native syntax check disables function entries and is not validation of
expanded includes, model selection or physical settings. Successful fixture
tasks and browser checks do not establish solver convergence.

## Independent surface electrochemistry

Date: 2026-10-24. The existing `openFuelCell` executable now has a separate
surface-reaction path. No additional production solver is built. The face
model, signed algebraic current closure and dedicated gas boundary conditions
live under `src/libSrc/fuelCellSystems/surfaceElectroChemistry/`.

Verification used the v2606/GCC 15.2.0/linux64GccDPInt32Opt environment described
above. An isolated incremental build under
`.validation/surface-reaction-xKyUGv/source/` reused previously verified objects
and libraries for unchanged components, rebuilt the affected library and solver,
and compiled both focused test executables. Final artifacts were explicitly
selected from `.validation/surface-reaction-xKyUGv/{bin,lib}`. This is not a new
full clean build of every project component. The only compiler warning was the
previously recorded unused native gravity reference in the application include.

Commands, with that environment and those artifacts selected:

```bash
wmake libso src/libSrc/fuelCellSystems
wmake src/appSrc
wmake tests/surfaceReaction
wmake tests/surfaceReaction/fields
Test-surfaceReaction
python3 -B tests/surfaceReaction/run_surface.py \
    --output .validation/surface-reaction-xKyUGv/final --steps 3 --mpi
python3 -B tests/configuration/run_configuration.py \
    --output .validation/surface-reaction-xKyUGv/volume-regression --steps 3
```

The commands were run on isolated build/case copies; shipped tutorials were not
meshed, decomposed or executed in place. Logs and summaries remain below the
validation directory. Final surface results are in `final/summary.json`;
`build.formatted.log` and `current.formatted.log` record the final formatted
source build and signed-current kernel check.

| Check | Result |
| --- | --- |
| Signed local algebraic closure | Passed zero, positive, negative and high-current checks |
| Native species/velocity boundary algebra | Passed initial, nonuniform DGM and MPI checks; species flux errors below 4e-26 kg/s |
| Galvanostatic SOFC, third step | ibar 7999.9999992068 A/m2; voltage 0.78570776624892 V; total current approximately 0.64 A |
| Potentiostatic SOFC, third step | Voltage 0.85137877584875 V; ibar 6279.3886615872 A/m2 |
| Reversed current | Three steps completed at approximately -8000 A/m2 |
| Restart | Restarted fourth-step voltage equals uninterrupted voltage at written precision: 0.76399364518287 V |
| Two-rank distributed face mapping | Passed through-thickness main-mesh decomposition and inherited sub-mesh partitions; paired gas faces are on different ranks |
| Serial/MPI comparison | Identical initial voltage; third-step voltage difference approximately 1.18e-7 V |
| Written composition | Gas fractions bounded; internal species-sum error below 1.1e-14 |
| Heat mapping | Generated and mapped heat both 0.31872400295688 W in the serial third step |
| Invalid face pairing | Expected rejection of an incompatible translation |
| Existing volume configuration suite | All 24 scenarios passed: 13 normal three-step cases and 11 expected input failures |
| Source style and paths | 486 real source files, zero audit findings; no case-folded path/include collisions |
| Formatter | Pinned clang-format 20.1.8 and repository wrapper; zero token changes in the 486-source snapshot comparison |
| Lightweight tests | 20 style/formatter, 2 build-driver, 5 case-header, 8 Makefile and 4 path self-tests passed |
| Surface ResidualPlot | Parsed and plotted the generated log successfully with gnuplot's dumb terminal |

The original openFuelCell main-mesh interface-temperature sampling is retained,
including handling for processor-cut main faces. This avoids depending on
gas-temperature patch reconstruction for the face electrical state and removed
the restart discrepancy found during development.

Scope remains one full-cell reaction, two single-phase gases, symmetric
Butler-Volmer kinetics and translated conformal static patches. Currents are
closed before the segregated flow/species solve; finalization closes species
and refreshes boundary coefficients without changing applied current/voltage.
Heat is deposited in adjacent solid cells, not distributed through a resolved
electrolyte resistance field. There are no electric-region potential solves.
The reversed-current check retains SOFC feeds and reaches species bounds; it is
not a validated electrolyzer operating point. Neither these short runs nor
current-target agreement establishes coupled convergence, mesh independence,
calibrated kinetics or physical validation.

## Low-temperature PEM surface reactions and membrane water

Date: 2026-10-24. `surfaceReactionModel` now selects the existing solid-oxide
surface implementation or an independent `pem` implementation inside the same
`openFuelCell` executable. No additional production solver was created.

An isolated incremental v2606/GCC 15.2.0/linux64GccDPInt32Opt build used
`.validation/pem-surface-5MWUCP/source/`, with executables/libraries explicitly
selected from `.validation/pem-surface-5MWUCP/{bin,lib}`. Unchanged component
objects and libraries were reused from the previous verified surface build;
affected sources, application and focused test executables were rebuilt. This
is not a full clean build of every project component. The final production
build log is `build.formatted.log`; the shared native boundary checker was
subsequently rebuilt in `build.fields.log`. Only the existing unused native
gravity-reference warning remained.

With matching artifacts and the supported environment selected:

```bash
wmake libso src/libSrc/fuelCellSystems
wmake src/appSrc
wmake tests/surfaceReaction
wmake tests/surfaceReaction/fields
Test-surfaceReaction
python3 -B tests/surfaceReaction/run_pem.py \
    --output .validation/pem-surface-5MWUCP/verified-pem --mpi
python3 -B tests/surfaceReaction/run_surface.py \
    --output .validation/pem-surface-5MWUCP/final-sofc --mpi
python3 -B tests/configuration/run_configuration.py \
    --output .validation/pem-surface-5MWUCP/final-volume --steps 3
```

All mesh preparation, decomposition and solver checks used disposable copies.
The original PEMFC, SOFC and volume-mode membrane source files/configurations
were not overwritten. New native phase-fraction boundary dispatch is the only
shared flow-adapter change; it retains the previous formula for other patches.

| Check | Result |
| --- | --- |
| PEM startup | Serial and two-rank through-thickness decomposition each completed three Euler steps of 1e-5 s |
| Native boundary algebra | H2, O2.air and H2O.air convective/diffusive flux checks passed; errors below 1.3e-26 kg/s |
| Phase flux before final synchronization | Maximum error across tested cases below 6.1e-24 kg/s |
| Initial liquid absence | Liquid formed from zero initial inventory; serial third-step alpha.water maximum approximately 5.60e-6; fractions remained complementary and bounded |
| Membrane storage balance | Maximum absolute error across six variants below 4.7e-13 mol/s |
| Membrane interface diffusion/drag/sorption balance | Maximum error below 3.4e-21 mol/s |
| Hydration feedback | Uniform lambda 4/14 produced membrane ASR 6.3810626668618e-6 / 1.6068760427469e-6 ohm m2 |
| Analytic hydration voltage shift | Dry/wet voltage difference matched ibar times the integrated membrane-ASR difference within 1e-8 V |
| Sealed membrane | Zero gas/liquid exchange retained total membrane inventory while resolving diffusion/drag |
| Restart | An additional physical Euler step completed with water and phase-flux budgets intact |
| Serial/MPI electrical comparison | Initial voltage identical; third-step difference approximately 2.46e-11 V |
| Serial third-step operation | ibar approximately 8000 A/m2; voltage 0.84154070877626 V; total current approximately 0.64 A |
| Thermal source mapping | Reaction plus sorption heat matched mapped heat; serial values approximately 0.40166464 - 0.03839597 = 0.36326867 W |
| SOFC surface regression | All six recorded scenarios passed, including constant voltage, reversal, restart, invalid mapping and MPI |
| Volume configuration regression | All 24 scenarios passed: 13 normal three-step variants and 11 expected input failures |
| Source audit | 507 real source files; zero findings and no case-insensitive path/include collisions |
| Formatting | Repository wrapper with clang-format 20.1.8; zero token mismatches in the 507-source formatting snapshot |
| Lightweight tests | 20 style/formatter, 2 build-driver, 5 case-header and 8 case-Makefile tests passed |
| PEM ResidualPlot | Successfully parsed and plotted a generated solver log with gnuplot's dumb terminal |

Early tests identified a small anode mass-flux discrepancy when pressure
correction used a lagged boundary velocity. The dedicated single-phase
`surfaceMassFluxPressure` boundary now sets the native pressure gradient from
the prescribed mass rate directly. The two-phase cathode retains native
fixedFluxPressure, with prescribed phase volume flux supplied to alpha
transport. The reported phase-flux error is measured before final boundary
refresh, so that refresh cannot conceal a native-flow discrepancy.

The new membrane class solves its own conservative boundary-flux equation on
the solid electrolyte mesh. The legacy `standardDWModel`, including its
historical global sorption-feedback/reference algorithm, is unchanged.
Material diffusion/drag/conductivity conventions are retained, but the face
model is not a reformulation of the old volume sorption sources.

Scope is a planar conformal PEMFC prototype with single humid anode gas,
gas/liquid cathode, pure-liquid hPolynomial/icoPolynomial thermodynamics and
fuel-cell current direction. Membrane currents follow conservative straight
columns without a potential PDE. Numerical injection fractions are not a
wetted-contact-area model; physical sorption contact uses adjacent liquid
inventory. The Euler tests are short, segregated startup/conservation checks,
not nonlinear steady-state convergence, calibrated PEM performance, a liquid-fed
PEM electrolyzer validation, freezing/swelling or a curved/nonmatching membrane
validation. Native bulk phase-change-model completeness is not established by
this extension.

## Surface settings in cellProperties and source organization

Date: 2026-10-25. Surface models now receive the `surfaceElectroChemistry`
subdictionary from the main `cellProperties` already registered by
`fuelCellSystem`. The runtime interface owns the settings; concrete models do
not read a separate configuration file. Omitting the subdictionary retains the
volume-mode branch. Current/voltage controls remain in the main
`regionProperties/surfaceControls` entries.

Surface sources are grouped into `surfaceReactionModel`, `solidOxide`, `pem`,
`membraneWater`, `surfaceReaction` and `derivedFvPatchFields` directories.
All 14 boundary source/header files are byte-identical to their preceding
versions; only their paths changed. Native `lnInclude` supplies client headers.

An isolated incremental OpenFOAM-v2606/GCC 15.2.0/linux64GccDPInt32Opt build used
`.validation/surface-cellProperties-eb4nn02j/source/`, with binaries and libraries
selected explicitly from its `bin/` and `lib/`. The affected library,
application and both native surface test clients were rebuilt. Moved test
headers required regenerating the clients' old dependency files. Unchanged
project objects/libraries were reused; this was not a full clean project build.
The successful build and local-current kernel check are in `check.log`.

The same disposable-copy runners listed above produced `pem/summary.json`,
`sofc/summary.json` and `volume/summary.json` under that validation directory:

- All six PEM scenarios passed, including through-thickness MPI and water budgets.
- All six solid-oxide surface scenarios passed, including restart and MPI.
- All 24 volume configuration scenarios passed.
- Each complete JSON summary equals the corresponding preceding validated
  summary, including electrical, thermal and water diagnostics.
- The 507-source audit, 1679-path collision check, 20 style/formatter tests,
  five case-header tests and eight case-Makefile tests passed.
- Formatting checks on the seven edited C++ files and `git diff --check` passed.

These checks establish configuration/path-refactor regression behavior; the
short-run physical and convergence limits of the preceding surface tests apply.

## Surface model ownership in fuelCellSystem

Date: 2026-10-25. `fuelCellSystem` now owns the optional surface model. It
constructs the model after the sub-meshes and destroys it before those meshes.
`correct()` updates regions before surface electrochemistry, `solve()` advances
regions before surface finalization, and `mapToCell()` adds surface heat after
regional mapping. The `solve(nCouplingIter)` overload selects the existing
surface or volume coupling sequence. The application no longer declares or
calls a surface model. The native boundary checker uses the system's owned
model through `correct()` instead of constructing another instance.

An isolated incremental OpenFOAM-v2606/GCC 15.2.0/linux64GccDPInt32Opt build
used `.validation/surface-system-bnkuu0sr/source/`, with executables/libraries
explicitly selected from that directory's `bin/` and `lib/`. The affected
library, application and native surface test clients rebuilt successfully;
the local-current kernel passed. Unchanged project objects/libraries were
reused, so this is not a full clean build. Build evidence is in `check.log`.

Disposable-copy PEM, solid-oxide surface and volume runners produced
`pem/summary.json`, `sofc/summary.json` and `volume/summary.json`. All six PEM,
six solid-oxide surface and 24 volume configuration scenarios passed. Each
complete summary is identical to its corresponding preceding cellProperties
validation, including serial/MPI, restart, electrical, thermal and water
diagnostics. This verifies unchanged short-run behavior after moving ownership
and scheduling; it does not extend the physical-validation scope.

The 507-source audit, 1679-path collision check, 20 style/formatter tests,
format checks on the five edited C++ files and `git diff --check` also passed.

## Surface versus supplied volume-model startup results

Date: 2026-10-25. Disposable original SOFC and PEMFC copies completed three
steps using the current v2606/GCC 15.2.0/linux64GccDPInt32Opt executable and
library from `.validation/surface-system-bnkuu0sr/{bin,lib}`. Only run length
and write settings were changed: deltaT 0.001, three steps, per-step output and
14-digit precision. Inputs, native schemes and physical parameters were retained.
Cases, environment metadata, scripts, CSV/JSON data and gnuplot figures are in
`.validation/surface-comparison-w3xgcnpw/`. Surface data are the preceding
system-ownership validation's serial baseline runs. Main points, faces, owner
and neighbour files are byte-identical within each original/surface pair.

| Case | Step 1 voltage [V] | Step 2 voltage [V] | Step 3 voltage [V] |
| --- | --- | --- | --- |
| SOFC volume | 0.84001585 | 0.89537641 | 0.90441109 |
| SOFC surface | 0.85137878 | 0.83229553 | 0.78570777 |
| PEMFC volume | 0.72303638 | 0.65885259 | 0.60607407 |
| PEMFC surface | 0.84166227 | 0.84159767 | 0.84154071 |

Each volume value is the last of three electric corrections. SOFC uses steady
transport; its time labels count iterations. Original PEMFC uses localEuler
for alpha and steady time derivatives elsewhere, including membrane water.
Surface PEMFC uses physical Euler steps of 1e-5 s. The PEM time labels therefore
do not represent matched physical durations.

All printed control currents remain approximately 8000 A/m2, corresponding to
0.64 A on 8e-5 m2. To distinguish nonlinear kinetics from that linearized
constraint, the analysis re-evaluated signed symmetric Butler-Volmer with final
electron/ion potentials and the saved Nernst, temperature and kinetic prefactor.
The prefactor was reconstructed from saved jPrime and eta; reconstructing the
saved j had relative error at most 5.1e-10. Native writeCellVolumes and serial
cellRegionAddressing provided volume integration and cross-region sampling.

At step three the frozen-state nonlinear currents were SOFC anode/cathode
0.41641491/0.55714714 A and PEMFC 0.26085187/0.47491664 A. The normal unrequested
reaction-current finalizer does not refresh j after the final potential update.
Surface applied currents were approximately 0.64 A on each side, closed before
flow/species transport. No surface post-transport kinetic residual was measured;
this is not proof of simultaneous electrochemical/transport convergence.

The configurations have different physical closures and unmatched coefficients.
SOFC surface ASR is 3e-5 ohm m2 and both area exchange currents are 1e4 A/m2;
volume kinetics use concentration-weighted 1e9 A/m3 and distributed conductive
losses. PEM surface starts at lambda 8, original PEM at lambda 1. After three
steps membrane-only volume-weighted lambda means are approximately 8.0000 and
9.6124 respectively, under their different time/water algorithms. Surface
cathode j0 is 10 A/m2 versus volume 120 A/m3 over a 20-micrometre catalyst layer
(nominal 0.0024 A/m2 before concentration weighting). Catalyst ionomer resistance,
sorption location/rates, liquid molecular weight and thermal time schemes also
differ. These voltage differences are not discretization errors or an accuracy
ranking. Three-step CPU readings include startup/I/O and are not a matched
convergence benchmark.

## Steady-state surface/volume comparison after 500 steps

Date: 2026-10-25. All four serial cases completed exactly 500 outer iterations
and ended normally under v2606/GCC 15.2.0/linux64GccDPInt32Opt, selecting the
verified `.validation/surface-system-bnkuu0sr/{bin,lib}` artifacts. Four
independent serial processes ran concurrently. Fresh disposable configurations,
initial fields and meshes were prepared under
`.validation/surface-500-lm9p71_x/`; the supplied tutorials were not modified.
The directory contains environment metadata, runner/analysis scripts, ten
50-step field checkpoints per case, full logs, JSON/CSV results and figures.

All cases used deltaT 0.001, endTime 0.5 and fixed step size. In these steady
iterations those labels are not physical elapsed time. Original tutorial
coupling counts were restored after preparation: SOFC uses one electric
correction and PEMFC three. Surface mode retains one reaction/transport pass.
PEMFC_surface was converted in the test copy from Euler startup settings to
steadyState for main heat, fuel and membrane water; air uses the original
PEMFC alpha-localEuler/otherwise-steady ddt dictionary. Material, kinetic,
resistance, inlet and relaxation settings were retained.

| Case | Step 500 voltage [V] | Main volume-mean T [K] | Last 50 voltage span [V] | Mean T change, step 450 to 500 [K] |
| --- | --- | --- | --- | --- |
| SOFC volume | 0.4431691262 | 1237.08409 | 0.40492782 | +16.52117 |
| SOFC surface | 0.5479520840 | 1351.31411 | 0.00265043 | +7.64943 |
| PEMFC volume | 0.4465270733 | 354.14936 | 0.00219121 | -0.00394790 |
| PEMFC surface | 0.8201500032 | 353.77826 | 0.00011789 | -0.00004674 |

The actual controlled target is 0.64 A on 8e-5 m2. At step 500 stored
volume j integrals were SOFC anode/cathode 0.63174859/0.64926151 A and PEMFC
0.64062487/0.64025492 A. Frozen-kinetic evaluation at the final potentials gave
0.64061370/0.63114006 A and 0.64063040/0.64037185 A respectively. Applied surface
currents on both sides were approximately 0.64 A. For single-correction SOFC,
written fluid T follows the flow update whereas kinetics preceded it. The
analysis therefore recovered frozen beta=F/(R*T) from the symmetric-BV identity
jPrime*abs(eta)/abs(j)=x/tanh(x), x=beta*abs(eta), before evaluating final-phi
currents. All nonzero/finite-exponent checks passed, and reconstruction of
stored j across checkpoints agreed to the recorded numerical precision.

PEM membrane-only mean lambda was 6.77140383 in volume mode and 6.24171852 in
surface mode. From step 450 to 500 the means changed by +0.15358445 and
+0.02038212 respectively. Maximum liquid fractions were 0.04208861 and
0.02534787; integrals of alpha.water*V were 5.25461008e-11 and 5.25115528e-11 m3,
only approximately 0.066% apart despite the different local distributions.
For steady membrane water, waterOut is the applicable net-flux diagnostic;
the existing printed waterBalance includes a per-iteration inventory increment
and must not be interpreted as physical transient storage in this configuration.

Native writeCellVolumes initially encountered duplicate project/native runtime
registrations and a shutdown error on surface cases. It was rerun successfully
with only those completed copies' controlDict libs temporarily empty; exact
controlDict bytes were restored afterward. All recovered native volume writes
returned zero. Original/surface main points, faces, owner and neighbour files
were byte-identical within each pair.

These are the requested 500-iteration results. SOFC volume remained oscillatory,
and both SOFC thermal states continued changing. PEM voltage drift was smaller,
especially for the surface model, but membrane/liquid fields still evolved.
Thus iteration count alone does not establish a converged steady solution.
The unmatched kinetic/resistance closures documented above still apply when
interpreting voltage differences; no physical accuracy ranking is established.

## Surface comparison repairs and 500-step verification

Date: 2026-10-25. Evidence is under
`.validation/surface-repair-w4m14g99/`. The completed comparisons, field
statistics, scripts and last-100-step voltage plots are in `coupled/`;
`coupled/comparison.md`, `analysis.json`, `summary500.csv`, `history.csv` and
`tail_voltage.png`/`.svg` provide the consolidated results.

The environment was OpenFOAM-v2606 `_481094f-20260618`, GCC 15.2.0,
`linux64GccDPInt32Opt`, in `/private/OpenFOAM/of2606`. Long runs used isolated
`fluxprobe/bin/openFuelCell` and `fluxprobe/lib` within that evidence root.
The final X-input precision-only change was compiled separately in
`precision/lib`, with matching executables in `precision/bin`. All four long
cases supply complete Y fields and do not enter the X-conversion branch.
No active simulation library was overwritten.

The repair addresses distinct configuration and implementation differences:

- Convert reference kinetics using the 20-micrometre catalyst thickness:
  SOFC anode/cathode 20000/20000 A/m2; PEM anode/cathode 2000/0.0024 A/m2.
  Surface kinetics now supports the volume model's molar concentration orders.
  SOFC ASR is a 3e-6 ohm m2 material-stack reduction; PEM contactASR remains
  an additional unresolved resistance. These remain reduced constitutive laws.
- Reconstruct electric current and reaction-current attribution from the
  potential Laplacian's face flux. On the earlier frozen PEM phiI snapshot,
  the cell-gradient and conservative reconstructions gave 0.11894308 and
  0.07326545 W Joule power respectively. The native two-layer series-conductor
  regression gives current error 7.75e-11 A/m2 and power 1.8181818 W.
- Map the actual continuous-phase temperature; close composition, update
  thermodynamics/density and mole fractions, then evaluate reactions.
  The native composition-perturbation regression fails with the preceding
  template order (relative current error 1.0594) and passes with the new order
  (errors below 2.11e-16). Final-frozen kinetic temperatures agree with written
  temperatures within 4.74e-10 K in SOFC and 1.70e-10 K in PEM.
- Establish pressure-corrected single-phase mass flux before solving species.
  Independent boundary checks also assemble YiEqn and verify its actual face
  flux, including the explicit DGM correction.
- Air pressure's former GAMG-preconditioned final solve diverged from residual
  3.07e-5 to 0.84885 immediately before an oxygen-fraction excursion. Native
  PCG/DIC is now configured for both pressure corrections. After restart,
  all measured air PCG residuals were below 1e-10, with at most 238 iterations.
  DGM was retained.
- Use native ddt(lambda) for membrane-water storage diagnostics. Steady storage
  is zero. The local surface-current tolerance reserves part of the global
  current-error budget and passes the small-cathode-j0 regression.

At the original SOFC inlet conditions, 0.236 m/s supplies 5.8078e-9 kg/s H2,
equivalent to only 0.55593 A, below the 0.64 A target. Both SOFC formulations
now use 0.34 m/s, equivalent to 0.80092 A feed capacity and about 79.9%
Faradaic utilization. Both gases use pressure relaxation 0.3 and velocity
relaxation 0.7. Volume SOFC uses six electric corrections and maxPhiStep 0.05 V;
PEM uses three corrections. Surface mode retains one reaction/transport pass.
All comparisons used deltaT 0.001, endTime 0.5 and 50-step checkpoints.

The surface SOFC trajectory restarted the intact step-100 checkpoint.
The volume SOFC restarted step 350: changing dictionaries during its preceding
run had retained the old final-solver object despite updating the ordinary
pressure solver. The failed trajectory remains in
`coupled/SOFC_pressure_cache_failure/`. Only the valid initial segments and
successful continuations form the reported 500-step histories. Both pressure
solver selections were confirmed in continuation logs. These are checkpoint
continuations, not four uninterrupted runs with the final configuration.

| Case | Step-500 voltage [V] | Main volume-mean T [K] | Last-50 voltage span [V] | Mean T change, 450 to 500 [K] | Final-frozen anode/cathode current [A] |
| --- | --- | --- | --- | --- | --- |
| SOFC volume | 0.77612609 | 1202.62201 | 0.00230556 | +4.98894 | 0.64010076 / 0.63976926 |
| SOFC surface | 0.78093000 | 1191.24492 | 0.00227082 | +4.82025 | 0.64000000 / 0.64000000 |
| PEMFC volume | 0.46462483 | 354.06534 | 0.00201921 | -0.002297 | 0.64059848 / 0.64025277 |
| PEMFC surface | 0.48325668 | 354.10992 | 0.00005815 | +0.000093 | 0.64000000 / 0.64000000 |

The step-500 voltage gaps are 4.804 mV for SOFC and 18.632 mV for PEMFC.
The preceding comparison had gaps 104.783 and 373.623 mV. Configuration
corrections, including the feasible SOFC feed, contribute to this change;
it is not an isolated algorithm-performance measurement. Thermal and membrane
states still drift. PEM membrane-only mean lambda is 7.74780 in volume mode
and 5.54844 in surface mode. The independent sorption model, unresolved
electrode resistance and distributed versus surface heat/current closures
remain different; the legacy standardDWModel was not changed.

The final regression checks passed: configuration (24 outcomes, `coupled/`),
inlets (14 top-level outcomes including four-species native chemistry),
SOFC_X serial/MPI, Nernst pressure (12 outcomes), six dry surface variants,
six PEM variants, updated-mixture kinetics, analytic electric current and
surface-current kernel. The latter suites use `precision/`, with inlet
results in `inlets-verified/`. Converted four-species inputs agree to 1e-14;
control-history comparisons allow 5 microvolts for iterative-solver roundoff.
The earlier result-write precision reduced the native-chemistry input fidelity
and produced about 50 microvolts discrepancy; retaining 17 significant digits
reduces it to about 1.1 microvolts. The existing binary comparison tolerance
was likewise changed from 1 to 5 microvolts; field precision was strengthened.

Path checks covered 1688 files without collisions; the source audit checked
507 C++ files with zero findings; all 20 style tests and diff whitespace checks
passed. No calibrated-physics or fully converged steady-state claim follows
from these implementation regressions.

## Unrelaxed thermal solve and kinetic relaxation 0.9

Date: 2026-10-25. The temperature equation now uses native
`SuSp(-dQdotdT,T) + dQdotdT*T` with the current source-evaluation temperature.
Only negative supplied derivatives are implicit; positive derivatives remain
explicit. The derivative remains a partial entropy derivative, not a complete
coupled thermal Jacobian. SOFC and SOFC_surface omit main T equation
relaxation. The optional native EEqn.relax call remains available to other
configurations. No new solver, model class or dictionary key was added.

The diagnostic `.validation/thermal-relax-wr4dtrco/` compared five-step
continuations of the earlier step-500 states. In SOFC_surface, main
volume-mean temperature changed 0.4155 K with equation relaxation 0.99995,
2.2208 K with relaxation 1 and 15.2536 K without relaxation. Unit relaxation
still modifies diagonal dominance. These short responses demonstrate numerical
damping; a larger temperature change alone does not prove faster convergence.
Volume SOFC without adequate electric coupling developed nonlinear current
imbalance when that global damping was removed.

The implementation and final checks are under
`.validation/thermal-source-rqdqz1bc/`. Its isolated `bin/openFuelCell` uses
the previously verified project libraries in
`.validation/surface-repair-w4m14g99/precision/lib`. The environment is
OpenFOAM-v2606, GCC 15.2.0, linux64GccDPInt32Opt, in
`/private/OpenFOAM/of2606`. Exact paths, source copies and logs are retained.
The production EEqns.H matches the compiled copy.

The user-selected electrode overpotential relaxation is 0.9 on both SOFC
electrodes. Six electric corrections remained oscillatory: the last-20-step
cell-mean temperature spans were 215.664 K in the cold start and 216.224 K
in the continuation. Both processes completed, but these results were not
accepted as converged. Independent 100-step cold starts with 12 and 18
corrections gave closely matching states:

| Corrections | Main volume-mean T at step 100 [K] | Last cell-mean T increment [K] | Voltage [V] | Final-frozen anode/cathode current [A] |
| --- | --- | --- | --- | --- |
| 12 | 1218.970961 | +0.00087922 | 0.768305331 | 0.639999645 / 0.639999987 |
| 18 | 1218.971068 | +0.00098037 | 0.768305223 | 0.639999927 / 0.640000011 |

The target current is 0.64 A (8000 A/m2). Final-frozen currents are recomputed
at the final potentials with the written mixture and temperature, rather than
taken from the linearised galvanostatic printout. The 12-correction case was
selected for the tutorial. Its mean/max absolute temperature changes from
step 90 to 100 were 0.01586/0.01661 K. A separate 30-step continuation from
the earlier step-500 state reached mean T 1218.982531 K with final-frozen
anode/cathode currents 0.640007794/0.639993945 A.

The independent surface case completed a 100-step cold start without T
equation relaxation. Its mean T was 1206.935723 K, voltage 0.773464993 V,
last cell-mean T increment 0.00067995 K and mean/max temperature changes
over steps 90 to 100 were 0.01309/0.01355 K. All thermal linear solves in
the cold tests met the 1e-10 residual tolerance. Earlier relaxation-0.5
trials remain as implementation references, not the final SOFC settings.

See `relax09/README.md`, `relax09/analysis.json` and
`relax09/temperature.png`/`.svg` within the thermal-source evidence directory.
Its `fresh-final/` directory records the surface cold start. Native cell
volumes were reused between the 12/18-correction copies only after exact
geometry/topology comparison in each required region. These observations
do not measure wall time to a common fully converged threshold, local
nonlinear charge residuals or calibrated physical accuracy.

The extended `tests/thermoCoupling` regression includes the production EEqns.H.
It checks a frozen zero-source step with positive supplied derivative and an
implicit linear sink, both with expected temperature 300 K. Source evaluation
uses 305 K while oldTime is deliberately 280 K. Errors were 2.04e-8 and
3.50e-8 K; the preceding thermal assembly fails with 0.03539 K error.
The fixture restores finite inlet conductivity because it disables advection;
the tutorial normally suppresses inlet conduction. Native PBiCGStab/DILU
solves this manufactured problem without multigrid agglomeration sensitivity.

The final regression set passed: configuration with relaxation 0.9
(24 outcomes in `configuration09/`), composition/inlet equivalence
(14 top-level outcomes in `inlets-isolated/`), SOFC_X serial/MPI, Nernst
pressure (12 outcomes), six solid-oxide surface variants, six PEM surface
variants and the manufactured thermal/source-kinetics checks
(`thermal-final09/`). The inlet-equivalence fixture fixes kinetic relaxation
to 1 and uses 17-digit output to isolate X/Y input from damped iteration
history; its voltage comparison tolerance was not increased for this change.
All 20 source-style tests, the 507-file source audit, 1688-file path check and
diff whitespace check passed.

## Tutorial temperature relaxation disabled, twelve electric corrections

Date: 2026-10-25. All thirteen tutorials discovered by `make -C run list`
were tested from fresh `0.orig` templates and newly prepared serial meshes.
The maintained main `fvSolution` dictionaries omit T relaxation; setting a
factor of one would still modify diagonal dominance and was not used.
All twelve openFuelCell cases configure `nCouplingIter 12`. The native CHT
solver has no use for this key. Surface electrochemistry still runs once per
outer step without potential equations. Pressure, velocity, species and
membrane-water relaxation settings were preserved.

SOFC retains `activationOverpotentialModel/relax 0.9` on both electrodes.
This is overpotential relaxation, distinct from main temperature relaxation.
The other volume cases retain their existing kinetic settings, including
`relax 1.0` where configured; they were not changed to 0.9 in this sweep.

Evidence is in `.validation/thermal-unrelaxed-rmviq897/`. The current sources
were synchronized into `source/`, then the fuelCellSystems library and
application were rebuilt. Test paths are `bin/openFuelCell` and `lib/` in that
directory. Native CHT uses
`/usr/lib/openfoam/openfoam2606/platforms/linux64GccDPInt32Opt/bin/chtMultiRegionSimpleFoam`.
The environment is OpenFOAM-v2606, GCC 15.2.0, linux64GccDPInt32Opt, in
Apptainer image `/private/OpenFOAM/of2606`; `build.log` records the build.
There were no new compile errors; the inherited unused gravity-variable
warning remains. No production equation or model code changed in this task.

Each final test requested 100 steps, retaining the shipped deltaT and physics.
Only test duration and output changed: every ten steps, 14-digit precision.
Case-local `make mesh` prepared the input; existing tutorial results were
untouched. All thirteen meshes prepared successfully. Twelve processes
completed 100 steps; PEMFC_surface exited during step two. Completion below
means normal process exit, not nonlinear or physical validation.

The final sweep is `cases12/`, `summary12.json` and
`cases12-analysis.json`, with per-case `history.csv`. Temperature ranges are
at the last completed step. The last-20-step span uses the printed cell mean,
not a volume-weighted average. Native CHT uses its three written regional T
fields and solves h rather than main T.

| Case | Completed steps / outcome | Final T range [K] | Last-20 cell-mean T span [K] | Main T solves above 1e-10 |
| --- | --- | --- | --- | --- |
| CHT/chtMultiRegionSimpleFoam | 100; completed | 313.722250 / 844.979494 | n/a | n/a (h equations) |
| CHT/openFuelCell | 100; completed | 339.730249 / 864.611015 | 2.968e-08 | 0 |
| HTPEMEC | 100; completed | 443.155445 / 446.302132 | 6.07399e-05 | 1 |
| HTPEMFC | 100; completed | 434.158318 / 440.834332 | 9.92505e-05 | 0 |
| PEMEC | 100; completed | 313.141410 / 314.158759 | 0.0368092 | 0 |
| PEMFC | 100; completed | 353.164625 / 360.345681 | 0.00488613 | 1 |
| PEMFC_surface | 1; exited during step 2 | unphysical | n/a | 1 |
| SOEC | 100; completed | 895.688327 / 917.850261 | 445.551 | 0 |
| SOFC | 100; completed | 1015.478869 / 1231.518539 | 0.0482803 | 0 |
| SOFC_CO_H2 | 100; completed | 891.409962 / 1143.924677 | 74.1394 | 0 |
| SOFC_X | 100; completed | 950.196078 / 1136.347320 | 0.0126913 | 0 |
| SOFC_surface | 100; completed | 1009.200754 / 1220.099367 | 0.0414721 | 0 |
| hydrogenPump | 100; completed | 343.161390 / 347.879192 | 0.0169861 | 1 |

HTPEMEC, PEMFC and hydrogenPump each hit 200 T iterations in the first step,
with final residuals 0.220619, 0.264479 and 1.71050, respectively. Subsequent
T solves met the specified tolerance and all three processes completed, but
the initial solves must not be counted as converged. PEMFC_surface's first
T solve reached 200 iterations with residual 6.90677e24 and unphysical
negative temperatures; it exited on the following step. Increasing the volume
electric correction count cannot affect this independent surface branch.

SOEC and SOFC_CO_H2 remain oscillatory at step 100 despite converged T linear
solves. Their last-20 temperature spans are 445.551 K and 74.1394 K. This
sweep does not support accepting either state as steady. The source/electric
coupling is still incomplete in SOEC: re-evaluation of symmetric Butler-Volmer
kinetics at final potentials with frozen written gas temperature/composition
gives anode/cathode currents 0.666016 / 0.552549 A, versus target magnitude
0.64 A. Its stored currents are 0.641048 / 0.754672 A, while the linearised
collector diagnostic prints exactly -8000 A/m2. The corresponding SOFC
final-frozen currents are 0.639999645 / 0.639999987 A. Native cell volumes
were generated only in these disposable completed cases; see
`volumes.log` and `nonlinear-currents.json`. Sign conventions account for
the reversed SOEC electron stoichiometry. Neither the collector printout nor
small linear residuals establish nonlinear charge closure.

The initial unrelaxed sweep, under `cases/` and `summary.json`, kept the
original counts (SOFC 12; other openFuelCell cases 3). PEMEC, SOEC and
hydrogenPump exited during steps 4, 14 and 2, respectively. The final fixed-12
sweep completes all three. HTPEMFC's last-20 cell-mean T span decreased from
0.846585 to 9.92505e-5 K; PEMFC's decreased from 0.752570 to 0.00488613 K.
This is a matched iteration-count observation, not a performance comparison
to the same steady-state threshold.

Matched 20-step copies in `controls/` restore the original 0.99995 T relaxation
for PEMEC, SOEC and PEMFC_surface at their initial three-correction settings.
All completed with converged T linear solves. A separate unrelaxed PEMEC copy
with native DILU also completed 20 steps but missed the linear tolerance in
several solves; it was not applied as a tutorial fix. These controls isolate
some startup sensitivity and do not validate the final unrelaxed settings.

The source audit checked 507 C++ files with zero findings; all 20 style tests,
the 1688-file path check and diff whitespace checks passed. Main dictionaries
were also checked for the absence of T relaxation and for fixed count 12 in
all openFuelCell cases. This sweep is serial only, with no new claim of MPI
equivalence, thermal-budget closure, mesh independence or calibrated physics.

## Two-hundred-step continuations and relaxed SOEC/CO kinetics

Date: 2026-10-25. The requested SOFC, SOFC_X, SOFC_surface and hydrogenPump
cases were continued from saved step 100 to total step 200. SOEC and
SOFC_CO_H2 were likewise continued after changing all five configured
Butler-Volmer pathways across their fuel/air dictionaries to overpotential
relaxation 0.9. They retain `nCouplingIter 12` and omit T relaxation.
PEMFC_surface was run for 200 steps from a fresh initial state after the
native temperature preconditioner change described below.

Evidence is in `.validation/thermal-200-9b8wqdmt/`: `cases/`,
`cases-analysis.json`, `nonlinear-currents.json`, combined `curves/*.dat`,
`temperature.png`/`.svg` and their gnuplot scripts. The six continuations
reuse the prepared serial meshes and the saved 0.1 fields from the preceding
sweep, with no remeshing. Production sources match the preceding compiled
source copy (`source-differences.json` is empty). Runs use its
`.validation/thermal-unrelaxed-rmviq897/bin/openFuelCell` and `lib/`,
OpenFOAM-v2606, GCC 15.2.0, linux64GccDPInt32Opt, in
`/private/OpenFOAM/of2606`. No production C++ changed or was rebuilt.

All seven reached total step 200. Every T solve in the new continuation
windows, and all 200 cold-start PEMFC_surface T solves, met 1e-10. This does
not erase startup linear failures in the previous hydrogenPump sweep.
Printed means below are cell averages, not volume-weighted values. Time
labels are iteration coordinates for these steady/LTS configurations.

| Case | Total steps | T cell mean [K] | Final T min / max [K] | Last-20 T-mean span [K] | Collector voltage [V] |
| --- | --- | --- | --- | --- | --- |
| PEMFC_surface | 200 | 356.229022 | 353.164029 / 360.945201 | 0.00224409 | 0.484061915 |
| SOFC | 200 | 1219.798569 | 1015.484763 / 1231.529621 | 0.000721309 | 0.768287132 |
| SOFC_X | 200 | 1125.597029 | 950.197048 / 1136.349644 | 0.000152036 | 0.781519005 |
| SOFC_surface | 200 | 1207.749362 | 1009.204992 / 1220.107674 | 0.000162724 | 0.773452952 |
| hydrogenPump | 200 | 344.880299 | 343.160996 / 347.555876 | 0.0145311 | 1.168295306 |
| SOEC | 200 | 730.578640 | 723.211733 / 800.259243 | 448.19 | 1.154344039 |
| SOFC_CO_H2 | 200 | 1121.405078 | 890.877469 / 1135.917061 | 64.4366 | 0.345998829 |

PEMFC_surface, SOFC, SOFC_X, SOFC_surface and hydrogenPump remain bounded with
small late temperature changes; hydrogenPump still drifts slowly. Normal exit
alone is not a prescribed nonlinear convergence test. Restart source fields
are reconstructed by the existing code; the overpotential field uses NO_READ,
so the continuation is a native restart, not a bitwise uninterrupted trajectory.

PEMFC_surface previously failed on its first GAMG-preconditioned T solve.
Adding only `directSolveCoarsest true` still failed. Native PBiCGStab/DILU
instead met the temperature tolerance in five startup solves, with at most
88 iterations. Its maintained main `fvSolution` now uses DILU preconditioning,
with the existing 1e-10 tolerance, relTol 0 and maxIter 200, and no T
relaxation. This completed the 200-step cold start with no T linear failures.
The six existing PEM surface regression outcomes, including water transfer,
hydration variants, restart and two-rank operation, also passed in
`pem-regression/`. At step 200, lambda is 3.73358 to 9.05216 and cathode
liquid fraction is 0 to 0.0139763 (`pem-final-bounds.json`). These bounds do
not establish a full long-run water/energy budget or calibrated physics.

SOEC and SOFC_CO_H2 remain oscillatory with relaxation 0.9 and twelve electric
corrections. Re-evaluating BV currents at final potentials with frozen gas
state gives SOEC anode/cathode currents 0.655105 / 0.631165 A versus target
magnitude 0.64 A. In SOFC_CO_H2, H2 and CO give 0.490802 and 0.143710 A
(sum 0.634513 A), while the cathode gives 0.841040 A. The corresponding
SOFC currents are 0.639999898 / 0.640000127 A. Source reconstruction errors
are below 1e-8 relative. Small T linear residuals and exact printed ibar do
not establish charge/source closure for the oscillatory cases.

### Feed and fixed-count diagnostics

The 20-step restart comparisons in `diagnostics/` start at step 200 and end
at step 220, keeping overpotential relaxation 0.9 and T relaxation disabled.
Their candidate flow rates/counts have not been applied to maintained cases.

SOFC_CO_H2's nominal fuel inlet has area 1e-6 m2, speed 0.236 m/s, T 973.15 K
and final pressure approximately 100018 Pa. Its mole fractions are approximately
H2/H2O/CO/CO2 = 0.4/0.3/0.2/0.1. The convective H2+CO electron-equivalent
feed is 0.337767 A, or nominal utilization 1.89480 for a 0.64 A target.
This is not a strict upper bound on total inlet supply: fixedValue species
also admit diffusion. An orthogonal inlet-face estimate with EOS density reconstructed from written
p, T, Y and molecular diffusivities gives roughly 0.256 A H2 plus 0.044 A CO
of additional inward diffusive electron equivalents. Total advective plus
estimated diffusive inlet supply is about 0.638 A in that snapshot. It is
therefore inaccurate to infer mathematical infeasibility solely from the
convective capacity. Actual material closure must include both inlet fluxes,
outlet fluxes and reaction sources; current species bounding alone is insufficient.

For an 80% nominal convective utilization, the estimated speed is 0.558965 m/s;
0.56 m/s was used in the copies. Water-gas-shift exchanges H2 and CO but
conserves their combined reducing equivalents. SOEC's pure-steam convective
feed is 1.19312 A equivalent at 0.5 m/s, implying nominal utilization 0.53641;
its current target does not exceed this convective steam supply.

| Diagnostic | Fixed corrections | Fuel inlet speed [m/s] | Last-10 T-mean span [K] | Final-frozen anode / cathode current [A] |
| --- | --- | --- | --- | --- |
| SOEC24 | 24 | 0.5 | 51.2517 | 0.637421 / 0.653532 |
| SOEC36 | 36 | 0.5 | 0.110242 | 0.640002 / 0.639993 |
| COH2_feed12 | 12 | 0.56 | 20.0801 | 0.641658 / 0.642625 |
| COH2_feed24 | 24 | 0.56 | 12.7092 | 0.640076 / 0.640102 |

All four short comparisons completed with converged T linear solves.
SOEC36 strongly improves charge closure and late temperature stability.
The CO feed corrections remove the pronounced alternating-temperature pattern
in the short window, but temperature continues to drift from the old state;
24 corrections improve current closure further. These are diagnostic candidates,
not completed long-run steady-state validation of either changed configuration.
See `feed-capacity.json`, `diagnostics.json` and `diagnostic-currents.json`.

The source audit covered 507 C++ files with zero findings; the 1688-file path
check and diff whitespace check passed. All physical and numerical limits of
the preceding serial tests still apply.

## Commit-preparation checks and shared run defaults

Date: 2026-10-25. All thirteen maintained controlDict files now request
240 steps from time zero, with writeControl timeStep and writeInterval 120.
The original deltaT values remain: 0.001 for electrochemical cases (endTime
0.24) and 1 for both CHT cases (endTime 240). OpenFOAM-v2606 foamDictionary
parsed and verified all thirteen files. Individual case READMEs and the shared
run guide match these settings. This is configuration verification, not a new
240-step CFD result; the preceding 200-step and short diagnostic results keep
their recorded inputs and limitations.

The local-only workbench and its runtime data are ignored by Git. Its
GUI fixtures discover the current
tutorial inventory and use an explicit copied numerical setting for edit tests,
independent of changing tutorial defaults. All 14 GUI tests passed, including
loopback HTTP checks, using disposable copies. The source audit checked 507
C++ files with zero findings; the path check covered 1696 files without
collisions. All 20 style, 2 build-driver, 8 case-Makefile and 5 case-header
tests passed, as did diff whitespace checks. No production C++ changed while
preparing these commits; the previously recorded v2606 build and solver tests
remain the numerical evidence. Line endings and trailing whitespace were
normalized in 49 new surface-template/test files, with non-whitespace tokens
unchanged; case-Makefile and case-header checks passed again.

## Limits

These short runs establish configuration and implementation regression behavior.
They do not establish nonlinear charge balance, steady-state convergence,
serial/MPI convergence equivalence, physical calibration, mesh independence or
performance improvement. DGM correction-sum closure is a local mass-average
flux identity, not a complete species balance including reaction sources and
boundary fluxes. Mixture and phase-change model completeness was not tested.

## Isothermal lithium-ion battery

Date: 2026-10-28. This entry covers the new independent battery branch inside
`openFuelCell`, its LIB_DFN tutorial and regression checks. The model uses
illustrative parameters; it is not an experimentally calibrated cell.

Environment: Apptainer `/private/OpenFOAM/of2606`, OpenFOAM-v2606,
GCC 15.2.0, `linux64GccDPInt32Opt`. Targeted builds of libfuelCellSystem,
openFuelCell and Test-batteryParticle passed. Unchanged project dependencies
and mesh tools came from the preceding matching v2606 isolated build.
New library/application builds and disposable cases are under:

```
.validation/battery-dfn-15o4zqhz/
  src/
  bin/openFuelCell
  bin/Test-batteryParticle
  lib/libfuelCellSystem.so
  environment.txt
  build-final-library.log
  build-final-app.log
  particle.log
  verified-regression/summary.json
  input-copy-regression/summary.json
  battery-metrics.json
  battery-curves.dat
  battery-curves.svg
  legacy-configuration/summary.json
  legacy-inlets/summary.json
  legacy-features/summary.json
  legacy-pressure/summary.json
  legacy-surface/summary.json
  legacy-pem/summary.json
```

The executable/library directories above were placed first on PATH and
LD_LIBRARY_PATH. Canonical run templates and existing simulation results were
not used as mutable test cases. The final input-copy regression copies only
configuration, local mesh tools and initial templates, excluding saved results.

The tutorial has 29 main cells, 13 cells in each electronic sub-mesh and 27 in
the electrolyte, with 12 radial shells per particle. Both collectors are
controlled galvanostatically at equal/opposite 1 mA. Temperature is fixed at
298.15 K. Global Euler uses deltaT 1 s. The coupling cap is 100 with
batteryTolerance 1e-9; both normalized current change and actual charge closure
must satisfy tolerance. Standard outputs are at steps 120 and 240.

The native particle kernel passes extraction mass balance, sealed-particle
relaxation and a spherical Neumann eigenmode check. Eigenmode weighted errors
for 16 and 32 radial shells are 0.0356264 and 0.00894478 mol/m3, approximately
second-order spatial convergence for this backward-Euler modal step.

The full case runner passed:

| Stage | End time [s] | Outward positive collector current [mA] | Final voltage [V] | Maximum corrections per step |
| --- | --- | --- | --- | --- |
| Discharge | 240 | +1 | 3.961655255255326 | 25 |
| Rest, restarted from discharge | 480 | 0 | 3.996736966264279 | 25 |
| Charge, restarted from rest | 720 | -1 | 4.046878853526702 | 26 |

Initial uniform open-circuit voltage is 4.010000000000011 V, matching the two
supplied U(theta) values. The maximum collector/reaction or paired-collector
mismatch over these three stages is 5.34e-12 A. Within-stage relative total
lithium drift is below 8.9e-12. Independent electrode Faraday checks passed.
Electrolyte concentration ranges are 918.011--1081.053 mol/m3 after discharge,
999.125--1000.719 after rest and 919.449--1081.794 after charge.

Restart at 120 s and continuation to 240 s differs from uninterrupted discharge
by 3.34e-14 V; every radial concentration field agrees within 1e-5 mol/m3.
Two-rank discharge differs from serial by 2.71e-14 V at 240 s. Coupled
partitioning validates main/sub-mesh cell/face addressing and exercises empty
local electronic regions. Unequal prescribed total collector currents produce
the expected charge-balance failure instead of accepting the ionic gauge as
a compensating source. A final 24-step-per-stage run also passed all seven
outcomes after tightening input-only copying in the test script.

Existing configuration (24 outcomes), composition/inlet (14 outcomes), SOFC_X
serial/MPI, Nernst pressure, solid-oxide surface and PEM surface/membrane suites
passed with the new library/application. These are the suites' recorded short
regression conditions, not additional long fuel-cell convergence studies.
The source audit checks 515 C++ files with zero findings; path checks pass.
All 20 style, 2 build-driver and 13 case header/Makefile tests passed.

Scope: the battery evidence establishes the stated kernel checks, nonlinear
integrated charge closure, lithium conservation, rest/charge response and
restart/MPI equivalence for this example. It does not establish an independent
full DFN comparison, time-step or macro-mesh independence, experimental
calibration, non-isothermal operation, degradation or charge-cutoff sequencing.

## Electroneutral Nernst-Planck ion transport

Date: 2026-10-28. This entry covers stationary ideal dilute multi-ion transport,
its coupling to the existing isothermal battery model, and the LIB_NP example.
The prescribed binary electrolyte remains selectable with its original inputs.

Environment: Apptainer `/private/OpenFOAM/of2606`, OpenFOAM-v2606,
GCC 15.2.0, `linux64GccDPInt32Opt`. Targeted libfuelCellSystem/openFuelCell
builds and Test-ionTransport passed. Matching unchanged dependencies and mesh
tools were copied from the preceding isolated v2606 battery build. Selected
application and library directories were placed first on PATH/LD_LIBRARY_PATH:

```
.validation/nernst-planck-u8fza7dq/
  src/
  bin/openFuelCell
  bin/Test-ionTransport
  lib/libfuelCellSystem.so
  environment.txt
  build-final-library.log
  build-final-app.log
  build-reference-test.log
  analytic-reference/summary.json
  np-full/summary.json
  dfn-full/summary.json
  np-final/summary.json
  np-flux-io/summary.json
  full-metrics.json
  np-curves.svg
  legacy-config/summary.json
  legacy-inlets/summary.json
  legacy-features/summary.json
  legacy-pressure/summary.json
```

All mutable cases were disposable copies. Native c.* concentration fields are
solved for N-1 species; the dependent charged species closes electroneutrality.
Molar face fluxes nPhi.* and current iPhi use native oriented metadata. The
potential conductivity and ion migration share the conservative Gauss scheme;
charge diffusion uses the same native Laplacian flux as each concentration.
Battery convergence also checks concentration updates and local charge residuals.
Physical psi is converted to psi+R*T/F*log(c.Li/cRef) for electrode kinetics.

Independent analytic/numerical checks passed:

| Check | Result |
| --- | --- |
| Uniform concentrations and linear potential | Relative Einstein migration/current error 4.91e-13; individual cation/anion flux signs and magnitudes pass |
| Liquid junction, 20/40/80 cells | Maximum physical-potential errors 3.986e-6 / 1.767e-6 / 8.283e-7 V |
| Same junction in the electrode reference | Reaction-potential errors follow the same convergent values against the independent 2*Dminus/(Dplus+Dminus) expression |
| Junction normalized spurious current | 0.005864 / 0.002967 / 0.001492, consistent with first-order Gauss upwind |
| Closed equal-D binary diffusion mode | Maximum concentration error 1.880e-5 mol/m3 against the backward-Euler analytic mode; inventory drift 5.13e-15 |
| Closed Li+/Na+/A- transport | Maximum individual inventory drift 6.29e-15; electroneutrality residual 1.12e-16 mol/m3 |

LIB_NP uses 29 main cells, 27 electrolyte cells, 12 shells per particle,
10 mol/m3 initial electrolyte, 298.15 K and equal/opposite 10 uA collectors.
Global Euler has deltaT 1 s. The coupling cap is fixed at 1000 with
batteryTolerance 1e-9; its weak ionic conductivity requires more corrections
than the prescribed binary example. Temperature remains fixed.

| Stage | Time window [s] | Final cell voltage [V] | Maximum corrections per step |
| --- | --- | --- | --- |
| Discharge | 0--240 | 4.006234235220609 | 517 |
| Rest | 240--480 | 4.009602541160519 | 504 |
| Reverse charging | 480--720 | 4.013435045938628 | 517 |

Initial uniform open-circuit voltage is 4.009999999999965 V. Within-stage
relative total lithium drift is below 6.1e-15. Nonreacting PF6 inventory drift
at the stage endpoints is 5.29e-9, 1.20e-9 and 4.26e-9 relative to its initial
5.8e-8 mol. Actual collector/reaction and cellwise ionic charge tests pass.
After discharge, c.Li ranges from 9.62449 to 10.34790 mol/m3; after rest the
range is 9.95266--10.02850 mol/m3.

Restart at 120 s agrees with uninterrupted 240 s voltage within 4.0e-14 V;
all particle radial fields pass the existing restart tolerance. Two-rank
voltage differs by 7.7e-14 V at 240 s. Native reconstructPar -allRegions at
240 s agrees with serial c.* within 6.96e-11 mol/m3, iPhi within 3.81e-16 A,
and nPhi.* within 3.03e-21 mol/s. This explicitly tests signed surface flux
reconstruction as well as concentration fields and cell co-location.

The final-source 24-step-per-stage NP regression also passes open circuit,
rest, reverse charging, native restart, incompatible-current rejection,
individual counter-ion inventory and two-rank oriented-flux reconstruction.
The prescribed binary LIB_DFN 240-step discharge/rest/charge/restart/MPI suite
passes with the shared interface and tighter local charge checks; discharge
voltage is 3.961655255213530 V and within-stage lithium drift stays below
7.8e-13. Existing configuration, composition/inlet, SOFC_X serial/MPI and
Nernst-pressure suites pass. These retain their short regression durations.

Source audit: 519 C++ files, zero findings. Path checks, all 20 style tests,
2 build-driver tests and 13 case header/Makefile tests pass.

Scope: the NP evidence covers ideal dilute stationary electrolytes with
conservative Gauss transport and compatible electroneutral boundary data.
It does not establish concentrated-solution activity/transport, resolved Debye
layers, bulk electrolyte advection, non-isothermal operation, electrode aging
or experimental calibration. The standalone diffusion error is a spatial
verification against an analytic time-discrete mode, not a battery time-step
independence study.

## Simple battery profiles and matched reference report

Date: 2026-10-28. The new `tests/battery/run_simple.py` prepares disposable
LIB_DFN, LIB_NP and dilute binary-reference cases. Each runs 240 s discharge,
240 s rest and 240 s reverse charging, with global Euler deltaT 1 s and output
every 120 steps. Canonical model/case settings are preserved. The reference
copy matches NP concentration/current and derives ambipolar D, tPlus and
initial conductivity from its ionic diffusivities; its conductivity stays
constant while NP conductivity varies.

The current 519 C++ files match the selected isolated compiled source after
removing comments/whitespace. This task reused the matching OpenFOAM-v2606,
GCC 15.2.0, linux64GccDPInt32Opt application/library under
`.validation/nernst-planck-u8fza7dq/{bin,lib}`; it did not modify solver source.
Full new case inputs, meshes, fields, logs, per-step CSV, process timings and
binary/environment fingerprints are under
`.validation/battery-simple-dfb42m83/results/`.

All nine serial stages passed actual current, local charge, initial lithium
inventory, positive concentration and prescribed-temperature checks. Across
all three configurations the maximum actual charge mismatch is 5.15e-12 A
and relative initial-lithium error is 1.06e-12. NP nonreacting counter-ion
endpoint inventory error stays below 5.3e-9. Matched NP/binary-reference voltage
differs by at most 4.91 uV over all 720 steps; endpoint concentration profiles
differ by at most 0.001885 mol/m3.

Measured solver wall times for 720 steps are 8.32 s (original DFN), 148.39 s
(original NP) and 113.39 s (matched dilute binary reference). Matching conditions
produces similar average coupling counts, 288.15 NP and 290.21 binary; NP wall
time per step is approximately 31% higher in this single measurement. The
original configurations have different concentrations, currents and transport
parameters, so their raw timing/voltage difference is not a pure model comparison.
Timings include solver process startup/log writing and exclude mesh preparation
and postprocessing. No parallel scaling or function-level profiling is claimed.

The [simple report](battery/reports/simple-2026-10-28/README.md) contains the
conditions, results, SVG plots, compact CSV and reproduction commands.
`plot_simple.gp` uses gnuplot without additional Python dependencies. This is
a numerical cross-check with shared electrode/particle implementations, not
independent-solver or experimental validation or a mesh/time-step study.

Comparability clarification: the dilute reference matches initial transport
coefficients but keeps constant conductivity, whereas NP uses kappa(c).
Migration discretization, concentration linear solvers and concentration-change
normalization also differ. Equal mesh/tolerance values do not establish equal
solution error. The observed 31% wall-time difference is a configuration-specific
measurement, not isolated NP formulation overhead. A strict benchmark requires
equivalent constitutive laws and common accuracy targets with refinement and
repeated timing. The simple report now states this limitation explicitly.

## Battery case input formatting (2026-10-30)

Reformatted all 113 maintained inputs in `run/LIB_DFN` and `run/LIB_NP`
under `0.orig`, `constant` and `system`. Dictionaries use aligned entries,
four-space indentation, expanded nested dictionaries and boundary conditions,
readable lists, `FoamFile` metadata and standard section separators. Updated
the NP README examples and the ion-test input writer to the same layout.

Whitespace/comment-insensitive token comparisons against pre-edit snapshots
found no changes in the 113 tutorial templates or the 97 input files produced
by the six analytic-test preparation configurations. No physical parameters,
dictionary keys, field classes or boundary types changed.

Verification used OpenFOAM-v2606 at
`/usr/lib/openfoam/openfoam2606`, GCC 15.2.0 and
`linux64GccDPInt32Opt` inside `/private/OpenFOAM/of2606`.
Native `foamDictionary -keywords` read every tutorial template successfully.
The production `Test-ionTransport` and matching `libfuelCellSystem.so` came
from `.validation/nernst-planck-u8fza7dq/{bin,lib}`. All six migration,
junction-refinement, diffusion and multi-ion checks passed using the updated
writer. Evidence is in `.validation/case-format-dYJfo70x/` (`environment.txt`,
`token-check.json`, `ions.log`, and `ions/summary.json`). Repository case-header
checks (five tests) and the path check (1839 files) also passed.

This verifies input preservation, native reading and the analytic test writer;
it does not add a new full-battery convergence or model-comparison result.

## Battery result cleanup (2026-10-30)

Removed 28 disposable DFN/NP/analytic result directories (approximately
1.31 GB of file contents), including generated meshes, time fields and full
case logs. Removed the battery test's local Make output and Python cache.
Tutorial inputs, test sources, the compact simple-case report and CSV/SVG
artifacts remain. Local summary JSON files were retained alongside each run
under `retained-summaries`; simple-profile CSV/JSON and environment fingerprints
remain in `.validation/battery-simple-dfb42m83/results/`.

The detailed case paths in earlier entries describe the original runs and
are no longer retained after cleanup. Reproduce those runs with the documented
test commands. Isolated build artifacts and unrelated legacy-case results were
preserved. The local deletion manifest is
`.validation/battery-cleanup-2026-10-30.json`.

## Main-mesh temperature relaxation (2026-11-28)

OpenFOAM-v2606, `linux64GccDPInt32Opt`, GCC 15.2.0, image
`/private/OpenFOAM/of2606`; isolated build of b881f45e in
`.validation/of2606-20261128/`.

Without `T` relaxation, the steady `limitedLinear` matrix is not diagonally
dominant and GAMG fails: PEMFC and HTPEMEC hit 200 iterations at step 1, PEMEC
and hydrogenPump diverge and stop, and five Nernst SOFC copies fail. DILU and
other GAMG coarse-level settings did not help.

Unrelaxed SOFC also oscillates with period 2 (mean 1211/1357 K). A restart
from the relaxed state near 1219 K is a fixed point, but the unrelaxed
iteration amplifies its error about 3.5 times per step with alternating sign:
`dQdotdT` omits the temperature dependence of current and overpotential.
Factors 0.7 and 0.5 left SOFC and SOEC within 0.1 K of 973 K for 240 steps.

Relaxation 1 is set in PEMFC, PEMEC, HTPEMEC, hydrogenPump, SOFC, SOFC_CO_H2,
SOFC_X and SOFC_surface. Shipped runs (240 steps, `nCouplingIter 12`) have no
unconverged `T` solve:

| Tutorial | Result |
| --- | --- |
| PEMFC / PEMEC | T 353.1--360.4 K / 313.1--314.4 K |
| HTPEMEC / hydrogenPump | T 443.1--446.3 K / 343.1--348.0 K |
| SOFC | mean 1219.54 K, monotonic, residual 6.9e-5 |
| SOFC_CO_H2 | mean 1081.0 K, monotonic, residual 3.1e-5 |
| SOFC_X | mean 1125.5 K, monotonic, residual 4.7e-5 |
| SOFC_surface | mean 1207.5 K, monotonic, residual 9.7e-5 |

The regression suite passed 14 of 14 with no unconverged `T` solve. SOFC-type
temperatures still change slowly at step 240; this is not steady convergence.
SOEC still oscillates with relaxation 1.

## SOEC secant heat-source term (2026-11-28)

Same environment; solver rebuilt from this checkout. `thermalSecant` adds
`max(-(q_k - q_{k-1})/(T_k - T_{k-1}), 0)` beyond the implicit `dQdotdT`
part, anchored at `T_k`. Printed `T` statistics are now reduced across ranks.

Shipped SOEC settings (240 steps, `nCouplingIter 12`):

| Variant | Mean T [K] | Final `T` residual |
| --- | --- | --- |
| No relaxation | 651--1040, oscillating | 4.2e-2 |
| Secant only | 658--794, erratic | 1.3e-1 |
| Secant + relaxation 1 | 840.0546 from step ~150 | 2.3e-10 |

Pseudo-time damping `rhoCp/dtau` was rejected: dtau 10 s was too slow and
dtau 30 s or more oscillated. A fresh SOEC run gave 1.119557 V with both
catalyst-layer currents at 0.64 A. A 4-rank run matched serial within 2e-4 K.
The secant left SOFC (1219.52 K) unchanged. HTPEMFC needs no change: its
largest max-T step change falls from 0.58 K (steps 1--20) to 0.0013 K after
step 80, with residual 8.3e-7. The regression suite passed 14 of 14 with no
unconverged `T` solve. This is numerical convergence, not physical validation.
