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

## Limits

These short runs establish configuration and implementation regression behavior.
They do not establish nonlinear charge balance, steady-state convergence,
serial/MPI convergence equivalence, physical calibration, mesh independence or
performance improvement. DGM correction-sum closure is a local mass-average
flux identity, not a complete species balance including reaction sources and
boundary fluxes. Mixture and phase-change model completeness was not tested.
