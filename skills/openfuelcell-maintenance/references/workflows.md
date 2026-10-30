# Build, case tools and verification

## Establish the environment

From the repository root, inspect `git status --short`, the relevant diff and
`run/README.md`. Identify the requested OpenFOAM version before compiling:

```bash
printf '%s\n' "$WM_PROJECT_VERSION" "$WM_OPTIONS" "$WM_PROJECT_DIR"
command -v wmake openFuelCell decomposeParID topoSet decomposePar
```

Load the chosen installation's `etc/bashrc` if necessary. OpenFOAM-v2606 is
the current supported environment. Earlier OF2312 checks are historical evidence,
not a substitute for separately validating any requested older-version support.
Host/container results and libraries must not be mixed. Installation paths
are machine-specific. Check `PATH`, `LD_LIBRARY_PATH`, `FOAM_USER_APPBIN` and
`FOAM_USER_LIBBIN`; this project provides a custom `topoSet` as well as
`decomposeParID`. Do not accidentally run a stale binary with new source.

Scotch availability is installation-dependent: a dictionary may parse while
the installed decomposition library is only a dummy. Treat that as an
environment limitation, not permission to independently partition sub-meshes.

## Build interface

```bash
# Full project build, with the chosen OpenFOAM environment loaded
./src/Allwmake -j 4

# Targeted rebuilds when the affected dependencies are already built
wmake libso src/libSrc/fuelCellSystems
wmake src/appSrc
wmake src/tools/decomposeParID
```

`src/Allwmake` builds libraries, application and tools. Library order is defined
in `src/libSrc/Allwmake`; use it rather than guessing dependencies. Project
drivers explicitly return a failed component's status and stop before later
components. The v2606 argument parser also enables errexit by default. Project
component failures remain fatal even when native keep-going mode is enabled.
Native wmake recursion and logging options retain their upstream behavior;
for a logged build, prefer an external Bash pipeline with pipefail enabled.
Inspect logs and verify expected artifacts as well as the return code.

`fuelCellSystem` declares its project-library link dependencies in
`Make/options`. Build those earlier libraries before a targeted rebuild;
focused clients should not need to reproduce the solver's full link list.

For isolated builds, set task-specific `FOAM_USER_APPBIN` and `FOAM_USER_LIBBIN`
to a disposable directory before building, and add those locations to the
executable/library search paths for tests. Do not reuse generated platform
objects across incompatible OpenFOAM versions. Do not edit `lnInclude` or
generated object/dependency files.

After source renames, regenerate affected lnInclude directories with
`wmakeLnInclude -u <library-directory>` and rebuild affected libraries. This
replaces generated links rather than retaining obsolete case-only aliases.
If an existing build's dependency cache still references deleted header paths,
use `wclean libso <library-directory>` before rebuilding to regenerate its
objects/dependencies. This is build cleanup, not tutorial-results cleanup.
Run `python3 tests/check_case_paths.py` to check both repository paths and the
case-folded basenames flattened into each library's include directory. This is
a naming-portability check, not proof that OpenFOAM itself runs natively on Windows.

## CLI and Make interfaces

| Entry point | Inputs / result |
| --- | --- |
| `make -C run list` | Discover current case Makefiles; do not hard-code the case inventory |
| `make -C run mesh CASE=SOFC` | Prepare one serial case |
| `make -C run parallel CASE=SOFC` | Prepare mesh and coupled partitions |
| Case `make mesh`, `make meshForce` | Cached preparation or forced regeneration |
| Case `make importMesh UNV=/absolute/path/mesh.unv` | Import and prepare a Salome mesh |
| Case `make parallel PARTITION_ARGS=--force` | Force coupled repartitioning |
| Case `make srun`, `make run` | Serial or MPI solver launch |
| Case `make reconstruct`, `make view` | Main plus named-region reconstruction / VTK export |

`prepare_case.py --case CASE [--mesh block|existing|unv] [--unv FILE] [--force]`
and `partition_case.py --case CASE [--force]` are the shared CLI interfaces.
Python 3.8+ and the selected OpenFOAM tools are required. The partition helper
expects a prepared serial case. Each tutorial bundles these helpers in `tools/`
and owns its complete Makefile. Copy the whole case to work elsewhere without
setting `RUN_TOOLS`; an explicit tools override remains available for developers.
Simple shell scripts have been removed: use
`make preprocessing` for an existing main mesh, `make parallel` for partitioning,
and `make clean` (or `clear`) for explicit cleanup. Case Makefiles preserve
separate main mesh and named-region operations without including shared recipes.
Plain `make` displays help. Cleanup preserves templates and recovery backups,
but deletes solver results; do not invoke it on populated user cases for tests.

Preparation stages output in `.mesh-stage-*`, validates it and installs meshes
and initial fields with `.mesh-backups/` recovery data. It uses separate
physical/electronic/ionic split passes because those regions overlap. It does
not delete old result times; those results become invalid after a mesh change.

Partitioning stages in `.partition-stage-*` and backs up replaced outputs in
`.partition-backups/`. Logs are `log.mesh` and `log.partition`. Cache signatures
include helper code; comment-only helper edits can therefore invalidate caches.
Changing main decomposition settings should invalidate partitioning, not
serial meshing. Do not remove caches or backups unless the task calls for it.

## Coupled decomposition sequence

1. Stock `decomposePar -cellDist` partitions only the main mesh using its configured
   method and `numberOfSubdomains`.
2. `decomposeParID -allRegions -fromParent` inherits main processor IDs through
   serial sub-mesh cell maps and writes `cellID` lists.
3. Sub-meshes use generated manual decomposition dictionaries with the same count.
4. The helper constructs processor-local region maps from the serial region
   maps and native processor addressing, validates co-location/orientation, then
   installs results without reordering the decomposed meshes or fields.

`decomposeParID -fromParent` requires `-allRegions`, excludes coordinate mode,
and needs the main mesh's existing `cellDecomposition`. Running it alone does not
complete solver-ready processor-local addressing. Use `make parallel` for the
full workflow. `NPROCS`, if supplied, must agree with the main dictionary;
legacy geometric `nx/ny` is not the new partition authority.

The shared parser expects ASCII label lists; do not claim binary addressing
support. Empty regions on a rank are legitimate and must survive validation.

`-allRegions` selects named regions but does not include the default main in
these workflows. Preserve the separate main calls in `make reconstruct` and
`make view`. To explicitly reconstruct time zero, OpenFOAM may also require
`-withZero`; an ordinary reconstruction reporting no nonzero times is not
evidence of a field-processing failure.

## Verification proportional to the change

OpenFOAM regression entry points share `tests/case_tools.py` for disposable
copies, command execution, scalar/addressing reads, feed checks and summaries.
Import this module directly rather than importing one test runner from another.
The module is internal test support; keep the documented CLI entry points and
test-specific numerical assertions in their owning scripts. For support-only
changes, check syntax/imports and fixture behavior without starting OpenFOAM;
actual solver regressions require matching freshly built binaries.

Build-driver changes can be checked without invoking a compiler:

```bash
python3 -B -m unittest discover -s tests/build -p 'test_*.py' -v
```

These fixtures replace wmake commands and the argument parser in a temporary
tree. They check dependency order, paths containing spaces and each component's
failure status, with and without errexit. They do not establish build success.

For documentation-only edits, validate skill frontmatter, reference links and
named source/interface paths; no simulation is required.

### Case file headers

Prepare case inputs in native OpenFOAM format: use `FoamFile` metadata,
four-space indentation, aligned keyword values, separate lines for dictionary
braces and readable lists. Expand nested dictionaries and patch conditions
instead of compressing them onto one line. Use native field classes,
dimensions and boundary dictionaries; preserve the model's expected input
units. Apply the same layout to inputs written by test scripts and to
configuration examples in documentation.

Maintained case dictionaries and field templates under `0.orig`, `constant`
and `system` use the compact openFuelCell2 banner, including the openFuelCell
origin, OpenFOAM basis, 2026 Forschungszentrum Jülich GmbH copyright and
`SPDX-License-Identifier: GPL-3.0-or-later`. Retain explicit third-party notices
where present. Workflow scripts use the same text in hash comments, after any
shebang and Python encoding declaration. Do not change the `FoamFile` metadata,
field values, model settings or script behavior when editing banners.

The shared and bundled `prepare_case.py` helpers define `FOAM_FILE_BANNER`.
Their corresponding partition helpers use it when writing label lists and
manual decomposition dictionaries. Native OpenFOAM utilities own the headers
of their generated mesh/field files. Do not rewrite existing meshes, solver
outputs, recovery copies or editor files to update template banners.

Check template/script headers and generated dictionary/list writers with:

```bash
python3 run/tools/tests/test_case_headers.py -v
```

Header edits affect the existing preparation fingerprints. A subsequent
preparation can therefore rebuild meshes/partitions and restore working `0`
from `0.orig`; perform verification on disposable copies.

### Script and solver checks

For independent surface electrochemistry, use the existing `openFuelCell`
executable and newly rebuilt `libfuelCellSystem`. Build the focused checks with
`wmake tests/surfaceReaction` and `wmake tests/surfaceReaction/fields`, then run
`Test-surfaceReaction` and
`python3 -B tests/surfaceReaction/run_surface.py --output NEW_DIRECTORY --mpi`.
The suite uses disposable SOFC_surface copies and separates signed algebraic
closure, actual native boundary flux checks, full solver startup and distributed
face mapping. See its README for restrictions and output interpretation.

For PEM surface reactions also run
`python3 -B tests/surfaceReaction/run_pem.py --output NEW_DIRECTORY --mpi`.
Rebuild `tests/surfaceReaction/fields` after source/interface changes; it selects
the configured surface type at runtime. The PEM suite uses physical Euler time
for directly measurable membrane inventory, initially absent liquid, sealed
water boundaries, dry/wet hydration variants, restart and cross-rank current
columns. It checks phase fluxes before the final boundary refresh, not just
the requested targets. Old volume-mode dissolved-water regressions remain
separate; do not apply the surface membrane discretization to the legacy model.

For C++ documentation or formatting changes, follow
[the source-style checks](../../../tests/style/README.md). Run
`python3 tests/style/check_sources.py` and the style unit tests, and compare
against a snapshot of the pre-edit working tree. Use the repository formatter
wrapper with its pinned optional developer tools; clang-format alone does not
produce the complete OpenFOAM layout. Review added control braces and rebuild
affected libraries, the solver and utilities. Formatting must not change
equations, dictionary keys, mapping conventions or runtime model names.

For Python helper edits, syntax-check without populating the case tree:

```bash
python3 -c 'import ast, pathlib; [ast.parse(p.read_text(), filename=str(p)) for p in pathlib.Path("run").rglob("*.py")]'
python3 run/tools/prepare_case.py --help
python3 run/tools/partition_case.py --help
```

For case Makefile changes, run `python3 run/tools/tests/test_case_make.py -v`.
It dry-runs every tutorial and exercises help, parameter forwarding, solver
failure propagation, copied-case local tools and guarded cleanup in disposable directories. The cleanup
test models OpenFOAM's unset optional locals. Set `OPENFOAM_CLEAN_TEST_DIR` to an
installation's `WM_PROJECT_DIR` to exercise its real CleanFunctions on the same
disposable fixture. This does not replace an actual mesh/solver check.

For mesh/partition changes, copy a relevant tutorial into `mktemp -d`, retaining
its configuration and `0.orig` but excluding generated meshes, processor output
and result times. Include its Makefile and local `tools/`; no external tools
override should be needed. Verify first preparation,
cache reuse, forced regeneration and failure preservation as applicable. Use
`checkMesh` on main mesh and affected sub-meshes. Test a small rank count, both simple
and a supported graph method when relevant, local maps including face signs,
and a short MPI startup. Reconstruction should include main mesh and sub-meshes.
Do not use broad cleanup scripts on the user's populated tutorial.

For solver/kinetic changes, rebuild affected components and run matched
disposable baseline/new cases. Keep mesh, boundary conditions, initial fields,
time-step controls and stop criteria identical except for the requested change.
Capture voltage and `ibar` versus time/iteration, actual reaction integrals,
charge mismatch, residuals, species bounds, temperature extrema, iterations and
wall time. Restart consistency and shared-reaction ordering/repeated correction
checks are important when those interfaces change. Time step is not equivalent
to physical time under local time stepping.

For coupling-count, current-control or reaction-filename changes, run
`python3 tests/configuration/run_configuration.py --output NEW_DIRECTORY --steps 3`
with the supported environment and newly built artifacts. It checks the main
`fvSolution` coupling count, main electric controls, optional unused solid files,
required sub-mesh settings, native chemistry
selection and migration diagnostics on disposable SOFC/SOFC_CO_H2 copies.
See `tests/configuration/README.md` for scope; short completion is not convergence.

For Nernst pressure or dictionary changes, run
`python3 tests/nernst/run_pressure.py --output NEW_DIRECTORY` with v2606 and
freshly built project artifacts. It checks standard without pRef and fixedValue
with its required model-local pRef, comparing first uniform-state potentials
at two pressures. Both air shifts must match the pressure correction once;
equimolar fuel pressure factors must cancel. It also changes the reference
pressure, checks an unchanged pressure/reference ratio and rejects invalid
references. See `tests/nernst/README.md` for scope and precision limits.

For X inputs or utilization inlets, run
`python3 -B tests/inlets/run_inlets.py --output NEW_DIRECTORY`.
The suite checks actual written Y inputs, mixed-basis consistency, existing-Y
precedence, input-precision-aware control histories, reactant supply,
restart and four-species native-chemistry Y/X equivalence.
Load the derived patch library through
controlDict `libs` for stock utilities reading custom U boundary types.
See `tests/inlets/README.md` for conversion scope and units.

The shipped combined-feature tutorial is `run/SOFC_X`. Verify that exact
configuration with `python3 tests/inlets/run_feature_case.py --output NEW_DIRECTORY --mpi`.
It prepares disposable copies and defaults to ten steps. This is the MPI
integration entry point, covering processor-local conversion, both feeds,
species bounds/closure and internal-face DGM correction-sum conservation after
main-mesh-based decomposition. Use `--steps 3` for a short regression; see
`tests/README.md` and `tests/VALIDATION.md` for commands and current evidence.

Case Make recipes use Bash with `-eu -o pipefail`, including serial and MPI
solver pipelines through `tee`. Verify failure propagation when changing those
recipes, inspect fatal errors and confirm the solver's final `End`. Still report
a one-step test as startup only.

OpenFOAM-v2606 CleanFunctions reads uninitialized optional `local region`
variables and is not compatible with `set -u`. The cleanup recipe sources and
calls it in a subshell with nounset disabled; errexit/pipefail remain enabled,
and the project's subsequent cleanup commands retain nounset. Do not fix this
by changing the installed OpenFOAM files or weakening all Make recipes.

Existing evidence is in `run/tools/VALIDATION.md`. Re-read its scope and version
before citing results; legacy algorithms and current native main-mesh partitioning
are not equivalent. Record new evidence with version, command, case inputs,
rank count, duration and limitations. Update documentation with changed keys or
contracts, without rewriting unrelated historical results.

## Battery verification

Build with the supported environment, then run the production particle kernel
and the copied-case integration suite:

```bash
wmake tests/battery
Test-batteryParticle
python3 -B tests/battery/run_battery.py --output /tmp/ofc-battery --steps 240 --mpi
```

The [battery guide](../../../tests/battery/README.md) defines the checks and
limits. Cases use illustrative inputs. Separate analytic-kernel agreement,
charge/lithium conservation, restart/MPI equivalence and calibration. A passed
suite does not establish agreement with an independent complete DFN solution.

For multi-ion transport and the dilute battery branch:

```bash
wmake tests/ionTransport
python3 -B tests/ionTransport/run_ions.py --output /tmp/ofc-ions
python3 -B tests/battery/run_battery.py --output /tmp/ofc-np-battery --case LIB_NP --steps 240 --mpi
```

The [ion guide](../../../tests/ionTransport/README.md) defines analytic
migration/junction/diffusion and multi-ion inventory checks. The NP battery
runner also checks native concentration and oriented-flux reconstruction.

For simple serial profiles and process timings, use
`python3 -B tests/battery/run_simple.py --output NEW_DIRECTORY`.
It prepares both original battery cases and a dilute binary reference, preserves
full case outputs, and separates solver wall time from mesh/postprocessing cost.
The [battery guide](../../../tests/battery/README.md#simple-profiles-and-report)
defines the fixed profile, matching convention and gnuplot export command.
