# openFuelCell2 tutorial workflow

## Available cases

| Application | Case directory |
| --- | --- |
| Conjugate heat transfer | `CHT/openFuelCell`, `CHT/chtMultiRegionSimpleFoam` |
| Low-temperature PEM electrolyzer / fuel cell | `PEMEC` / `PEMFC` |
| High-temperature PEM electrolyzer / fuel cell | `HTPEMEC` / `HTPEMFC` |
| Hydrogen pump | `hydrogenPump` |
| Solid oxide fuel cell / electrolyzer | `SOFC` / `SOEC` |
| Surface-reaction SOFC without potential equations | [SOFC_surface](SOFC_surface/README.md) |
| Two-phase PEM surface reactions and membrane water | [PEMFC_surface](PEMFC_surface/README.md) |
| SOFC with mole-fraction inputs, utilization inlets and DGM | [SOFC_X](SOFC_X/README.md) |
| Multi-pathway SOFC with native chemistry | [SOFC_CO_H2](SOFC_CO_H2/README.md) |
| Isothermal lithium-ion battery | [LIB_DFN](LIB_DFN/README.md) |
| Isothermal battery with Nernst-Planck ions | [LIB_NP](LIB_NP/README.md) |

The instructions below describe the current case-local Makefiles and Python
helpers. Paths are relative to the selected case unless stated otherwise.
`<region>` means a declared sub-mesh, for example `fuel`, `air`,
`electrolyte`, `interconnect`, `phiEA`, `phiEC` or `phiI` in SOFC.
`<time>` means an OpenFOAM output directory.

The main mesh is the default mesh under `constant/polyMesh`. Each named
sub-mesh is stored under `constant/<region>/polyMesh` and carries its regional
fields and models.

## 1. Prepare the environment and case directory

Use the supported OpenFOAM-v2606 environment and build this project before
preparing a case. Do not mix executables or libraries from different OpenFOAM
installations. The workflow requires Bash, Make, Python 3.8+ and OpenFOAM tools.
Parallel execution additionally requires MPI; plotting requires gnuplot.
SALOME and ParaView are optional, for geometry generation and visualization.

Check the selected environment and executable paths:

```bash
printf '%s\n' "$WM_PROJECT_VERSION" "$WM_OPTIONS" "$WM_PROJECT_DIR"
command -v openFuelCell topoSet decomposeParID decomposePar
# From the repository root, if the project has not yet been built:
./src/Allwmake -j 4
```

The project's custom `topoSet` must precede the stock utility on PATH.
`decomposeParID` must also come from this project. The CHT comparison case
`CHT/chtMultiRegionSimpleFoam` uses the native `chtMultiRegionSimpleFoam` solver;
the other case Makefiles default to `openFuelCell`.

Prepare or retain the following case structure:

| File or directory | What the user prepares |
| --- | --- |
| `Makefile` | The complete case-local command definitions. Copy it with the case. |
| `tools/prepare_case.py`, `tools/partition_case.py` | Bundled preparation and partition algorithms; copy the whole `tools/` directory. |
| `0.orig/` | Maintained initial-field and boundary-condition templates, including main fields and `0.orig/<region>/` fields. This is an input, not a generated backup. |
| `constant/` | Main region declarations, regional material/model dictionaries and any referenced data files. |
| `system/` | Mesh dictionaries, solver controls, discretization and linear-solver settings. |
| `ResidualPlot` | Optional case-specific gnuplot script, needed only for `make plot`. |
| `salomeMesh.py` | Needed only for `make salomeMesh`; retain any geometry-script dependencies as well. |

Copy the entire case, including its Makefile and local tools, to create a new
working case. No shared Makefile include or `RUN_TOOLS` setting is needed.
`RUN_TOOLS` remains an optional developer override.

Inside a case, plain `make` or `make help` displays commands without modifying
it. The optional dispatcher in `run/` supports the same workflow:

```bash
# From run/:
make list
make mesh CASE=SOFC
make srun CASE=SOFC
# Other examples:
make mesh CASE=CHT/openFuelCell
# Mesh preparation only, for every available tutorial:
make mesh-all
```

For a normal blockMesh-based case, the minimal command sequences inside the
case directory are:

```bash
# Serial:
make mesh
make srun

# Alternatively, parallel (edit system/decomposeParDict first):
make parallel
make run
make reconstruct
make view
```

`make srun` and `make run` only launch the solver: they do not prepare meshes
or partitions, restore initial fields, or clean previous results.

## 2. Prepare the inputs for mesh generation and region splitting

### Choose the main-mesh source

All three mesh routes require `constant/regionProperties`, `0.orig/` and the
applicable splitting dictionaries described below.

| Command | Additional input files | Operation |
| --- | --- | --- |
| `make mesh` | `system/blockMeshDict`, plus any files it includes | Generate the main mesh with blockMesh, renumber it, then prepare sub-meshes and fields. |
| `make preprocessing` | An existing `constant/polyMesh/`, including material `cellZones` used by the splitting dictionaries | Reuse the main mesh without blockMesh or renumbering; regenerate sub-meshes and initial fields. |
| `make importMesh UNV=/absolute/path/mesh.unv` | The specified UNV file, with suitable named groups for material zones and boundaries | Import with ideasUnvToFoam, renumber, then prepare sub-meshes and fields. |
| `make salomeMesh` | `salomeMesh.py`, its dependencies, and an available `salome` executable | Generate `salome.unv`, then follow the UNV import route. |

A reusable main `polyMesh` contains `points`, `faces`, `owner`,
`neighbour` and `boundary`, plus the material `cellZones` required by the case.
Geometry alone is insufficient if its zone or patch names do not match the
case dictionaries.

### Prepare the region and splitting dictionaries

| Input | Purpose and consistency requirements |
| --- | --- |
| `constant/regionProperties` | Declares sub-mesh names under `regions`. Directory names in `constant`, `system` and `0.orig` must match these declarations. |
| `system/controlDict.mesh` | Utility-stage control dictionary. Recommended for mesh preparation and required by the current partition helper. It replaces `controlDict` only inside staging. |
| `system/controlDict` | Active run controls; also used during mesh staging if `controlDict.mesh` is absent. An existing file is preserved. |
| `system/controlDict.run` | Fallback copied to `system/controlDict` only when the latter is absent. In that situation provide `controlDict.mesh` for the mesh utilities as well. Editing this template does not update an existing active `controlDict`. |
| `system/topoSetDict.zoneToSet` | Fuel-cell route: creates material cellSets from main cellZones. Every referenced zone must exist in the main mesh. |
| `system/topoSetDict.afei` | Fuel-cell route: groups material sets into fluid and solid sub-meshes. Its presence selects the three-pass splitting workflow. |
| `system/topoSetDict.phiE` | Fuel-cell route: groups material sets into electronic conducting regions. |
| `system/topoSetDict.phiI` | Fuel-cell route: groups material sets into ionic conducting regions. |
| `system/<region>/topoSetDict` | Required where local catalyst/material zones must be rebuilt in a sub-mesh. Referenced master sets and resulting local zone names must match the physics dictionaries. |
| `0.orig/` and `0.orig/<region>/` | Initial fields and boundary conditions copied to working `0/`. Patch names/types must match the resulting main mesh and sub-mesh `polyMesh/boundary` files. |

For the fuel-cell route, prepare all four root `topoSetDict.*` files together.
For the simpler CHT route without `topoSetDict.afei`, the helper directly runs
`splitMeshRegions -cellZonesOnly -overwrite`: main cellZone names must already
correspond to the declared sub-meshes. Use the selected tutorial's actual
dictionaries as the template rather than mixing CHT and fuel-cell layouts.

Material zones, computational regions and patches are different names with
different roles. For example, SOFC main material zones such as `achannel`,
`anode`, `ampl` and `acl` are grouped into the `fuel` fluid region. Local
catalyst zones referenced by electrochemistry must also exist in the resulting
sub-mesh. Changing geometry therefore requires checking zone selections,
region declarations, reaction/conductivity/diffusion zone names and field
boundary names together.

The helper performs physical, electronic and ionic splits separately because
these meshes overlap. It restores main material zones, builds sub-mesh-local
zones and generates addressing files automatically. Meshes are installed under
`constant/`. The preparation workflow does not invoke `createPatch`.

### Generated files, checks and cache behavior

Successful preparation installs:

| Generated output | Use |
| --- | --- |
| `constant/polyMesh/` | Main thermal mesh and material zones. |
| `constant/<region>/polyMesh/` | Declared sub-meshes, local zones and generated `*RegionAddressing` maps. |
| `0/`, `0/<region>/` | Working initial fields copied afresh from `0.orig`; not solver results. |
| `log.mesh` | Commands and diagnostics from the preparation stage. |
| `.mesh-prepared.json` | Input fingerprint for skipping unchanged preparation. |
| `.mesh-backups/<timestamp>/` | Replaced meshes and working initial fields, when previous outputs existed. |

Preparation runs in an isolated staging directory before installing outputs.
A generation/splitting failure leaves the existing prepared meshes in place.
The readiness check verifies required files, not mesh quality. Check the main mesh
and relevant sub-meshes explicitly, for example:

```bash
checkMesh -constant
checkMesh -constant -region fuel
checkMesh -constant -region phiI
```

Unchanged inputs and existing outputs reuse the cache. Force preparation with
`make meshForce` or `make mesh MESH_ARGS=--force`. The fingerprint includes
templates, most dictionaries, helper code and the mesh-source mode; even some
non-geometric edits can invalidate it. The active `system/controlDict` and
decomposition dictionaries are excluded. A real preparation restores `0` from
`0.orig`, so preserve any deliberate edits to working initial fields first.

Old solver times and processor directories are not deleted by mesh preparation.
They are incompatible after a mesh change: use a fresh case for a new mesh and
rebuild partitions before MPI execution. Do not restart from old-mesh results.

## 3. Prepare physical models, numerical settings and initial fields

Mesh preparation does not establish that the physical configuration is complete.
Before solver launch, review these inputs for the chosen models:

| Input files | What to prepare |
| --- | --- |
| `system/controlDict` | Start/restart selection, end time, time step, output controls and required `libs`. The Makefile's `SOLVER` variable selects the executable; changing `application` alone does not change the Make command. |
| `system/fvSchemes`, `system/fvSolution` | Main thermal discretization, linear solvers and algorithm settings. The top-level `nCouplingIter` in `fvSolution` sets electric coupling iterations per step (default 3, minimum 1; read once at startup). |
| `system/<region>/fvSchemes`, `system/<region>/fvSolution` | Numerical settings for each sub-mesh and its active equations. |
| `0.orig/T`, `0.orig/k` | Required main temperature and thermal-conductivity fields for openFuelCell, including their boundary conditions. The current solver reads both at startup; do not omit `k` merely because regional material data are also provided. |
| `0.orig/<fluid>/` | Fluid fields required by the selected formulation: for example `U`, `T`, `p`, `p_rgh` and species fields in SOFC. Multiphase models also require their phase fields and phase fractions. |
| `0.orig/<solid>/` | Solid fields required by the selected case/thermo, including temperature. |
| `0.orig/<electric>/phi` | Initial potential and electric boundary conditions. Supply additional dissolved-model fields, such as `lambda`, when required by that model. |
| `constant/<fluid>/regionProperties` | Fluid system type, phases and regional model settings. |
| `constant/<fluid>/thermophysicalProperties` | Thermo model, species, inert species, state equation and material data. Retain any externally referenced thermo/mechanism files. |
| `constant/<fluid>/turbulenceProperties` | Selected turbulence/laminar settings in the shipped cases; supply any fields required by the selected turbulence model. |
| `constant/<fluid>/diffusivityModel` | Diffusion models and zone-specific parameters, including DGM settings. |
| `constant/<fluid>/porousZones` | Porous flow/material parameters where porous zones are used; zone names must exist in that fluid mesh. |
| `constant/<solid>/thermophysicalProperties` | Solid density, heat capacity and thermal transport data. |
| `constant/<electric>/regionProperties` | Conductivity `sigma` and applicable dissolved-model settings, with valid local zone names. |
| `constant/g` | Gravity field read at openFuelCell startup, including when gravity is set to zero. |
| `constant/cellProperties` | Main cell properties; optional for volume mode, required for the `surfaceElectroChemistry` settings in surface mode. MPI partition settings are read from `system/decomposeParDict`. |
| Other selected-model dictionaries | Retain additional multiphase, radiation, source or transport inputs used by the chosen tutorial. The list above is not a universal replacement for model-specific requirements. |

All tutorials run 240 steps from time zero and write fields every 120 steps
using `writeControl timeStep` and `writeInterval 120`. The existing `deltaT`
is retained: `endTime` is 0.24 for the electrochemical cases (`deltaT 0.001`)
and 240 for both CHT and battery cases (`deltaT 1`). For steady/LTS cases, these time
labels are iteration coordinates.

Non-CHT fuel-cell/electrolyzer tutorials use PBiCGStab for the main temperature equation in
`system/fvSolution`, with tolerance 1e-10, relative tolerance 0 and a maximum
of 200 linear iterations. PEMFC_surface uses DILU preconditioning; the other
cases use a GAMG preconditioner with DILU smoothing.
PEMFC, PEMEC, HTPEMEC, hydrogenPump, SOEC, SOFC, SOFC_CO_H2, SOFC_X and
SOFC_surface set main-mesh `T` relaxation 1. It enforces diagonal dominance
without under-relaxing and keeps the steady solution. Without it, GAMG fails
on the steady `limitedLinear` matrix (PEMEC and hydrogenPump stop), and the
SOFC thermal iteration oscillates because `dQdotdT` keeps only the entropy
term. Factors below 1 nearly freeze the global thermal mode.
SOEC also oscillates with relaxation 1 and additionally sets the top-level
`thermalSecant true` (default `false`). It adds the stabilizing part of a
per-cell secant estimate of the heat-source derivative, anchored at the
current temperature, and holds it where `T` changed by no more than
`thermalSecantMinDeltaT` (default 0.1 K).
The fuel-cell/electrolyzer cases set
`nCouplingIter 12`; volume electrochemistry re-solves the electric regions after
the first flow/species correction. Surface models still run once per outer
step without potential equations. The native CHT solver does not use this key.
Volume SOFC retains electrode overpotential relaxation 0.9.
The GAMG preconditioner tolerance is 1e-12 with relative tolerance 0.
These settings apply to the main T equation only;
sub-mesh equations retain their case-specific controls. CHT tutorials retain
their separate thermal solver settings.

LIB_DFN uses a prescribed temperature and skips the main thermal solve. It
retains the shared main T/k inputs. Its `battery` subdictionary in
`constant/cellProperties` configures the two electrodes and particle diffusion;
the electrolyte's `regionProperties` configures salt transport. Initial fields
include every radial `csN` field as well as ce and both potentials. Global Euler
time stepping, `adjustTimeStep no`, `nCouplingIter 100` and
`batteryTolerance 1e-9` are supplied. See the
[battery case guide](LIB_DFN/README.md) for units, current signs and restart.

LIB_NP selects `nernstPlanckElectrolyte` for the salt sub-mesh. Supply native
`c.<ion>` inputs, ion valences/diffusivities, a dependent counter-ion and the
conservative `div(ionMigration,c)` scheme. Conductivity follows the ion data;
no independent kappa or transference number is supplied. The dilute example
uses `nCouplingIter 1000` as a fixed cap. Its complete inputs, potential
reference and boundary/flux conventions are in [LIB_NP](LIB_NP/README.md).

The thermal equation uses native SuSp to keep stabilising heat-source
derivatives implicit, anchored at the source-evaluation temperature. Read the
[validation record](../tests/VALIDATION.md) for measured temperature drift and
nonlinear current balance; a completed linear solve alone does not establish
coupled steady-state convergence.

### Electric coupling stability

Increasing `nCouplingIter` can improve the stability of volume electrochemical
coupling when potentials, reaction currents or coupled temperatures oscillate.
Set it at the top level of the main `system/fvSolution`, for example:

```foam
nCouplingIter 24;
```

Increase the count gradually, for example from 12 to 24 and then 36, and
compare actual integrated reaction currents, collector voltage and late
temperature changes. The appropriate count depends on the case. The solver
reads this setting once at startup, so restart after changing it. Additional
corrections re-solve only electric regions after the first flow/species solve,
increasing the computational cost per outer step.

This can improve electric/heat-source coupling without temperature
under-relaxation. Check inlet reactant supply and temperature linear-solver
convergence separately; more electric corrections do not resolve those issues.
Agreement of the printed galvanostatic `ibar` with its target alone does not
establish nonlinear convergence. This setting does not iterate the independent
surface-reaction models and is not used by the native CHT solver.

Phase-qualified models use corresponding filenames, for example
`thermophysicalProperties.air`, `diffusivityModel.air` and
`electroChemicalProperties.air`. Field names may likewise be `U.air`,
`T.air`, `O2.air` and `alpha.air`. Preserve the selected case's naming convention;
do not blindly remove phase suffixes.

Local settings belong in
`constant/<region>/regionProperties`. A sub-mesh file can be omitted only when that
region needs no additional settings, for example a solid without overrides;
required fluid phase definitions and electric conductivity settings cannot be
omitted.

### Current/voltage control and reactions

[SOFC_surface](SOFC_surface/README.md) uses an independent face-reaction module
in the same `openFuelCell` executable. Its main
`surfaceElectroChemistry` in `constant/cellProperties` selects the module and
`surfaceControls/<cell>` in `constant/regionProperties` sets current or voltage.
It requires no electric sub-meshes or volume electrochemical dictionaries.
The collector controls and reaction files below describe the volume mode.

Configure collector control in the main mesh's `constant/regionProperties`, not
in a sub-mesh file:

```foam
electricControls
{
    phiEC
    {
        mode galvanostatic;
        patchName interconnect0;
        ibar constant 8000;
        maxPhiStep 0.2;
    }
}
```

Use `mode potentiostatic` with `voltage` for voltage control. Both `ibar` and
`voltage` support OpenFOAM Function1 syntax. The collector region and patch must
exist in the prepared electric mesh. Omit a control entry to use the supplied
boundary conditions.

| Reaction input | When it is needed |
| --- | --- |
| `constant/<fluid>/electroChemicalProperties[.<phase>]` | Electrochemical reactions. Keep `combustionModel electroChemicalReaction;` here; check species stoichiometry, catalyst zones and coupled electronic/ionic region names. |
| `constant/<fluid>/combustionProperties[.<phase>]` | Ordinary native OpenFOAM chemical reactions, not electrochemical model selection. |
| `chemistryProperties`, mechanism/thermo data and model-specific coefficients in the fluid directory | Required by the chosen native chemistry/combustion model. SOFC_CO_H2 provides `reactions`, `thermo` and `zoneCombustionProperties` as a concrete configuration. |

Electrochemistry and ordinary chemistry can operate together; see
[SOFC_CO_H2](SOFC_CO_H2/README.md). Restart the solver after
model/configuration changes.

### Optional composition and inlet inputs

For ready-configured inputs, see [SOFC_X](SOFC_X/README.md).
Detailed syntax and supported boundary types are documented in the
[composition and inlet guide](../tests/inlets/README.md).

| Feature | Files to prepare and important constraints |
| --- | --- |
| Mole-fraction input | If a native mass-fraction species field is absent, provide `0.orig/<fluid>/X.<species>` instead, for example `X.H2` or phase-qualified `X.O2.air`. Supply a consistent complete composition and valid thermo molecular weights. An existing native mass field, such as `H2`, takes precedence. |
| Utilization-based inlet | Set `type utilizationInletVelocity` in the relevant velocity inlet patch. Supply the reactant species, utilization, electron number and either the supported electric-region link or an explicit current function, as described in the guide. |
| Custom inlet library | Add `libs ("libfuelCellEulerianFvPatchFields.so");` to active `system/controlDict` and to utility-stage controls that read these fields, including `system/controlDict.mesh`. Native decomposition/reconstruction/export tools need to recognize the boundary type too. |
| Dusty-gas diffusion | Select/configure dustyGas in existing `diffusivityModel[.<phase>]`. The default formulation is `general`; explicitly select `wilke` for its scalar approximation. Match local porous-zone names and provide the required pore/transport parameters. |

`make mesh` only copies the X inputs. X-to-Y conversion occurs at solver
startup, with generated missing native mass-fraction fields written into the
working time directory; the case must be writable. Existing working or restart
Y fields remain authoritative. Editing X templates does not override an
already-written Y field. Do not assume that general DGM supports every
multiphase formulation; consult the feature case and its documented scope.

## 4. Prepare the files for parallel execution

`make parallel` (alias `make decompose`) first invokes `make mesh`, then
partitions the prepared serial case. Prepare these inputs:

| Input | Requirement |
| --- | --- |
| `system/decomposeParDict` | Main method and `numberOfSubdomains >= 2`. For `simple`, the product of `simpleCoeffs/n` must equal that count. |
| `system/controlDict.mesh` | Required utility-stage control file for the current partition helper, including libraries needed for custom boundary conditions. |
| `constant/polyMesh/` and `constant/<region>/polyMesh/` | Compatible prepared serial main mesh and sub-meshes. |
| Sub-mesh `cellRegionAddressing`, `faceRegionAddressing`, `pointRegionAddressing` and `boundaryRegionAddressing` | Serial sub-mesh-to-main maps generated during preparation. Keep all four, in ASCII label-list format. |
| `0/` and `0/<region>/` | Complete working initial fields to decompose. |
| Physical/numerical dictionaries from step 3 | Must remain available when native utilities read fields and when the parallel solver starts. |

Configure only the main partition, for example:

```foam
numberOfSubdomains 4;
method simple;
simpleCoeffs
{
    n (4 1 1);
    delta 0.001;
}
```

A working Scotch installation permits `method scotch;` instead; other installed
native methods can be selected here. The helper partitions the main mesh once
with native `decomposePar -cellDist`, then uses
`decomposeParID -allRegions -fromParent` to inherit its processor IDs.
Sub-meshes use automatically generated manual dictionaries. Do not partition
coupled sub-meshes independently: corresponding main mesh and sub-mesh cells must stay
on the same rank.

For blockMesh-based cases:

```bash
make parallel
make run
```

For an imported or already-existing main mesh, explicitly preserve that
source when invoking the mesh prerequisite:

```bash
make importMesh UNV=/absolute/path/mesh.unv
# Or make preprocessing, if constant/polyMesh is already available.
make parallel MESH_ARGS="--mesh existing"
make run
```

Plain `make parallel` defaults to blockMesh preparation; it does not remember
an earlier import choice. Switching mesh-source modes can also invalidate the
preparation cache and restore working `0` from its templates.

The partition stage automatically produces:

| Generated output | Use |
| --- | --- |
| `processorN/constant/polyMesh/` and `processorN/constant/<region>/polyMesh/` | Rank-local main mesh and sub-meshes, native `*ProcAddressing` and solver-local `*RegionAddressing`. Keep both addressing families. |
| `processorN/0/` and `processorN/0/<region>/` | Decomposed initial fields. |
| `constant/cellDecomposition`, main/sub-mesh `cellID` lists | Generated processor assignments; do not prepare them manually. |
| `system/<region>/decomposeParDict` | Generated manual decomposition dictionaries with inherited IDs and matching processor count. |
| `log.partition`, `.partition-prepared.json` | Diagnostics and cache state. |
| `.partition-backups/` | Previous replaced partition outputs and regional dictionaries. |

Cell co-location and face orientation are checked before installation.
`numberOfSubdomains` also determines the MPI rank count in `make run`.
An optional `NPROCS` environment variable, if supplied, must agree with the
main dictionary.

Unchanged inputs reuse the partition cache. Changing the main decomposition
dictionary triggers repartitioning without itself invalidating the mesh cache.
Use `PARTITION_ARGS=--force` to force repartitioning, retaining the appropriate
`MESH_ARGS` for imported meshes. Running `decomposeParID` alone does not create
the complete solver-ready processor-local mapping.

Partition preparation decomposes time `0` only. It is not a command for
repartitioning an existing latest-time restart.

## 5. Launch a fresh calculation or restart

For serial `make srun`, prepare the serial meshes, working fields and all active
dictionaries from steps 2–3. For MPI `make run`, additionally prepare compatible
`processorN` directories from step 4 and ensure the main rank count matches
them. MPI output uses the uncollated file handler.

For a fresh run, ensure `system/controlDict` selects the intended initial time.
For a restart, retain complete `<time>/` and `<time>/<region>/` fields on the
same meshes, or the corresponding `processorN/<time>/` fields for MPI. Set
`startFrom`/`startTime` accordingly. Do not mix serial and decomposed restart
fields or change the processor count without an explicit compatible
reconstruction/repartition workflow. Neither launch command selects a fresh
start on your behalf; `startFrom latestTime` can pick up old results.

Both commands write `log.run` and solver output time directories. Each launch
overwrites `log.run` via tee, so archive earlier logs if needed.
For local time stepping, iteration/time-directory progression is not by itself
physical transient time. Solver completion is also not proof of convergence;
inspect residuals, conservation, reaction/current balance and voltage.

## 6. Prepare residual plotting

```bash
make plot
# Equivalent:
gnuplot ResidualPlot
```

Required inputs are a case-local `ResidualPlot` script and a compatible
`log.run` containing the field/residual names that script extracts.
gnuplot and a suitable display terminal are needed for interactive plotting.
No reconstruction is needed for a parallel log. Not every new case includes a
`ResidualPlot` file; copy and adapt a suitable script, such as SOFC's, before
using this target. The target does not generate a plotting script.

## 7. Prepare reconstruction and visualization

| Command | Required inputs | Generated output |
| --- | --- | --- |
| `make reconstruct` | Compatible `processorN` meshes, native `*ProcAddressing`, written processor time fields, `constant/regionProperties` and required dictionaries/libraries | Reconstructed serial main mesh and named-region meshes and time fields. |
| `make view` | Serial or reconstructed meshes, latest-time fields, region declarations and required dictionaries/libraries | VTK export of the latest selected time. |
| `make viewAll` | The same inputs, with all desired serial time fields available | VTK export across available times. |
| `paraview` | Exported VTK data and an installed ParaView application | Interactive visualization; not part of mesh preparation or solving. |

After a parallel run, use `make reconstruct` before the serial VTK targets.
Reconstruction processes the default main mesh separately, then all named regions
with `-allRegions`. VTK export follows the same pattern. `-allRegions` alone
does not include the default main in this workflow.

The reconstruction target uses native reconstruction utilities and uncollated
processor files. It does not repair missing ranks or incompatible meshes.
To reconstruct time zero explicitly, the native field command may additionally
need `-withZero`; the ordinary Make target does not add it.

## 8. Cleanup, recovery and deciding what to rerun

`make clean` (`make clear` is an alias) is an explicit destructive operation,
not a prerequisite of preparation or solving. Before running it, save any
results that must be retained. Its safety guards require `0.orig/`,
`constant/`, `system/controlDict` and a loaded OpenFOAM environment.

Cleanup removes generated meshes, working `0`, processor outputs, solver time
results, preparation stamps and generated ID lists; OpenFOAM CleanFunctions
also performs its standard log/post-processing cleanup. The Makefile explicitly
removes generated `salome.unv`, so retain an external copy if it is your only
mesh source. It preserves `0.orig`, physical dictionaries and referenced
`thermo` data, local Makefiles/tools and the recovery directories
`.mesh-backups/` and `.partition-backups/`.

Mesh/partition backups are not complete solver-result archives. Restoring an
old mesh alone does not make newer result times compatible with it.

| Change | What to check or rerun |
| --- | --- |
| Main geometry, material zones, splitting dictionaries or region declarations | Prepare meshes again, check boundary/zone names and all affected fields/models, then rebuild partitions. Do not reuse old-mesh result times. |
| `0.orig` initial/boundary templates | Prepare a fresh working `0` and rebuild MPI initial fields; review that preparation may reinstall meshes. A solver launch alone does not copy these templates. |
| Working `0` fields only | Serial launch reads them if time zero is selected. Repartition before a fresh MPI run; existing `processorN/0` is not updated automatically by editing serial `0`. |
| Main `system/decomposeParDict` | Rebuild coupled partitions, then run with the matching count; do not independently edit generated sub-mesh dictionaries. |
| Active `system/controlDict` run duration/output controls | No remeshing is required for this edit alone; launch with the intended start/restart selection. Editing only `controlDict.run` does not change an existing active file. |
| Physics dictionaries, reaction parameters or regional thermal data | Restart with the updated configuration and compatible fields. If preparation is invoked again, its broad fingerprint can trigger rebuilding; do not assume these edits are cache-neutral. |
| Plot script only | Rerun `make plot` against a retained compatible log. |
| Desired VTK time range only | Use `make view` or `make viewAll`; MPI data must first be reconstructed. |

Case-local Makefiles provide the workflow commands. Bundled Python helpers
implement mesh preparation and coupled partitioning; SALOME scripts provide
optional geometry generation.

For a non-CFD check of the case-local command recipes, run from the repository
root:

```bash
python3 run/tools/tests/test_case_make.py -v
python3 run/tools/tests/test_case_headers.py -v
```

Recorded mesh/partition checks and their limitations are documented in
[tools/VALIDATION.md](tools/VALIDATION.md).

## Where can I find more information?

We are happy to provide more information. If you have problems, please send us Emails:

- Contact persons:
  - Shidong Zhang (s.zhang@fz-juelich.de)
    - Main Developer
  - Steffen Hess (s.hess@fz-juelich.de)
    - Main Developer
  - Steven B. Beale (s.beale@fz-juelich.de)
    - Supervisor
