# openFuelCell2 — SOFC_X tutorial

This case derives from [SOFC](../SOFC/README.md) and supplies ready-to-run
configurations for mole-fraction input, utilization-driven inlets and general
dusty-gas transport. It retains the SOFC geometry,
973.15 K initial temperature, nominal 1 bar feeds and electrochemical models.
Transport parameters are illustrative.

## Configured features

| Feature | Configuration |
| --- | --- |
| Fuel composition | `0.orig/fuel/X.H2` = 0.9 and `X.H2O` = 0.1 mole fraction |
| Air composition | `0.orig/air/X.O2` = 0.21 and `X.N2` = 0.79 mole fraction |
| Fuel feed | `0.orig/fuel/U`: H2 utilization 0.8, electron number 2 |
| Air feed | `0.orig/air/U`: O2 utilization 0.25, electron number 4 |
| Collector | Main `constant/regionProperties`: `phiEC`, +8000 A/m2, maximum voltage step 0.2 V |
| Transport | General DGM in fuel `anode/mpl/acl` and air `cathode/mpl/ccl`; channels retain binaryFSG |
| Run controls | 240 steps, deltaT = 0.001, twelve electric coupling iterations, output every 120 steps |
| Parallel layout | Two ranks, main `simple` decomposition `(2 1 1)`, inherited sub-mesh IDs |

Native mass-fraction species files are absent from `0.orig`. Solver startup
converts X into missing working Y fields in `0` (or processor-local `0`),
including the fuel outlet's `inletOutlet` inflow values. Expected generated
mass fractions are approximately H2 = 0.5017722, H2O = 0.4982278,
O2 = 0.2329175 and N2 = 0.7670825. Fuel X = 0.9 is a mole fraction;
it must not be interpreted as a mass fraction Y = 0.9.
Existing working Y fields take precedence on subsequent starts.

Both velocity boundaries read `electricRegion phiEC`, using target current
`ibar * collectorArea`, nominally 0.64 A for this mesh. Each reactant feed uses
the full current (`currentFraction 1`): fuel and oxidant supply the two sides of
the same reaction. If several inlets supply the same reactant, allocate their
current fractions explicitly. A zero `value` seeds initialization; the solver
computes inward velocity when thermo and the electric regions are available.

Thermophysical properties come from each region's native
`thermophysicalProperties`. Porous conductivity uses the existing `porousZones`
settings. The interconnect uses rho = 2700 kg/m3, Cp = 1980 J/(kg K) and
k = 20 W/(m K).

## Environment and case layout

Use OpenFOAM-v2606 with the matching compiler/runtime and project build.
The case-local [Makefile](Makefile) selects `openFuelCell`. Bash,
Make and Python 3.8+ are required; MPI is required for parallel execution.
Check that the project's `decomposeParID` and, where used, custom `topoSet`
are on PATH. Do not mix executables or libraries from different OpenFOAM versions.

Copy the whole case, including `Makefile` and `tools/`, to run it elsewhere.
Plain `make` or `make help` displays commands. All commands below run inside
this case directory. The [tutorial workflow](../README.md) explains
shared interfaces and each stage's inputs/outputs in more detail.

## Files to prepare

### Geometry, controls and templates

| Input | Purpose |
| --- | --- |
| `system/blockMeshDict` | Main geometry, cell counts, material cellZones and external patches for `make mesh`. |
| `constant/regionProperties` | Named sub-meshes and main collector controls in `electricControls/phiEC`. |
| `system/controlDict.mesh` | Utility-stage controls used in staging; required for partition preparation. Include any libraries needed to read custom fields. |
| `system/controlDict` | Active start/restart, duration, time-step and output settings. |
| `system/controlDict.run` | Run-control template used only if active `controlDict` is absent; editing it does not update an existing active file. |
| `system/fvSchemes`, `system/fvSolution` | Main numerical settings for the thermal equation. |
| `system/<region>/fvSchemes`, `system/<region>/fvSolution` | Numerical settings for each declared sub-mesh. |
| `system/decomposeParDict` | Authoritative main partition method and MPI count. |
| `constant/g` | Gravity input; retain the dictionary even when gravity is zero. |
| `system/topoSetDict.zoneToSet` | Converts main material zones into reusable cellSets. |
| `system/topoSetDict.afei`, `system/topoSetDict.phiE`, `system/topoSetDict.phiI` | Physical, electronic and ionic split definitions. |
| `system/<region>/topoSetDict` where supplied | Sub-mesh-local material/catalyst zones used by models. |

The `air`/`fuel` fluid regions, `electrolyte`/`interconnect` solids and
`phiEA`/`phiEC`/`phiI` electric regions overlap where required by their physics.
Preparation handles the three split passes and creates sub-mesh-local zones.

Zone names in material, diffusion, conductivity and reaction dictionaries must
match the prepared meshes. Boundary names in field templates must match
`constant/<region>/polyMesh/boundary`. Do not hand-write the generated
addressing files or sub-mesh manual decomposition dictionaries.

### Initial-field templates

Edit `0.orig` for a new calculation. Preparation copies these inputs into
working `0`; solver launch alone does not copy them.

| Template directory | Supplied fields |
| --- | --- |
| `0.orig/` | `T`, `k` (both read by openFuelCell at startup) |
| `0.orig/air/` | `T`, `U`, `X.N2`, `X.O2`, `p`, `p_rgh` |
| `0.orig/fuel/` | `T`, `U`, `X.H2`, `X.H2O`, `p`, `p_rgh` |
| `0.orig/electrolyte/` | `T`, `p` |
| `0.orig/interconnect/` | `T`, `p` |
| `0.orig/phiEA/` | `phi` |
| `0.orig/phiEC/` | `phi` |
| `0.orig/phiI/` | `lambda`, `phi` |

The X fields contain mole fractions, not mass fractions. Missing working Y
files are generated at solver startup using thermo molecular weights. Existing
native mass-fraction fields take precedence on a restart; editing X does not
override an existing Y field.

### Regional physical-model dictionaries

The following files are supplied under each `constant/<region>/` directory.
Retain the inputs required by the selected region/model when adapting the case.

| Region | Supplied dictionaries/data |
| --- | --- |
| `air` | `diffusivityModel`, `electroChemicalProperties`, `porousZones`, `regionProperties`, `thermophysicalProperties`, `turbulenceProperties` |
| `fuel` | `diffusivityModel`, `electroChemicalProperties`, `porousZones`, `regionProperties`, `thermophysicalProperties`, `turbulenceProperties` |
| `electrolyte` | `regionProperties`, `thermophysicalProperties` |
| `interconnect` | `thermophysicalProperties` |
| `phiEA` | `regionProperties` |
| `phiEC` | `regionProperties` |
| `phiI` | `regionProperties` |

Collector control belongs to the main `constant/regionProperties`; electric
conductivity and applicable dissolved-model parameters belong to each electric
sub-mesh's `regionProperties`. Electrochemistry is defined in the fluid
`electroChemicalProperties` file. Current density is in A/m2 and electric
reaction-volume sources are in A/m3. Restart after changing model settings.

The utilization inlet needs `libfuelCellEulerianFvPatchFields.so`. Ensure
`libs ("libfuelCellEulerianFvPatchFields.so");` is present in the active and
utility-stage control dictionaries used by tools reading the custom velocity
fields, including `system/controlDict.mesh` during decomposition. See the
[composition and inlet guide](../../tests/inlets/README.md) for units and boundary types.

## Run controls

The active `system/controlDict` supplies:

| Entry | Supplied value |
| --- | --- |
| `startFrom` | `startTime` |
| `startTime` | `0` |
| `endTime` | `0.24` |
| `deltaT` | `0.001` |
| `writeControl` | `timeStep` |
| `writeInterval` | `120` |

The top-level `nCouplingIter` in the main `system/fvSolution` is
`12`. It sets the electric coupling iterations per step (default 3, minimum 1)
and is read once at startup.

With `writeControl runTime`, `writeInterval` is a time-label interval; with
`writeControl timeStep`, it is a step count. These controls do not establish
physical transient time when local time stepping is selected.

## Mesh preparation and serial run

```bash
make mesh
# Inspect the main mesh and an example sub-mesh:
checkMesh -constant
checkMesh -constant -region fuel
make srun
```

Preparation generates `constant/polyMesh`, named-region meshes, serial
`*RegionAddressing` and working `0`. Diagnostics are in `log.mesh`.
It stages work before installation and backs up replaced meshes/fields under
`.mesh-backups/`. Check all relevant sub-meshes when changing geometry.
`make srun` launches only the solver; it does not prepare a mesh or clean results.

Unchanged preparation inputs reuse the cache. `make meshForce` forces rebuilding.
Input fingerprints include templates, dictionaries and helper contents,
including their headers. A rebuild restores working `0` from `0.orig`.
Preserve deliberate working-field edits before invoking preparation again.

### Imported or existing main mesh

Use one appropriate mesh route:

```bash
# Or import an existing UNV mesh with matching zone/patch groups:
make importMesh UNV=/absolute/path/mesh.unv

# Or prepare sub-meshes from an existing constant/polyMesh:
make preprocessing
```

For serial operation, follow the selected preparation route with `make srun`.
This case does not include `salomeMesh.py`; direct UNV import does not need SALOME.

## Parallel preparation and run

Configure the main `system/decomposeParDict`. The supplied layout is:

```foam
numberOfSubdomains 2;
method simple;
simpleCoeffs
{
    n (2 1 1);
    delta 0.001;
}
```

The product of `n` must equal `numberOfSubdomains`. A working installed Scotch
library permits `method scotch;` instead. For a blockMesh-based calculation:

```bash
make parallel
make run
```

`make parallel` prepares the serial mesh, partitions only the main mesh and lets
sub-meshes inherit its processor IDs. It validates main/sub-mesh cell co-location
and face orientation before installing `processorN` directories. Do not
independently partition the sub-meshes. Their manual dictionaries, `cellID`
lists and processor-local region maps are generated automatically.

After UNV import or preparation from an existing main mesh, preserve that mesh source:

```bash
make parallel MESH_ARGS="--mesh existing"
make run
```

Plain `make parallel` uses the default blockMesh prerequisite. The explicit
`MESH_ARGS` above prevents regenerating imported geometry. Changing preparation
mode can still rebuild sub-meshes and restore working initial fields.

`make run` launches MPI with the count from the main dictionary and uses
uncollated processor files. It does not decompose fields automatically.
Partition diagnostics are in `log.partition`, replaced outputs are in
`.partition-backups/`, and unchanged inputs reuse the partition cache.
`PARTITION_ARGS=--force` forces repartitioning; retain the correct `MESH_ARGS`
for an imported main mesh. `make decompose` is an alias of `make parallel`.

Partition preparation uses time `0` only; it does not repartition a latest-time
restart. Run serial/MPI comparisons on separate fresh copies.

## Logs and post-processing

Both solver launch targets write `log.run` through tee and overwrite that log
on each launch. Save histories before rerunning if needed.

This case does not ship `ResidualPlot`. `make plot` requires a case-specific
gnuplot script of that name and a compatible `log.run`; prepare the script
before using that optional target.

```bash
# After an MPI run, reconstruct before serial VTK export:
make reconstruct
# Latest time, or all available times:
make view
# make viewAll
paraview
```

For a serial run, omit reconstruction. Reconstruction and VTK export process
the default main mesh separately and named regions with `-allRegions`.
`make reconstruct` needs complete, matching processor meshes, native
`*ProcAddressing` and written time fields. Custom field libraries must remain
available to the tools. ParaView is needed only for interactive visualization.

## Restart, cleanup and recovery

`make srun`/`make run` use active `startFrom`/`startTime`. A restart requires
complete compatible serial or processor time fields, unchanged mesh mappings
and, for MPI, the matching rank count. Keep the corresponding model dictionaries.
Never restart from results belonging to a different mesh.

`make clean` (alias `make clear`) explicitly deletes generated meshes, working
`0`, processor data, solver results, preparation stamps and generated
`salome.unv`, with OpenFOAM's standard log/post-processing cleanup. It requires
a loaded OpenFOAM environment and the case's `0.orig`, `constant` and active
`system/controlDict`. Save needed results and externally sourced mesh files first.
It preserves templates, physical dictionaries, Makefile/tools and
`.mesh-backups`/`.partition-backups`; those backups are not full result archives.
Cleanup is never a prerequisite of preparation or solver launch.

Mesh preparation leaves existing solver times and processor directories in
place, but a changed mesh invalidates them. Rebuild partitions for a new MPI
calculation and use a fresh case when changing geometry.

## Verification and scope

From the repository root, check this configuration on disposable copies:

```bash
python3 tests/inlets/run_feature_case.py --output /tmp/sofc-features-check --mpi
```

Choose a new output directory. The check defaults to ten steps (`--steps N`
changes the duration) and tests generated Y fields, both Faradaic feeds, all six
DGM selections, species bounds/closure and native interconnect coefficient mapping.
MPI uses the main-mesh-based two-rank layout. See [VALIDATION.md](VALIDATION.md)
for the recorded environment and scope. Utilization sizes the Faradaic feed;
actual outlet utilization requires reaction convergence. This single-gas-phase
case does not test mixture phase change or native ordinary chemistry; the
[multi-pathway case](../SOFC_CO_H2/README.md) supplies the latter configuration.
See the [DGM guide](../../tests/dustyGas/README.md) for transport assumptions.

Successful preparation, dictionary parsing or solver startup does not
establish steady-state convergence or physical accuracy. Check actual nonlinear
charge/reaction balance, voltage, species bounds and the thermal budget;
a small printed galvanostatic `ibar` error alone is insufficient.

Maintained input and script headers identify openFuelCell2, its openFuelCell
origin, OpenFOAM basis and GPL-3.0-or-later licensing. Repository checks,
from the repository root, are:

```bash
python3 run/tools/tests/test_case_make.py -v
python3 run/tools/tests/test_case_headers.py -v
```

These checks do not run CFD. See the [mesh/partition validation record](../tools/VALIDATION.md)
for its tested environment and limitations.
