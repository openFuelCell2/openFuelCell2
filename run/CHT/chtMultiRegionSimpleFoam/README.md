# openFuelCell2 — conjugate heat transfer (chtMultiRegionSimpleFoam)

This heat-exchanger tutorial has two fluid regions (`hot`, `cold`) separated by
`solid`. The hot-side temperature template and inlet are 973.15 K; the cold-side
temperature template and inlet are 293.15 K. Their thermophysical properties
are defined independently under `constant/hot` and `constant/cold`.

This variant uses native OpenFOAM `chtMultiRegionSimpleFoam` and solves energy
in the named regions. Keep the thermal interface boundary conditions in
`0.orig/hot/T`, `0.orig/cold/T` and `0.orig/solid/T`, including their
`compressible::turbulentTemperatureCoupledBaffleMixed` settings. The main
`T`/`k` templates are retained for the shared preparation layout, not as a
main energy equation for this native solver. The
[openFuelCell variant](../openFuelCell/README.md) uses a different thermal
coupling strategy; compare consistent boundary conditions and convergence.

## Environment and case layout

Use OpenFOAM-v2606 with the matching compiler/runtime and project build.
The case-local [Makefile](Makefile) selects `chtMultiRegionSimpleFoam`. Bash,
Make and Python 3.8+ are required; MPI is required for parallel execution.
Check that the project's `decomposeParID` and, where used, custom `topoSet`
are on PATH. Do not mix executables or libraries from different OpenFOAM versions.

Copy the whole case, including `Makefile` and `tools/`, to run it elsewhere.
Plain `make` or `make help` displays commands. All commands below run inside
this case directory. The [tutorial workflow](../../README.md) explains
shared interfaces and each stage's inputs/outputs in more detail.

## Files to prepare

### Geometry, controls and templates

| Input | Purpose |
| --- | --- |
| `system/blockMeshDict` | Main geometry, cell counts, material cellZones and external patches for `make mesh`. |
| `constant/regionProperties` | Named sub-meshes. |
| `system/controlDict.mesh` | Utility-stage controls used in staging; required for partition preparation. Include any libraries needed to read custom fields. |
| `system/controlDict` | Active start/restart, duration, time-step and output settings. |
| `system/controlDict.run` | Run-control template used only if active `controlDict` is absent; editing it does not update an existing active file. |
| `system/fvSchemes`, `system/fvSolution` | Main numerical settings retained by the shared preparation layout. |
| `system/<region>/fvSchemes`, `system/<region>/fvSolution` | Numerical settings for each declared sub-mesh. |
| `system/decomposeParDict` | Authoritative main partition method and MPI count. |
| `constant/g` | Gravity input; retain the dictionary even when gravity is zero. |

The main cellZones must match `hot`, `cold` and `solid`; preparation splits
these into the declared sub-meshes. Preserve the named thermal interfaces.

Zone names in material, diffusion, conductivity and reaction dictionaries must
match the prepared meshes. Boundary names in field templates must match
`constant/<region>/polyMesh/boundary`. Do not hand-write the generated
addressing files or sub-mesh manual decomposition dictionaries.

### Initial-field templates

Edit `0.orig` for a new calculation. Preparation copies these inputs into
working `0`; solver launch alone does not copy them.

| Template directory | Supplied fields |
| --- | --- |
| `0.orig/` | `T`, `k` (main templates for the shared preparation layout) |
| `0.orig/hot/` | `T`, `U`, `p`, `p_rgh` |
| `0.orig/cold/` | `T`, `U`, `p`, `p_rgh` |
| `0.orig/solid/` | `T`, `p` |

The sub-mesh temperature and pressure templates accompany their native thermo
models. For the native CHT variant, retain its coupled thermal interfaces.

### Regional physical-model dictionaries

The following files are supplied under each `constant/<region>/` directory.
Retain the inputs required by the selected region/model when adapting the case.

| Region | Supplied dictionaries/data |
| --- | --- |
| `hot` | `phaseProperties`, `porousZones`, `regionProperties`, `thermophysicalProperties`, `turbulenceProperties` |
| `cold` | `phaseProperties`, `porousZones`, `regionProperties`, `thermophysicalProperties`, `turbulenceProperties` |
| `solid` | `regionProperties`, `thermophysicalProperties` |

The native solver uses regional thermo/turbulence dictionaries and coupled
thermal boundary conditions. Project-specific regional/phase dictionaries in
the copied layout do not select an openFuelCell main energy solve.

## Run controls

The active `system/controlDict` supplies:

| Entry | Supplied value |
| --- | --- |
| `startFrom` | `startTime` |
| `startTime` | `0` |
| `endTime` | `240` |
| `deltaT` | `1` |
| `writeControl` | `timeStep` |
| `writeInterval` | `120` |

With `writeControl runTime`, `writeInterval` is a time-label interval; with
`writeControl timeStep`, it is a step count. These controls do not establish
physical transient time when local time stepping is selected.

## Mesh preparation and serial run

```bash
make mesh
# Inspect the main mesh and an example sub-mesh:
checkMesh -constant
checkMesh -constant -region hot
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
numberOfSubdomains 4;
method simple;
simpleCoeffs
{
    n (4 1 1);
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

```bash
# Requires gnuplot and the case-local ResidualPlot script:
make plot
```

The plot reads field residuals from `log.run`; adapt the extractors if field
names change. Plotting does not require reconstructed MPI fields.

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

Successful preparation, dictionary parsing or solver startup does not
establish steady-state convergence or physical accuracy. Check heat balance,
interface temperatures/fluxes, flow conservation and mesh sensitivity.

Maintained input and script headers identify openFuelCell2, its openFuelCell
origin, OpenFOAM basis and GPL-3.0-or-later licensing. Repository checks,
from the repository root, are:

```bash
python3 run/tools/tests/test_case_make.py -v
python3 run/tools/tests/test_case_headers.py -v
```

These checks do not run CFD. See the [mesh/partition validation record](../../tools/VALIDATION.md)
for its tested environment and limitations.
