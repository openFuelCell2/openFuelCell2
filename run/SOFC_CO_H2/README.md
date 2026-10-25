# openFuelCell2 — SOFC with CO/H2/H2O/CO2 fuel

This case extends `run/SOFC` to supply four gas species to the fuel channel and
anode porous layer. The cathode, geometry, operating temperature (973.15 K), and
pressure (approximately 1 bar) follow the original SOFC tutorial. The air
inlet velocity is 6 m/s.

The illustrative inlet mole fractions and corresponding mass fractions are:

| Species | Mole fraction | Mass fraction in `0.orig/fuel` |
| --- | ---: | ---: |
| H2 | 0.40 | 0.049733053099632 |
| H2O | 0.30 | 0.333326836924388 |
| CO | 0.20 | 0.345509453940234 |
| CO2 | 0.10 | 0.271430656035746 |

The mass fractions sum to one. Change all four inlet fields together when using
a different feed. `CO2` is the inert species for the species-equation closure;
it remains a product and participant in reactions.

Two **electrochemical** anode pathways are configured in
`constant/fuel/electroChemicalProperties`:

- `hydrogenOxidation`: H2 + O^2- -> H2O + 2e-.
- `carbonMonoxideOxidation`: CO + O^2- -> CO2 + 2e-.

They have separate Butler-Volmer parameters and Nernst reaction lists, and
both contribute to the shared electron and ion potential equations. The
`reactionResolvedCurrent` setting in `constant/phiEA/regionProperties` and
`constant/phiI/regionProperties` writes `J.<reaction>` source fields and
`i.<reaction>` current-response fields in both conductors. `i.unassigned`
contains the remaining imposed or shared-conductor current. The ion region
uses a PCG/DIC solve for the nearly singular auxiliary current equation.

The **chemical** water-gas-shift reaction, CO + H2O <=> CO2 + H2, is defined
in OpenFOAM's native `constant/fuel/reactions` mechanism and enabled in the
anode and active-layer zones by `combustionProperties`. It is not an
electrochemical pathway. Its Arrhenius parameters are illustrative and must
be calibrated for predictive work. CO and CO2 JANAF heat-capacity data come
from OpenFOAM v2606 `thermoData`; their Sutherland transport parameters are
illustrative SOFC surrogate values and likewise need calibration.
The two Butler-Volmer exchange-current parameters are also illustrative.

The native chemical configuration uses `combustionProperties`,
`zoneCombustionProperties`, `chemistryProperties`, `reactions` and `thermo`
under `constant/fuel`. The zone wrapper loads `laminar`. With
`integrateReactionRate false`, rates are evaluated instantaneously; the selected
EulerImplicit solver is not time-integrated in this mode. Electrochemical
H2/CO pathways remain in `electroChemicalProperties`.

The prescribed collector current density is +8000 A/m2 in
`constant/regionProperties` (`electricControls/phiEC`). Validate actual reaction
charge balance, the heat budget and time-step sensitivity before interpreting
this illustrative case quantitatively.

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
| `0.orig/air/` | `N2`, `O2`, `T`, `U`, `p`, `p_rgh` |
| `0.orig/fuel/` | `CO`, `CO2`, `H2`, `H2O`, `T`, `U`, `p`, `p_rgh` |
| `0.orig/electrolyte/` | `T`, `p` |
| `0.orig/interconnect/` | `T`, `p` |
| `0.orig/phiEA/` | `phi` |
| `0.orig/phiEC/` | `phi` |
| `0.orig/phiI/` | `lambda`, `phi` |

Species files such as `H2` and `H2O` contain mass fractions. Keep the complete
species set and its boundary values consistent with the selected thermo model.

### Regional physical-model dictionaries

The following files are supplied under each `constant/<region>/` directory.
Retain the inputs required by the selected region/model when adapting the case.

| Region | Supplied dictionaries/data |
| --- | --- |
| `air` | `diffusivityModel`, `electroChemicalProperties`, `porousZones`, `regionProperties`, `thermophysicalProperties`, `turbulenceProperties` |
| `fuel` | `chemistryProperties`, `combustionProperties`, `diffusivityModel`, `electroChemicalProperties`, `porousZones`, `reactions`, `regionProperties`, `thermo`, `thermophysicalProperties`, `turbulenceProperties`, `zoneCombustionProperties` |
| `electrolyte` | `regionProperties`, `thermophysicalProperties` |
| `interconnect` | `regionProperties`, `thermophysicalProperties` |
| `phiEA` | `regionProperties` |
| `phiEC` | `regionProperties` |
| `phiI` | `regionProperties` |

Collector control belongs to the main `constant/regionProperties`; electric
conductivity and applicable dissolved-model parameters belong to each electric
sub-mesh's `regionProperties`. Electrochemistry is defined in the fluid
`electroChemicalProperties` file. Current density is in A/m2 and electric
reaction-volume sources are in A/m3. Restart after changing model settings.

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

Overpotential relaxation is 0.9 for hydrogen oxidation, carbon monoxide
oxidation and the air-side reaction in `electroChemicalProperties`.
Main temperature equation relaxation is disabled.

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
# Generate geometry with SALOME, if installed:
make salomeMesh

# Or import an existing UNV mesh with matching zone/patch groups:
make importMesh UNV=/absolute/path/mesh.unv

# Or prepare sub-meshes from an existing constant/polyMesh:
make preprocessing
```

For serial operation, follow the selected preparation route with `make srun`.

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

The [configuration checks](../../tests/configuration/README.md) exercise
collector controls and electrochemical/native chemistry selection on disposable
cases. The [composition and inlet checks](../../tests/inlets/README.md) cover
composition conversion and related inputs. These checks do not calibrate the
illustrative kinetic/transport parameters in this case.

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
