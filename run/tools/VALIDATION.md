# Mesh preparation validation

Date: 2026-10-13. Mesh/partition checks and the parallel startup checks stated
below were performed; no mixture simulation or physical validation was performed.

Current solver regression commands and results are maintained in the
[test index](../../tests/README.md) and
[validation record](../../tests/VALIDATION.md). Their short runs are not a
steady-state convergence claim; the historical mesh checks below retain their
original scope.

## Native main partitioning (current workflow)

### Case-local Makefiles and bundled tools — 2026-10-20

All 11 tutorials now own complete Makefiles and bundle `tools/prepare_case.py`
and `tools/partition_case.py`. Current Makefiles do not include `run/tools/case.mk`.
The root run Makefile dispatches to each case's local tools by default. The
legacy shared recipe file remains available for external users only.

`python3 run/tools/tests/test_case_make.py -v` passed eight tests. These dry-run
all tutorial commands, copy each Makefile and its tools outside the repository
(including paths with spaces), check helper CLI imports, and exercise default
help, failure propagation and guarded cleanup. Python syntax checks and the
case-insensitive path/include checks also passed.

An actual standalone copy of SOFC_X was tested in
`/tmp/openfuelcell-case-local-20261020-KloCnx`, with RUN_TOOLS unset, using:

```bash
make mesh
make parallel
make srun
make run
make reconstruct
make view
```

The copy contained only configuration, initial templates, its Makefile and
local tools. The endTime was reduced to 0.001 for one-step serial and two-rank
MPI checks. All commands succeeded, including separate main mesh and `-allRegions`
reconstruction/VTK export. Inherited partitioning validated 104,000 sub-mesh cells
and 332,400 face IDs/orientations. Logs are `log.make.*` in the temporary copy.

Environment: OpenFOAM-v2606 `_481094f-20260618`, GCC 15.2.0,
`linux64GccDPInt32Opt`, in the local `/private/OpenFOAM/of2606` Apptainer image.
OpenFOAM was loaded from `/usr/lib/openfoam/openfoam2606/etc/bashrc`.
Project executables/libraries came from the checkout's matching
`.validation/platforms/linux64GccDPInt32Opt/{bin,lib}` paths. No source rebuild
was needed for this workflow packaging change. No populated tutorial was
modified or cleaned, and no steady-state or physical-validation claim is made.

### Partition algorithm

The current workflow uses `system/decomposeParDict` as the authoritative main
configuration and rank count. `decomposePar -cellDist -time 0` partitions and
decomposes the main exactly once using its native selected method, producing
`cellDecomposition`. `decomposeParID -allRegions -fromParent` reads that list and
maps each sub-mesh cell through serial `cellRegionAddressing`. Only the sub-meshes
use generated manual dictionaries; the user's main dictionary is preserved.
The nx/ny settings in cellProperties are not used by this native workflow.
The old coordinate-based utility mode remains available for legacy use.

Processor-local region addressing is constructed directly from the native
cell/face/point/boundary ProcAddressing and serial RegionAddressing lists. No
parallel topoSet/splitMeshRegions pass is used. This preserves native mesh
ordering and field/reconstruction addressing even when a Scotch partition
produces an ordering different from a re-split mesh. Legal empty-rank 0() lists
are supported. Each local cell is checked against the main processor ID;
signed face mappings and processor-patch membership are also checked.

The final direct-mapping workflow additionally passed native scotch on a
four-rank SOFC v2606 copy, including all 104000 sub-mesh cells and all signed face
mappings. One parallel solver step completed with exit 0 and End, including
the fluid, electric and main temperature equations.
The Scotch SOFC checked 334154 local sub-mesh faces; the simple v2312 SOFC checked
337600. These counts differ because processor-interface duplication differs.
The direct-mapping CHT scotch case also passed a zero-time all-region field
reconstruction (`reconstructPar -allRegions -time 0 -withZero`), preserving the
standard reconstruction addressing.
Main cellDecomposition and main/sub-mesh cellID lists are installed together
with the processor data; generated ID files do not invalidate mesh caching.

The tool compiled in v2312 and v2606. Native simple on a four-rank SOFC v2312
copy passed the 104000 sub-mesh-cell co-location check and all face order/orientation
checks. Native scotch on a two-rank CHT v2606 copy passed 52000 sub-mesh-cell checks
and all face checks; its one-step parallel solver run completed with exit 0 and
End. Unchanged CHT inputs skipped repeat decomposition.

The v2312 installation tested here contains only dummyScotchDecomp, so a native
scotch main run fails before modifying existing processor output. The v2606
environment has a working Scotch installation. Scotch support in v2312 requires
installing/building that OpenFOAM optional decomposition library; this is an
environment prerequisite, not an independent sub-mesh-partition fallback.

Changing the main dictionary invalidates partition caching without invalidating
mesh preparation. All tutorial defaults use native simple with four ranks and
simpleCoeffs/n=(4 1 1); users can select scotch or other installed native methods.
No method-independent load-balance or wall-time speedup is claimed.

## Earlier geometric partition checks (superseded configuration)

The updated decomposeParID compiled successfully in both OpenFOAM v2312 and
v2606. With -allRegions it computes one main XY partition (nx*ny from
cellProperties, mesh bounding box by default), then maps each sub-mesh's serial
cellRegionAddressing to main processor IDs. Independent per-region geometric
classification is no longer used in this mode; legacy -region/-coordinate
invocations remain supported.

partition_case.py decomposes initial fields, re-splits the parallel main mesh
to create processor-local cell/face/boundary addressing, restores the original
region initial fields, and checks sub-mesh-to-main cell order plus face order
and orientation before installing output. Standard processor reconstruction
addressing is retained after the local split. The regenerated manual dictionaries
are installed with matching processor counts. Existing processor directories
and dictionaries are backed up; generation errors leave them untouched.

Executed checks on disposable copies:

- SOFC, v2312, four ranks: 104000 sub-mesh cells have matching local main cells;
  all 337600 sub-mesh faces match main global face IDs and orientation.
- CHT/openFuelCell, v2606, two ranks: 52000 sub-mesh cells pass co-location/order
  checks and all face checks pass. An unchanged repeat skips decomposition.
- The CHT case then completed one parallel solver step with exit 0 and End.
  This verifies parallel coupling startup; it is not thermal convergence evidence.
- hydrogenPump's restored historical fields passed seven-region mesh preparation.

The new workflow uses uncollated storage and derives the rank count from nx*ny;
there is no requirement to export NPROCS. An explicitly supplied NPROCS that
disagrees is rejected. Geometric XY partitioning is retained; no improved load
balance or parallel wall-time speedup is claimed by these correctness checks.

All ten tutorial Makefiles under run use prepare_case.py. The seven legacy
fuel-cell preprocessing scripts and the SOFC_CO_H2 script delegate to the same
tool with --mesh existing. Existing solver, decomposition and plotting targets
are retained.

Disposable copies were tested at `/tmp/openfuelcell-mesh-check.YnRA0a`.

| Tutorial | Environment | Result |
| --- | --- | --- |
| SOFC | OpenFOAM v2606 | Seven region meshes and initial fields prepared |
| PEMFC | OpenFOAM v2606 | Seven regions prepared |
| PEMEC | OpenFOAM v2606 | Seven regions prepared |
| HTPEMFC | OpenFOAM v2606 | Seven regions prepared |
| HTPEMEC | OpenFOAM v2606 | Seven regions prepared |
| SOEC | OpenFOAM v2606 | Seven regions prepared |
| SOFC_CO_H2 | OpenFOAM v2606 | Seven regions prepared; phiI checkMesh reports Mesh OK |
| CHT/openFuelCell | OpenFOAM v2606 | Three regions prepared |
| CHT/chtMultiRegionSimpleFoam | OpenFOAM v2606 | Three regions prepared |
| hydrogenPump | OpenFOAM v2312 | Initial fields restored from git bce980c; seven regions prepared |
| SOFC | OpenFOAM v2312 | Seven regions prepared |

Additional checks:

- A second preparation skips generation when the input fingerprint matches.
- Forced CHT rebuild creates a recoverable backup of the old meshes and 0.
- A deliberately invalid blockMeshDict fails with exit 1; SHA256 hashes of
  the original main points and 0/T remain identical.
- The temporary generation stage is cleaned on success and handled failure.
- make list discovers all ten tutorials; Python command-line help works and
  git diff --check reports no whitespace errors in tracked run changes.

UNV import and interactive Salome generation were not executed; their existing
OpenFOAM import commands remain supported by the shared preparation path.
The hydrogenPump initial fields have now been restored verbatim from git
`bce980cdb094acf5f2c11b1e361cbfaaad2107ac` (24 files), immediately preceding
their removal in a8d9b1a0. No other tutorial's initial conditions were substituted.
Historical text matches all 24 restored files; CRLF line endings were normalised
to LF in the five affected files.

Configuration changes trigger rebuilding, which backs up and replaces 0 along
with the meshes. Existing solver time directories and processor directories
are preserved, but must not be used as restart/decomposition data for a changed
mesh. Existing system/controlDict is preserved so user run settings survive;
controlDict.run initialises it only when it does not already exist.
