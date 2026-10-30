# openFuelCell2

[openFuelCell2](https://openfuelcell2.github.io/) is a computational fluid dynamics (CFD) toolbox for simulating electrochemical devices such as fuel cells and electrolysis. The solver is based on the open-source library, OpenFOAM®.

For agent-assisted maintenance, start with [AGENTS.md](AGENTS.md). It links the
repository-local maintenance skill, source/interface map, numerical invariants
and build/verification workflows. Current tutorial commands are documented in
[run/README.md](run/README.md).

## About the code

The source code was developed from a previous open-source repository called [openFuelCell](http://openfuelcell.sourceforge.net/). It was also inspired by the standard solver "reactingTwoPhaseEulerFoam" in OpenFOAM®. The solver can consider coupled problems with multi-region and multi-physics issues, including single and two phase flows, multiple species components, charge transfer, and electrochemical reactions in different regions. More applications and solvers will be available in the future.

## Supported environment

The current code supports **OpenFOAM-v2606** (the OpenFOAM.com distribution).
Use this version for the build and tutorial commands below. References to older
releases in the project history do not imply support for those releases in the
current checkout. OpenFOAM Foundation releases are a separate distribution and
are not interchangeable with this build environment.

Requirements:

- OpenFOAM-v2606 with its compiler, `wmake` and runtime environment.
- Bash, Make and Python 3.8 or newer for tutorial preparation.
- MPI for parallel calculations; a working Scotch decomposition library if
  selecting `method scotch` instead of the default `simple`.
- Optional SALOME for its geometry scripts, gnuplot for residual plots and
  ParaView for visualization.

## Recent changes — October 2026

The current checkout includes the following solver and case-workflow changes:

| Area | Change |
| --- | --- |
| Electric solution | Newton-linearized reaction sources and voltage-step-limited galvanostatic control; additional coupling iterations re-solve only electric regions. |
| Coupled thermodynamics | Continuous-phase temperature follows the main mesh through composition changes. Electric current and Joule heat use the potential equation's discrete face flux. |
| Reactions | Named electrochemical pathways can share potential equations and run alongside native OpenFOAM chemical reactions. SOFC_CO_H2 demonstrates H2/CO pathways and water-gas-shift chemistry. |
| Surface electrochemistry | Independent paired-face kinetics and scalar current/voltage control run inside the same `openFuelCell` executable, without potential equations. Configure `surfaceElectroChemistry` in main `constant/cellProperties`; SOFC_surface provides an example. |
| Low-temperature surface reactions | PEMFC_surface couples cathode gas/liquid flow, membrane-water diffusion/drag, finite-rate sorption and hydration-dependent membrane resistance without potential equations. |
| Isothermal battery | LIB_DFN adds binary-electrolyte concentration/potential transport, spherical active-material diffusion and paired intercalation reactions inside the existing executable. Its parameters are illustrative. |
| Ion transport | LIB_NP uses ideal dilute multi-ion Nernst-Planck equations, electroneutrality and charge-conservative face fluxes. The electrode potential reference includes the reacting ion's activity. |
| Configuration | Collector controls live in main `constant/regionProperties`; regional model settings live in `constant/<region>/regionProperties`. Electrochemical and ordinary chemical reaction dictionaries have separate names. |
| Porous species transport | `dustyGas` uses coupled `general` transport by default; `wilke` explicitly selects its scalar approximation in the same `diffusivityModel` dictionary. |
| Composition inputs | Missing native mass-fraction files can be initialized from `X.<species>` mole-fraction fields, including supported inlet boundary values. Existing mass-fraction files take precedence. |
| Inlet velocity | `utilizationInletVelocity` computes reactant feed from prescribed current, reactant composition and utilization, using global patch sums in parallel. |
| Case preparation | Each case has a complete Makefile and bundled Python mesh tools. The main mesh is partitioned once; sub-meshes inherit processor IDs. Reconstruction and export cover the main mesh and all named regions. |
| Maintenance | Case-insensitive source/include naming, repository-local agent instructions and regression guides support subsequent development. |

Detailed configuration interfaces are described
[below](#current-numerical-and-development-notes). Restart after model or
dictionary changes. Use `make parallel` to regenerate coupled partitions after
remeshing.

The [composition and inlet guide](tests/inlets/README.md) documents X conversion
and utilization settings. X conversion generates only
missing working Y files and supports static boundary types; complex time-varying
X conditions require native Y inputs. Utilization specifies Faradaic feed sizing;
users must allocate current among multiple inlets or reaction pathways.

The [test index](tests/README.md) lists focused regression commands for source
checks, configuration, composition inputs, DGM and Nernst pressure conventions.
Current v2606 verification is recorded in [tests/VALIDATION.md](tests/VALIDATION.md),
including SOFC serial/two-rank startup, Y-based restart and the four-species
SOFC_CO_H2 X/Y comparison with ordinary chemistry enabled.
Short startup tests establish configuration and numerical behavior; steady-state
convergence and physical calibration require separate checks. Mixture/phase-change
model completeness is not established by these tests.

## Build

Load the installation's environment, then build from the repository root:

```bash
# Replace this path with the location of your OpenFOAM-v2606 installation.
source /path/to/OpenFOAM-v2606/etc/bashrc

echo "$WM_PROJECT_VERSION"
./src/Allwmake -j 4
```

`Allwmake` builds the libraries, the `openFuelCell` application and project
utilities including `decomposeParID`, `masterRegionToCell` and custom `topoSet`.
Ensure the resulting project executable/library directories are on `PATH` and
`LD_LIBRARY_PATH`; use the same OpenFOAM environment for compilation and runs.
The project's `topoSet` should precede the stock utility on `PATH`.

```bash
command -v openFuelCell decomposeParID topoSet
```

Project build drivers stop and return the failing component's status.
Inspect the build log and expected artifacts as well as the final exit status.
For external logging through `tee`, enable Bash `pipefail`.
Do not mix libraries or generated build objects from different OpenFOAM versions.
To remove generated build files, use `./src/Allwclean` explicitly; it is not a
tutorial-results cleanup command.

For source contributions, follow the OpenFOAM layout and concise English
class/member documentation described in [Source style and checks](tests/style/README.md).
The optional formatter is a developer tool, not a tutorial dependency.

## Run a tutorial

From the repository root, list available cases and prepare/run one case:

```bash
make -C run list

# Serial example
make -C run mesh CASE=SOFC
make -C run srun CASE=SOFC
```

For a parallel calculation, configure `run/SOFC/system/decomposeParDict` with
the main partition method and `numberOfSubdomains`, then run:

```bash
make -C run parallel CASE=SOFC
make -C run run CASE=SOFC
make -C run reconstruct CASE=SOFC
make -C run view CASE=SOFC
```

Only the main mesh is partitioned with `simple`, `scotch` or another installed
native method. Sub-meshes inherit processor IDs through their cell mappings,
keeping coupled main/sub-mesh cells on the same rank. Do not partition sub-meshes
independently. `make run` reads the MPI rank count from the main dictionary;
there is no need to export `NPROCS` or edit geometric `nx/ny` values.

Each case has a complete [Makefile](run/SOFC/Makefile) and local
`tools/prepare_case.py` and `tools/partition_case.py` helpers. Copy the entire
case directory, including `tools/`, to run it elsewhere; no shared Makefile
include or `RUN_TOOLS` setting is needed. Inside a case, `make` displays help:

- `make mesh` / `make meshForce`: cached mesh preparation / forced regeneration.
- `make preprocessing`: prepare regions from an existing main mesh.
- `make importMesh UNV=/absolute/path/mesh.unv`: import a UNV mesh.
- `make parallel`, `make srun`, `make run`: prepare partitions, run serial or MPI.
- `make reconstruct`, `make view`, `make viewAll`: reconstruction and VTK export.
- `make clean` (alias `clear`): explicitly delete generated case data and results.

Reconstruction and VTK export include separate default main mesh operations and
`-allRegions` operations for named regions.

Preparation uses staging directories, input fingerprints and recoverable backups
under `.mesh-backups/` and `.partition-backups/`. Cleanup preserves `0.orig`,
physical dictionaries and these backups, but deletes working fields and solver
results. Remeshing invalidates existing time results and processor partitions:
use a fresh case or rebuild partitions, and never restart from incompatible
results. Edit `system/controlDict` for run controls; preparation preserves it.

See [run/README.md](run/README.md) and the individual case READMEs for details.

## Tutorial cases

| Case | Application |
| --- | --- |
| [PEMFC](run/PEMFC/README.md) | Low-temperature PEM fuel cell |
| [PEMEC](run/PEMEC/README.md) | Low-temperature PEM water electrolyzer |
| [HTPEMFC](run/HTPEMFC/README.md) | High-temperature PEM fuel cell |
| [HTPEMEC](run/HTPEMEC/README.md) | High-temperature PEM water electrolyzer |
| [hydrogenPump](run/hydrogenPump/README.md) | Hydrogen pump cell |
| [SOFC](run/SOFC/README.md) | Solid oxide fuel cell |
| [SOFC_surface](run/SOFC_surface/README.md) | Independent surface electrochemistry without electric sub-meshes |
| [PEMFC_surface](run/PEMFC_surface/README.md) | Two-phase PEM surface reactions and independent membrane-water transport |
| [LIB_DFN](run/LIB_DFN/README.md) | Isothermal lithium-ion battery with porous electrodes and radial particle diffusion |
| [LIB_NP](run/LIB_NP/README.md) | Isothermal battery with explicit Nernst-Planck ion transport |
| [SOFC_X](run/SOFC_X/README.md) | SOFC with X inputs, utilization-driven feeds and general DGM |
| [SOEC](run/SOEC/README.md) | Solid oxide electrolyzer |
| [SOFC_CO_H2](run/SOFC_CO_H2/README.md) | SOFC with H2/CO electrochemical pathways and native chemical reactions |
| [CHT/openFuelCell](run/CHT/openFuelCell/README.md) | Conjugate heat transfer with `openFuelCell` |
| [CHT/chtMultiRegionSimpleFoam](run/CHT/chtMultiRegionSimpleFoam/README.md) | Conjugate heat transfer with the standard OpenFOAM solver |

## Current numerical and development notes

The `standard` Nernst model includes pressure effects through native
`Ha(p,T) - T*S(p,T)` and uses mole fractions for its separate reaction quotient;
no `pRef` setting is required for that model. The `fixedValue` model instead
requires prescribed `E0` and positive `pRef` [Pa], and uses ideal-gas activities
`X*p/pRef`. Its reference potential is not recomputed from native Gibbs energy.
See the
[Nernst pressure convention and checks](tests/nernst/README.md).

Missing species mass-fraction inputs can be supplied as `X.<species>` mole
fractions and are converted to native Y fields at startup. The new
`utilizationInletVelocity` boundary sizes reactant feed from cell current and
utilization. See the [composition and inlet guide](tests/inlets/README.md)
for examples and limitations.

The electric potential equation uses a Newton-linearized reaction source
(`jPrime`, `jSource`). Galvanostatic control uses two boundary-response solves
with a positive `maxPhiStep` limit (default 0.2 V). `nCouplingIter` in
the main `system/fvSolution` controls electrochemical coupling iterations
(top-level entry, default 3, minimum 1; read once at startup);
In volume fuel-cell mode, only electric regions are re-solved after the first
iteration of each step. The fuel-cell/electrolyzer tutorials configure 12
corrections and omit main temperature
equation relaxation. Surface electrochemistry runs once per outer step without
potential equations; the native CHT solver does not use `nCouplingIter`.

The [LIB_DFN battery case](run/LIB_DFN/README.md) uses a separate isothermal
branch selected by `battery` in main `constant/cellProperties`. Its maximum
`nCouplingIter` is 100; `batteryTolerance` controls interfacial-current changes
and actual terminal/reaction charge closure. Electrolyte concentration and
particle states are corrected within the same physical Euler step. This branch
skips the main temperature equation. See the [battery checks](tests/battery/README.md)
for conservation, rest, charging, restart and MPI validation commands.

The electrolyte runtime selections are `electrolyte`/`binaryElectrolyte` for
prescribed binary salt transport and `nernstPlanckElectrolyte` for explicit
ideal dilute ion transport. The latter reads `c.<ion>` fields and ion z/D data,
derives conductivity, and writes oriented nPhi.<ion>/iPhi face fluxes. Its
physical potential is converted to the electrode's lithium reference for
kinetics. Both branches check concentration changes and local ionic charge
residuals in addition to actual terminal/reaction closure. See
[LIB_NP](run/LIB_NP/README.md) and [analytic ion checks](tests/ionTransport/README.md).

**User note:** Increasing `nCouplingIter` in the main `system/fvSolution` can
improve the stability of volume electrochemical coupling when potentials,
reaction currents or coupled temperatures oscillate. Increase it gradually
and restart the solver after changing it; additional corrections increase
the cost per step. See the [electric coupling stability guidance](run/README.md#electric-coupling-stability)
for configuration and convergence checks.

Named `electrochemicalReactions` can share the potential equations. Optional
ordinary chemical reactions use OpenFOAM's native
`constant/<fluid>/combustionProperties` configuration, while electrochemical
kinetics use `constant/<fluid>/electroChemicalProperties`; see SOFC_CO_H2.
Its kinetic/transport parameters are illustrative and require calibration.

Collector current/voltage control belongs to `electricControls/<region>` in
`constant/regionProperties`:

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

For voltage control, use `mode potentiostatic; voltage constant 0.8;` instead
of `ibar`. Omit a region's control entry to leave its boundary conditions in
charge. Regional model parameters belong in each sub-mesh's
`constant/<region>/regionProperties`.
A sub-mesh file may be omitted only if its model needs no settings, such as a
solid using its native thermophysical dictionary. Fluid phase definitions and electric
conductivity parameters remain required. See the
[configuration interface](skills/openfuelcell-maintenance/references/interfaces.md).

A small printed `ibar` error measures the linearized current constraint, not
necessarily the final nonlinear charge balance. Assess actual reaction-current
integrals, voltage, species bounds and the thermal budget when checking
convergence. Available two-phase/interface-composition models require their own
validation; runtime registration is not a guarantee of model completeness.

The [validation record](run/tools/VALIDATION.md) describes the environment and
scope of mesh/partition checks. To check case-local Make commands without a CFD run:

```bash
python3 run/tools/tests/test_case_make.py -v
```

For source changes, start with [AGENTS.md](AGENTS.md) and the repository-local
[maintenance skill](skills/openfuelcell-maintenance/SKILL.md). These document
source interfaces, numerical invariants and proportionate verification.

Source template adapters use distinct `*ModelTemplates/` directories and
`*ModelTemplate.H/.C` filenames to avoid case-insensitive path and OpenFOAM
lnInclude collisions. Check new or renamed files with
`python3 tests/check_case_paths.py`. This improves checkout/build-file portability;
it does not imply native Windows support for the OpenFOAM runtime.

[Dusty-gas species transport](tests/dustyGas/README.md) adds coupled
molecular/Knudsen diffusion in porous zones of a single ideal-gas phase. SOFC
selects `type dustyGas` with `formulation general` in its existing
`diffusivityModel` dictionaries. Omitting `formulation` also selects `general`;
explicit `formulation wilke` selects the scalar mixture/Bosanquet approximation.
Both forms share one molecular/Knudsen resistance kernel. No extra dictionary
is required, and existing diffusivity model types remain available.
This mass-average closure retains the existing flow/pressure equations; it is
not a standalone porous DGM total-flow solver or a two-phase extension.

## Computational domains

---

Take the cross-section of a fuel cell as an example. The computational domain gives,

<div align="center">
  <img src="images/computationDomain.jpg" height="70%" width="70%">
</div>

In a PEM fuel cell or other types, there are several domains/regions: air, fuel, electrolyte, and interconnect. This can be found from the repository [openFuelCell](http://openfuelcell.sourceforge.net/). However, additional domains/regions, e.g. phiEA, phiEC, and phiI are also necessary to account for electron/ion and dissolved water transfer.

The main mesh carries the global energy equation. Named sub-meshes carry the
local flow, species and electric models. During simulation, material properties
such as density and thermal conductivity are mapped from the sub-meshes to the
main mesh, while temperature is mapped from the main mesh to the sub-meshes.

The local regions can be classified as three different types, namely fluid, solid, and electric regions. See the [code](src/libSrc/fuelCellSystems/regions).

- Fluid region:

  This region represents the space where fluid flows by. In a fuel cell or electrolyzer, it consists with gas channels and/or porous regions. In this region, the following processes are addressed:

  - Fluid flow (single/two phase)
  - Species transfer
  - Electrochemical reaction
  - Heat and mass transfer

  For example, in a fuel cell, the following parts apply to this region,

  - Air flow paths + porous electrodes
  - Fuel flow paths + porous electrodes
  - Cooling channels

- Solid region:

  This represents the solid components in fuel cell or electrolyzer. In the current solver, no equations will be solved here. However, stress analysis during assembly and thermal effects may be implemented in future applications.

  For example. in a fuel cell, the following components apply to this region,

  - Electrolyte/membrane
  - Interconnect/Bipolar-plate
  - Endplate

- Electric region:

  This region accounts for the electric-conductive components. It is designed to consider electron/ion transfer specifically. However, it is found that the proton transfer region is the same as the region where dissolved water transfer takes place. Therefore, a switcher is enabled in the code to turn on/off the dissolved water transfer model. The following equations will be solved,

  - Potential equations (Poisson equations)
  - Dissolved water transfer equations (diffusion and electro-osmotic-drag)

  For example, in a fuel cell, the following components belong to this region:

  - Bipolar-plate, GDL, MPL, CL -> electron transfer regions
  - Catalyst coated membrane, CCM, -> proton transfer and dissolved water transfer region

- Global region:

  The heat source/sinks in local regions will be mapped to this region. And the obtained temperature is mapped back to the local regions. The heat source/sink include:

  - Joule heat from the electron/proton regions.
  - Condensation/evaporation in the fluid regions.
  - Electrochemical reactions in the fluid regions.

## Project history

---

- [Oct. 2020] A new branch for openFOAM-ESI
  > The majority part of this update was conducted by Mr. Steffen Hess. The code is able to compile in the OpenFOAM-ESI environment.
- [Nov. 2020] The new branch for openFOAM-ESI
  > Some bugs were found and fixed:
    1. The compiling sequence.
    2. The locations of gravity fields, g. The files "g" move to constant/.
    3. The functionObjects library is missing.
    4. Remove some warnings: apply new functions in OpenFOAM-ESI.
- [Nov. 2021] The new branch for openFOAM-2106
  > Some bugs were found and fixed:
    1. The method **heatTransfer(T, cellListIO)** in class "TwoResistanceHeatTransferPhaseSystem" is fixed.
  > Dictionary structure is rearranged:
    1. src: source files
    2. appSrc: application source files
    3. libSrc: libraries source files
    4. run: test cases
- [Jun. 2022] Clean the source code for releasing
  > Bugs are found and fixed:
    1. The previous solver might predict results with singularities in phiI region. This is fixed.
  > The source code is updated:
    1. Change the phase name to none if single-phase flow is simulated. This makes the variable names change from _A.air_ to _A_.
    2. Moving the correction of diffusivity from MultiComponentPhaseModel to **diffusivityModelList**.
    3. Moving the definition of phase properties from phaseProperties to regionProperties.
    4. Avoiding redundant output of diffusivity coefficients.
    5. Applying a different method to Update the value of phi in phiI region --> use setReference of phiEqn. This seems to make the solution more stable.
    6. Making the "porousZone" flexible to read. If the file doesn't exist, no porous zones are applied.
    7. Update the test cases: rewrite the scripts.
    8. Change the header of each file. openFuelCell is included.
- [Dec. 2022] Update the repository
    1. Fixed a bug in diffusivityList
    2. Update the tutorial
- [Sep. 2023] Update the repository for public release
    1. A new branch is included for OpenFOAM-v2306
    2. The prescribed mean current density and voltage are now defined as a function of time. (Assailable functions can be found in OpenFOAM/primitives/functions/Function1).
    3. Include the radiation model in solid region.
    4. Copy thermoTools to the repo. (need to remove this in next update.)
    5. In test cases, when it comes to two-phase flow, a steadyState scheme is now used, specially for ddt term of species transfer.
    6. Update the preprocessing script for an easier usage.
- [Sep. 2026] OpenFOAM-v2606 compatibility and solver/case fixes
    1. The source was ported to OpenFOAM-v2606: deprecated `clip()` and `autoPtr::set()` calls were replaced, `tmp<>` holders were added where `phaseModel`/`rhoThermo` accessors now return fields by value, the boundary-field and `fixedValueFvPatchField` copy constructors were updated to the new interface, and `using` declarations were added to resolve hidden base-class overloads. Version-porting checks should be distinguished from validation of later numerical changes.
    2. The dissolved-water (lambda) equation in `standardDWModel::solve()` uses a single reference cell instead of forcing a reference on every cell, which previously pinned the whole field and effectively froze the local water-content solution. Cases with `dissolveOnOff true` require appropriate reference and water-balance checks.
    3. The test cases were updated: `p_rgh`/`p_rghFinal` now use a GAMG-preconditioned Krylov solver. Parallel preparation is now available through `make parallel`; see [run/README.md](run/README.md).
    4. Electric potential equations use Newton-linearized electrochemical sources with an implicit reaction Jacobian. Galvanostatic voltage is obtained from two boundary-response solves with a maximum voltage step. See the current numerical notes above for convergence checks rather than assuming numerical equivalence from a successful startup.

- [Oct. 2026] Shared tutorial and maintenance workflows
    1. Mesh preparation and coupled main/sub-mesh decomposition use bundled Python helpers with staging, caching and backups.
    2. Simple tutorial shell scripts have been integrated into per-case Makefiles; each case bundles its mesh tools and can be copied independently. Reconstruction and export use `-allRegions` plus a separate main operation.
    3. Individual case READMEs and repository-local agent instructions describe the current interfaces and validation boundaries.
    4. Multi-reaction/native chemistry integration, main-mesh-owned electric controls, regional model settings, dusty-gas transport, mole-fraction inputs and utilization-driven inlets are summarized in [Recent changes](#recent-changes--october-2026).

## Related publications

- Journal

  - Zhang, Shidong, Steffen Hess, Holger Marschall, Uwe Reimer, Steven Beale, and Werner Lehnert. "openFuelCell2: A New Computational Tool for Fuel Cells, Electrolyzers, and other Electrochemical Devices and Processes." Computer Physics Communications, Forthcoming (2023).

  - Zhang, Shidong, Shangzhe Yu, Roland Peters, Steven B. Beale, Holger Marschall, Felix Kunz, and Rüdiger-A. Eichel. "A new procedure for rapid convergence in numerical performance calculations of electrochemical cells." Electrochimica Acta (2023): 143275.

  - Yu, Shangzhe, Shidong Zhang, Dominik Schäfer, Roland Peters, Felix Kunz, and Rüdiger-A. Eichel. "Numerical Modeling and Simulation of the Solid Oxide Cell Stacks and Metal Interconnect Oxidation with OpenFOAM." Energies 16, no. 9 (2023): 3827.

  - Zhang, Shidong, Steven B. Beale, Uwe Reimer, Martine Andersson, and Werner Lehnert. "Polymer electrolyte fuel cell modeling-A comparison of two models with different levels of complexity." International Journal of Hydrogen Energy 45, no. 38 (2020): 19761-19777.

  - Zhang, Shidong. "Low-Temperature Polymer Electrolyte Fuel Cells." In Electrochemical Cell Calculations with OpenFOAM, pp. 59-85. Springer, Cham, 2022.

- Conference

  - Hess, Steffen, Shidong Zhang, Thomas Kadyk, Werner Lehnert, Michael Eikerling, and Steven B. Beale. "Numerical Two-Phase Simulations of Alkaline Water Electrolyzers." ECS Transactions 112, no. 4 (2023): 419.

  - Zhang, Shidong, Kai Wang, Shangzhe Yu, Nicolas Kruse, Roland Peters, Felix Kunz, and Rudiger-A. Eichel. "Multiscale and Multiphysical Numerical Simulations of Solid Oxide Cell (SOC)." ECS Transactions 111, no. 6 (2023): 937.

  - Zhang, Shidong, Steven B. Beale, Yan Shi, Holger Janßen, Uwe Reimer, and Werner Lehnert. "Development of an Open-Source Solver for Polymer Electrolyte Fuel Cells." ECS Transactions 98, no. 9 (2020): 317.

- Thesis

  - Zhang, Shidong. Modeling and Simulation of Polymer Electrolyte Fuel Cells. No. FZJ-2020-02318. Elektrochemische Verfahrenstechnik, 2020.

## Copyright and license

Copyright (C) 2026 Forschungszentrum Jülich GmbH

openFuelCell2 is distributed under the GNU General Public License, version 3
or (at your option) any later version (`GPL-3.0-or-later`). See [LICENSE](LICENSE)
for the full license text.

This project notice does not replace the existing copyright, attribution,
license or warranty notices in OpenFOAM-derived and other third-party files.
Those notices remain applicable to their respective contributions.

## Developers

---

- Shidong Zhang (s.zhang@fz-juelich.de), Forschungszentrum Juelich, IET-1

- Steffen Hess (s.hess@fz-juelich.de), Forschungszentrum Juelich, IET-3

- Prof. Steven B. Beale (s.beale@fz-juelich.de), Forschungszentrum Juelich, IET-3

To be continued...
