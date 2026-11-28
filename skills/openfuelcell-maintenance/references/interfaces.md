# Architecture and extension interfaces

Paths below are relative to the repository root. Start with the named source,
then its header and callers. Use `rg` to locate symbols rather than reading
generated include trees.

## Source map

| Responsibility | Source entry point |
| --- | --- |
| Application and coupling loop | `src/appSrc/openFuelCell.C` |
| Main thermal equation | `src/appSrc/EEqns.H` |
| Main fields and region orchestration | `src/libSrc/fuelCellSystems/fuelCellSystem/` |
| Region selection, ordering and mappings | `src/libSrc/fuelCellSystems/regions/region/` |
| Potential equation and current control | `src/libSrc/fuelCellSystems/regions/electric/` |
| Electrolyte interface, binary salt and Nernst-Planck ions | `src/libSrc/fuelCellSystems/regions/electrolyte/` |
| Battery coupling, intercalation and radial particles | `src/libSrc/fuelCellSystems/batteryModels/` |
| Species and reaction assembly | `src/libSrc/fuelCellSystems/electroChemicalModel/` |
| Kinetics and charge-source contribution wrapper | `src/libSrc/fuelCellSystems/activationOverpotentialModels/` |
| Independent paired-face electrochemistry and dedicated gas boundaries | `src/libSrc/fuelCellSystems/surfaceElectroChemistry/` |
| Equilibrium voltage and reaction stoichiometry | `src/libSrc/fuelCellSystems/nernstModels/` |
| Phase abstractions and species closure | `src/libSrc/fuelCellSystems/phaseModel/` |
| Fluid algorithms and phase-system composites | `src/libSrc/fuelCellSystems/solvers/`, `src/libSrc/fuelCellSystems/phaseSystem/`, `src/libSrc/fuelCellSystems/PhaseSystems/` |
| Interface composition and mass transfer | `src/libSrc/interfacialCompositionModels/` |
| Boundary conditions | `src/libSrc/derivedFvPatchFields/` |
| Y/X input conversion | `src/libSrc/fuelCellSystems/phaseModel/compositionInput.H/.C` |
| Main partition inheritance | `src/tools/decomposeParID/decomposeParID.C` |
| Transactional case preparation | Each tutorial's `tools/prepare_case.py` and `tools/partition_case.py`; common development copies remain under `run/tools/` |

## Solver call sequence

`constant/regionProperties` declares regional runtime types and sub-mesh names.
`regionTypeList::reset()` retains fluid -> solid -> electric ordering, then
appends other declared type keys. The current
application reads the top-level `nCouplingIter` from the main
`system/fvSolution` once at startup
(default 3; minimum 1).

```text
startup: fuelCell constructs regions and the optional surface or battery model
         fuelCell.mapToCell()
time step
  advance time; update deltaT or local reciprocal time step
  fuelCell.mapFromCell()
  fuelCell.solve(nCouplingIter)
  fuelCell.mapToCell()
  EEqns.H: solve main temperature unless the battery prescribes it
  write fields
```

`fuelCellSystem::solve(nCouplingIter)` owns the coupling sequence. In volume
mode it calls `correct()` each iteration, `solve()` for all regions on the
first iteration, then `solveElectric()` on later iterations. It finishes with
`finalizeReactionCurrents()`, which refreshes reaction sources at the last
potentials and resolves pathway currents only when an electric region requests
`reactionResolvedCurrent`. Otherwise it returns without another reaction
evaluation, so written volume `j` can precede the last potential update.
Surface mode calls
`correct()` and `solve()` once per time step, regardless of nCouplingIter.
`mapToCell()` gathers regional thermal coefficients and reaction heat, then
adds the owned surface heat. Changing this sequence changes which state
species, charge and heat sources represent; document any new synchronization
point explicitly.

## Configuration boundary

### Isothermal battery

Main `constant/cellProperties/battery` selects the concrete lithium-ion module;
the dictionary is read by fuelCellSystem, not by a separate application.
`fuelCellSystem` owns `lithiumIonBattery` after the regional meshes and destroys
it first. Battery and surface mode are mutually exclusive. Battery mode uses
its own coupling loop instead of the volume-mode electric-only corrections.
`isothermal()` skips the shared main energy equation only for this branch.

Declare two `electric` regions and one electrolyte transport region; its instance name
can differ from the type. Configure the two galvanostatic terminals in main
electricControls, with equal/opposite total currents. `electric::controlPatch()`
and `currentControlled()` expose their existing control metadata. One ionic
reference cell fixes the common gauge, including when rank zero has no local
ionic cells. Native fixedValue and zeroGradient boundaries suffice.

The module owns two porousElectrode objects; each owns particleDiffusion and
reads U(theta), jRef [A/m2], ceRef/cMax [mol/m3], activeFraction, electron region,
cellZone and particle settings. The abstract `regionTypes::electrolyte` owns
phi, T, porosity/transport factor, oriented iPhi and paired J/jPrime/jSource.
`binaryElectrolyte`, also selected by the `electrolyte` runtime key, owns ce
and reads D/kappa/transferenceNumber. `nernstPlanckElectrolyte` owns c.<ion>
and nPhi.<ion>; its dictionary reads ions/<name>/{z,D}, reactingIon,
dependentIon and cRef. Both use the same porous zone interface. `ce()` returns
the binary salt or reacting Li+ concentration. All radial csN states are native volume
fields on the electronic mesh, including inert collector cells.

The complete input contract is in [LIB_DFN](../../../run/LIB_DFN/README.md).
See [the battery tests](../../../tests/battery/README.md) for commands.

Nernst-Planck potential phi is physical psi. `reactionPotential(celli)` adds
R*T/F*log(c.Li/cRef), whereas the binary model returns its electrode-reference
phi unchanged. The electrode source anchor continues to use the solved phi,
so its Newton diagonal differentiates with respect to that unknown at fixed
concentration. Do not add the activity term twice.

Native conservative migration interpolation is shared by the species and
potential equations. After concentration corrections, `correctFluxes()`
refreshes actual oriented ion/charge fluxes; `chargeError(scale)` measures the
local divergence residual. Battery convergence includes this residual and
`transportError()` as well as terminal/nonlinear-reaction closure. Inputs and
limits are in [LIB_NP](../../../run/LIB_NP/README.md); independent checks are in
[ionTransport](../../../tests/ionTransport/README.md).

### Independent surface mode

`fuelCellSystem` owns an optional `autoPtr<surfaceReactionModel>`, selected through
the `surfaceElectroChemistry` subdictionary in main `constant/cellProperties`
when present. The factory uses the dictionary already read by `fuelCellSystem`;
models own a copy of the subdictionary and perform no separate file read.
The native runtime table selects `type solidOxide` (default) or `type pem`. The model
does not derive from volume kinetics and does not assemble charge source fields.
Its constructor rejects electric regions and volume electrochemistry on either
reacting gas region. Controls belong to `surfaceControls/<cell>` in the main
`constant/regionProperties`, not to `electricControls`.

The system constructs the model after all sub-meshes exist and destroys it
before destroying those sub-meshes. The application neither declares nor calls
the model directly. `fuelCellSystem::correct()` refreshes regions before the
surface reaction, and `solve()` advances regions before surface finalization.
Finalization refreshes
native thermodynamics/composition closure and boundary flux coefficients while
holding the applied current and voltage fixed. After normal regional thermal
mapping, `mapToCell()` adds the model's separately owned heat field.
The volume coupling loop, `solveElectric()` and reaction-current attribution
are not called by this branch. No additional executable is built.

The solid-oxide implementation supports one full-cell reaction on two single-phase
gas regions with inert-species closure and translated conformal static patches.
Mapped integrated currents and solid-side heat rates use native distributed
`mappedPatchBase` addressing. A one-to-one area/position check rejects
nonmatching patches. Active species use `surfaceReactionMassFraction`, velocity
uses `surfaceReactionVelocity` and pressure uses native `fixedFluxPressure`.
Dedicated patch classes are compiled into `libfuelCellSystem.so`; load it in
controlDict for native utilities reading these fields. The unsolved species
closes the sum, including when it participates in the reaction.

See [the case guide](../../../run/SOFC_surface/README.md) and
[focused tests](../../../tests/surfaceReaction/README.md).

Files under `fuelCellSystems/surfaceElectroChemistry/` are grouped by role:

| Directory | Responsibility |
| --- | --- |
| `surfaceReactionModel/` | Dictionary-owning runtime interface and model selection |
| `solidOxide/` | Single-phase solid-oxide surface reaction |
| `pem/` | Low-temperature PEM surface reaction |
| `membraneWater/` | Independent membrane transport and interface sorption |
| `surfaceReaction/` | Shared current/voltage closure, thermal sampling and mapping |
| `derivedFvPatchFields/` | Dedicated species, phase, velocity, pressure and membrane boundaries |

Runtime constructors take `(const fvMesh&, const dictionary&)`. Add new
compilation units to `fuelCellSystems/Make/files`; clients include public
headers through the library's `lnInclude` directory.

Surface `j0` remains an area-based Function1 [A/m2]. Optional electrode
`species/<name>` entries read native `cRef` [mol/m3] and order `ksi`; the
multiplier is the product of `(rho*Y/(W*cRef))^ksi`, with W in kg/mol. Convert
volume exchange current with the catalyst thickness before supplying j0.
This does not resolve the catalyst's internal potential distribution.

The independent PEM class uses single-phase humid anode gas, cathode gas/liquid
flow and `membraneWaterTransport` on the existing solid electrolyte mesh. It
does not create an electric mesh or call the legacy dissolved-water model.
`membraneWaterTransfer` supplies one gas/liquid sorption law to both fluid and
membrane boundaries. The material `nd` coefficient means nDrag=nd*lambda.
Native FaceCellWave/globalIndex/mapDistribute construct conservative straight
current columns and integrate local membrane resistance from lambda and T.
Only additional contact resistance belongs in `contactASR`.

PEM boundaries are `membraneWaterContent`, `surfacePhaseMassFraction`,
`surfacePhaseFraction` and `surfacePhaseMassFluxVelocity`. The phase-fraction
boundary exposes prescribed volume flux to `phaseModel::correctInflowOutflow`;
that method otherwise retains its original behavior. Single-phase anode pressure
uses `surfaceMassFluxPressure`, a fixedFluxPressure extension overriding the
native updateSnGrad callback with a prescribed mass target. Cathode pressure
continues using native fixedFluxPressure. No reaction law is added to the flow
or volume-reaction algorithms. See
[PEMFC_surface](../../../run/PEMFC_surface/README.md) for coefficients, field
names, phase-allocation closure, liquid thermodynamics and scope.

### Volume-mode inputs

| Input | Owner / meaning |
| --- | --- |
| `constant/regionProperties` | Region list and `electricControls` |
| `constant/<region>/regionProperties` | Regional model properties and conductivity; required whenever the model needs settings |
| `constant/<fluid>/electroChemicalProperties` | Electrochemical reaction configuration |
| `electrochemicalReactions` | Named multi-reaction collection; mutually exclusive with legacy `activationOverpotentialModel` |
| `constant/<fluid>/combustionProperties` | Optional native OpenFOAM chemical combustion model |
| `constant/<fluid>/diffusivityModel` | Zone transport selection; `type dustyGas` defaults to `general`; explicit `dustyGasCoeffs/formulation wilke` selects the scalar approximation |
| `system/fvSolution` / `nCouplingIter` | Top-level electric coupling iterations per time step; default 3, minimum 1, read once at startup |
| `system/fvSolution` / `thermalSecant`, `thermalSecantMinDeltaT` | Optional secant stabilization of the main-mesh heat source; default `false` and 0.1 K (positive), read every thermal solve |
| `system/decomposeParDict` | Authoritative main method and processor count |
| `system/<region>/decomposeParDict` | Generated manual sub-mesh partition configuration |
| `0.orig/` | Initial-field templates, not current solver output |

Diffusivity model dictionaries do not need placeholder `speciesA`/`speciesB`:
the mixture driver sets actual pairs for binaryFSG/porousFSG. Explicit pairs
remain optional for standalone calls; supplying just one name is an error.
The internal `setSpecies()` interface remains active. The old `doBinary` setting
had no effect and has been removed from tutorial inputs and dead code comments.

DGM uses stateless `Foam::dustyGasDiffusion` functions with `scalarField`,
`scalarSquareMatrix` and OpenFOAM `LUsolve` for coupled face transport and its
scalar Wilke/Bosanquet approximation. The model list dispatches
the all-species `correctMixture(X, diffSp)` overload once per zone; a false return
retains the legacy per-species path. The existing three-argument
`correctMixture(X, diffSp, speciesIndex)`, `diffusivityModelList::correct()` and
`coupled()` interfaces remain available. The phase call sequence, dictionary
names and `dgmCorrection.<species>` fields are unchanged. Rebuild clients after
source changes; this is source compatibility, not a binary ABI guarantee.
The kernel is an internal implementation interface, not a standalone STL API.

Native region/reaction type checks use `isA`/`refCast`, or `dynamicCast` where
the mesh has ambiguous inherited runtime type information. Kinetic models use
`lookupObjectRef` for writable registered charge fields. DGM zone overlap is
checked once by `diffusivityModelList::reset`, before constructing face transport.
Composition conversion
operates in place on a local scalar buffer, checks both closures before any
file is written and handles inletOutlet inflow values separately from face
values. Select supported X patch types and inletOutlet species once per patch,
not per face; keep the current and inflow compositions independent. Charge
assembly uses the existing region maps directly for all three source/Jacobian
fields, without an additional mapping cache. Use native OpenFOAM input
diagnostics and physical range constraints. Do not add explicit NaN/Inf guards,
generic validation frameworks or repeated array/configuration checks in inner
kernels. Do not substitute arbitrary magnitude cutoffs for removed guards.

Nernst dictionaries contain the selected `type`, `RxnList` and model-specific
data. The `standard` model has no `pRef` requirement; it obtains pressure
effects from native `Ha(p,T) - T*S(p,T)` and applies a mole-fraction-only quotient.
`fixedValue` requires `E0` [V] and positive `pRef` [Pa], and applies
ideal-gas activities `X*p/pRef`. This reference pressure belongs only to
`fixedValue`, not the common base class. See the equilibrium-potential notes in
[numerics.md](numerics.md); flow pressure-reference settings are unaffected.

Electric control is read only from the main mesh's `electricControls/<region>`.
Each entry names a declared electric region and contains `mode galvanostatic`
or `mode potentiostatic`, `patchName`, optional `zoneName`, and either `ibar`
or `voltage`, using OpenFOAM `Function1`. Omit the entry to disable control.
Multiple controlled regions are supported. `maxPhiStep` is a positive voltage
step limit in that entry, default 0.2 V.

Regional settings are read only from sub-mesh `regionProperties` files. An absent
file gives an empty regional dictionary, which is valid only when the model
needs no settings (for example, a solid using native thermophysical data). Fluid
`type`/`phases` and electric `sigma` remain required in their sub-mesh files.
The main `regionProperties` remains mandatory. The phase-system selector and constructor
use the same sub-mesh dictionary. Restart after changing configuration.

Electrochemical properties retain `combustionModel electroChemicalReaction`
for runtime selection. The electrochemical wrapper derives directly from
`CombustionModel` because v2606 `ThermoCombustion` hard-codes the standard
filename. Its optional native chemistry model reads `combustionProperties`.
Without an electrochemical file, a reacting phase selects the native model
directly. Multiphase filenames retain OpenFOAM phase suffixes (for example,
`electroChemicalProperties.air`). Never select `electroChemicalReaction` from
the native chemical dictionary.

## Composition and inlet interfaces

The patch-field library provides generic phase-change thermal wall functions,
copied values, multiphase heat flux and utilization-driven velocity inlets.
Wall-boiling boundary conditions and their dedicated submodels are not included;
the dependent population-balance nucleation and IATE wall-boiling sources are
also excluded. Keep the generic phase-change base: the thermal phase system
uses its mass/latent-heat interface independently of boiling-specific models.

`ThermoPhaseModel` calls `prepareMoleFractionFields()` before native thermo
construction. Existing species Y files win. Missing Y files can be initialized
from `X.<species>[.<phase>]` with matching molecular weights. Converted Y files
are written to the working time directory, never to templates or over existing
Y inputs. Validate complete internal, boundary and inletOutlet inflow compositions
before writing. Coupled patches exchange values first. This is static input
conversion; arbitrary time-dependent or nonzero-gradient X conditions require
native Y conditions instead. Keep native Ydefault behavior when no X fallback
is requested. Reacting mixtures use the native mechanism's species ordering.
Generated Y inputs retain at least 17 significant digits; their precision is
independent of result-write settings. Restore the stream precision after writing.
Field reading, boundary compatibility and composition conversion have separate
responsibilities within compositionInput.C; no additional input-manager class
or persistent conversion state is used.

Computed mole fields retain phase suffixes. Use `moleFractionSpecies()` instead
of `.group()` when deriving chemical species from `X.<species>.<phase>` names;
the latter would return the phase and select incorrect diffusivity data.

`utilizationInletVelocity` belongs to the derived patch-field library. It reads
one explicit `current` Function1 or an `electricRegion` whose main control is
galvanostatic. It sizes globally integrated reactant inflow using `species`,
`electronNumber`, `utilization`, optional `currentFraction`, and native inlet
rho/Y/alpha. Do not evaluate it in the dictionary constructor: fluid fields are
created before the electric meshes. Preserve cloning/mapping and dictionary
serialization. Stock OpenFOAM tools need the patch library in controlDict `libs`.

Examples, units and limitations are in
[the composition and inlet guide](../../../tests/inlets/README.md).

## Mesh-addressing contract

Serial `*RegionAddressing` maps sub-mesh indices to main indices. Decomposed
`*ProcAddressing` maps processor-local indices to serial indices. The solver
also needs processor-local `*RegionAddressing`; serial indices are not usable
in its local array accesses.

| Map | Representation |
| --- | --- |
| `cellRegionAddressing` | Zero-based sub-mesh cell -> main cell |
| `faceRegionAddressing` | Signed `+/- (mainFace + 1)`; sign encodes orientation |
| `pointRegionAddressing` | Zero-based sub-mesh point -> main point |
| `boundaryRegionAddressing` | Sub-mesh patch -> main patch; `-1` for exposed internal cuts |

For each sub-mesh cell, `rank(subCell) == rank(mainCells[cellRegionAddressing[subCell]])`.
The inverse main-mesh cell lookup in `regionType` is local, not an MPI exchange.
Equal processor counts or geometrically similar splits do not satisfy this
constraint by themselves.

The partition helper composes serial region maps with native processor maps.
Face signs must compose and round-trip correctly. Original physical patches,
internal cuts and new processor patches require different handling. Do not
reorder decomposed meshes or fields to manufacture matching IDs, and do not
replace standard `*ProcAddressing` with region maps. Empty local sub-meshes
are valid, including OpenFOAM ASCII lists written as `0()`.

## Extension points

For a new kinetic model, inspect the abstract
`activationOverpotentialModel/` and template adapter
`ActivationOverpotentialModelTemplates/`, then an existing concrete model.
Register supported phase types in `ActivationOverpotentialModels.C` and update
`src/libSrc/fuelCellSystems/Make/files` if compilation units change. Follow the
same pattern for `nernstModel/` and `NernstModelTemplates/`. Interface-composition
adapters use `InterfaceCompositionModelTemplates/` in their own library.
The template files are `ActivationOverpotentialModelTemplate.H/.C`,
`NernstModelTemplate.H/.C` and `InterfaceCompositionModelTemplate.H/.C`.
Keep the original C++ template class names; only the filenames differ. The
`Template` filename suffix prevents collisions with lowercase base headers in
the flattened library lnInclude directory on case-insensitive filesystems.

Runtime selection, template instantiation and source compilation are separate
requirements: compiling a class does not ensure it can be selected from a case.
Keep model configuration dictionaries owned where lifetime spans constructor
locals; do not retain references to temporary per-reaction dictionaries.

For a new region or phase-system composite, inspect the `New` selectors and
runtime registration files as well as the class implementation. The long
`interfaceCompositionPhaseChangeDriftFluxSystem` name is a registered composite
in `solvers/driftFluxSystem/driftFluxSystems.C`, not a standalone class file.

Each tutorial's Makefile owns its complete commands, with `RUN_TOOLS` defaulting
to `$(CURDIR)/tools`. Both mesh helpers are bundled locally, so whole-case copies
run without a repository-relative include or external tools path. The root run
Makefile only dispatches to these local entry points. `RUN_TOOLS` remains an
optional developer override. The old `run/tools/case.mk` is retained for legacy
external users but is not included by current tutorials. Simple preprocessing,
parallel and cleaning shell scripts have been replaced by Make targets.

The shared Python helpers are CLI entry points, not a promised stable Python
API. If changing their functions, inspect imports: `partition_case.py` imports
`regions`, `ready` and `fingerprint` from `prepare_case.py`. Keep tutorial
Make recipes consistent with any CLI changes. Propagate common helper fixes to
the bundled tutorial copies; do not change the main/sub-mesh addressing contract.
