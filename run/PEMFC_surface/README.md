# PEMFC surface reaction

This case uses the existing `openFuelCell` executable with `type pem` in the
`surfaceElectroChemistry` subdictionary of `constant/cellProperties`.
The anode is humid single-phase gas; the cathode contains gas and liquid water.
Reaction water enters the
cathode liquid. There are no electronic or ionic potential equations.

## Run

Load OpenFOAM-v2606 and build the current project before running:

```bash
make mesh
make srun
# Or configure system/decomposeParDict, then:
make parallel
make run
make reconstruct
make view
make plot
```

The case owns its Makefile and both preparation helpers in `tools/`.
Copy the entire directory to work elsewhere. The standard mesh preparation
uses the existing physical/electrical split passes in staging but installs only
the declared physical regions: air, fuel, electrolyte and interconnect.
Partition only the main mesh; the helpers inherit its IDs for sub-meshes.

The default configuration runs 240 steady outer iterations and writes fields
every 120 steps. Air phase fractions use localEuler; the other time derivatives
use steadyState. The time label is
an iteration coordinate. Check voltage, temperature and water-field changes
before accepting a steady state. The focused water-budget tests explicitly
select physical Euler time on disposable copies.

## Required configuration

| Input | Role |
| --- | --- |
| `constant/regionProperties` | Physical regions and `surfaceControls/cell1` current/voltage Function1 |
| `constant/cellProperties` / `surfaceElectroChemistry` | `type pem`, phase/patch names, kinetics, contact resistance, membrane and sorption data |
| `constant/fuel/regionProperties` | Humid single-phase multicomponent gas |
| `constant/air/regionProperties` | Native two-phase composition/phase-change system with multicomponent gas and pure liquid |
| `constant/<gas>/diffusivityModel[.<phase>]` | Native binaryFSG/porousFSG gas diffusion; current dustyGas requires alpha=1 and is not used |
| `constant/<region>/thermophysicalProperties[.<phase>]` | Native gas, liquid and solid material data |
| `0.orig/<fluid>/` | Species, phase fractions, phase velocities, pressure and temperature |
| `0.orig/electrolyte/lambda` | Independent membrane water content; no phi field |
| `system/electrolyte/fvSchemes,fvSolution` | Conservative lambda equation, including the selected storage scheme, drag divergence and diffusion |
| `system/<fluid>/fvSchemes,fvSolution` | Native flow/species/phase-fraction algorithms |
| `system/fvSolution` | Main T: PBiCGStab with DILU, tolerance 1e-10, maximum 200 iterations, no equation relaxation |
| `system/controlDict` | Loads libfuelCellSystem.so for the dedicated boundaries and native tools |
| `system/blockMeshDict,topoSetDict.*` | Main geometry and split-region/zone preparation |
| `system/decomposeParDict` | Main partition method and processor count |

Gas phases do not select volume electrochemistry. The legacy membrane-water
solver is not used or modified by this configuration.

## Independent membrane model

The existing solid `electrolyte` sub-mesh owns lambda through
`membraneWaterTransport`. The equation contains fixed-site storage,
water diffusion and electro-osmotic drag:

`d(rhoOnEW*lambda)/dt + div(nd*ionicCurrent/F, lambda)
 - laplacian(rhoOnEW*Dwm, lambda) = 0`.

`rhoOnEW` is mol of fixed sites per m3. Here `nd` is the coefficient in
`nDrag = nd*lambda`, retaining the existing material convention. Dwm and
conductivity use the existing membrane material correlations, without altering
`standardDWModel` or its historical feedback treatment.

Native FaceCellWave labels straight through-plane current columns;
mapDistribute transfers column values and sums resistance across MPI ranks.
The model rejects nonconservative columns. This is a planar, conformal,
extruded-membrane approximation, not a lateral current-distribution solution.

Membrane resistance is integrated from `1/sigma(lambda,T)` in each column.
`contactASR(T)` [ohm m2] represents unresolved electrode/contact resistance;
it must not include the resolved membrane resistance again. `j0(T)` is A/m2,
multiplied by gas availability to power 1.5 and optional concentration factors
`product((c/cRef)^ksi)` from each electrode's `species` dictionary. Concentration
is native `rho*Y/W` in mol/m3; `cRef` has the same units. Omitting `species`
retains concentration-independent kinetics.

The supplied area exchange currents are reduced from the PEMFC volume inputs
over a 20-micrometre catalyst layer: 1e8*20e-6 = 2000 A/m2 on the anode and
120*20e-6 = 0.0024 A/m2 on the cathode. The concentration references/orders are
the same as the volume case. A collapsed catalyst layer and constant additional
resistance do not reproduce all distributed ionomer/kinetic effects. The
sorption parameters are illustrative, not experimentally calibrated.

## Water interfaces and boundary conditions

Finite-rate sorption uses native saturation pressure and gas water activity.
Liquid-contact weighting uses the adjacent liquid inventory. It does not use
residualAlpha or the numerical injection fraction. Gas and liquid rates [m/s]
and liquid-equilibrium lambda are specified in
`surfaceElectroChemistry/membrane/transfer` in `constant/cellProperties`.

- `membraneWaterContent` balances diffusion, drag and the combined sorption law.
- `surfacePhaseMassFraction` applies gas-species reaction/exchange fluxes with
  phase-weighted diffusion and mass-average convection.
- `surfacePhaseFraction` allocates the boundary fractions from the prescribed
  absolute phase volume fluxes and supplies their volume flux directly to alpha
  transport. This allocation is a flux boundary closure, not a wet-contact model.
- `surfacePhaseMassFluxVelocity` uses that same allocation to avoid dividing
  by a vanished interior liquid fraction.
- The single-phase anode uses `surfaceMassFluxPressure` to preserve the imposed
  mass rate directly in pressure correction. The two-phase cathode uses native
  `fixedFluxPressure`.

The cathode starts with zero liquid inventory. A nonzero prescribed liquid
inflow creates liquid through the phase equation, without residual inventory
injection. All boundary evaluations consume stored fluxes; they never advance
the electrochemical or membrane solver.

Reaction heat is full liquid-water reaction enthalpy consumption minus
electrical work. Sorption heat uses one bound-water enthalpy referenced to liquid
water by `membrane/sorptionHeat` [J/mol]; native gas/liquid enthalpies account for
the remaining difference. Native bulk evaporation/condensation and interphase
heat transfer remain in the phase system and are not added again at the membrane.

## Outputs and verification scope

`surfaceReactionState` records voltage, ibar, membrane resistance, membrane
water inventory, total outward membrane water flux, water-balance error,
interface exchange error, phase-flux error measured before final synchronization,
and reaction/sorption/mapped heat. Storage in `waterBalance` uses the selected
native ddt scheme, so the storage term vanishes for steadyState.

Membrane fields include lambda, Dwm, membraneConductivity, membraneCurrent and
membraneWaterDrag. Gas/phase fields named surfaceSpeciesMassFlux and
surfacePhaseMassFlux are produced rates [kg/s per face], positive into the fluid.
MPI scalar dictionaries remain under processor directories after native field
reconstruction.

The electrical state is closed at the pre-flow state, followed by a conservative
membrane solve and native flow/species transport. This is a segregated coupling
scheme; monitor its convergence. This prototype requires the
fuel-cell current direction; a liquid-fed PEM electrolyzer needs its own phase
routing/configuration. Freezing, swelling and nonconformal/curved current paths
are not included.

Run `python3 -B tests/surfaceReaction/run_pem.py --output NEW_DIRECTORY --mpi`
from the repository root with matching artifacts. See
[the focused test guide](../../tests/surfaceReaction/README.md).
