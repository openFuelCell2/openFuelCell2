# Numerical and physical invariants

These notes describe the current implementation. Re-read the affected model
before modifying its signs, source linearization or conservation properties.

## Electric coupling

`regions/electric/electric.C` solves

```text
-laplacian(sigma, phi) + jPrime * phi = jSource
```

| Field | Units / role |
| --- | --- |
| `phi` | V, potential |
| `i` | A/m2, conductive current density |
| `J` | A/m3, charge source in an electric region |
| `jPrime` | A/m3/V, reaction Jacobian contribution |
| `jSource` | A/m3, Newton-linearized source |

The reaction's fluid-side `j` and electric-side `J` are distinct fields and may
have different sign conventions. Trace stoichiometric `n` and both electron
and ion mappings before comparing them. For monotonic supported kinetics, the
assembled diagonal contribution is nonnegative. Preserve the electron/ion
source balance and the expansion point used by the actual relaxed
overpotential; do not silently linearize around an unrelaxed value.

Galvanostatic control solves two boundary-response potential problems and uses
the integrated linearized source `sum((jSource-jPrime*phi)*V)` to determine the
boundary voltage, limited by `maxPhiStep`. A reported target `ibar` therefore
tests the linearized constraint, not the final nonlinear reaction current.
Evaluate actual reaction currents after refreshing them at the final potentials
and compare their integrals, collector current and voltage. Record controlled
zone and collector area as well as sign conventions.

An all-Neumann potential needs an appropriate reference. Do not pin every cell
or infer physical accuracy from linear residual alone. Increasing coupling
iterations has a cost; the current loop re-solves only electric regions after
the first iteration, not flow and species.

Electric current is reconstructed from the potential Laplacian's face flux,
including its selected interpolation and correction scheme. Multiplying a
cell gradient by cell conductivity gives inconsistent interface currents and
Joule heat at conductivity jumps. Reaction-current attribution uses the same
flux convention. The analytic check is in `tests/electricCurrent/README.md`.

## Equilibrium potential and pressure

The solid-oxide surface mode in `surfaceElectroChemistry/` does not solve
electric equations or reuse volume charge sources. It closes
`E - V = etaA(j) + etaC(j) + ASR*j`, with signed `j` [A/m2], area-based
exchange currents and a positive ASR [ohm m2]. Both kinetic laws are symmetric
Butler-Volmer. Native species Gibbs energies include pressure once; the
remaining reaction quotient contains only mole fractions.

Its constant-current constraint integrates actual face currents and areas using
MPI reductions. This is an algebraic constraint at the pre-flow composition,
not proof of coupled steady-state convergence. Faraday production [kg/s per
face] has the opposite sign to gas-outward flux. The active-species mixed
condition includes both mass-average convection and the frozen DGM correction
on the left of YiEqn. The unsolved species carries the complementary flux.
Post-flow finalization closes written compositions and refreshes boundary
coefficients, without re-solving or relabelling the applied electrical state.
Reaction enthalpy minus electrical work supplies heat to adjacent solid cells;
do not add volume activation/Joule heat again. Only conformal translated
patches are currently supported. See `tests/surfaceReaction/README.md`.

`fuelCellSystem` owns surface-model lifetime and calls its correction once per
time step before regional transport. Finalization follows regional solves;
surface heat enters `mapToCell()` after regional thermal mapping. Keep that
order when changing application or system-level coupling.

Optional surface concentration orders use the same molar-concentration law as
volume kinetics. Area exchange currents equal volumetric reference values times
the represented catalyst thickness; do not copy values between A/m3 and A/m2.
Lumped ASR must represent the material stack being reduced. The local current
solve reserves half the global current-error budget using ASR as a lower bound
on d(deltaV)/dj, avoiding an inconsistent local voltage-tolerance floor.

The `standard` Nernst model evaluates species `Ha(p,T)` and `S(p,T)` at local
absolute pressure and temperature. Their Gibbs combination `Ha - T*S` already
contains the EOS pressure contribution. Its separate reaction quotient uses
mole fractions only; do not multiply those fractions by another `p/pRef`.
For perfectGas, `H(p,T) = 0` and `S(p,T) = -R*log(p/Pstd)`: the pressure
effect is carried by entropy, not by the ideal-gas enthalpy alone. The native
thermodynamic standard pressure remains part of the EOS convention.

The `fixedValue` model instead uses prescribed E0 at a positive, explicitly
configured `pRef` [Pa]. It computes
`E0 + R*T*(log(Q_X) + sum(nu_gas)*log(p/pRef))/(n*F)` for ideal-gas activities.
Its entropy diagnostics do not enter that voltage, so this explicit pressure
factor is not double counted. A separate condensed-water phase retains unit
activity, while same-phase water contributes to gas stoichiometry. Pressure
corrections cancel for an equimolar gas reaction. Fugacity and condensed-phase
Poynting corrections are not part of this model. Supply E0 for unit activities
at pRef and the intended temperature; it is not recomputed from native Gibbs
energy. If E0 already includes a working-pressure shift, use that pressure as
its reference, not an additional standard-pressure correction.

There is no shared Nernst `pRef` member or accessor. Only `fixedValue` owns and
requires that dictionary entry, with positive pressure validation.
Flow-equation `pRefCell`/`pRefValue` settings and native EOS reference states
are separate interfaces and must be preserved. See
[the pressure regression](../../../tests/nernst/README.md).

## Multiple electrochemical reactions

The orchestration interface is `activationOverpotentialModel::correctCharge()`.
It removes that reaction's previous contributions, invokes its model-specific
`correct()`, stores its new contributions and restores the sum from other
reactions. Six contribution fields cover `J`, `jPrime` and `jSource` on the
electron and ion meshes. Bypassing this wrapper can overwrite another pathway
or accumulate stale sources.

The electrochemical wrapper's `correct()` coordinates charge updates and native
chemistry. Its private `correctSpecies()` and `correctWater()` methods assemble
non-water and shared-zone water sources without changing that update order.

Changes must preserve repeat-call behavior and dictionary-order independence,
including reactions sharing a catalyst zone. Constant-current kinetics must
clear their Jacobian and provide a consistent source. Do not impose a blanket
`max(j, 0)` on reversible pathways. Preserve the model's actual phase-fraction
multiplier (`pow(s, gamma)` where used), not an assumed complement.

`reactionResolvedCurrent` is opt-in in electric regional properties. It creates
pathway source/current diagnostics and an `i.unassigned` remainder. Conductive
pathway responses are an attribution convention in a shared potential field,
not independently solved physical pathway potentials. They add auxiliary
linear solves; account for this overhead in performance comparisons.

## Dusty-gas transport

A runtime-selected `dustyGas` diffusivityModel defaults to `formulation general`
for coupled porous molecular/Knudsen face fluxes. Explicit `formulation wilke`
selects a scalar mixture/Bosanquet approximation of the shared resistance
system, not an equivalent general multicomponent closure. All parameters belong to the zone's
`dustyGasCoeffs` in the existing diffusivityModel dictionary, not a separate file.
The model list owns the general-form helper. Read
[the model guide](../../../tests/dustyGas/README.md) before changing it: raw
stationary-solid molar flux must not be added directly to mass-average advection.
The first implementation requires a single perfect-gas phase and inert-species
closure; it does not replace the pressure/total-flow equations. Tests are in
`tests/dustyGas/`; SOFC fuel/air porous zones select general DGM.

The internal kernel uses OpenFOAM `scalarField`, `scalarSquareMatrix` and
`LUsolve`, with `constant::physicoChemical::R` in molar SI units. There is no
separate hard-coded gas constant or persistent resistance-state cache. Run the
focused kernel check with `wmake tests/dustyGas` and `Test-dustyGas` in the
selected environment.

## Native chemical reactions and species

Keep electrochemical kinetics in `electroChemicalProperties`. Optional ordinary
chemical reactions use standard `combustionProperties`, together with the
selected model's chemistry
and thermophysical files. `run/SOFC_CO_H2/constant/fuel/` provides a concrete
`zoneCombustionProperties`, `chemistryProperties`, `reactions` and `thermo`
configuration. Do not revive the rejected custom inline `chemicalReactions`
format.

The zone wrapper selects `laminar`. With `integrateReactionRate false`, it uses
instantaneous rates; selecting EulerImplicit in chemistryProperties does not
mean an ODE is actually integrated in that mode.

Chemical rates are per phase volume and receive a phase-fraction multiplier in
the species/heat assembly. Electrochemical sources are assembled per bulk
volume. Do not multiply both identically without checking their definitions.
Positive species sources are explicit; sinks use the current implicit
linearization. Inert species still participate in reactions despite serving
the mass-fraction closure. Check all species, not just actively solved ones.

For shared water-producing pathways, preserve aggregated reaction-zone water
sources and compatibility checks for destination phase/ion region. Preserve
nonzero electron-stoichiometry checks and molar versus mass units in dissolved
water transfer. Validate stoichiometric mass and charge closure when extending
the reaction list.

SOFC_CO_H2 kinetics and some transport data are illustrative, not calibrated.
Startup or bounded fractions alone do not establish predictive performance.

## Dissolved-water transport

Surface water-storage diagnostics evaluate native fvc::ddt(lambda), matching
the equation scheme. Their storage term is zero for steadyState; a per-iteration
inventory increment divided by deltaT is not steady storage.

### Independent PEM surface mode

`pemSurfaceElectroChemicalModel` owns `membraneWaterTransport` on the solid
electrolyte sub-mesh. It solves fixed-site storage, diffusion and drag with
finite-rate boundary sorption, without potential fields or the legacy per-cell
reference feedback. Do not change `standardDWModel` to obtain this behavior.
The current-column mapping must be locally conservative and the membrane must
be a straight conformal extrusion. Area-specific membrane resistance is the
column integral of 1/sigma(lambda,T), not a resistance from mean lambda.

Reaction water enters cathode liquid; membrane gas/liquid exchange is separate.
Equal and opposite molar transfers feed the lambda boundary and fluid mass
rates. Check d(integral(rhoOnEW*lambda))/dt plus outward membrane water flux,
including boundary drag; a diffusion-only lambda gradient is not sufficient.
Coefficients remain frozen during each conservative water solve. Native bulk
evaporation/condensation remains owned by the existing phase system.

The injected boundary phase fractions are an absolute-volume-flux allocation,
not a wetted-area correlation. Physical wet-contact weighting uses adjacent
liquid inventory. The alpha transport callback and single-phase pressure
boundary preserve prescribed fluxes before final field synchronization; do not
hide errors by checking only after the model reapplies its boundary values.
Hydration-dependent membrane resistance replaces, rather than augments, any
membrane contribution in contactASR. Native liquid hPolynomial/icoPolynomial
thermo supplies full liquid Gibbs/enthalpy values. Sorption heat uses one bound
water enthalpy referenced to liquid, while native bulk latent heat is not added
again. See the independent PEM case/test guide for limits.

### Existing volume-mode membrane model

`dissolvedModels::standardDWModel::solve()` retains the global sorption-feedback
reference treatment. Before matrix relaxation and solution, it computes
`iDot = gSum(dmdt*V)/gSum(V)` and calls
`setReference(cell, lambda[cell] + iDot*relax, true)` for every local cell.
The reductions must cover all MPI ranks; preserve `forceReference=true` and the
model's `standardCoeffs/relax` feedback. This is not interchangeable with setting
one reference cell. Keep the transport equation, feedback and solve order intact
during documentation or formatting changes.

## Thermal equation

Continuous-phase temperature is owned by the main mesh. Map it into the actual
phase T field, close composition before updating properties, and recompute he
from p,T for that continuous phase. Inverting old he after changing composition
creates an artificial temperature change and feeds it into reaction kinetics.
Non-continuous phases retain their own energy equations. The native surface
field checker perturbs composition and verifies preservation of imposed T.
Gas-model composition wraps the anisothermal update; the reacting wrapper
evaluates sources last, after density and mole fractions are current. Species
equations obtain sources through the shared virtual reactionRateMatrix API.
`tests/thermoCoupling` checks this ordering against an explicit kinetic law.

The single-phase PIMPLE loop corrects momentum and pressure before species.
The first species equation must use an established mass flux when surface
reactions prescribe a nonzero boundary transfer. A zero initial internal flux
with an active reaction can exhaust a species before the pressure solve.

Each physical region supplies native thermophysical data through
`thermophysicalProperties`. Fluid storage uses phase*rho*Cp and solid storage
uses rho*Cp; these coefficients are mapped to the main mesh. The existing
`porousZones` conductivity treatment mixes solid conductivity with the fluid
contribution. Its Cp entry does not add separate skeleton heat storage. Preserve
the native advection and conduction paths when changing the energy equation.

`src/appSrc/EEqns.H` solves the main energy equation with mapped `QdotCell`.
Its heat linearisation is `Q(Tk) + min(dQdotdT,0)*(T-Tk)`: negative derivatives
are implicit and positive derivatives remain explicit through native SuSp.
The compensation uses the current source-evaluation temperature, not physical
oldTime. Each repeated correction re-anchors at its new source-evaluation state.

The electrochemical heat derivative is not a complete coupled Newton
derivative: current/overpotential dependencies are not all differentiated.
Do not advertise it as a full thermal Newton method. Optional `thermalSecant`
adds the stabilizing part of `-(q_k - q_{k-1})/(T_k - T_{k-1})` for the explicit
source `q`, anchored at `T_k`; fixed points are unchanged. Check total heat budget,
temperature extrema and drift, thermal boundary fluxes and time-step
sensitivity in addition to electric convergence.

PEMFC, PEMEC, HTPEMEC, hydrogenPump and the SOFC/SOEC tutorials set temperature
relaxation 1, which enforces diagonal dominance without under-relaxing; SOEC
also sets `thermalSecant`.
Relaxation below 1 nearly freezes smooth global thermal modes on thin
conducting cells. SteadyState removes the solid heat-capacity
term, so that damping is numerical storage. SOFC, SOEC and SOFC_CO_H2 use
electrode overpotential relaxation 0.9. The openFuelCell tutorials
configure twelve electric corrections; surface mode still runs once per outer
step. Native CHT does not use nCouplingIter.
Validate actual nonlinear charge balance alongside its mapped heat; the printed
linearised galvanostatic target alone is insufficient.

## Drift-flux and phase-change status

Runtime registration of `interfaceCompositionPhaseChangeDriftFluxSystem`
establishes model availability, not completeness or stability. Trace the
composite through `InterfaceCompositionPhaseChangePhaseSystem`,
`PhaseTransferPhaseSystem`, `TwoResistanceHeatTransferPhaseSystem` and
`driftFluxSystem`.

Before claiming readiness, audit complementary phase-fraction bounding,
residual-alpha handling, relative-velocity updates, phase-flux denominators,
porous/capillary corrections, and consistent phase-change sources in momentum,
continuity and species. A bounding helper in another solver does not prove
drift-flux uses it. Check transient versus steady/local-time-step settings.

The user previously deferred mixture-case testing pending model improvement.
Do not restart those tests as an incidental documentation or mesh task; a new
explicit request can change that scope. Do not infer readiness of an absent
PEMFC_MIXTURE case or a model mentioned only in historical reports.

## Isothermal lithium-ion battery

`cellProperties/battery` activates a separate DFN coupling path. The initial
module assumes a binary electroneutral ideal electrolyte, constant intrinsic
transport/transference number, spherical single-material active particles and
symmetric Butler-Volmer kinetics. It prescribes temperature; do not apply the
fuel-cell gas Nernst or DGM models to the electrolyte.

Positive jF denotes oxidation. With as=3*activeFraction/radius, electronic
charge has source -as*jF, ionic charge +as*jF, and outward particle lithium flux
jF/F. For constant transference number tPlus, the salt equation has source
(1-tPlus)*as*jF/F. Porosity multiplies salt storage; effective D/kappa use the
zone's porosity^bruggeman. Use a common face conductivity for the Laplacian and
diffusion-potential flux at material interfaces. One global ionic gauge fixes
the reference; collector currents must be equal/opposite in amperes.

Every physical step repeats electronic charge, ionic charge, salt transport and
radial diffusion corrections. Native oldTime storage retains the same previous
physical state throughout these corrections; capacity must not be accumulated
per correction. Radial diffusion uses spherical finite volumes and backward
Euler. Native csN fields carry every shell state through decomposition,
reconstruction and restart; derived surface concentration alone is insufficient.

`batteryTolerance` controls interfacial-current changes normalized by jRef,
concentration corrections, actual collector/reaction closure and local ionic
charge residual normalized by integrated exchange current.
`nCouplingIter` is a maximum; failure to satisfy either stops the time advance.
The current controller's printed linearized target is not the convergence test.
The initial model uses global Euler and a fixed physical time step; the existing
flow-Courant controller does not assess battery transient accuracy.

### Nernst-Planck electrolyte

Select `nernstPlanckElectrolyte` for explicit stationary ideal dilute ion
transport. Ni=-DiEff*grad(ci)-zi*DiEff*F/(R*T)*ci*grad(psi), with
DiEff=porosity^bruggeman*Di. Solve N-1 transient concentrations and determine
one charged counter-ion from sum(zi*ci)=0. The active Li+ source is J/F;
other species have no reaction source in this battery model. Physical current
is F*sum(zi*Ni), and its divergence equals J. No independent conductivity or
transference number is read by this branch.

The species migration interpolation supplies the face concentration in the
potential conductivity too. Diffusive current uses each native species
Laplacian flux, including face orientation and corrections. Use conservative
Gauss convection; bounded forms that subtract div(migration)*c do not represent
the same ion balance. The examples select Gauss upwind and verify its spatial
convergence. Preserve oriented metadata on nPhi.* and iPhi when reconstructing.

Kinetics uses psi+R*T/F*log(c.Li/cRef) in the electrode OCP reference. This
chemical-potential transformation explains why the binary model's diffusion
potential coefficient cannot simply be reused with physical psi. Boundary
data must satisfy electroneutrality. Zero concentration gradient blocks an ion
only when its normal migration flux also vanishes. The sealed example pairs
zeroGradient concentration with zeroGradient psi; reservoir tests prescribe
compatible concentration and potential values.

Ideal dilute NP omits ion-ion interactions, activity corrections and resolved
space-charge layers. It is not a calibrated replacement for concentrated
battery electrolyte transport. LIB_NP uses 10 mol/m3 and 10 uA to demonstrate
this branch, with a fixed coupling cap of 1000 for its weak ionic conductivity.
