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

## Equilibrium potential and pressure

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

`dissolvedModels::standardDWModel::solve()` retains the global sorption-feedback
reference treatment. Before matrix relaxation and solution, it computes
`iDot = gSum(dmdt*V)/gSum(V)` and calls
`setReference(cell, lambda[cell] + iDot*relax, true)` for every local cell.
The reductions must cover all MPI ranks; preserve `forceReference=true` and the
model's `standardCoeffs/relax` feedback. This is not interchangeable with setting
one reference cell. Keep the transport equation, feedback and solve order intact
during documentation or formatting changes.

## Thermal equation

Each physical region supplies native thermophysical data through
`thermophysicalProperties`. Fluid storage uses phase*rho*Cp and solid storage
uses rho*Cp; these coefficients are mapped to the main mesh. The existing
`porousZones` conductivity treatment mixes solid conductivity with the fluid
contribution. Its Cp entry does not add separate skeleton heat storage. Preserve
the native advection and conduction paths when changing the energy equation.

`src/appSrc/EEqns.H` currently solves the main energy equation; it is not
disabled. It includes `QdotCell`, an implicit `dQdotdTCell` contribution and an
old-time temperature compensation term. Inspect that equation and reaction
heat construction together before changing the linearization anchor.

The electrochemical heat derivative is not a complete coupled Newton
derivative: current/overpotential dependencies are not all differentiated.
Do not advertise it as a full thermal Newton method. Check total heat budget,
temperature extrema and drift, thermal boundary fluxes and time-step
sensitivity in addition to electric convergence.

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
