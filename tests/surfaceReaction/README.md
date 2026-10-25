# Independent surface-electrochemistry checks

The implementation stays in `fuelCellSystems/surfaceElectroChemistry`.
`fuelCellSystem` owns the optional model, updates it before regional transport,
finalizes it after transport and gathers its heat during main-mesh mapping.
The existing `openFuelCell` executable calls the unified system interface.
Volume electrochemistry and its potential loop are not used in this mode.

Both surface cases configure `surfaceElectroChemistry` in main
`constant/cellProperties`. The factory selects `type solidOxide` (default) or
`type pem` from that subdictionary. Omitting it retains volume mode.

## Build and run

Load OpenFOAM-v2606 and place freshly built project binaries and libraries first
on PATH/LD_LIBRARY_PATH. From the repository root:

```bash
wmake libso src/libSrc/fuelCellSystems
wmake src/appSrc
wmake tests/surfaceReaction
wmake tests/surfaceReaction/fields
Test-surfaceReaction
python3 -B tests/surfaceReaction/run_surface.py \
    --output /tmp/openfuelcell-surface-check --steps 3 --mpi
```

Use a new output directory. The runner copies `run/SOFC_surface` through shared
`tests/case_tools.py`; it does not remesh or run the shipped tutorial in place.
MPI checks additionally require the project `decomposeParID`, custom `topoSet`
and native OpenFOAM decomposition/reconstruction tools.

## Coverage

- Local signed current closure against prescribed-current voltages: zero,
  positive, negative and high current.
- Native boundary fields: full advective plus diffusive Faraday species
  flux, including the frozen DGM correction; net velocity mass flux and
  boundary composition closure. The field checker also assembles YiEqn and
  checks its actual boundary matrix flux.
- Initial uniform and later nonuniform compositions, without advancing the
  reaction model from a boundary-condition callback.
- Constant-current, constant-voltage and reversed-current solver startup.
  Uniform-state constant-current/constant-voltage results must agree.
- Written species bounds and closure, actual mass rates on both gas patches,
  equivalent Faraday current and equality of generated and mapped heat.
- Restart versus an uninterrupted next step.
- Rejection of geometrically incompatible patch mapping.
- Two-rank through-thickness decomposition: the paired gas reaction faces
  reside on different ranks. The suite checks native distributed boundary
  fluxes, launches `openFuelCell -parallel`, reconstructs fields and compares
  the initial electrical closure with serial.

The dictionary `surfaceReactionState` contains globally reduced scalars.
Native reconstructPar does not reconstruct dictionaries: the MPI check reads
that state from processor0 and reads reconstructed fields from the case root.
A few ppm of tolerance in the Python Faraday comparison accommodates the
native OpenFOAM Faraday constant; the C++ field checks use actual native
transport coefficients and do not rely on rounded log output.

## Physical and numerical scope

### Low-temperature PEM extension

The independent `type pem` implementation uses the same executable and a
separate membrane-water/phase-flux path. With freshly built artifacts, run
`python3 -B tests/surfaceReaction/run_pem.py --output NEW_DIRECTORY --mpi`.
The runner checks initially absent liquid formation, actual native phase-flux
preservation before post-flow synchronization, membrane storage plus outward
water flux, hydration-dependent resistance, a sealed-membrane inventory,
restart, heat mapping and distributed membrane current/resistance columns.
`Test-surfaceReactionFields` also checks the native gas-species and velocity
boundary flux algebra for either surface type. See the
[PEMFC_surface guide](../../run/PEMFC_surface/README.md) for constitutive laws,
phase boundary closure and limitations. These tests are startup/conservation
checks, not calibration or converged low-temperature performance validation.

The supplied PEM tutorial is steady. This conservation runner explicitly
switches main, fuel, air and membrane storage to Euler in its disposable copy.
The native field checker also perturbs composition at imposed temperature and
verifies that thermodynamics preserves that continuous-phase temperature.

### Solid-oxide mode

This is one paired reaction between single-phase gases with inert-species
closure, symmetric Butler-Volmer kinetics and translated conformal static
patches. `ASR(T)` [ohm m2] and `j0(T)` [A/m2] use native Function1; targets use
Function1 of simulation time. Native gas Gibbs energy provides pressure
dependence once. No electric mesh or separate potential PDE is present.
Reaction temperatures come from main-mesh face interpolation, not independently
reconstructed gas-temperature patch values; this preserves restart consistency.

Current and voltage are closed at the pre-flow state and held fixed during a
segregated step. Post-flow finalization updates composition, thermodynamic and
boundary coefficients without changing the applied electrical state. Matching
the imposed current does not demonstrate nonlinear coupled convergence.

Heat deposition conserves total reaction enthalpy consumption minus electrical
work and places that heat in cells adjacent to the selected solid patch.
It does not resolve through-thickness potential or distribute Joule heating
through the electrolyte volume. The ordinary SOFC case is not an equivalent
reference solution for this simplified physical model.

Short completion, small boundary algebra errors and bounded/normalised species
do not validate calibrated kinetics, mesh/time-step independence or converged
SOFC/electrolysis performance. In particular the reversed-current test uses
the original SOFC feeds, not a physically validated electrolyzer feed.
