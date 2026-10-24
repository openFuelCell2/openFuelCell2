# Dusty-gas species transport

## Scope

`dustyGas` is a runtime-selected `diffusivityModel`, configured in the existing
`constant/<fluid>/diffusivityModel` file. Each porous-zone entry chooses
`formulation general` (the default, coupled face fluxes) or explicitly selects
`formulation wilke` (the scalar mixture approximation). No additional transport
configuration file is needed. SOFC uses general DGM; legacy `porousFSG`, `binaryFSG` and
other model types remain available without changing their dictionaries.

The first implementation supports one ideal-gas phase (`alpha=1`,
`equationOfState perfectGas`), an `inertSpecie` closure and active non-inert
species. Unsupported phase/thermodynamic configurations stop with an error.
No Cantera installation or additional numerical library is required.

This is a **mass-average species closure inside the existing flow solver**, not
a standalone stationary-solid DGM pressure/total-flow solver. Mixture momentum,
Darcy/Forchheimer resistance, continuity and thermal transport remain unchanged.
Thermal diffusion, thermal transpiration, surface diffusion, anisotropic pore
geometry and gas/liquid extension are not implemented.

## Constitutive equation and reference frame

For local temperature T and absolute pressure p, the kernel solves

```text
H_ii = 1/D_Ki_eff + sum(j != i, X_j/D_ij_eff)
H_ij = -X_i/D_ij_eff
H N = -(p grad(X) + X grad(p))/(R T)
D_ij_eff = (epsilon/tau) D_ij_Fuller
D_Ki_eff = (epsilon/tau) (d_pore/3) sqrt(8 R T/(pi W_i))
```

Here N is in mol/m2/s and W in kg/mol. The Fuller correlation uses the existing
repository diffusion-volume table; molecular weights come from the selected
thermodynamics for the general flux, and from the existing Fuller molecular-
weight table for the scalar diagonal. `dPore` is a **diameter**, not a radius, and tortuosity follows
the repository's `epsilon/tau` convention, not `epsilon/tau^2`.

The full stationary-solid DGM can additionally contain a permeability-driven
Darcy term. That contributes a common velocity proportional to X to N and
cancels on transformation to the mass-average diffusion frame:

```text
j_i = W_i N_i - Y_i sum(k, W_k N_k)
sum(i, j_i) = 0
```

The pressure-gradient diffusion term above is retained. Do not add the raw DGM
molar flux to `alphaRhoPhi*Y`: doing so would mix reference frames and count bulk
transport twice. The existing flow pressure is used, without imposing the
stationary-solid DGM total-mass-flow constraint. This distinction matters when
comparing against non-equimolar porous-membrane measurements.

The constitutive basis is documented in the
[Cantera DGM reference](https://cantera.org/3.1/cxx/dc/de6/classCantera_1_1DustyGasTransport.html).
The code here is an independent implementation with the mass-average coupling
described above; it does not reproduce Cantera's complete transport subsystem.

## Finite-volume coupling

`Foam::dustyGasDiffusion` contains two stateless operations: `coefficients()`
assembles molecular/Knudsen resistances and the scalar Wilke/Bosanquet
approximation; `flux()` uses the same assembly and OpenFOAM `LUsolve` for the
coupled flux. Fields use `scalarField` and the local resistance matrix uses
`scalarSquareMatrix`. No custom matrix solver, persistent state cache or STL
adapter is needed. This kernel is internal; the runtime-selected model,
dictionary and phase-facing interfaces remain unchanged.

The model layer supplies matched species arrays, normalized nonnegative X and
positive temperature/pressure and molecular/pore data. The kernel performs
coefficient and flux calculations directly through void functions; it has no
per-call validation/status layer or explicit NaN/Inf guards. Native dictionary
reads validate pore dimensions and physical parameter ranges. No persistent
species-data cache is added.

`diffusivityModelList::correct()` dispatches complete-mixture models once per
zone before falling back to the existing per-species interfaces for other
models. `dustyGas::correctMixture(X, diffSp)` updates all coefficients in one
cell traversal; the existing one-species overload remains callable. The inert
coefficient is also populated, although its species equation is not solved.

The diffusivity-model list owns the coupled helper and builds its face masks
from models selecting `general`; the phase model no longer owns a separate
transport configuration. Each dustyGas model supplies a Wilke/Bosanquet diagonal:

```text
D_i,mix = sum(j != i, X_j) / sum(j != i, X_j/D_ij)
D_i,Wilke = (epsilon/tau) / (1/D_i,mix + 1/D_Ki)
```

The pure-species limit uses zero molecular resistance and a finite Knudsen
coefficient. `wilke` uses this diagonal in the ordinary species equations and
does not create DGM correction fields or solve a coupled face system. It has no
explicit pressure-diffusion term. `general` uses the same diagonal as an implicit
preconditioner and adds the coupled correction below. The two formulations are
not claimed to be equivalent for a multicomponent gas.

`MultiComponentPhaseModel::correctThermo()` updates the face correction from a
common species snapshot. `YiEqn()` keeps the existing implicit scalar diffusion
operator and adds the divergence of the deferred correction on its left side:

```text
correction_i = porousWeight * (DGM_massFlux_i - baseline_FickFlux_i)
```

Outside selected zones, this correction is zero. Porous-zone masks and weighted
pore properties use explicit linear face interpolation; at a channel/porous
interface this blends Fick and DGM closures. It is not a sharp-interface
resistance reconstruction. The unsolved inert species carries the negative sum
of other baseline fluxes, so the correction preserves total mixture mass.
Internal faces share one correction; normal OpenFOAM divergence provides the
equal/opposite cell contributions.

This is a segregated deferred-correction method, not a fully implicit block
species solve. Check iteration/time-step sensitivity for stiff diffusion. The
usual solver clipping/normalization remains in place; bounded mass fractions
alone are not a complete global species-conservation check. On non-orthogonal
meshes also check consistency between the selected snGrad and laplacian schemes.

`dgmCorrection.<species>` surface fields are written in kg/s for inspection.
They represent the difference from the implicit baseline, not total species
flux or total DGM molar flux.

## Configuration

Edit a zone entry in `constant/<fluid>/diffusivityModel` (or the existing
phase-grouped `diffusivityModel.<phase>`). For example:

```foam
acl
{
    type dustyGas;
    dustyGasCoeffs
    {
        formulation general; // Default if omitted; wilke selects the approximation.
        Tname T;
        pName p;
        porosity 0.3;
        tortuosity 1.8;
        dPore dPore [0 1 0 0 0 0 0] 1.333333e-6;
    }
}
```

All named zones must exist and must not overlap. Parameters must satisfy
`0 < porosity <= 1`, `tortuosity >= 1`, and positive length-valued `dPore`.
Every species needs a positive Fuller diffusion volume. Configuration is read
at startup; restart the process after changing it.

Channel entries can remain `binaryFSG`; other zones can use `wilke` or the
existing model types. Keep pore parameters identical when comparing forms.
`speciesA`/`speciesB` are not required in solver dictionaries: the mixture
driver supplies the actual pair to binaryFSG/porousFSG before evaluation, and
dustyGas obtains the full composition directly. Optional explicit pairs remain
supported by legacy binary models for direct calls; both names must be supplied
together and must exist in the Fuller tables. `setSpecies()` remains necessary
internally.
For general DGM, `Tname T` and `pName p` are required if specified; the flux uses
thermodynamic T and absolute p, not hydrostatic-reduced `p_rgh`. All pore settings
belong in `diffusivityModel`.

## Build and reproducible SOFC tests

Load OpenFOAM-v2606, build the modified library and rebuild the application if
its dependencies require it:

```bash
wmake -j 4 libso src/libSrc/fuelCellSystems
wmake src/appSrc
```

The kernel test uses the selected OpenFOAM environment and the rebuilt project
library. Build and run it with the standard OpenFOAM tools:

```bash
wmake tests/dustyGas
Test-dustyGas
```

With newly built tools/libraries first on PATH/LD_LIBRARY_PATH, run from the
repository root:

```bash
python3 -B tests/inlets/run_feature_case.py \
    --output /tmp/sofc-dgm-check --steps 3 --mpi
python3 -B tests/configuration/run_configuration.py \
    --output /tmp/sofc-configuration-check --steps 3
```

Each output directory must be new. The integration runner copies the shipped
`SOFC_X` configuration, prepares fresh meshes and checks general DGM in
all six porous zones, expected step counts, finite species fields, bounds/closure
and internal-face correction-sum conservation in serial and on both MPI ranks.
Serial corrections must be nonzero in both fluid regions. Empty or inactive
processor-local portions are allowed. Correction closure is checked to
`max(1e-20 kg/s, 1e-5 * max(abs(correction)))`; this is not a global species
balance including boundary fluxes and reaction sources.

The configuration runner checks the shipped SOFC general formulation, equality
of omitted/explicit general selection, explicit Wilke with no coupled correction
fields, mixed general/Wilke zones and invalid formulation rejection. Binary/ternary kernel
behavior is checked separately by the OpenFOAM kernel test. Complete logs and
`summary.json` stay in each output directory; source tutorials are untouched.
The SOFC dictionaries retain `steadyState` discretization, so time labels are
pseudo-iteration labels, not a resolved transient study.

These tests establish implementation/startup behavior, not calibrated electrode
performance, mesh independence or steady-state convergence. Compare final
nonlinear reaction-current integrals as well as voltage and heat balance before
claiming an operating-point prediction or a convergence speedup.

See [../VALIDATION.md](../VALIDATION.md) for the current v2606 checks.
