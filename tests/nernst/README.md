# Nernst pressure convention

Current environment and verification results are in
[../VALIDATION.md](../VALIDATION.md).

`standard` obtains reaction Gibbs energy from species `Ha(p,T) - T*S(p,T)`
at the local absolute pressure and temperature. Its additional reaction
quotient uses mole fractions only. Multiplying those fractions by a separate
`p/pRef` would count the thermodynamic pressure correction twice.

For the native perfectGas EOS, the enthalpy correction is zero and the
entropy correction is `-R*log(p/Pstd)`. Thus it is the Gibbs combination,
not ideal-gas Ha alone, that carries pressure dependence. Native EOS reference
states are retained. The Nernst base class has no pRef member/accessor, and
`standard` does not require a pRef entry. Flow `pRefCell` and `pRefValue` are
unrelated and remain unchanged.

## Prescribed reference potential

`fixedValue` instead evaluates ideal-gas activities explicitly:

```text
E = E0 + R*T/(n_e*F) * log(Q_a)
Q_a = Q_X * (p/pRef)^sum(nu_gas)
Q_X = product(max(X_i, residualY)^nu_i)
```

The signs of `nu_i` and `n_e` are those of `RxnList`. Pressure terms are
accumulated as `sum(nu_gas)*(log(p) - log(pRef))` to avoid overflow from an
explicit pressure ratio. Same-phase water participates in gas activities;
a separate condensed-water phase retains unit activity. Fugacity and
condensed-phase Poynting corrections are not included.

Supply E0 at unit gas activities, the specified reference pressure and the
intended temperature. E0 is not recalculated from native Gibbs energy. The
model computes entropy diagnostics, but they do not enter its voltage formula,
so this explicit pressure correction is not counted twice. If E0 already
contains a working-pressure shift, use that pressure as its reference.

Example for the SOFC air half-reaction (illustrative E0, not calibrated):

```foam
nernstModel
{
    type fixedValue;
    E0 -0.55;          // Reference voltage [V] at unit gas activities.
    pRef 101325;       // Required positive reference pressure [Pa].
    RxnList (O2 -0.5 e -2);
}
```

`pRef [1 -1 -2 0 0 0 0] 101325;` is also accepted. Invalid dimensions,
missing pRef and nonpositive reference pressures are rejected.
This key belongs only to `fixedValue`; do not add it to standard tutorials.

## Regression

Load OpenFOAM-v2606 and put the freshly built project binaries and libraries
first on PATH/LD_LIBRARY_PATH. From the repository root:

```bash
python3 tests/nernst/run_pressure.py --output NEW_DIRECTORY
```

The script prepares SOFC on disposable copies. Standard cases omit pRef;
fixedValue cases specify their model-local reference. Doubling pressure from
100000 to 200000 Pa must shift both models' first uniform-state air potentials
by `R*T*log(2)/(4*F)` at 973.15 K, with zero shift for the equimolar H2/H2O
half-reaction. It also doubles pRef alone, doubles pressure and pRef together,
checks explicit pressure dimensions and rejects missing, zero, negative or
dimensionally invalid references. Comparisons allow 2e-6 V for printed
diagnostic precision. Initial potentials are compared before a flow solve.

Each valid variant completes one step; these checks establish the pressure
convention and startup behavior, not convergence or calibrated physics.
