# Thermodynamic and thermal-source coupling

Build and run from the repository root with matching OpenFOAM-v2606 project
libraries:

```bash
wmake tests/thermoCoupling
python3 -B tests/thermoCoupling/run_thermo.py --output /tmp/ofc-thermo
```

The runner prepares a disposable SOFC case without advancing the solver.
The native test changes both gas compositions at the imposed main-mesh
temperature, calls the production correction path, and compares its
Butler–Volmer currents with the updated mixture density, mass fractions and
temperature. This checks that composition, thermodynamics and mole fractions
are refreshed before reaction evaluation.

The same executable includes the production EEqns.H for two manufactured
thermal steps: a frozen zero heat source with positive supplied derivative,
and an implicit linear sink towards 300 K. Both must give 300 K, with current
temperature 305 K and old-time temperature 280 K. This checks derivative sign
splitting and the heat-source evaluation anchor independently of physical
time storage. The fixture sets finite inlet conductivity and uses native
PBiCGStab/DILU for its conduction matrix. It does not establish steady-state
convergence of the coupled fuel-cell model.
