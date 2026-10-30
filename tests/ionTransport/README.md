# Nernst-Planck transport verification

Use OpenFOAM-v2606 and the matching newly built project library:

```bash
wmake tests/ionTransport
python3 -B tests/ionTransport/run_ions.py --output /tmp/ofc-ions
python3 -B tests/battery/run_battery.py --output /tmp/ofc-np-battery --case LIB_NP --steps 240 --mpi
```

All generated analytic inputs and battery copies go into fresh output
directories. No complete duplicate test case is stored here. The native test
application calls production regional ion/potential equations directly; the
battery suite uses the existing openFuelCell executable.

The analytic checks are:

- Uniform concentration and a linear potential: each ion's signed Einstein
  migration flux and their charge-weighted current match the analytic result.
- Binary liquid junction: imposed linear concentration and exact endpoint
  potentials, with spatial refinement of the internal potential and spurious
  current. The lithium-reference reaction potential is checked against its
  independent junction expression too. Conservative Gauss upwind gives
  first-order migration convergence.
- Equal-diffusivity binary salt: a sealed cosine concentration mode has no
  artificial electric field and follows the backward-Euler analytic diffusion
  mode within spatial discretization error.
- Three mobile ions: sealed Li+/Na+/A- transport preserves each individual
  inventory and electroneutrality while solving two independent concentrations.

The battery runner additionally checks actual collector/reaction balance,
local ionic charge closure, total lithium, electrode Faraday balance, rest,
charging, all radial restart fields and two-rank main/sub-mesh co-location.
See [LIB_NP](../../run/LIB_NP/README.md) for dictionary keys, potential reference,
ion flux units, boundary conditions and the dilute-model assumptions.

These are numerical verification examples, not experimental calibration or a
validation of dilute transport for concentrated battery electrolytes.
