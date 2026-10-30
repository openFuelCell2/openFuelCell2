# Isothermal battery checks

Use the supported OpenFOAM-v2606 environment and matching newly built project
libraries/executable. Case tests copy [LIB_DFN](../../run/LIB_DFN/README.md)
or [LIB_NP](../../run/LIB_NP/README.md)
into a fresh output directory; they do not modify tutorial results.

```bash
wmake tests/battery
Test-batteryParticle
python3 -B tests/battery/run_battery.py --output /tmp/ofc-battery --steps 240 --mpi
python3 -B tests/battery/run_battery.py --output /tmp/ofc-np-battery --case LIB_NP --steps 240 --mpi
```

The native kernel test calls production `particleDiffusion::advance`. It checks
exact spherical inventory loss under imposed molar flux, conservation and
uniform relaxation in a sealed particle, and spatial convergence against a
spherical Neumann eigenfunction with exact backward-Euler time dependence.
The eigenmode check exercises diffusion rate, not only total conservation.

The integration runner checks equal/opposite actual collector currents,
collector/reaction agreement, total lithium and electrode Faraday balance. It
runs discharge, a uniform open-circuit check, native-field restart, rest and reverse charging; all radial
states are compared across restart. With `--mpi`, it partitions the main mesh
once, inherits the sub-mesh partitions and compares a two-rank discharge with
serial. This also exercises ranks with an empty electronic region. A mismatched
collector-current case must fail rather than using the ionic gauge as a source.

For LIB_NP, the runner also checks nonreacting PF6 inventory and native
reconstruction of c.* concentrations, nPhi.* molar fluxes and ionic iPhi current.
The [ion transport suite](../ionTransport/README.md) adds independent analytic
migration, junction and multi-ion conservation checks.

`--steps` is the duration of each discharge/rest/charge stage, in 1 s steps;
it must be even and at least four. The default 24-step run is a fast numerical
regression. The 240-step option runs discharge over 0--240 s, rest over
240--480 s and charging over 480--720 s. Output includes logs and summary.json.
The runner's Faraday check uses OpenFOAM-v2606's C/mol convention.

These checks establish kernel/conservation behavior for the illustrative case.
They do not establish experimental calibration, full DFN reference equivalence,
time-step or macro-mesh independence, non-isothermal operation or aging.

## Simple profiles and report

`run_simple.py` copies the two tutorials and a dilute binary reference into a
fresh output directory. Each case runs 240 s discharge, 240 s rest and 240 s
reverse charging with global Euler, deltaT 1 s and output every 120 steps.
It checks actual currents, local charge residuals, initial lithium inventory,
concentration bounds and prescribed temperature. Solver process timing excludes
meshing and postprocessing. Full cases, logs, traces and environment/binary
fingerprints remain in the output directory.

```bash
python3 -B tests/battery/run_simple.py --output /tmp/ofc-battery-simple
mkdir -p /tmp/ofc-battery-figures
gnuplot -c tests/battery/plot_simple.gp /tmp/ofc-battery-simple /tmp/ofc-battery-figures
```

The dilute reference uses the NP initial concentration/current and matches
ambipolar D, transference number and reference conductivity; the binary
conductivity remains constant while NP conductivity varies with concentration.
This helps separate operating-condition differences from implementation cost.
The script relies on the shipped slab dimensions and initial particle states.
See the [dated simple-case report](reports/simple-2026-10-28/README.md) for
results, figures, timing scope and limits.
