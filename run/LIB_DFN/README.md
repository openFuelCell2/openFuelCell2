# Isothermal lithium-ion battery

This case runs a porous-electrode DFN model inside the existing `openFuelCell`
application. The parameters are illustrative numerical inputs, not a calibrated
commercial cell. The default run is **240 physical steps of 1 s**, with native
fields written at **120 s and 240 s**. The prescribed discharge current is
1 mA through a 1 cm2 cross-section.

## Model and regions

The main mesh contains a 10 um negative collector, 80 um negative electrode,
20 um separator, 80 um positive electrode and 10 um positive collector.

| Sub-mesh | Coverage | Fields |
| --- | --- | --- |
| `electronNegative` | Negative collector and electrode | `phi`, `cs0` ... `cs11`, derived `csSurface`, `csAverage`, `jF` |
| `electronPositive` | Positive electrode and collector | Same electronic and radial fields |
| `salt` | Both porous electrodes and separator | `ce`, `phi`, `T`, derived `J` |

`electrolyte` is the runtime region type; `salt` is its case-specific name.
The electrolyte remains connected across both electrode/separator interfaces.
Electronic regions overlap the porous electrodes. Only the electrode cellZone
participates in storage/reaction; radial fields in collector cells remain inert.

The model uses electroneutral binary-electrolyte transport with constant
intrinsic D, kappa and cation transference number. Each cellZone supplies its
porosity and Bruggeman exponent. The diffusion potential uses ideal activity
coefficients. There is one spherical active material per electrode, constant
solid diffusivity, symmetric Butler-Volmer kinetics and a tabulated electrode
open-circuit potential U(theta). The reference exchange current is defined at
ceRef and theta = 0.5:

```
as = 3*activeFraction/radius
j0 = 2*jRef*sqrt((ce/ceRef)*theta*(1-theta))
eta = phiSolid - phiElectrolyte - U(theta)
jF = j0*(exp(F*eta/(2*R*T)) - exp(-F*eta/(2*R*T)))
jVolume = as*jF
```

Positive `jF` means oxidation, including on the positive electrode during
charging. The same current supplies electronic/ionic charge sources and outward
particle molar flux jF/F. Concentrations use **mol/m3**, current density uses
**A/m2 of active surface**, and `J` uses **A/m3 of bulk electrode**.

Temperature is prescribed by the main `T` field and remains at 298.15 K here.
The battery branch skips the main energy solve. The main `k` input remains
required by the shared field constructor; this isothermal model does not use it
for thermal evolution. Non-isothermal heat generation, side reactions, aging,
CC-CV sequencing and voltage cutoff events are outside this initial model.

## Input files

| Input | What to prepare |
| --- | --- |
| `constant/regionProperties` | Region types/names and paired `electricControls`; the two collectors require galvanostatic control. |
| `constant/cellProperties/battery` | Electrolyte region name, electronic region and reacting cellZone for each electrode, active fraction, cMax, jRef, ceRef, U(theta), particle radius, D and nRadial. These are dictionary entries, not a separate file. |
| `constant/salt/regionProperties` | D [m2/s], kappa [S/m], transferenceNumber, and non-overlapping porous zones covering the electrolyte. |
| `constant/electron*/regionProperties` | Electronic conductivity; the coefficient in this case is already an effective conductivity. |
| `0.orig/T`, `0.orig/k` | Required main fields. |
| `0.orig/salt/{ce,phi,T}` | Initial electrolyte concentration, ionic potential and temperature. |
| `0.orig/electron*/phi` | Initial electronic potential and fixedValue collector patch. |
| `0.orig/electron*/cs0` ... `cs11` | All radial shell concentrations; initial negative theta is 0.8 and positive theta is 0.3. |
| `system/blockMeshDict`, `topoSetDict.*` | Main geometry and the three overlapping split passes. |
| `system/<region>/topoSetDict` | Local active-electrode and porous-material cellZones. |
| `system/controlDict`, `controlDict.mesh` | Physical run controls and utility-stage controls. |
| `system/fvSolution` | nCouplingIter and batteryTolerance. |
| `system/<region>/fvSchemes`, `fvSolution` | Global Euler time stepping and native phi/ce linear solvers. |
| `system/decomposeParDict` | Main partition method and processor count. |

Use global **Euler**, with `adjustTimeStep no`; the current flow-Courant time
controller does not measure battery transient accuracy. Particle diffusion also
uses implicit Euler. Inner corrections always retain the same previous physical
time layer. Increasing nRadial requires matching additional `csN` initial files.

Both collectors float relative to one electrolyte gauge. During discharge,
`electronNegative/ibar` is -10 A/m2 and `electronPositive/ibar` is +10 A/m2.
The signs refer to outward electronic current at the collector. Reverse both
signs for charging; set both to zero for rest. Time-dependent Function1 currents
must remain equal and opposite after multiplication by their collector areas.
`U` is evaluated at surface stoichiometry, whereas `ibar` is evaluated at time.

## Prepare and run

Load OpenFOAM-v2606 and build the project, then run inside a copied case:

```bash
make mesh
make srun
make plot
make view
```

`make mesh` stages blockMesh, renumbering, material sets, three split passes,
local cellZones and initial fields. `make plot` uses the bundled gnuplot script
to show terminal voltage from `log.run`.

For two MPI ranks:

```bash
make parallel
make run
make reconstruct
```

Only the main mesh is partitioned. Sub-meshes inherit its processor IDs through
native/project addressing. Reconstruct operations include the main mesh and
`-allRegions`; the radial concentrations are ordinary volume fields.

To restart, preserve all written radial fields and electrolyte concentration,
select `startFrom latestTime` in `system/controlDict`, and extend endTime.
Do not run mesh preparation or decomposition over saved results. The preparation
workflow decomposes initial time zero; it is not a serial-to-parallel restart
converter.

## Coupling and diagnostics

`nCouplingIter 100` is a maximum. `batteryTolerance 1e-9` controls both the
normalized change in interfacial current and actual terminal/reaction closure.
Concentration changes and the local ionic charge residual must also satisfy
the same tolerance; current balance is evaluated from native equation fluxes.
The current-change scale is jRef; the balance scale is the summed integrated
exchange current. Failure to meet either condition stops the physical advance.
No overpotential or concentration clipping is applied.

Each `Battery:` line reports cell voltage, outward collector currents,
oxidation-positive reaction integrals, stored lithium in each electrode and the
electrolyte, total lithium, coupling error and iteration count. Voltage is the
positive collector's area-average potential minus the negative collector's.
Charge closure compares the discrete collector flux with the final nonlinear
reaction current, rather than relying on the printed linearized `ibar`.

For reproducible kernel, conservation, restart and MPI checks, see
[the battery tests](../../tests/battery/README.md). For the reference equation
set, see [PyBaMM's DFN equations](https://docs.pybamm.org/en/v25.4.1/source/examples/notebooks/models/DFN.html).

The [LIB_NP example](../LIB_NP/README.md) selects explicit ideal dilute ion
transport through the same battery interface. This case selects the prescribed
binary salt model with its independent D, kappa and transference number.
