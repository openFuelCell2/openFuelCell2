# Isothermal battery with Nernst-Planck ion transport

This case uses the existing `openFuelCell` application and battery coupling,
with an ideal dilute multi-ion electrolyte. It runs **240 physical steps of
1 s**, writing at **120 s and 240 s**. All material and kinetic data are
illustrative. The prescribed discharge current is **10 uA** through a 1 cm2
cross-section; electrolyte concentration initially equals 10 mol/m3.

The mesh, particle state files and case-local Make workflow follow
[LIB_DFN](../LIB_DFN/README.md). The electronic regions cover each electrode
and collector; the continuous `salt` sub-mesh covers both porous electrodes and
the separator. Only the main mesh is partitioned; sub-meshes inherit its IDs.

## Equations and potential reference

For a stationary electrolyte, each mobile species has molar flux

```
Ni = -DiEff*grad(ci) - zi*DiEff*F/(R*T)*ci*grad(psi)
ddt(epsilon*ci) + div(Ni) = Si
DiEff = porosity^bruggeman * Di
```

`ci` is pore concentration [mol/m3], `zi` is signed charge number, and `Di` is
intrinsic diffusivity [m2/s]. Mobility follows the Einstein relation. The model
solves N-1 concentration equations; the dependent species is determined by
`sum(zi*ci)=0`. Ionic charge conservation determines physical potential psi:

```
i = F*sum(zi*Ni)
div(i) = J
```

Conductivity is derived from the ion concentrations and diffusivities. The
Nernst-Planck dictionary therefore supplies no independent `kappa`, salt `D`
or `transferenceNumber`. Ion equations and the potential equation use the same
native migration interpolation and diffusive equation flux. Current residuals
are checked cell by cell as well as at both collectors.

The written `salt/phi` field is physical potential psi [V]. The battery's
open-circuit potential uses a lithium reference, so reaction evaluation uses

```
phiReaction = psi + R*T/F*log(c.Li/cRef)
eta = phiSolid - phiReaction - U(theta)
```

This is an ideal, isothermal activity relation. `cRef` defines its concentration
reference; the electrodes' `ceRef` defines the exchange-current reference.
Both are 10 mol/m3 here. Initial Upositive-Unegative is 4.01 V.

The reacting species is monovalent Li+ and has source J/F. Other mobile species
have no reaction source in this battery module. PF6- closes electroneutrality;
its conservation follows from the independent species and charge balances.

## Inputs

Select the regional type in main `constant/regionProperties`:

```
regions
(
    electric               (electronNegative electronPositive)
    nernstPlanckElectrolyte (salt)
);
```

Configure the existing `battery` subdictionary in main `constant/cellProperties`
and equal/opposite galvanostatic collectors in main `constant/regionProperties`.
For this area, ibar -0.1/+0.1 A/m2 gives outward -10/+10 uA collector currents.

`constant/salt/regionProperties` contains:

```
reactingIon     Li;
dependentIon    PF6;
cRef            10;

ions
{
    Li
    {
        z               1;
        D               1.5e-10;
    }

    PF6
    {
        z               -1;
        D               2.5e-10;
    }
}

zones
{
    negative
    {
        porosity        0.3;
        bruggeman       1.5;
    }

    separator
    {
        porosity        0.5;
        bruggeman       1.5;
    }

    positive
    {
        porosity        0.3;
        bruggeman       1.5;
    }
}
```

Supply `0.orig/salt/c.Li` and `c.PF6`, plus phi and T. Every declared species
needs a native field, including the dependent species' boundary data. Its
internal concentration is calculated from electroneutrality. Reservoir values
must satisfy electroneutrality too. The closed-cell example uses zeroGradient
for all concentrations and physical potential, giving zero normal flux for
every ion. Under an imposed normal electric field, zero concentration gradient
alone does not represent an impermeable ion boundary.

Additional nonreacting species can be declared in `ions`, with matching c.*
fields. The reacting and dependent species must be distinct; the dependent
species needs nonzero charge. The reacting lithium species has z=1.

Use conservative native Gauss migration discretization; the supplied
`system/salt/fvSchemes` sets `div(ionMigration,c) Gauss upwind`. Bounded
convection forms that add a nonconservative divergence source are unsuitable.
The c.* equations use PBiCGStab/DILU, and phi uses PCG/DIC. Time stepping is
global Euler with `adjustTimeStep no`. The dilute example uses a fixed
`nCouplingIter 1000` cap; batteryTolerance 1e-9 controls concentration/current
changes and local/integrated charge closure. Corrections stop when these pass.

## Prepare, run and restart

Load OpenFOAM-v2606, build the project, then use a copied case:

```bash
make mesh
make srun
make plot
make view
```

For MPI, set the main decomposeParDict, then run `make parallel` and `make run`.
`make reconstruct` covers the main mesh and all named regions. Preserve every
c.* and particle csN field when restarting from `latestTime`.

Outputs include `c.<ion>`, oriented molar face flux `nPhi.<ion>` [mol/s] and
oriented ionic face current `iPhi` [A]. The `Battery:` log reports actual
terminal/reaction currents and total lithium. The main T field remains fixed;
this model does not solve temperature or space-charge layers.

## Verification and scope

See [ion transport tests](../../tests/ionTransport/README.md) for Einstein
migration, junction-potential refinement, neutral diffusion and three-ion
conservation. The battery suite tests this configuration with
`--case LIB_NP`, including rest, reverse current, restart and MPI.

Ideal dilute Nernst-Planck transport neglects ion-ion interactions. Concentrated
battery electrolytes require appropriate concentrated-solution transport and
activity data; this example is not calibrated for such electrolytes. The
[COMSOL charge-conservation discussion](https://doc.comsol.com/6.4/doc/com.comsol.help.edecm/edecm_ug_modeling.05.07.html)
explains the dilute, electroneutral and space-charge distinctions.
