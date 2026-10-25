# Composition input and utilization inlets

A ready-configured combined example is provided in
[run/SOFC_X](../../run/SOFC_X/README.md). It uses X fields for
both feeds, utilization-based velocities and general DGM.
Check the shipped case on disposable serial/two-rank copies with
`python3 tests/inlets/run_feature_case.py --output NEW_DIRECTORY --mpi`.

## Mole-fraction field inputs

Mass-fraction files retain their native names, for example `0/fuel/H2` and
`0/fuel/H2O`. If a species mass-fraction file is missing, the solver can read
`0/fuel/X.H2` or `0/fuel/X.H2O` instead. A phase-qualified mass field such as
`H2.air` uses input `X.H2.air`. Computed X fields preserve the same phase suffix.
All fraction fields are dimensionless OpenFOAM `volScalarField` files, with
the usual `internalField` and `boundaryField` dictionaries.

For a complete X composition, conversion uses

```text
Y_i = X_i W_i / sum_j(X_j W_j)
```

Molecular weights come from the thermophysical species data. With native
`foamChemistryReader`, species order comes from `foamChemistryFile` and weights
come from `foamChemistryThermoFile`. Otherwise the thermophysical dictionary
must declare its `species` list and per-species `specie/molWeight` entries.
Other chemistry-reader layouts are not automatically translated by this helper.

Copy the existing species template to `X.<species>`, set its values to **mole**
fractions and omit the corresponding mass file. For example, a binary feed may
use `internalField uniform 0.9;` for X.H2 and `uniform 0.1;` for X.H2O, with
matching fixed-value inlet fractions. These are not mass fractions 0.9/0.1.

Conversion takes place before native thermodynamics is constructed. The solver
writes only the missing Y files into the current working time directory; it
does not overwrite existing Y files or change `0.orig`. The case must therefore
be writable. The complete composition is validated before any converted file
is written. Invalid existing Y headers fail rather than being overwritten.

An existing Y file wins over X, even when both are present. If all Y files exist,
X inputs are ignored. Partial Y/X input is accepted only if it satisfies both
mass and mole closure: for the known-Y species and missing-Y species respectively,

```text
Wmix = (1 - sum_missing X_i) / sum_known(Y_i/W_i)
Y_missing,i = X_i W_i / Wmix
```

Both bases must describe the same mixture. Fractions must be finite and within
[0,1], with closure tolerance 1e-6. Supplying an incomplete composition during
X fallback is an error, not an implicit zero-species assumption. When there are
no X fallback fields, the native Y/Ydefault behavior is retained.

Supported X patch types are `fixedValue`, `zeroGradient`, `inletOutlet`, zero
`fixedGradient`, `empty`, symmetry/wedge and coupled patches. `inletOutlet`
converts both its current value and its separately stored `inletValue`.
Processor/cyclic values are exchanged before conversion. Nonzero X gradients,
time-varying/coded X boundary conditions and arbitrary mixed conditions are
rejected: their functional derivatives cannot be replaced by a one-time scalar
conversion. Provide native Y boundary conditions for those cases.

This is input conversion, not an additional X transport equation. Subsequent
steps and restarts solve/read Y; written X fields remain derived diagnostics.
To change an X-based initial composition, remove only the deliberately replaced
working Y inputs yourself, or prepare a fresh disposable case. Do not delete
valid restart data merely to change the input basis. In MPI, use the same
Y/X availability on every rank; normal decomposition of a complete input set
provides this. Each rank writes its missing processor-local Y fields.

## Utilization-driven velocity

Set the inlet patch of `U` (or `U.<phase>`) to:

```foam
fuelInlet
{
    type utilizationInletVelocity;
    species H2;
    utilization 0.8;
    electronNumber 2;
    electricRegion phiEC;
    currentFraction 1;
    value uniform (0 0 0);
}
```

`electricRegion` selects the main mesh's `electricControls/<region>` entry. The
entry must be galvanostatic. Reference current is `ibar(t)` times the globally
summed collector patch area. It is the **prescribed** current, not a noisy
instantaneous reaction integral. For potentiostatic operation, a selected
reaction pathway or an externally prescribed current, replace `electricRegion`
with an explicit Function1, for example `current constant 0.64;` in amperes.
Exactly one current source must be specified.

For stock tools such as decomposePar/reconstructPar to read this custom boundary,
add the following to `system/controlDict` (merge it with any existing library list):

```foam
libs ("libfuelCellEulerianFvPatchFields.so");
```

With utilization u, electron number n and molar mass M in kg/mol:

```text
required reactant mass rate = abs(I(t)) * currentFraction * M / (n F u)
normal speed = required rate / globalSum(alpha rho Y_reactant faceArea)
U_face = -normal_outward_face * normal_speed
```

The code uses OpenFOAM's configured Faraday constant. Native molecular weights
are kg/kmol and are converted to kg/mol. Velocity is inward, patch-normal, with
one globally uniform speed; density, composition and phase-fraction weights
can vary over the patch. Global reductions preserve the total reactant supply
when an inlet spans MPI ranks. Boundary `value` seeds initialization; coefficients
are evaluated after thermo and the electric regions are available.

Require 0 < utilization <= 1, electronNumber > 0, and 0 < currentFraction <= 1.
For example, n is 2 for H2, CO or H2O in their corresponding two-electron
half-reactions, and 4 for O2. Choose a **consumed** species and the appropriate
current sign convention; the boundary uses the magnitude of the current.
Nonpositive reactant mass capacity is an error. This boundary requires a
reacting, species-resolving thermo, not a pure fluid thermo without composition.

For multiple inlets sharing a current, allocate `currentFraction` explicitly;
their fractions must sum to one. The code does not infer which patches belong
to the same fuel supply. Multiple reaction pathways also require an explicit
choice of the current assigned to the selected reactant. The boundary does not
infer H2/CO pathway shares or chemical-reaction consumption. Thus the specified
utilization is a Faradaic feed-sizing target, not proof of actual outlet
utilization during nonlinear convergence or when ordinary chemistry is active.


## Regression command

Load v2606 and put freshly built project binaries/libraries first on the search
paths, then run from the repository root:

```bash
python3 -B tests/inlets/run_inlets.py --output /tmp/openfuelcell-inlet-check
```

The path must be new. The suite prepares disposable SOFC copies, checks equivalent
Y/X and mixed input, Y precedence, automatic/explicit utilization current,
rejected inputs and Y-based restart.
The binary input-equivalence fixture uses undamped kinetic updates and
17-digit output to isolate composition conversion from kinetic damping history.
Boundary checks include distinct current/inflow compositions, zero X gradients,
and rejection of nonzero X gradients or unsupported X patch types before writing Y.
It also compares four-species Y/X input with native water-gas-shift chemistry,
checks reaction-model selection and verifies final species bounds/closure.
Converted four-species inputs must agree with the supplied mass fractions to
1e-14. Control histories allow 5 microvolts for roundoff-sensitive iterative
solves; input files retain at least 17 significant digits independently of
the result-write precision.
Shared case operations, ASCII field reading and feed checks live in
`tests/case_tools.py`; the inlet suite does not depend on another test runner.
The shipped combined case provides the serial/MPI integration check:

```bash
python3 -B tests/inlets/run_feature_case.py --output /tmp/openfuelcell-feature-check --steps 3 --mpi
```

This covers both feeds, processor-local X conversion, utilization, native solid
thermo mapping, general DGM activation, final species bounds/closure and internal-face
DGM correction-sum conservation. Partitions inherit main-mesh processor IDs.
Each command requires a different new output directory and retains logs plus
`summary.json` there. Short runs are configuration/numerical regression, not
physical validation.

Recorded environment, results and limitations are in [../VALIDATION.md](../VALIDATION.md).
