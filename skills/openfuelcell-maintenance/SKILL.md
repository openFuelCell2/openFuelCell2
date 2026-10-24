---
name: openfuelcell-maintenance
description: Inspect, update and verify this openFuelCell2 repository's OpenFOAM solver, electrochemical models, native chemistry configurations and coupled main/sub-mesh workflows. Use for maintenance of this repository, not generic OpenFOAM support.
---

# openFuelCell2 maintenance

Preserve the requested physics and operating mode while making the requested
change. Resolve paths from the repository root containing `src/` and `run/`;
do not depend on a developer's absolute installation paths.

## Select the relevant reference

- For code navigation, model extension, dictionary interfaces or mesh-addressing
  changes, read [interfaces.md](references/interfaces.md).
- For electric convergence, reaction assembly, native chemistry, heat sources or
  two-phase changes, read [numerics.md](references/numerics.md).
- For builds, tutorial preparation, decomposition, comparison runs or regression
  checks, read [workflows.md](references/workflows.md).

Read the actual implementation and affected case dictionaries before editing.
The references describe the inspected checkout, not an immutable API contract.
If code and documentation disagree, identify the discrepancy and update the
relevant reference when implementing the requested change.

## Essential constraints

The main thermal mesh and physical/electric sub-meshes overlap. Their local
mapping requires corresponding cells on the same processor, with signed face
orientation preserved. Standard OpenFOAM processor addressing and this project's
region addressing are different interfaces; retain both.

Electrochemical coupling uses Newton-linearized charge sources and summed
per-reaction contributions. Changing only a printed current metric or linear
solver tolerance does not establish nonlinear convergence. Compare actual
reaction integrals, voltage, conservation and cost where relevant.

Each tutorial owns its Makefile and bundles the existing mesh helper algorithms
in its local tools directory so copied cases remain runnable. Preserve coupled
mapping invariants when updating these copies; propagate common algorithm fixes
to the bundled helpers as well as run/tools. Preserve unrelated work and perform
destructive/regenerative testing on a disposable case copy.

## Handoff

Report changed interfaces and affected files, exact environment and checks,
observable results and remaining limitations. For performance work, separate
time per step from steps to the same convergence threshold. Do not promote a
short startup test to a steady-state or calibrated-physics claim.
