# Agent entry point

This repository implements openFuelCell2, a multi-region OpenFOAM fuel-cell and
electrolyzer solver. The main mesh carries the thermal equation; overlapping
sub-meshes carry fluid, solid and electric models.

## Repository-specific skill

For source, numerical-model, case-configuration, build or mesh-workflow work,
read [openfuelcell-maintenance](skills/openfuelcell-maintenance/SKILL.md) first,
then load only the references relevant to the task. The skill is versioned here
so agents other than Codex can use the same instructions. This link is the
discovery entry point; do not assume `skills/` is automatically registered in
the agent's global skill catalog.

## Working conventions

- Follow the repository's [OpenFOAM source-style checks](tests/style/README.md)
  when editing C++. Use concise `//-` member briefs and header `Class` and
  `Description` metadata; include units and configuration usage where useful.
- Use `main mesh` and `sub-mesh` in maintained prose. Preserve the exact names
  of existing API symbols, dictionary keys, command options and file paths.
- Inspect the current diff before editing. This checkout may include ongoing
  solver changes, generated meshes, simulation results and restored templates.
  Do not clean or overwrite unrelated work.
- Read real sources, not generated `lnInclude` links or `Make/linux*` objects.
  Template adapters use `*ModelTemplates` directories and `*ModelTemplate.H/.C`
  filenames to avoid case-insensitive path and flattened lnInclude collisions;
  do not revert them to the older names. Run `python3 tests/check_case_paths.py`
  when adding or renaming source files.
- OpenFOAM environments and binaries are not interchangeable. Record the
  selected version, compiler/platform and executable/library paths when testing.
  OpenFOAM-v2606 is the current supported environment. If an older-version
  compatibility check is requested, validate it separately rather than inferring
  compatibility from a successful v2606 test.
- Preserve main/sub-mesh cell co-location on each MPI rank. Partition the main mesh
  once, then inherit its processor IDs; do not partition coupled sub-meshes
  independently.
- Run mutating case checks on disposable copies unless the user requests changes
  to that case. Remeshing invalidates old time directories and decompositions.
- Distinguish compile success, startup success, numerical convergence and
  physical validation. In particular, a small printed galvanostatic `ibar`
  error does not establish nonlinear charge balance.

## Maintained entry points

- [Case commands and configuration](run/README.md)
- [Recorded mesh/partition validation](run/tools/VALIDATION.md)
- [Architecture and extension interfaces](skills/openfuelcell-maintenance/references/interfaces.md)
- [Electrochemistry and multiphase invariants](skills/openfuelcell-maintenance/references/numerics.md)
- [Build and verification workflow](skills/openfuelcell-maintenance/references/workflows.md)

When changing an interface, dictionary key, mapping convention or validation
command, update its reference in the same change. Existing case READMEs and
historical validation reports are useful context, not proof about a changed
checkout. Check that cited test files actually exist before relying on them.
