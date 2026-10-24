# Source style and documentation

Current regression evidence is in [../VALIDATION.md](../VALIDATION.md).

The C++ layout follows the [OpenFOAM coding style guide](https://openfoam.org/dev/coding-style-guide/):
four-space indentation, Allman braces, an 80-column target, `//-` member briefs,
and `Class`, `Description`, optional `Usage` and `SourceFiles` header sections.
Preserve applicable upstream copyright attribution. Document physical quantities with
units and use **main mesh** and **sub-mesh** in mesh-related explanations.
Describe non-obvious local variables and algorithms; do not annotate every
loop counter or repeat the spelling of an accessor.

Prefer OpenFOAM `scalar`/`label`, fields/lists, ownership classes, math functions,
`isA`/`refCast`, and `Info`/`FatalError` over parallel STL implementations.
Keep implementations minimal and use native OpenFOAM facilities. Check required
physical parameter ranges where inputs are read. Do not add explicit NaN/Inf
guards, arbitrary magnitude cutoffs, generic validation wrappers or persistent
caches merely for defensive programming. Inner numerical kernels may rely on
their documented caller preconditions.

Direct-copy code under `fuelCellSystems` directories `BlendedInterfacialModel`,
`diameterModels`, `PhaseSystems` and `populationBalanceModel` retains its original
OpenFOAM declaration and license block. This also applies to nested directories
with those names.
`derivedFvPatchFields` also retains its original OpenFOAM declarations, except
for the project-specific `utilizationInletVelocity` boundary condition.
All C++ files under `interfacialModels` and `interfacialCompositionModels`
retain their original
OpenFOAM declarations and license blocks, including the renamed template
adapters. Preserve current class documentation and SourceFiles paths.

Other C++ sources under `src`, including `appSrc`, use the compact openFuelCell2
banner: project description, upstream attribution, the 2026 Forschungszentrum
Jülich GmbH notice, the modification statement and SPDX identifier. Do not add
`OriginalCopyright` or `License` sections to these compact headers; the full GPL
text remains in the repository's LICENSE. Preserve any explicit upstream
copyright names and years, followed by the unchanged class/application metadata.
For new files, use source-specific attribution rather than copying a copyright
year merely because the code uses OpenFOAM. The project notice does not transfer
rights in inherited code.

`.clang-format` defines the baseline layout. The wrapper adds OpenFOAM's
multiline parentheses, constructor alignment, stream insertion and arithmetic
spacing. Class members use the v2606 template's extra indentation below section
headings; access labels, runtime declarations and destructors retain their
native outer placement. Multiline string contents remain unchanged.
Neither renames interfaces nor reorders includes. Existing comments
and string literals are not reflowed, so long notices and diagnostic strings
can exceed the column target. This is a layout/documentation check, not a full
static analysis of all OpenFOAM conventions.

## Lightweight checks

Run from the repository root; these require only Python's standard library:

```bash
python3 tests/style/check_sources.py
python3 -m unittest discover -s tests/style -p 'test_*.py' -v
python3 tests/check_case_paths.py
```

The audit scans real C++ files under `src/`. It excludes generated `lnInclude`
links and build/platform output. It checks tabs, trailing whitespace, header
descriptions, class-header metadata and `SourceFiles` targets. Review description
accuracy and member
documentation separately; their meaning cannot be validated by this audit.
Optional formatter tests are skipped if their tools are unavailable.

## Formatting

Optional developer dependencies tested with this wrapper are `clang-format`
20.1.8, `tree-sitter` 0.23.2 and `tree-sitter-cpp` 0.23.4. Install them in a
development environment; case users do not need them. Use the wrapper instead
of running clang-format alone:

```bash
# Check without modifying files; a nonzero status reports pending formatting.
python3 tests/style/format_sources.py

# Apply to all real C++ inputs, or pass individual source paths.
python3 tests/style/format_sources.py --write
python3 tests/style/format_sources.py --write src/appSrc/openFuelCell.C
```

Pass `--clang-format /path/to/clang-format` if needed. For layout unit tests,
set `STYLE_CLANG_FORMAT` to that executable's path.

## Guard against unintended solver changes

Take a snapshot of the **current working tree**, not HEAD, before a broad
cleanup. Existing unrelated edits must remain intact:

```bash
python3 tests/style/check_sources.py --snapshot /tmp/style-before.json
# Make the requested documentation/layout edits.
python3 tests/style/check_sources.py --compare /tmp/style-before.json \
    --allow-added-braces
```

The comparison ignores comments, whitespace, macro line-splice reflow and the
spacing of adjacent closing template brackets. A separate directive comparison
checks that macro bodies do not escape onto a new logical line. It preserves
literal contents, numbers, identifiers and other operators.
`--allow-added-braces` allows brace
additions while requiring the remaining token sequence to match, and lists
affected files for review. This is not a semantic proof: brace placement,
preprocessor behavior and the overloaded `>>` spelling require review and
compilation. The snapshot contains source text; keep it local and choose a
new path rather than overwriting another snapshot.

After source-wide formatting, compile all libraries, the application and
utilities with the supported OpenFOAM-v2606 environment. Run the focused
DGM kernel checks in the OpenFOAM environment and relevant disposable-case
startup/regression checks.
Compilation or startup does not establish nonlinear convergence or physical
validation.
