# openFuelCell2 Workbench

An optional local browser interface for the existing OpenFOAM case workflow.
It uses Python 3.8+ and a modern browser, without third-party Python packages,
Node.js, a frontend build step, external assets or plotting dependencies.
The command-line solver and tutorial Makefiles remain usable independently.

## Start

From the repository root:

```bash
# Load your supported OpenFOAM-v2606 environment and matching project binaries.
python3 -B gui/workbench.py --open
```

Open `http://127.0.0.1:8765` if the browser is not opened automatically. Without
OpenFOAM loaded, templates and logs can still be viewed, working cases copied,
and diffs previewed. Saving requires `foamDictionary`; tasks require the v2606
environment and the commands used by the selected case Makefile. Inspect the
paths on the Results page; do not mix installations or stale project libraries.

Working cases default to `.workbench/cases/`, which Git ignores. Choose another
directory or port with:

```bash
python3 -B gui/workbench.py --workspace /path/to/working-cases --port 8765
```

The workspace must not overlap the shipped `run/` templates. Existing working
cases can be discovered one directory below the workspace, with an additional
`CHT/<case>` level supported. They must contain a case-local Makefile. The GUI
does not move, clean or automatically run these cases.

For a remote Linux host, start the backend there and forward the same port:

```bash
ssh -L 8765:127.0.0.1:8765 user@host
```

The server always binds to `127.0.0.1`, checks its Host header, and authenticates
API requests with a per-session token supplied to the same-origin frontend.
Do not publish it as a public or multi-user service. Only open trusted cases:
their Makefiles and OpenFOAM dictionaries can execute code when native tools run.

## First working case

1. Select the read-only SOFC_X template and choose **Working copy**. Configuration,
   `0.orig`, local tools and supported case entry files are copied; generated
   meshes, working `0`, processors and result times are excluded.
2. Browse Physics, Boundaries and Numerical settings. The editor uses native
   text, not a parallel JSON representation of the model configuration.
3. Preview the diff before saving. `foamDictionary` checks the candidate with
   function entries disabled; this is a syntax check, not a check of included
   dictionaries, runtime model availability or physical consistency. A successful
   save preserves the original in a backup and refuses stale editor revisions.
4. Prepare the main mesh and sub-meshes using **Mesh & partition**. Select
   blockMesh or an existing main mesh explicitly. UNV imports remain available
   through the existing CLI; this first interface does not upload geometry.
5. Run serially, or prepare parallel partitions and then run MPI. Sub-meshes
   inherit the main processor IDs through the existing tools. No independent
   sub-mesh partition controls are provided.
6. Inspect the monitor, then reconstruct MPI output and export VTK. Open the
   exported data in ParaView separately. The GUI does not embed a 3D renderer.

All tasks require confirmation. There is one managed task at a time, and its
inputs cannot be edited or copied while it runs. Existing `log.run` is archived
before a managed solver launch. The task allowlist is limited to `mesh`,
`preprocessing`, `parallel`, `srun`, `run`, `reconstruct` and `view`; there is no
arbitrary command input or cleanup endpoint.

Editing `0.orig` does not edit active fields. Existing working Y fields take
precedence over X; the GUI never deletes Y to force conversion. Configuration
changes can invalidate preparation fingerprints and restore working `0` on the
next preparation. Existing time results may become incompatible after remeshing.
Startup-only settings such as main `fvSolution/nCouplingIter` require restart.

## Monitor and task records

The monitor reads actual log samples, including all reported coupling
corrections. Electrical histories retain explicit region context; flow residuals
without a region label remain `unscoped` rather than being guessed. Initial
residuals use a logarithmic y axis and omit zero samples. Time labels are not
necessarily physical time under local time stepping. No synthetic history or
fixed `every N` extraction is used.

Only the latest 2 MiB of a log is read; the interface indicates truncated
history. The console shows the last 18000 characters of that window. A successful
process exit is labelled **completed**, not converged. Reported `ibar` alone is
not nonlinear charge balance. Reaction-current data are available only when
the solver actually writes the corresponding diagnostics.

The workspace's hidden `.workbench/` directory contains:

- `jobs/<id>/output.log`: the managed command's stdout/stderr.
- `jobs/<id>/request.json`: command, case, start time and inherited tool paths.
- `jobs/<id>/previous.log.run`: the previous solver log, when present.
- `backups/<id>/<relative-file>`: the original of an edited input.

The current task status is held in memory, not recovered after backend restart.
Closing a browser tab does not stop a task. **Terminate task**, or Ctrl+C in
the backend terminal, sends SIGTERM to the managed process group; this is not a
write-and-stop operation. Check MPI cleanup and completeness of the last output
before attempting restart. Do not run another application against the same case
while the GUI manages a task there.

## Scope and tests

The first interface provides case browsing/copying, source editing with diffs,
task management, native log charts and reconstruction/export actions. Dedicated
model-specific forms, CAD, embedded VTK rendering, scheduler integration and
automatic convergence decisions are not implemented. Region architecture is
explicitly a literal dictionary preview: includes and expressions are not
expanded into an alternative OpenFOAM parser.

```bash
python3 -B -m unittest discover -s tests/gui -p 'test_*.py' -v
```

Tests use disposable cases and fixture Makefiles, never a CFD solver. The HTTP
tests need permission to bind a loopback socket. Native save verification should
additionally be performed with the selected OpenFOAM environment. Browser
rendering and solver convergence are separate checks.
