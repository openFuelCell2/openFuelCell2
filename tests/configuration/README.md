# Configuration regression

Load OpenFOAM-v2606 and put the newly built project binaries/libraries first
on PATH/LD_LIBRARY_PATH. From the repository root:

```bash
python3 tests/configuration/run_configuration.py \
    --output /tmp/openfuelcell-configuration-check --steps 3
```

Use a new output path. The script copies configuration and templates from SOFC
and SOFC_CO_H2, prepares disposable meshes and never changes tutorial results.
It records logs and `summary.json` in that output directory.

Checks cover:

- Main `system/fvSolution` coupling counts 1 and 2, default 3 when omitted,
  and rejection of zero. Iteration logs are checked for every time step.
- Main `electricControls`, including galvanostatic and 0.8 V potentiostatic modes.
- Identical current/voltage histories when unused solid sub-mesh files are omitted.
- General DGM is the SOFC default; omitted and explicit `general` give identical
  histories, species, diffusion coefficients and correction fields.
- Explicit `wilke` remains a scalar approximation without coupled correction
  fields; general and Wilke zones can share a fluid region.
- Regional settings are supplied by sub-mesh `constant/<region>/regionProperties`
  files; no main settings fallback is implemented.
- Nonpositive DGM pore diameter/porosity and tortuosity below one fail at the
  model's dictionary input boundary.
- Native chemistry alongside electrochemistry, and native chemistry without
  an electrochemical file. The latter disables collector control because
  ordinary chemistry does not supply electrochemical charge sources.
- General DGM with four fuel species alongside ordinary and electrochemical
  reactions on a disposable SOFC_CO_H2 copy.
- Reaction-resolved current output for both fuel pathways in the electronic
  and ionic regions, including the unassigned contribution.
- Explicit failures for an unknown controlled region, an invalid mode, a
  nonpositive voltage step limit, invalid diffusion formulation, missing required
  fluid or conductivity settings, and electrochemistry selected from the native
  chemical file (preventing recursion). Missing entries use native dictionary
  diagnostics.

This is a startup/configuration regression, not steady-state convergence,
kinetics calibration or physical validation. Numerical histories are compared
with and without unused solid dictionaries, not between different operating modes.
