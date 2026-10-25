/* openFuelCell2 | Copyright (C) 2026 Forschungszentrum Jülich GmbH
   SPDX-License-Identifier: GPL-3.0-or-later */
"use strict";

const token = document.querySelector('meta[name="workbench-token"]').content;
const state = {page: "overview", detail: null, env: null, file: null,
    revision: null, original: "", dirty: false, preview: null, log: null, job: null};
const $ = id => document.getElementById(id);
const titles = {
    overview: ["Case overview", "A clear view of your regions, inputs and next steps."],
    mesh: ["Mesh & partition", "Prepare the main mesh once. Inherit its processor IDs on every sub-mesh."],
    physics: ["Physics & reactions", "Native material, electrochemical and chemical dictionaries."],
    boundaries: ["Boundaries & species", "Edit initial-field templates. Existing working Y fields take precedence over X."],
    numerics: ["Numerical settings", "Main and sub-mesh discretization, solvers and coupling controls."],
    monitor: ["Run monitor", "Inspect every reported correction. Completion does not establish convergence."],
    results: ["Results & export", "Reconstruct the main mesh and all named regions before serial export."]
};

function element(tag, className = "", text = "") {
    const node = document.createElement(tag);
    if (className) node.className = className;
    if (text) node.textContent = text;
    return node;
}

function button(label, action, style = "secondary") {
    const node = element("button", `button ${style}`, label);
    node.addEventListener("click", () => perform(action));
    return node;
}

function notice(message, kind = "") {
    $("notice").textContent = message;
    $("notice").className = `notice ${kind}`;
    $("notice").hidden = !message;
}

async function api(route, data) {
    const response = await fetch(route, {
        method: data ? "POST" : "GET",
        headers: {"X-Workbench-Token": token, ...(data ? {"Content-Type": "application/json"} : {})},
        ...(data ? {body: JSON.stringify(data)} : {})
    });
    const result = await response.json();
    if (!response.ok) throw new Error(result.error || "Request failed");
    return result;
}

async function perform(action) {
    try { await action(); } catch (error) { notice(error.message, "error"); }
}

function confirmAction(title, message, detail, name = null) {
    const dialog = $("action-dialog");
    $("dialog-title").textContent = title;
    $("dialog-message").textContent = message;
    $("dialog-detail").textContent = detail;
    $("name-label").hidden = name === null;
    $("clone-name").value = name || "";
    dialog.returnValue = "cancel";
    return new Promise(resolve => {
        dialog.addEventListener("close", () => resolve(
            dialog.returnValue === "confirm" ? {name: $("clone-name").value.trim()} : null), {once: true});
        dialog.showModal();
    });
}

function panel(title, subtitle = "") {
    const node = element("section", "panel");
    const head = element("div", "panel-heading");
    head.append(element("strong", "", title), element("span", "muted", subtitle));
    node.append(head);
    return node;
}

function stats(items) {
    const row = element("div", "stats");
    for (const [label, value, caption] of items) {
        const node = element("div", "stat");
        node.append(element("div", "stat-label", label), element("div", "stat-value", value),
            element("small", "", caption));
        row.append(node);
    }
    return row;
}

function leaveEditor() {
    return !state.dirty || window.confirm("Discard unsaved editor changes?");
}

async function listCases(selected) {
    const data = await api("/api/cases");
    state.env = data.environment;
    $("case-select").replaceChildren();
    for (const group of ["workspace", "templates"]) {
        const node = document.createElement("optgroup");
        node.label = group === "workspace" ? "Working cases" : "Read-only templates";
        for (const item of data.cases.filter(c => c.group === group)) {
            const option = element("option", "", item.name);
            option.value = item.id;
            node.append(option);
        }
        if (node.children.length) $("case-select").append(node);
    }
    $("environment").textContent = state.env.version
        ? `OpenFOAM ${state.env.version} · ${state.env.platform}` : "Viewer mode · OpenFOAM not loaded";
    $("environment").classList.toggle("ready", Boolean(state.env.version));
    const choice = selected || (data.cases.some(c => c.id === "templates/SOFC_X")
        ? "templates/SOFC_X" : data.cases[0]?.id);
    if (choice) { $("case-select").value = choice; await selectCase(choice); }
    else notice("No case-local Makefiles were found.");
}

async function selectCase(id) {
    const detail = await api(`/api/case?${new URLSearchParams({case: id})}`);
    if ($("case-select").value !== id) return;
    state.detail = detail;
    state.file = null; state.dirty = false; state.log = null;
    $("breadcrumb").textContent = id.split("/").slice(1).join("/");
    $("case-kind").textContent = detail.readonly ? "Read-only tutorial template" : "Editable working case";
    notice(""); render(); await refresh();
}

function navigate(page, file = null) {
    if (!leaveEditor()) return;
    state.page = page; state.file = file; state.dirty = false;
    render();
}

function render() {
    if (!state.detail) return;
    const [title, subtitle] = titles[state.page];
    $("page-title").textContent = title;
    $("page-subtitle").textContent = subtitle;
    document.querySelectorAll("[data-page]").forEach(node =>
        node.classList.toggle("active", node.dataset.page === state.page));
    $("content").replaceChildren();
    updateActions();
    if (state.page === "overview") overview();
    else if (state.page === "monitor") monitor();
    else if (state.page === "results") results();
    else {
        if (state.page === "mesh") meshTasks();
        if (state.page === "boundaries") $("content").append(element("div", "banner",
            state.detail.existing_y.length
                ? `Existing working Y inputs take precedence: ${state.detail.existing_y.join(", ")}. They will not be deleted by the GUI.`
                : "These are 0.orig templates, not active working fields. Preparation copies them into 0; X-to-Y conversion happens at solver startup."));
        if (state.page === "numerics") $("content").append(element("div", "banner",
            "nCouplingIter belongs at the top level of main system/fvSolution (default 3, minimum 1; read at startup). Pressure relaxation belongs in fields, not equations."));
        editor();
    }
}

function overview() {
    const d = state.detail;
    $("content").append(stats([
        ["Main mesh", d.main_mesh_present ? "Files present" : "Not prepared", "File presence is not mesh validation"],
        ["Sub-meshes", String(d.regions.length), "Literal region declarations"],
        ["Composition", d.mole_inputs.length ? "Mole inputs" : "Native fields", `${d.mole_inputs.length} X templates detected`],
        ["Case mode", d.readonly ? "Template" : "Working copy", d.readonly ? "Create a copy to edit or run" : "Explicit actions only"]
    ]));
    const grid = element("div", "overview-grid");
    const regions = panel("Region architecture", "Overlapping physical domains");
    const body = element("div", "panel-body");
    const main = element("div", "mesh-origin", "Main mesh · Temperature");
    main.append(element("small", "", "Shared thermal coupling and decomposition"));
    body.append(main);
    const columns = element("div", "region-columns");
    for (const kind of ["fluid", "solid", "electric"]) {
        const column = element("div", `region-column ${kind}`);
        column.append(element("div", "region-heading", `${kind} sub-meshes`));
        for (const region of d.regions.filter(r => r.type === kind)) {
            const property = [`constant/${region.name}/regionProperties`,
                `constant/${region.name}/thermophysicalProperties`].find(file => d.files.includes(file));
            const chip = button(region.name, () => navigate("physics", property));
            chip.className = "region-chip"; column.append(chip);
        }
        columns.append(column);
    }
    body.append(columns, element("p", "helper", "Sub-meshes overlap the main mesh. Corresponding cells must remain on the same MPI rank. Includes and generated region declarations are not expanded in this literal preview."));
    regions.append(body); grid.append(regions);
    const inputs = panel("Configuration map", `${d.files.length} input files`);
    const inputBody = element("div", "panel-body");
    for (const [label, caption, file, page] of [
        ["Collector controls", "Main electricControls / A m⁻² or V", "constant/regionProperties", "physics"],
        ["Coupling & temperature", "Main fvSolution / nCouplingIter", "system/fvSolution", "numerics"],
        ["Initial fields", "Templates stay separate from working 0", null, "boundaries"],
        ["Environment", state.env.version || "Load OpenFOAM to save and execute", null, "results"]]) {
        const row = element("div", "check");
        row.append(element("b", "", "↗"));
        const link = element("div");
        link.append(button(label, () => navigate(page, file)), element("small", "", caption));
        row.append(link); inputBody.append(row);
    }
    inputs.append(inputBody); grid.append(inputs); $("content").append(grid);
    const steps = element("div", "step-cards");
    for (const [index, title, caption, page] of [
        ["01", "Configure the case", "Review regions, reactions, units and boundary templates.", "physics"],
        ["02", "Prepare & partition", "Use case-local tools and inherited sub-mesh processor IDs.", "mesh"],
        ["03", "Run & inspect", "Track residuals, reported current and voltage without fixed-stride sampling.", "monitor"]]) {
        const card = element("div", "panel step-card");
        card.append(element("div", "step-number", index), element("h2", "", title),
            element("p", "", caption), button("Open workspace →", () => navigate(page)));
        steps.append(card);
    }
    $("content").append(steps, element("p", "path", d.path));
}

function editor() {
    const page = state.page;
    const files = state.detail.files.filter(file => {
        if (page === "physics") return file.startsWith("constant/");
        if (page === "boundaries") return file.startsWith("0.orig/");
        if (page === "numerics") return /\/fv(Solution|Schemes)$|\/controlDict/.test(file);
        return file.startsWith("system/") && /blockMesh|decomposePar|topoSet|createPatch/.test(file)
            && !/^system\/.+\/decomposeParDict$/.test(file);
    });
    const node = panel("Native dictionary editor", state.detail.readonly ? "READ-ONLY TEMPLATE" : "Diff preview → native syntax check → backup → save");
    const layout = element("div", "editor");
    const list = element("div", "file-list");
    for (const file of files) {
        const link = button(file, async () => {
            if (leaveEditor()) await openFile(file);
        });
        link.dataset.file = file; list.append(link);
    }
    const body = element("div", "editor-body");
    const toolbar = element("div", "editor-toolbar");
    toolbar.append(element("span", "path", "Select an input file"));
    const actions = element("div", "actions");
    actions.append(button("Preview diff", preview), button("Save", save, "primary"));
    actions.children[0].id = "preview-button"; actions.children[1].id = "save-button";
    toolbar.append(actions);
    const area = element("textarea");
    area.id = "dictionary"; area.spellcheck = false;
    area.setAttribute("aria-label", "OpenFOAM dictionary source");
    area.readOnly = state.detail.readonly;
    area.addEventListener("input", () => {
        state.dirty = area.value !== state.original; state.preview = null;
        $("save-button").disabled = true;
    });
    const diff = element("pre", "diff"); diff.id = "diff-output"; diff.hidden = true;
    body.append(toolbar, area, diff); layout.append(list, body); node.append(layout);
    $("content").append(node);
    const defaultFile = page === "numerics" ? "system/fvSolution" : "constant/regionProperties";
    const selected = files.includes(state.file) ? state.file : files.includes(defaultFile) ? defaultFile : files[0];
    if (selected) perform(() => openFile(selected));
    else { $("preview-button").disabled = true; $("save-button").disabled = true; }
}

async function openFile(file) {
    state.file = file; state.preview = null;
    const caseId = state.detail.id;
    const data = await api(`/api/file?${new URLSearchParams({case: caseId, file})}`);
    if (!$("dictionary") || state.file !== file || state.detail.id !== caseId) return;
    $("dictionary").value = data.text;
    state.original = $("dictionary").value; state.revision = data.revision; state.dirty = false;
    document.querySelector(".editor-toolbar .path").textContent = file;
    document.querySelectorAll("[data-file]").forEach(node => node.classList.toggle("active", node.dataset.file === file));
    $("diff-output").hidden = true;
    $("preview-button").disabled = state.detail.readonly;
    $("save-button").disabled = true;
}

function editData() {
    return {case: state.detail.id, file: state.file, text: $("dictionary").value, revision: state.revision};
}

async function preview() {
    const data = editData();
    const result = await api("/api/preview", data);
    state.preview = data.text;
    $("diff-output").hidden = false;
    $("diff-output").textContent = result.diff || "No changes.";
    $("save-button").disabled = !result.checked || !result.diff;
    notice(result.checked
        ? "Native dictionary syntax checked with function entries disabled. This is not a model or physics validation. Review the diff before saving."
        : "Preview only: load OpenFOAM so foamDictionary can check the candidate before saving.");
}

async function save() {
    if (state.preview !== $("dictionary").value) throw new Error("Preview the current edit first.");
    if (!await confirmAction("Save configuration?", "The current input will be backed up. Template edits require preparation before they affect working fields.", state.file)) return;
    const result = await api("/api/save", {...editData(), confirm: true});
    await openFile(state.file);
    notice(`Saved. Backup: ${result.backup || "No changes"}. Restart the solver for startup-only settings.`, "success");
}

function taskButton(label, target) {
    const node = button(label, () => launch(target), "primary");
    node.dataset.task = target;
    node.disabled = state.detail.readonly || Boolean(state.job && ["running", "stopping"].includes(state.job.status));
    return node;
}

function meshTasks() {
    const label = element("label", "field-label", "Main mesh source");
    const select = element("select"); select.id = "mesh-source";
    for (const [value, caption] of [["block", "Generate with blockMesh"], ["existing", "Keep an existing main mesh"]]) {
        const option = element("option", "", caption); option.value = value; select.append(option);
    }
    label.append(select); $("content").append(label);
    taskCards([
        ["Prepare meshes", "Runs the existing staged workflow. Input changes can restore working 0 and invalidate old results.", "Prepare meshes", "mesh"],
        ["Prepare MPI layout", "Partitions only the main mesh. Sub-meshes inherit processor IDs and mapping validation.", "Prepare parallel", "parallel"],
        ["Existing main mesh", "Use after importing a mesh with the command-line workflow. No new geometry is generated.", "Prepare sub-meshes", "preprocessing"]
    ]);
}

function taskCards(cards) {
    const grid = element("div", "task-grid");
    for (const [title, description, action, target] of cards) {
        const card = element("div", "panel task-card");
        card.append(element("h2", "", title), element("p", "", description), taskButton(action, target));
        grid.append(card);
    }
    $("content").append(grid);
}

async function launch(target) {
    if (!leaveEditor()) return;
    const source = $("mesh-source")?.value || "block";
    const effect = ["mesh", "parallel", "preprocessing"].includes(target)
        ? "Preparation may replace working 0, mesh files or partitions with backups. Existing result times may become incompatible."
        : ["run", "srun"].includes(target)
        ? "The selected start/restart settings will be used. Existing log.run is archived first; output fields may be written."
        : "This writes reconstructed fields or exported VTK data in the working case.";
    if (!await confirmAction(`Execute make ${target}?`, effect + " Only run trusted case Makefiles.",
        `${state.detail.path}\nmake ${target}${["mesh", "parallel"].includes(target) && source === "existing" ? " MESH_ARGS=--mesh existing" : ""}`)) return;
    state.job = await api("/api/task", {case: state.detail.id, target, mesh_source: source, confirm: true});
    notice("Task started. Inspect the console for the actual command output.", "success");
    if (["srun", "run"].includes(target)) navigate("monitor");
    await refresh();
}

function results() {
    taskCards([
        ["Reconstruct", "Reconstructs the default main mesh separately, then all named regions with -allRegions.", "Reconstruct results", "reconstruct"],
        ["Export VTK", "Exports the latest serial main mesh and named-region fields. Reconstruct MPI output first.", "Export latest fields", "view"],
        ["Parallel solver", "Uses the processor count in the main decomposeParDict. Prepare compatible partitions first.", "Run parallel", "run"]
    ]);
    const node = panel("Runtime environment", "Inherited from the backend process");
    const body = element("div", "panel-body");
    for (const [tool, path] of Object.entries(state.env.tools)) {
        body.append(element("p", "path", `${tool.padEnd(16)} ${path || "Not found on PATH"}`));
    }
    body.append(element("p", "helper", `Open exported VTK data in ParaView. ${state.detail.residual_plot
        ? "The case also contains ResidualPlot for the existing gnuplot workflow."
        : "This case does not contain ResidualPlot; the built-in monitor does not require it."}`));
    node.append(body); $("content").append(node);
}

function svgNode(tag, attributes = {}, text = "") {
    const node = document.createElementNS("http://www.w3.org/2000/svg", tag);
    for (const [key, value] of Object.entries(attributes)) node.setAttribute(key, value);
    node.textContent = text;
    return node;
}

function chart(points, logarithmic = false, timeAxis = false) {
    points = points.filter(p => !logarithmic || p.value > 0);
    if (!points.length) return element("div", "chart-empty", "No samples available. Run a prepared working case or select one with log.run.");
    const svg = svgNode("svg", {viewBox: "0 0 480 230", class: "chart", role: "img", "aria-label": "Solver history chart"});
    const ys = points.map(p => logarithmic ? Math.log10(p.value) : p.value);
    const xs = points.map((p, i) => timeAxis && p.time !== null ? p.time : i);
    const ymin = Math.min(...ys), ymax = Math.max(...ys);
    const xmin = Math.min(...xs), xmax = Math.max(...xs);
    for (let i = 0; i < 4; i++) {
        const y = 20 + i * 52;
        svg.append(svgNode("line", {x1: 62, x2: 460, y1: y, y2: y, class: "grid"}));
        const value = ymax - (ymax - ymin) * i / 3;
        svg.append(svgNode("text", {x: 53, y: y + 3, "text-anchor": "end"},
            logarithmic ? (10 ** value).toExponential(1) : value.toPrecision(4)));
    }
    const coordinates = ys.map((y, i) => `${62 + (xmax === xmin ? .5 : (xs[i] - xmin) / (xmax - xmin)) * 398},${20 + (ymax === ymin ? .5 : (ymax - y) / (ymax - ymin)) * 156}`);
    svg.append(svgNode("polyline", {points: coordinates.join(" "), class: "curve"}));
    if (coordinates.length === 1) {
        const [cx, cy] = coordinates[0].split(",");
        svg.append(svgNode("circle", {cx, cy, r: 3, fill: "#087e81"}));
    }
    svg.append(svgNode("text", {x: 62, y: 197}, String(xmin)),
        svgNode("text", {x: 460, y: 197, "text-anchor": "end"}, String(xmax)),
        svgNode("text", {x: 260, y: 221, "text-anchor": "middle"}, timeAxis ? "Time label / pseudo-time · all corrections" : "Visible solve sample · no fixed stride"));
    return svg;
}

function monitor() {
    const log = state.log || {controls: {}, residuals: {}, reactions: [], last_time: null};
    const control = Object.values(log.controls).flat().slice(-1)[0];
    $("content").append(stats([
        ["Time label", log.last_time === null ? "—" : String(log.last_time), "Not necessarily physical time"],
        ["Reported ibar", control ? String(control.ibar) : "—", "A/m² · controller-reported constraint"],
        ["Reported voltage", control ? String(control.voltage) : "—", "V · check the electrical reference"],
        ["Managed task", state.job?.status || "Not started", "No automatic convergence verdict"]
    ]));
    const actions = element("div", "actions");
    actions.append(taskButton("▶ Run serial", "srun"), taskButton("▶ Run parallel", "run"));
    $("content").append(actions);
    const grid = element("div", "chart-grid");
    for (const [title, key, caption] of [["Voltage history", "voltage", "V"], ["Reported current density", "ibar", "A/m²"]]) {
        const card = panel(title, caption);
        // Separate controlled regions instead of concatenating their histories.
        const entries = Object.entries(log.controls);
        for (const [region, samples] of entries) {
            card.append(element("p", "helper", `  ${region}`), chart(samples.map(p => ({time: p.time, value: p[key]})), false, true));
        }
        if (!entries.length) card.append(chart([]));
        grid.append(card);
    }
    $("content").append(grid);
    const residual = panel("Initial residual", "Logarithmic y · zero samples omitted");
    const picker = element("select");
    picker.setAttribute("aria-label", "Residual field");
    for (const key of Object.keys(log.residuals)) {
        const option = element("option", "", key); option.value = key; picker.append(option);
    }
    const previous = sessionStorage.getItem("residual-field");
    if (log.residuals[previous]) picker.value = previous;
    const drawing = element("div");
    const draw = () => {
        sessionStorage.setItem("residual-field", picker.value);
        drawing.replaceChildren(chart(log.residuals[picker.value] || [], true));
    };
    picker.addEventListener("change", draw); residual.append(picker, drawing); draw();
    $("content").append(residual, element("p", "helper",
        `${log.truncated ? "Only the latest 2 MiB of log history is shown. " : ""}Unlabelled flow residuals remain unscoped. Reported ibar is not proof of nonlinear charge balance. ${log.reactions.length ? "Reaction-current diagnostics are present in the log." : "Reaction-current diagnostics are not available in this log."}`));
}

function updateActions() {
    const running = state.job && ["running", "stopping"].includes(state.job.status);
    $("run-button").disabled = state.detail.readonly || Boolean(running);
    $("run-button").title = state.detail.readonly ? "Create a working copy first" : "Run make srun after confirmation";
    document.querySelectorAll("[data-task]").forEach(node => node.disabled = state.detail.readonly || Boolean(running));
    $("stop-button").disabled = !running;
    $("task-state").textContent = state.job ? `${state.job.case} · ${state.job.target} · ${state.job.status}` : "No managed task";
}

async function refresh() {
    if (!state.detail) return;
    const id = state.detail.id;
    const data = await api(`/api/status?${new URLSearchParams({case: id})}`);
    if (state.detail.id !== id) return;
    state.log = data.log; state.job = data.job;
    const output = $("console-output");
    const atBottom = output.scrollHeight - output.scrollTop - output.clientHeight < 50;
    output.textContent = data.log.text.slice(-18000) || "No log yet. Prepare and run a working copy to collect diagnostics.";
    if (atBottom) output.scrollTop = output.scrollHeight;
    updateActions();
    if (state.page === "monitor") { $("content").replaceChildren(); monitor(); }
}

document.querySelectorAll("[data-page]").forEach(node => node.addEventListener("click", () => navigate(node.dataset.page)));
$("case-select").addEventListener("change", () => perform(async () => {
    if (leaveEditor()) await selectCase($("case-select").value);
    else $("case-select").value = state.detail.id;
}));
$("clone-button").addEventListener("click", () => perform(async () => {
    if (!leaveEditor()) return;
    const choice = await confirmAction("Create a working copy", "Copy configuration, templates and local tools only. Meshes, processor directories and results are not copied.",
        state.detail.path, state.detail.id.split("/").slice(1).join("-") + "-work");
    if (!choice) return;
    const result = await api("/api/clone", {case: state.detail.id, name: choice.name});
    await listCases(result.id); notice("Working copy created. Review its configuration before preparation.", "success");
}));
$("run-button").addEventListener("click", () => perform(() => launch("srun")));
$("refresh-button").addEventListener("click", () => perform(refresh));
$("stop-button").addEventListener("click", () => perform(async () => {
    if (!await confirmAction("Terminate the managed task?", "SIGTERM is sent to the managed process group. MPI cleanup depends on its runtime. This does not guarantee a complete field write or a restartable last time directory.", state.job?.command.join(" ") || "")) return;
    state.job = await api("/api/stop", {confirm: true}); await refresh();
}));
window.addEventListener("beforeunload", event => { if (state.dirty) { event.preventDefault(); event.returnValue = ""; } });
perform(() => listCases());
setInterval(() => perform(refresh), 3000);
