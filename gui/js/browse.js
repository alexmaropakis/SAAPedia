// Browse page: search, filter, sort, select and export SAAPs.
// Each change asks the server (/api/saaps) for one page of matching rows.
// Uses helpers from common.js.

// ---------------------------------------------------------------------
// Table columns, keyed by database column. `visible: false` columns start
// hidden but can be turned on from the Columns menu. Every column sorts.
// ---------------------------------------------------------------------
const COLUMNS = [
  { key: "mtp_seq", label: "SAAP", cls: "seq",
    render: (r) => `<a class="saap-link" href="saap.html?id=${r.id}">${highlight(r.mtp_seq, r.sub_index, "sub-residue")}</a>` },
  { key: "bp_seq", label: "Base peptide", cls: "seq", render: (r) => highlight(r.bp_seq, r.sub_index, "base-residue") },
  { key: "aa_sub", label: "AAS", title: "Amino acid substitution" },
  { key: "source_gene", label: "Gene" },
  { key: "ref_proteins", label: "Protein", cls: "truncate" },
  { key: "source_accession", label: "UniProt Accession", render: (r) => uniprotLinks(r.source_accession) },
  { key: "position_in_protein", label: "Position", num: true },
  { key: "n_datasets", label: "Datasets",
    render: (r) => r.datasets.map((d) => `<span class="chip">${esc(d)}</span>`).join(" ") },
  { key: "n_samples", label: "Samples", num: true, title: "Distinct dataset/sample pairs" },
  { key: "n_observations", label: "Observations", num: true, visible: false },
  { key: "best_pep", label: "Best PEP", num: true, render: (r) => sci(r.best_pep), title: "Lowest posterior error probability" },
  { key: "max_positional_probability", label: "Best PosProb", num: true,
    render: (r) => fixed(r.max_positional_probability, 2), title: "Highest positional probability" },
  { key: "max_evidence_fragments", label: "Fragments", num: true, visible: false, title: "Most evidence fragments" },
  { key: "missed_cleavage", label: "Missed cleavage", visible: false, sortable: false, render: (r) => yesNo(r.missed_cleavage) },
  { key: "aas_terminus", label: "AAS at terminus", visible: false, sortable: false,
    title: "Substitution within two residues of the peptide's N or C terminus",
    render: (r) => (r.aas_terminus ? `${r.aas_terminus}-terminus` : "No") },
  { key: "acquisition", label: "Acquisition", sortable: false,
    render: (r) => (r.acquisition ? r.acquisition.split(";").join(", ") : DASH) },
  { key: "am_pathogenicity", label: "AlphaMissense", num: true,
    render: (r) => (r.am_pathogenicity == null ? DASH
      : `${fixed(r.am_pathogenicity, 2)}${r.am_class ? ` (${AM_CLASSES[r.am_class]})` : ""}`) },
  { key: "esm1b_llr", label: "ESM1b", num: true, visible: false, render: (r) => fixed(r.esm1b_llr, 2), title: "ESM1b log-likelihood ratio" },
  { key: "rasp_ddg", label: "RaSP ΔΔG", num: true, visible: false, render: (r) => fixed(r.rasp_ddg, 2) },
  { key: "gnomad_af", label: "gnomAD AF", num: true, render: (r) => sci(r.gnomad_af), title: "gnomAD allele frequency of the same substitution" },
  { key: "disordered", label: "Disordered", visible: false, sortable: false, render: (r) => yesNo(r.disordered) },
];

// ---------------------------------------------------------------------
// Filters, shown in this order under their `group` heading. `key` is the
// /api/saaps parameter. Options named by a string come from /api/facets.
// ---------------------------------------------------------------------
const FILTERS = [
  { key: "dataset", group: "Source", label: "Dataset", type: "datasets" },
  { key: "dataset_only", group: "Source", label: "Only in the selected datasets", type: "checkbox" },
  { key: "acquisition", group: "Source", label: "Acquisition", type: "select",
    options: [["DDA", "DDA only"], ["DIA", "DIA only"], ["both", "Both DDA and DIA"]] },
  { key: "min_datasets", group: "Source", label: "Seen in at least … datasets", type: "number", min: 1, step: 1 },

  { key: "aa_from", group: "Substitution", label: "Original residue", type: "select", options: "aa_from" },
  { key: "aa_to", group: "Substitution", label: "Substituted residue", type: "select", options: "aa_to" },

  { key: "max_pep", group: "Evidence", label: "Best PEP at most", type: "number", min: 0, step: "any" },
  { key: "min_pos_prob", group: "Evidence", label: "Best PosProb at least", type: "number", min: 0, max: 1, step: 0.01 },

  { key: "missed_cleavage", group: "Peptide", label: "Missed cleavage", type: "yesno" },
  { key: "terminus", group: "Peptide", label: "AAS at peptide terminus", type: "select",
    options: [["N", "N-terminus"], ["C", "C-terminus"], ["none", "Not at a terminus"]] },

  { key: "am_class", group: "Annotation", label: "AlphaMissense", type: "select", options: Object.entries(AM_CLASSES) },
  { key: "gnomad_status", group: "Annotation", label: "gnomAD", type: "select",
    options: [["present", "Same variant in gnomAD"], ["absent", "Not in gnomAD"]] },
  { key: "disordered", group: "Annotation", label: "Disordered region", type: "yesno" },
];

// ---------------------------------------------------------------------
// State
// ---------------------------------------------------------------------
const HIDDEN_KEY = "saapedia.browse.hiddenColumns";
const state = {
  facets: null,
  query: new URLSearchParams(location.search).get("q") || "",
  filters: {},
  sort: { key: "n_samples", dir: "desc" },
  page: 1,
  pageSize: 50,
  total: 0,
  items: [],
  selected: new Set(),
  hidden: new Set(JSON.parse(localStorage.getItem(HIDDEN_KEY)) ??
    COLUMNS.filter((c) => c.visible === false).map((c) => c.key)),
};

// ---------------------------------------------------------------------
// Talking to the server
// ---------------------------------------------------------------------
// Current search + filters as /api/saaps parameters (empty ones left out)
function filterParams() {
  const params = new URLSearchParams();
  if (state.query.trim()) params.set("q", state.query.trim());
  for (const [key, value] of Object.entries(state.filters)) {
    if (Array.isArray(value)) value.forEach((v) => params.append(key, v));
    else if (value !== "") params.set(key, value);
  }
  return params;
}

let latestRequest = 0;
async function load() {
  const request = ++latestRequest;
  const params = filterParams();
  params.set("sort", state.sort.key);
  params.set("order", state.sort.dir);
  params.set("page", state.page);
  params.set("page_size", state.pageSize);

  const response = await fetch(`${API}/saaps?${params}`);
  if (request !== latestRequest) return;     // a newer request has replaced this one
  if (!response.ok) {
    showMessage("Could not load SAAPs (" + response.status + ")");
    return;
  }
  const data = await response.json();
  state.total = data.total;
  state.items = data.items;
  render();
}

// Search + filters as the JSON object the export endpoints expect
function filtersForExport() {
  const filters = {};
  if (state.query.trim()) filters.q = state.query.trim();
  for (const [key, value] of Object.entries(state.filters)) {
    if (Array.isArray(value) ? value.length : value !== "") filters[key] = value;
  }
  return filters;
}

// ---------------------------------------------------------------------
// Rendering
// ---------------------------------------------------------------------
function showMessage(text) {
  $("table-body").innerHTML = `<tr><td class="table-message" colspan="${COLUMNS.length + 1}">${esc(text)}</td></tr>`;
}

function render() {
  const cols = COLUMNS.filter((c) => !state.hidden.has(c.key));
  const pages = Math.max(1, Math.ceil(state.total / state.pageSize));
  const allOnPage = state.items.length > 0 && state.items.every((r) => state.selected.has(r.id));

  $("table-head").innerHTML = "<tr>" +
    `<th class="check"><input type="checkbox" id="select-page" ${allOnPage ? "checked" : ""} aria-label="Select page"></th>` +
    cols.map((c) => {
      const arrow = state.sort.key === c.key ? (state.sort.dir === "asc" ? " ▲" : " ▼") : "";
      const sortAttr = c.sortable === false ? "" : `data-sort="${c.key}"`;
      return `<th ${sortAttr} class="${c.num ? "num" : ""}" title="${esc(c.title || "")}">${c.label}${arrow}</th>`;
    }).join("") + "</tr>";

  $("table-body").innerHTML = state.items.length
    ? state.items.map((r) => `<tr class="${state.selected.has(r.id) ? "selected" : ""}">` +
        `<td class="check"><input type="checkbox" data-id="${r.id}" ${state.selected.has(r.id) ? "checked" : ""} aria-label="Select row"></td>` +
        cols.map((c) => {
          const html = c.render ? c.render(r) : r[c.key] == null ? DASH : esc(r[c.key]);
          return `<td class="${c.cls || ""} ${c.num ? "num" : ""}">${html}</td>`;
        }).join("") + "</tr>").join("")
    : `<tr><td class="table-message" colspan="${cols.length + 1}">No SAAPs match these filters</td></tr>`;

  $("result-count").textContent = `${state.total.toLocaleString()} of ${state.facets.total.toLocaleString()} SAAPs`;
  $("page-info").textContent = `${state.page} / ${pages}`;
  $("prev-page").disabled = state.page <= 1;
  $("next-page").disabled = state.page >= pages;
  $("selection-info").innerHTML = state.selected.size
    ? `${state.selected.size.toLocaleString()} selected · <button type="button" class="text-button" id="clear-selection">Clear selection</button>`
    : "";
  $("export-title").textContent = state.selected.size
    ? `Export ${state.selected.size.toLocaleString()} selected SAAPs`
    : `Export ${state.total.toLocaleString()} SAAPs`;
}

function buildFilterPanel() {
  let html = "", group = null;
  for (const f of FILTERS) {
    if (f.group !== group) {
      group = f.group;
      html += `<h3>${group}</h3>`;
    }
    if (f.type === "checkbox") {
      html += `<div class="filter-field"><label class="check-option"><input type="checkbox" name="${f.key}" value="true">${f.label}</label></div>`;
      continue;
    }
    if (f.type === "datasets") {
      html += `<div class="filter-field"><span class="filter-label">${f.label}</span>`;
      let category = null;
      for (const d of state.facets.datasets) {
        if (d.category !== category) {
          category = d.category;
          html += `<div class="checklist-heading">${esc(category)}</div>`;
        }
        html += `<label class="check-option"><input type="checkbox" name="${f.key}" value="${esc(d.name)}">` +
          `<span>${esc(d.name)}</span><span class="muted">${d.n_saaps.toLocaleString()}</span></label>`;
      }
    } else {
      html += `<div class="filter-field"><label class="filter-label" for="f-${f.key}">${f.label}</label>`;
      if (f.type === "number") {
        html += `<input id="f-${f.key}" name="${f.key}" type="number" min="${f.min ?? ""}" max="${f.max ?? ""}" step="${f.step}">`;
      } else {
        const options = f.type === "yesno" ? [["true", "Yes"], ["false", "No"]]
          : typeof f.options === "string" ? state.facets[f.options].map((v) => [v, v])
          : f.options;
        html += `<select id="f-${f.key}" name="${f.key}"><option value="">Any</option>` +
          options.map(([v, label]) => `<option value="${esc(v)}">${esc(label)}</option>`).join("") + "</select>";
      }
    }
    html += "</div>";
  }
  $("filters").innerHTML = html;
}

function buildColumnMenu() {
  $("column-options").innerHTML = COLUMNS.map((c) =>
    `<label class="check-option"><input type="checkbox" value="${c.key}" ${state.hidden.has(c.key) ? "" : "checked"}>${c.label}</label>`).join("");
}

// ---------------------------------------------------------------------
// Events
// ---------------------------------------------------------------------
function readFilters() {
  const form = $("filters");
  for (const f of FILTERS) {
    state.filters[f.key] = f.type === "datasets"
      ? [...form.querySelectorAll(`input[name="${f.key}"]:checked`)].map((el) => el.value)
      : f.type === "checkbox" ? (form.elements[f.key].checked ? "true" : "")
      : form.elements[f.key].value;
  }
}

function reload() {
  state.page = 1;
  load();
}

function wireEvents() {
  $("filters").addEventListener("input", () => { readFilters(); reload(); });
  $("clear-filters").addEventListener("click", () => { $("filters").reset(); readFilters(); reload(); });

  let timer;
  $("browse-search").addEventListener("input", (e) => {
    clearTimeout(timer);
    timer = setTimeout(() => { state.query = e.target.value; reload(); }, 250);
  });

  $("table-head").addEventListener("click", (e) => {
    if (e.target.id === "select-page") {
      for (const r of state.items) e.target.checked ? state.selected.add(r.id) : state.selected.delete(r.id);
      return render();
    }
    const th = e.target.closest("th[data-sort]");
    if (!th) return;
    const key = th.dataset.sort;
    state.sort = state.sort.key === key
      ? { key, dir: state.sort.dir === "asc" ? "desc" : "asc" }
      : { key, dir: COLUMNS.find((c) => c.key === key).num ? "desc" : "asc" };
    reload();
  });

  $("table-body").addEventListener("change", (e) => {
    const id = Number(e.target.dataset.id);
    e.target.checked ? state.selected.add(id) : state.selected.delete(id);
    render();
  });

  $("selection-info").addEventListener("click", (e) => {
    if (e.target.id === "clear-selection") { state.selected.clear(); render(); }
  });

  $("column-options").addEventListener("change", (e) => {
    e.target.checked ? state.hidden.delete(e.target.value) : state.hidden.add(e.target.value);
    localStorage.setItem(HIDDEN_KEY, JSON.stringify([...state.hidden]));
    render();
  });

  // Close an open menu when clicking elsewhere
  document.addEventListener("click", (e) => {
    for (const menu of document.querySelectorAll("details.menu[open]")) {
      if (!menu.contains(e.target)) menu.open = false;
    }
  });

  $("page-size").addEventListener("change", (e) => { state.pageSize = Number(e.target.value); reload(); });
  $("prev-page").addEventListener("click", () => { state.page--; load(); });
  $("next-page").addEventListener("click", () => { state.page++; load(); });
}

// ---------------------------------------------------------------------
// Export dialog: FASTA (peptides or full-length proteins, base peptides,
// decoys, reference proteome, header templates), CSV, or SAAP-BP pairs
// ---------------------------------------------------------------------
let templates = null;    // defaults from the server, loaded on first open

async function openExport() {
  const form = $("export-form");
  if (!templates) {
    templates = await (await fetch(`${API}/export/header-templates`)).json();
    form.elements.header_template.value = templates.peptide;
    form.elements.base_header_template.value = templates.base;
  }
  $("export-error").textContent = "";
  updateExportForm();
  $("export-dialog").showModal();
}

// Show only the options that apply to the chosen format and entry type
function updateExportForm() {
  const form = $("export-form");
  const fasta = form.elements.format.value === "fasta";
  const peptides = form.elements.entry_mode.value === "peptide";
  $("fasta-options").hidden = !fasta;
  $("base-peptides-option").hidden = !peptides;
  form.elements.base_header_template.hidden = !(peptides && form.elements.base_peptides.checked);
}

function setReference(file) {
  const label = $("reference-label");
  label.innerHTML = file ? `<strong>${esc(file.name)}</strong> · <a href="#" id="remove-reference">remove</a>`
    : "<strong>Drop a FASTA</strong> or click to browse";
  state.reference = file || null;
}

async function runExport() {
  const form = $("export-form");
  const format = form.elements.format.value;
  const target = state.selected.size ? { ids: [...state.selected] } : { filters: filtersForExport() };
  const request = { ...target, sort: state.sort.key, order: state.sort.dir };

  let options;
  if (format === "fasta") {
    const peptides = form.elements.entry_mode.value === "peptide";
    const payload = {
      ...request,
      entry_mode: form.elements.entry_mode.value,
      base_peptides: peptides && form.elements.base_peptides.checked,
      decoys: form.elements.decoys.checked,
      header_template: form.elements.header_template.value,
      base_header_template: form.elements.base_header_template.value,
    };
    const body = new FormData();
    body.append("payload", JSON.stringify(payload));
    if (state.reference) body.append("reference", state.reference);
    options = { method: "POST", body };
  } else {
    options = { method: "POST", headers: { "Content-Type": "application/json" }, body: JSON.stringify(request) };
  }

  $("run-export").disabled = true;
  try {
    const response = await fetch(`${API}/export/${format}`, options);
    if (!response.ok) {
      $("export-error").textContent = (await response.json()).detail || `Export failed (${response.status})`;
      return;
    }
    const name = (response.headers.get("Content-Disposition") || "").match(/filename="(.+)"/);
    const link = document.createElement("a");
    link.href = URL.createObjectURL(await response.blob());
    link.download = name ? name[1] : `saapedia_export.${format === "pairs" ? "csv" : format}`;
    link.click();
    URL.revokeObjectURL(link.href);

    const skipped = Number(response.headers.get("X-SAAP-Skipped") || 0);
    $("browse-note").textContent = skipped
      ? `${skipped.toLocaleString()} SAAPs skipped (no gene, species mismatch, or not positioned)` : "";
    $("export-dialog").close();
  } finally {
    $("run-export").disabled = false;
  }
}

function wireExport() {
  const form = $("export-form");
  $("open-export").addEventListener("click", openExport);
  $("cancel-export").addEventListener("click", () => $("export-dialog").close());
  form.addEventListener("change", (e) => {
    // Switching entry type swaps the header template unless it was edited
    if (e.target.name === "entry_mode" && templates) {
      const t = form.elements.header_template;
      if (t.value === templates.peptide || t.value === templates.protein) t.value = templates[e.target.value];
    }
    if (e.target.name === "reference") setReference(e.target.files[0]);
    updateExportForm();
  });
  form.addEventListener("submit", (e) => { e.preventDefault(); runExport(); });

  const drop = $("reference-drop");
  drop.addEventListener("dragover", (e) => e.preventDefault());
  drop.addEventListener("drop", (e) => { e.preventDefault(); setReference(e.dataTransfer.files[0]); });
  drop.addEventListener("click", (e) => {
    if (e.target.id === "remove-reference") {
      e.preventDefault();
      form.elements.reference.value = "";
      setReference(null);
    }
  });
}

// ---------------------------------------------------------------------
// Start
// ---------------------------------------------------------------------
async function init() {
  try {
    state.facets = await (await fetch(`${API}/facets`)).json();
  } catch {
    showMessage("Could not reach the SAAPedia server. Start it with ./run.sh");
    return;
  }
  $("browse-search").value = state.query;
  buildFilterPanel();
  buildColumnMenu();
  readFilters();
  wireEvents();
  wireExport();
  load();
}

init();
