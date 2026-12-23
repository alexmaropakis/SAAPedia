// SAAP page: one substituted peptide with its evidence, annotations,
// per-sample quantification and observations. Uses common.js and structure.js.

const saapId = new URLSearchParams(location.search).get("id");

// ---------------------------------------------------------------------
// Score interpretation (thresholds as in SAAPedia v1)
// ---------------------------------------------------------------------
const raspClass = (v) => (v >= 3 ? "Destabilizing" : v <= -3 ? "Stabilizing" : v > -2 && v < 2 ? "Neutral" : "Uncertain");

function positions(s) {
  const all = (s.positions_all || "").split(",").map(Number).filter(Boolean);
  return all.length ? all : s.position_in_protein ? [s.position_in_protein] : [];
}

// One labelled value with an optional description; tone "good" or "bad" colors the description
function metric(label, value, description = "", tone = "", title = "") {
  return `<div class="metric" title="${esc(title)}">
    <div class="metric-label">${label}</div>
    <div class="metric-value">${value ?? DASH}</div>
    ${description ? `<div class="metric-note ${tone}">${description}</div>` : ""}
  </div>`;
}

// ---------------------------------------------------------------------
// Sections
// ---------------------------------------------------------------------
function header(s) {
  const gene = (s.source_gene || "").split(";")[0];
  const species = [...new Set(s.observations.map((o) => o.species).filter(Boolean))];
  document.title = `SAAPedia · ${gene || "SAAP"} ${s.aa_sub}`;
  return `
    <nav class="crumbs"><a href="browse.html">Browse</a> / <span>${esc(gene || "Unannotated")}</span> / <span>${esc(s.aa_sub)}</span></nav>
    <h1 class="saap-title">${highlight(s.mtp_seq, s.sub_index, "sub-residue")}</h1>
    <div class="saap-subtitle">
      <span class="chip">${esc(s.aa_sub)}</span>
      ${gene ? `<b>${esc(gene)}</b>` : ""}
      ${s.protein_description || s.ref_proteins ? `<span>${esc(s.protein_description || s.ref_proteins)}</span>` : ""}
      ${s.source_accession ? uniprotLinks(s.source_accession) : ""}
      ${species.map((x) => `<i>${esc(x)}</i>`).join(" ")}
      <span class="muted">${s.n_samples} samples · ${s.n_datasets} datasets</span>
    </div>`;
}

function structureCard(s) {
  const sites = positions(s);
  const ref = s.bp_seq[s.sub_index], alt = s.mtp_seq[s.sub_index];
  const proteinResidue = s.protein_sequence && sites.length ? s.protein_sequence[sites[0] - 1] : null;
  const mismatch = proteinResidue && proteinResidue !== ref && !("IL".includes(proteinResidue) && "IL".includes(ref));
  const variant = sites.length ? `${ref}${sites[0]}${alt}` : null;
  const variantNote = !variant ? "Not positioned"
    : mismatch ? `Protein has ${proteinResidue}${sites[0]}, not ${ref}`
    : `p.${AA3[ref] || ref}${sites[0]}${AA3[alt] || alt}${sites.length > 1 ? ` · ${sites.length} repeat sites` : ""}`;

  return `<section class="card"><h2>Structure &amp; function</h2><div class="metrics">
    ${metric("Variant", variant && `<span class="mono">${variant}</span>`, variantNote, mismatch ? "bad" : "")}
    ${metric("AlphaMissense", s.am_pathogenicity == null ? null : s.am_pathogenicity.toFixed(3),
      AM_CLASSES[s.am_class] || "Not available", s.am_class === "LPath" ? "bad" : "",
      "AlphaMissense pathogenicity · likely benign < 0.34 · ambiguous 0.34–0.564 · likely pathogenic > 0.564")}
    ${metric("ESM1b", s.esm1b_llr == null ? null : s.esm1b_llr.toFixed(1),
      s.esm1b_llr == null ? "Not available" : s.esm1b_llr < -7.5 ? "Predicted pathogenic" : "Predicted benign",
      s.esm1b_llr != null && s.esm1b_llr < -7.5 ? "bad" : "",
      "ESM1b log-likelihood ratio, substituted vs reference residue · predicted pathogenic < −7.5 (Brandes et al., 2023)")}
    ${metric("RaSP ΔΔG", s.rasp_ddg == null ? null : `${signed(s.rasp_ddg, 2)} kcal/mol`,
      s.rasp_ddg == null ? "Not available" : raspClass(s.rasp_ddg), s.rasp_ddg >= 3 ? "bad" : "",
      "RaSP predicted change in folding stability, positive = destabilizing (Blaabjerg et al., 2023)")}
    ${metric("Sequence context", s.disordered == null ? null : s.disordered ? "Disordered" : "Ordered",
      "", "", "UniProt MobiDB-lite disordered regions")}
  </div></section>`;
}

function evidenceCard(s) {
  const raas = s.samples.map((x) => x.raas).filter((v) => v != null).sort((a, b) => a - b);
  const gnomad = !s.gnomad_status ? [null, "Not checked"]
    : s.gnomad_status === "unmapped" ? ["Not mapped", "No Ensembl transcript identical to this protein"]
    : s.gnomad_status === "absent" ? ["Absent", "Not a known polymorphism", "good"]
    : [`AF ${sci(s.gnomad_af)}`, "Known polymorphism", "bad"];

  return `<section class="card"><h2>Evidence &amp; validity</h2><div class="metrics">
    ${metric("Best PEP", s.best_pep == null ? null : sci(s.best_pep),
      s.best_pep == null ? "Not reported" : s.best_pep <= 0.01 ? "Confident identification (≤ 0.01)" : "Above 0.01",
      s.best_pep == null ? "" : s.best_pep <= 0.01 ? "good" : "bad",
      "Lowest posterior error probability of the SAAP identification across datasets")}
    ${metric("Positional probability", s.max_positional_probability == null ? null : s.max_positional_probability.toFixed(2),
      s.max_positional_probability == null ? "Not reported" : s.max_positional_probability >= 0.9 ? "Site localized (≥ 0.9)" : "Below 0.9: site uncertain",
      s.max_positional_probability == null ? "" : s.max_positional_probability >= 0.9 ? "good" : "bad")}
    ${metric("Samples", s.n_samples.toLocaleString(),
      `${s.n_datasets} datasets${s.samples.length ? ` · <a href="#" data-tab="samples">View</a> · <a href="${API}/saaps/${s.id}/samples.csv" download>Download CSV</a>` : ""}`)}
    ${metric("RAAS", s.raas_median == null ? null : s.raas_median.toFixed(2),
      raas.length ? `Median of ${raas.length} samples · ${raas[0].toFixed(1)} to ${raas[raas.length - 1].toFixed(1)}` : "No sample-level quantification",
      "", "log10 ratio of SAAP to base-peptide abundance: −2 means the substituted form is 1% as abundant")}
    ${metric("Evidence fragments", s.max_evidence_fragments,
      s.max_evidence_fragments ? "Most fragment ions supporting the site" : "Not reported")}
    ${metric("gnomAD", gnomad[0], gnomad[1], gnomad[2] || "",
      "gnomAD v4 germline variants producing this exact substitution")}
  </div></section>`;
}

// Base peptide and SAAP aligned under their stretch of the protein
function alignment(s) {
  const FLANK = 12;
  const start = s.protein_sequence && s.peptide_start;
  const line = (label, n, body, end) =>
    `<div><span class="aln-label">${label.padEnd(8)}${String(n ?? "").padStart(5)}  </span>${body}<span class="aln-end">  ${end ?? ""}</span></div>`;
  let html = "";
  let pad = "";
  if (start) {
    const seq = s.protein_sequence;
    const lo = Math.max(1, start - FLANK);
    const hi = Math.min(seq.length, start + s.bp_seq.length - 1 + FLANK);
    pad = " ".repeat(start - lo);
    html += line("Protein", lo, `<span class="muted">${seq.slice(lo - 1, start - 1)}</span>` +
      `<b>${seq.slice(start - 1, start - 1 + s.bp_seq.length)}</b>` +
      `<span class="muted">${seq.slice(start - 1 + s.bp_seq.length, hi)}</span>`, hi);
  }
  const last = start ? start + s.bp_seq.length - 1 : null;
  html += line("Base", start, pad + highlight(s.bp_seq, s.sub_index, "base-residue"), last);
  html += line("SAAP", start, pad + highlight(s.mtp_seq, s.sub_index, "sub-residue"), last);
  return `<section class="card"><h2>Alignment</h2><div class="alignment">${html}</div></section>`;
}

// ---------------------------------------------------------------------
// Tabs: Samples, Datasets, Structure, Details
// ---------------------------------------------------------------------
function samplesTab(s) {
  if (!s.samples.length) return `<p class="muted">No sample-level quantification for this SAAP; see Datasets.</p>`;
  const rows = s.samples.map((x, i) => ({ n: i + 1, ...x }));
  return `<div class="tab-toolbar"><span class="muted">${s.samples.length.toLocaleString()} samples · RAAS = log10(SAAP / base peptide)</span>
      <a class="button small" href="${API}/saaps/${s.id}/samples.csv" download>Download CSV</a></div>
    <div class="table-wrap">${dataTable(rows, [
      ["n", "#", (v) => v], ["dataset", "Dataset"], ["sample", "Sample ID"], ["tmt_set", "TMT Set"], ["acquisition_type", "Acquisition"], ["group", "Group"], ["tissue", "Tissue"],
      ["species", "Species"], ["digest", "Digest"], ["raas", "RAAS", (v) => fixed(v, 2)], ["raas_method", "RAAS level"],
      ["saap_pep", "PEP", sci], ["positional_probability", "PosProb", (v) => fixed(v, 2)],
    ])}</div>`;
}

function datasetsTab(s) {
  return `<div class="table-wrap">${dataTable(s.observations, [
    ["dataset", "Dataset"], ["tmt_tissue", "TMT Set / Tissue"], ["digest", "Digest"], ["species", "Species"],
    ["acquisition_type", "Acquisition"], ["saap_pep", "PEP", sci],
    ["positional_probability", "PosProb", (v) => fixed(v, 3)], ["n_evidence_fragments", "Fragments", (v) => v ?? DASH],
  ])}</div>`;
}

function detailsTab(s) {
  const rows = [
    ["Base peptide", s.bp_seq], ["UniProt (source)", s.source_accession], ["Protein accession", s.protein_accession],
    ["Ensembl gene", s.ensembl_gene], ["Ensembl transcript", s.ensembl_transcript], ["Ensembl protein", s.ensembl_protein],
    ["Protein length", s.protein_length], ["Position(s) in protein", s.positions_all || s.position_in_protein],
    ["Peptide start", s.peptide_starts_all || s.peptide_start], ["Annotation source", s.annotation_source],
    ["SAAPedia ID", s.id],
  ];
  return `<dl class="details">${rows.map(([k, v]) =>
    `<dt>${k}</dt><dd>${v == null || v === "" ? DASH : esc(v)}</dd>`).join("")}</dl>`;
}

const TABS = [
  ["samples", "Samples", (s) => s.samples.length],
  ["datasets", "Datasets", (s) => s.n_datasets],
  ["structure", "Structure"],
  ["details", "Details"],
];

function showTab(s, name) {
  for (const button of document.querySelectorAll(".tabs button")) button.classList.toggle("active", button.dataset.tab === name);
  const panel = $("tab-panel");
  if (name === "samples") panel.innerHTML = samplesTab(s);
  if (name === "datasets") panel.innerHTML = datasetsTab(s);
  if (name === "details") panel.innerHTML = detailsTab(s);
  if (name === "structure") showStructure(s, panel);
}

async function showStructure(s, panel) {
  const accession = s.protein_accession || (s.source_accession || "").split(";")[0];
  if (!accession) {
    panel.innerHTML = `<p class="muted">No protein accession, so no structure to show.</p>`;
    return;
  }
  panel.innerHTML = `<div id="saap-structure" class="saap-structure"></div>
    <p class="muted small">AlphaFold model for ${esc(accession)}; this substitution in <span class="substitution">coral</span>.</p>`;
  const response = await fetch(`${API}/structure/${accession}`);
  if (!response.ok) {
    panel.innerHTML = `<p class="muted">${esc((await response.json()).detail || "No structure available")}.</p>`;
    return;
  }
  drawProtein("saap-structure", await response.text(), positions(s), { sphereSize: 2.2, spinSpeed: 0.4 });
}

// ---------------------------------------------------------------------
// Start
// ---------------------------------------------------------------------
async function init() {
  const page = $("saap-page");
  const response = saapId ? await fetch(`${API}/saaps/${encodeURIComponent(saapId)}`) : null;
  if (!response || !response.ok) {
    page.innerHTML = `<p>SAAP not found. <a href="browse.html">Back to Browse</a></p>`;
    return;
  }
  const s = await response.json();

  page.innerHTML = header(s) +
    `<div class="saap-split">${structureCard(s)}${evidenceCard(s)}</div>` +
    alignment(s) +
    `<section class="card">
      <div class="tabs">${TABS.map(([key, label, count]) =>
        `<button type="button" data-tab="${key}">${label}${count ? ` <span class="muted">${count(s).toLocaleString()}</span>` : ""}</button>`).join("")}</div>
      <div id="tab-panel" class="tab-panel"></div>
    </section>`;

  page.addEventListener("click", (e) => {
    const tab = e.target.closest("[data-tab]");
    if (!tab) return;
    e.preventDefault();
    showTab(s, tab.dataset.tab);
    if (tab.tagName === "A") $("tab-panel").scrollIntoView({ behavior: "smooth" });
  });
  // A link ending in #structure, #datasets, ... opens that tab
  const requested = location.hash.slice(1);
  showTab(s, TABS.some(([key]) => key === requested) ? requested : "samples");
}

init();
