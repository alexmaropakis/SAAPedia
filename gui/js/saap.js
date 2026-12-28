// SAAP page: one substituted peptide with its evidence,
// per-sample quantification and observations. Uses common.js and structure.js.

const saapId = new URLSearchParams(location.search).get("id");

function positions(s) {
  const all = (s.positions_all || "").split(",").map(Number).filter(Boolean);
  return all.length ? all : s.position_in_protein ? [s.position_in_protein] : [];
}

// ---------------------------------------------------------------------
// Header
// ---------------------------------------------------------------------
// Variant in protein coordinates, e.g. { short: "C94S", hgvs: "p.Cys94Ser" }
function variantInfo(s) {
  const sites = positions(s);
  const ref = s.bp_seq[s.sub_index], alt = s.mtp_seq[s.sub_index];
  if (!sites.length) return { short: null, hgvs: null, note: "Not positioned in a protein" };
  const proteinResidue = s.protein_sequence ? s.protein_sequence[sites[0] - 1] : null;
  const mismatch = proteinResidue && proteinResidue !== ref && !("IL".includes(proteinResidue) && "IL".includes(ref));
  return {
    short: `${ref}${sites[0]}${alt}`,
    hgvs: `p.${AA3[ref] || ref}${sites[0]}${AA3[alt] || alt}`,
    note: mismatch ? `Protein has ${proteinResidue}${sites[0]}, not ${ref}`
      : sites.length > 1 ? `also at ${sites.slice(1).join(", ")} (repeated peptide)` : "",
    mismatch,
  };
}

function header(s) {
  const gene = (s.source_gene || "").split(";")[0];
  const name = s.protein_description || s.ref_proteins;
  const species = [...new Set(s.observations.map((o) => o.species).filter(Boolean))];
  const v = variantInfo(s);
  document.title = `SAAPedia · ${gene || "SAAP"} ${v.short || s.aa_sub}`;

  const geneHtml = gene ? (s.protein_accession ? `<a href="${proteinUrl(s.protein_accession)}">${esc(gene)}</a>` : esc(gene)) : "";
  const ids = [geneHtml, s.source_accession ? uniprotLinks(s.source_accession) : ""].filter(Boolean).join(", ");
  const protein = name ? `${esc(name)}${ids ? ` (${ids})` : ""}` : ids || `<span class="muted">Unannotated protein</span>`;
  const variant = v.hgvs
    ? `<span class="mono">${v.hgvs}</span>${v.note ? ` <span class="muted small">(${esc(v.note)})</span>` : ""}`
    : `<span class="mono">${esc(s.aa_sub)}</span>`;

  const stat = (label, value, text) => `<div><dt>${label}</dt><dd>${value ?? DASH}${help(text)}</dd></div>`;
  const parts = [protein, variant, species.map((x) => `<i>${esc(x)}</i>`).join(", ")].filter(Boolean);

  return `
    <div class="crumb-bar"><nav class="crumbs"><a href="browse.html">Browse</a> / ${s.protein_accession
      ? `<a href="${proteinUrl(s.protein_accession)}">${esc(gene || s.protein_accession)}</a>`
      : `<span>${esc(gene || "Unannotated")}</span>`} / <span>${esc(v.short || s.aa_sub)}</span></nav><div class="list-nav" id="list-nav"></div></div>
    <div class="saap-seqs">
      <span class="seq-label">Base peptide</span><h1 class="saap-title">${highlight(s.bp_seq, s.sub_index, "base-residue")}</h1>
      <span class="seq-label">SAAP</span><div class="saap-title">${highlight(s.mtp_seq, s.sub_index, "sub-residue")}</div>
    </div>
    <p class="saap-subtitle divided">${parts.map((x) => `<span>${x}</span>`).join("")}</p>
    <dl class="saap-stats divided">
      ${stat("Best PEP", s.best_pep == null ? null : sci(s.best_pep), "<b>Best PEP:</b> the lowest posterior error probability across all observations, i.e. the estimated probability that the identification is wrong.")}
      ${stat("Best localization probability", s.max_positional_probability == null ? null : s.max_positional_probability.toFixed(2),
        "<b>Best localization probability:</b> the highest positional probability across observations, i.e. the estimated probability that the substitution is on this residue rather than another residue of the peptide.")}
      ${stat("Most ion fragments", s.max_evidence_fragments, "<b>Most ion fragments:</b> the most fragment ions supporting the substituted site in a single observation.")}
    </dl>
    <dl class="saap-stats saap-context">
      <div><dt>Protein region</dt><dd><span id="ctx-region"><span class="muted">…</span></span>${help(HELP.region)}</dd></div>
      <div><dt>Nearby sites</dt><dd class="ctx-list"><span id="ctx-nearby"><span class="muted">…</span></span>${help(HELP.nearby)}</dd></div>
    </dl>`;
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
  return `<div class="alignment">${html}</div>`;
}

// ---------------------------------------------------------------------
// Tabs: Samples, Datasets, Structure, Details
// ---------------------------------------------------------------------
// Column sort of the Samples and Datasets tables; null key keeps the server's order
const tableSort = { samples: { key: null, dir: "asc" }, datasets: { key: null, dir: "asc" } };

function samplesTab(s) {
  if (!s.samples.length) return `<p class="muted">No sample-level quantification for this SAAP; see Datasets.</p>`;
  return `<div class="tab-toolbar"><span></span>
      <a class="button small" href="${API}/saaps/${s.id}/samples.csv" download>Download CSV</a></div>
    <div class="table-wrap">${dataTable(s.samples, [
      ["dataset", "Dataset"], ["sample", "Sample ID"], ["tmt_set", "TMT Set"], ["acquisition_type", "Acquisition"], ["group", "Group"], ["tissue", "Tissue"],
      ["species", "Species"], ["digest", "Digest"], ["precursor_raas", "Precursor_RAAS", (v) => fixed(v, 2)], ["reporter_raas", "Reporter_RAAS", (v) => fixed(v, 2)],
      ["saap_pep", "PEP", sci], ["positional_probability", "PosProb", (v) => fixed(v, 2)],
    ], tableSort.samples)}</div>`;
}

function datasetsTab(s) {
  return `<div class="table-wrap">${dataTable(s.observations, [
    ["dataset", "Dataset"], ["tmt_tissue", "TMT Set / Tissue"], ["digest", "Digest"], ["species", "Species"],
    ["acquisition_type", "Acquisition"], ["saap_pep", "PEP", sci],
    ["positional_probability", "PosProb", (v) => fixed(v, 3)], ["n_evidence_fragments", "Fragments", (v) => v ?? DASH],
  ], tableSort.datasets)}</div>`;
}

function detailsTab(s) {
  const v = variantInfo(s);
  const rows = [
    ["Variant", v.short ? `${v.short} (${v.hgvs})` : s.aa_sub], ["Substitution", s.aa_sub],
    ["Base peptide", s.bp_seq], ["SAAP", s.mtp_seq], ["UniProt (source)", s.source_accession], ["Protein accession", s.protein_accession],
    ["Protein length", s.protein_length], ["Position(s) in protein", s.positions_all || s.position_in_protein],
    ["Peptide start", s.peptide_starts_all || s.peptide_start],
    ["SAAPedia ID", s.id],
  ];
  return `<h3 class="tab-heading">Alignment to the protein</h3>${alignment(s)}
    <h3 class="tab-heading">Identifiers</h3><dl class="details">${rows.map(([k, val]) =>
    `<dt>${k}</dt><dd>${val == null || val === "" ? DASH : esc(val)}</dd>`).join("")}</dl>`;
}

const TABS = [
  ["samples", "Samples", (s) => s.samples.length],
  ["datasets", "Datasets", (s) => s.n_datasets],
  ["structure", "Structure"],
  ["details", "Details"],
];

let currentTab = "samples";

function showTab(s, name) {
  currentTab = name;
  for (const button of document.querySelectorAll(".tabs button")) button.classList.toggle("active", button.dataset.tab === name);
  const panel = $("tab-panel");
  if (name === "samples") panel.innerHTML = samplesTab(s);
  if (name === "datasets") panel.innerHTML = datasetsTab(s);
  if (name === "details") panel.innerHTML = detailsTab(s);
  if (name === "structure") showStructure(s, panel);
}

const structureState = { color: "plddt" };

async function showStructure(s, panel) {
  const accession = s.protein_accession || (s.source_accession || "").split(";")[0];
  if (!accession) {
    panel.innerHTML = `<p class="muted">No protein accession, so no structure to show.</p>`;
    return;
  }
  panel.innerHTML = `<p class="muted">Loading the AlphaFold model…</p>`;
  const response = await fetch(`${API}/structure/${accession}`);
  if (!response.ok) {
    panel.innerHTML = `<p class="muted">${esc((await response.json()).detail || "No structure available")}.</p>`;
    return;
  }
  const pdb = await response.text();
  const v = variantInfo(s);
  const sites = positions(s);
  const features = (await uniprotEntry(accession))?.features || [];
  const hoverLabels = Object.fromEntries(sites.map((p) =>
    [p, siteHoverText(`${s.bp_seq[s.sub_index]}${p}${s.mtp_seq[s.sub_index]}`, domainsAt(features, p))]));
  structurePanel(panel, { pdb, accession, sites, siteText: v.short || s.aa_sub, hoverLabels,
    sphereSize: 2.2, spinSpeed: 0.4, state: structureState });
}

// UniProt entry for the SAAP's protein (features and sequence), or null
async function uniprotEntry(accession) {
  try {
    const response = await fetch(`${API}/proteins/${encodeURIComponent(accession)}/uniprot`);
    const u = response.ok ? await response.json() : null;
    return u && u.available ? u : null;
  } catch {
    return null;
  }
}

// Fill the header's Protein region and Nearby sites once UniProt arrives
async function showContext(s) {
  const accession = s.protein_accession || (s.source_accession || "").split(";")[0];
  const sites = positions(s);
  const u = accession && sites.length ? await uniprotEntry(accession) : null;
  const [region, nearby] = u ? siteContextHtml(u.features, sites, u.sequence, { regionSep: ", ", detail: true }) : [null, null];
  $("ctx-region").innerHTML = region || DASH;
  $("ctx-nearby").innerHTML = nearby || DASH;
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
    `<section class="card">
      <div class="tabs">${TABS.map(([key, label, count]) =>
        `<button type="button" data-tab="${key}">${label}${count ? ` <span class="muted">${count(s).toLocaleString()}</span>` : ""}</button>`).join("")}</div>
      <div id="tab-panel" class="tab-panel"></div>
    </section>`;
  showContext(s);

  page.addEventListener("click", (e) => {
    // Header click: sort by that column, ascending first, then toggle
    if (e.target.closest(".help")) return;
    const th = e.target.closest("th[data-sort]");
    if (th && tableSort[currentTab]) {
      const sort = tableSort[currentTab];
      sort.dir = sort.key === th.dataset.sort && sort.dir === "asc" ? "desc" : "asc";
      sort.key = th.dataset.sort;
      const scrollLeft = $("tab-panel").querySelector(".table-wrap")?.scrollLeft || 0;
      showTab(s, currentTab);
      const wrap = $("tab-panel").querySelector(".table-wrap");
      if (wrap) wrap.scrollLeft = scrollLeft;
      return;
    }
    const tab = e.target.closest("[data-tab]");
    if (!tab) return;
    e.preventDefault();
    showTab(s, tab.dataset.tab);
    if (tab.tagName === "A") $("tab-panel").scrollIntoView({ behavior: "smooth" });
  });
  listNav($("list-nav"), { name: "browse", idsUrl: "saaps/ids", current: s.id, href: (id) => `saap.html?id=${id}`, noun: "SAAP" });
  // A link ending in #structure, #datasets, ... opens that tab
  const requested = location.hash.slice(1);
  showTab(s, TABS.some(([key]) => key === requested) ? requested : "samples");
}

init();
