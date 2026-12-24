// Helpers shared by the data pages (Browse, Proteins, Protein, SAAP).

const API = "api";
const $ = (id) => document.getElementById(id);

const AA3 = { A: "Ala", R: "Arg", N: "Asn", D: "Asp", C: "Cys", Q: "Gln", E: "Glu", G: "Gly", H: "His", I: "Ile",
  L: "Leu", K: "Lys", M: "Met", F: "Phe", P: "Pro", S: "Ser", T: "Thr", W: "Trp", Y: "Tyr", V: "Val" };

// Formatting; empty values show as a dash
const DASH = '<span class="muted">–</span>';
const esc = (s) => String(s).replace(/[&<>"]/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c]));
// Escaped UniProt free text with abbreviated species names in italics ("by <i>N.americanus</i> apr-2")
const speciesText = (s) => esc(s).replace(/\b[A-Z]\. ?[a-z]{3,}\b/g, (m) => `<i>${m}</i>`);
const fixed = (x, digits) => (x == null ? DASH : x.toFixed(digits));
const sci = (x) => (x == null ? DASH : x === 0 ? "0" : x < 0.001 ? x.toExponential(1) : x.toPrecision(2));
const yesNo = (x) => (x == null ? DASH : x ? "Yes" : "No");

// A "?" that shows `html` while hovered or focused
const help = (html) => `<span class="help" tabindex="0" aria-label="Help">?<span class="help-text">${html}</span></span>`;

// One floating tooltip for every "?": it sits in <body> (or the open dialog,
// which is drawn above the page) so no header, card or table can clip it
(() => {
  let tip = null;
  const hide = () => tip?.remove();
  const show = (el) => {
    const text = el.querySelector(".help-text");
    if (!text) return;
    hide();
    tip = document.createElement("div");
    tip.id = "help-tip";
    tip.innerHTML = text.innerHTML;
    (el.closest("dialog[open]") || document.body).appendChild(tip);
    const r = el.getBoundingClientRect(), w = tip.offsetWidth, h = tip.offsetHeight, pad = 8;
    const left = Math.min(Math.max(pad, r.left), window.innerWidth - w - pad);
    const below = r.bottom + 6;
    const top = below + h > window.innerHeight - pad ? Math.max(pad, r.top - h - 6) : below;
    tip.style.left = `${left}px`;
    tip.style.top = `${top}px`;
  };
  document.addEventListener("mouseover", (e) => { const el = e.target.closest?.(".help"); if (el) show(el); });
  document.addEventListener("mouseout", (e) => { const el = e.target.closest?.(".help"); if (el && !el.contains(e.relatedTarget)) hide(); });
  // Keyboard focus only: a dialog focusing its first "?" on opening should not pop it up
  document.addEventListener("focusin", (e) => { const el = e.target.closest?.(".help"); if (el && el.matches(":focus-visible")) show(el); });
  document.addEventListener("focusout", (e) => { if (e.target.closest?.(".help")) hide(); });
  window.addEventListener("scroll", hide, true);
})();

// Explanations behind the "?" next to these quantities, wherever they appear
const HELP = {
  pep: "<b>PEP:</b> posterior error probability of the peptide-spectrum match, i.e. the estimated probability that the identification is wrong.",
  posprob: "<b>PosProb:</b> positional (localization) probability, i.e. the estimated probability that the substitution is on this residue rather than another residue of the peptide.",
  fragments: "<b>Fragments:</b> number of fragment ions supporting the substituted site.",
  raas: "<p><b>RAAS (ratio of amino acid substitution):</b> the log<sub>10</sub> ratio of the SAAP's abundance to its base peptide's abundance, quantified as in Tsour et al. 2026. 0 means equal amounts; −2 means the SAAP is 100 times less abundant than the base peptide.</p>" +
        "<p>Both peptides are quantified from the same MS run. RAAS level says which signal the abundances come from.</p>",
  raasLevel: "<p><b>RAAS level:</b> which signal the SAAP and base peptide abundances come from, following Tsour et al. 2026.</p>" +
        "<p><b>Precursor:</b> MS1 precursor-ion intensity, summed over every precursor matched to the peptide in the run (all fractions and charge states). Used for label-free data, giving one value per run.</p>" +
        "<p><b>Reporter:</b> TMT reporter-ion intensity, for multiplexed data. The peptide's precursor intensity in its TMT set is split among the samples in proportion to each sample's share of the reporter-ion signal, giving one SAAP and one base peptide abundance per sample.</p>",
  raasMedian: "<b>Median RAAS:</b> the median of this SAAP's RAAS values across all its samples.",
  region: "<b>Protein region:</b> the UniProt domains, regions, motifs and topology (e.g. transmembrane, cytoplasmic) that contain the substituted residue. " +
        "A SAAP whose base peptide occurs more than once in the protein is listed at each position.",
  nearby: "<b>Nearby sites:</b> UniProt functional sites (active, binding and other sites) and modified residues (PTMs, glycosylation, lipidation, cross-links, disulfide bonds) " +
        "within 5 residues of the substituted residue, with their distance along the sequence (+ toward the C-terminus). <i>At site</i> means the substituted residue itself.",
};
const COLUMN_HELP = { saap_pep: HELP.pep, positional_probability: HELP.posprob, n_evidence_fragments: HELP.fragments,
  raas: HELP.raas, raas_method: HELP.raasLevel };

// One labelled value with an optional description
function metric(label, value, description = "", tone = "", title = "") {
  return `<div class="metric" title="${esc(title)}">
    <div class="metric-label">${label}</div>
    <div class="metric-value">${value ?? DASH}</div>
    ${description ? `<div class="metric-note ${tone}">${description}</div>` : ""}
  </div>`;
}

// "1 dataset", "7 datasets"; `many` for irregular plurals
const plural = (n, one, many = `${one}s`) => `${n.toLocaleString()} ${n === 1 ? one : many}`;
const tmtSets = (n) => plural(n, "TMT set/tissue", "TMT sets/tissues");

// Link to a protein's page
const proteinUrl = (accession) => `protein.html?acc=${encodeURIComponent(accession)}`;

// Peptide with residue `i` wrapped in a span of class `cls`
function highlight(seq, i, cls) {
  return esc(seq.slice(0, i)) + `<span class="${cls}">${esc(seq[i])}</span>` + esc(seq.slice(i + 1));
}

// "P60709;I3L4N8" -> links to UniProt
function uniprotLinks(field) {
  if (!field) return DASH;
  return field.split(";").map((acc) =>
    `<a href="https://www.uniprot.org/uniprotkb/${esc(acc)}" target="_blank" rel="noopener">${esc(acc)}</a>`).join(" ");
}

// Sort rows by `key`: numbers numerically, text naturally ("S2" before "S10"), blanks last
function sortRows(rows, key, dir) {
  if (!key) return rows;
  const sign = dir === "desc" ? -1 : 1;
  const blank = (v) => v == null || v === "";
  return [...rows].sort((a, b) => {
    const x = a[key], y = b[key];
    if (blank(x) || blank(y)) return blank(x) - blank(y);
    return sign * (typeof x === "number" && typeof y === "number" ? x - y
      : String(x).localeCompare(String(y), undefined, { numeric: true, sensitivity: "base" }));
  });
}

// Table with a leading # column: columns are [key, label, format?]; format(value, row) returns HTML.
// With `sort` ({ key, dir }), headers carry data-sort and the rows are sorted; the page handles clicks.
// With `limit`, only rows offset..offset+limit are shown (numbered from offset + 1).
function dataTable(rows, columns, sort = null, { offset = 0, limit = null } = {}) {
  if (sort) rows = sortRows(rows, sort.key, sort.dir);
  if (limit != null) rows = rows.slice(offset, offset + limit);
  const arrow = (key) => (sort && sort.key === key ? (sort.dir === "asc" ? " ▲" : " ▼") : "");
  const head = `<th class="num row-n">#</th>` + columns.map(([key, label, format]) =>
    `<th class="${format ? "num" : ""}"${sort ? ` data-sort="${key}"` : ""}>${label}${arrow(key)}${COLUMN_HELP[key] ? help(COLUMN_HELP[key]) : ""}</th>`).join("");
  const body = rows.map((r, i) => `<tr><td class="num row-n">${offset + i + 1}</td>` + columns.map(([key, , format]) => {
    const html = format ? format(r[key], r) : r[key] == null || r[key] === "" ? DASH : esc(r[key]);
    return `<td class="${format ? "num" : ""}">${html}</td>`;
  }).join("") + "</tr>").join("");
  return `<table class="data-table"><thead><tr>${head}</tr></thead><tbody>${body}</tbody></table>`;
}

// ---------------------------------------------------------------------
// Previous / next through the list a page was opened from. The Browse and
// Proteins pages remember their search, filters and sort; a SAAP or protein
// page asks the server for that list's ids in order and links its neighbours.
// ---------------------------------------------------------------------
function rememberList(name, params) {
  try { sessionStorage.setItem(`saapedia.list.${name}`, params.toString()); } catch { /* storage off */ }
}

function rememberedList(name) {
  try { return sessionStorage.getItem(`saapedia.list.${name}`) || ""; } catch { return ""; }
}

// Fill `box` with ‹ n of N › for `current` in the list; ←/→ keys work too.
// Falls back to the unfiltered list when `current` is not in the remembered one.
async function listNav(box, { name, idsUrl, current, href, noun }) {
  if (!box) return;
  const fetchIds = async (query) => {
    const response = await fetch(`${API}/${idsUrl}${query ? `?${query}` : ""}`);
    return response.ok ? response.json() : [];
  };
  const remembered = rememberedList(name);
  let ids = await fetchIds(remembered);
  let filtered = Boolean(remembered);
  let i = ids.findIndex((id) => String(id) === String(current));
  if (i < 0 && remembered) {
    ids = await fetchIds("");
    filtered = false;
    i = ids.findIndex((id) => String(id) === String(current));
  }
  if (i < 0) return;
  const prev = ids[i - 1], next = ids[i + 1];
  const arrow = (id, symbol, label) => (id != null
    ? `<a class="nav-arrow" href="${href(id)}" title="${label} ${noun}" aria-label="${label} ${noun}">${symbol}</a>`
    : `<span class="nav-arrow disabled" aria-hidden="true">${symbol}</span>`);
  box.innerHTML = `${arrow(prev, "‹", "Previous")}
    <span class="nav-count" title="${filtered ? "Position in your filtered, sorted list" : "Position in the full list"}">
      ${(i + 1).toLocaleString()} of ${ids.length.toLocaleString()}</span>
    ${arrow(next, "›", "Next")}`;
  document.addEventListener("keydown", (e) => {
    if (e.target.closest("input, textarea, select, [contenteditable]") || e.metaKey || e.ctrlKey || e.altKey) return;
    if (e.key === "ArrowLeft" && prev != null) location.href = href(prev);
    if (e.key === "ArrowRight" && next != null) location.href = href(next);
  });
}
