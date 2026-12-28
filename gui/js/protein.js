// Protein page: one protein with all its SAAPs (as in SAAPedia v1). A zoomable
// map of the substitution sites with UniProt features and AlphaFold confidence,
// the UniProt function, the sequence, and tabs for SAAPs, features and the 3D
// structure. Uses common.js and structure.js.
//
// UniProt features and the AlphaFold model are fetched after the page shows;
// both are used only if their sequence is identical to the one SAAPs were mapped to.

const accession = new URLSearchParams(location.search).get("acc");

// AlphaFold pLDDT bands and colors (Jumper et al., 2021)
const AA1 = Object.fromEntries(Object.entries(AA3).map(([one, three]) => [three.toUpperCase(), one]));

const page = {
  protein: null,       // /api/proteins/{accession}
  uniprot: null,       // UniProt entry, or { issue } when there is none
  pdb: null,           // AlphaFold model text
  plddt: null,         // per-residue pLDDT from the model, or null
  structureIssue: null,
  position: null,      // SAAP table limited to this site
  tab: "saaps",
  sequenceMode: "sites",
  samples: null,       // every sample-level row of this protein's SAAPs
  samplesSort: { key: null, dir: "asc" },
  samplesPage: 0,
  structure: { color: "plddt" },
};
const SAMPLES_PER_PAGE = 250;
const features = () => (page.uniprot && page.uniprot.features) || [];

// ---------------------------------------------------------------------
// SAAP helpers
// ---------------------------------------------------------------------
function variantLabel(s) {
  const p = s.positions[0];
  return p ? `${s.bp_seq[s.sub_index]}${p}${s.mtp_seq[s.sub_index]}` : null;
}

// Protein span [start, end] of a SAAP's peptide at each of its sites
const peptideSpans = (s) => s.positions.map((p) => [p - s.sub_index, p - s.sub_index + s.bp_seq.length - 1]);

// One entry per substituted position with its SAAPs
function siteGroups() {
  const groups = new Map();
  for (const s of page.protein.saaps) {
    for (const p of s.positions) {
      const g = groups.get(p) || { pos: p, saaps: [] };
      g.saaps.push(s);
      groups.set(p, g);
    }
  }
  return [...groups.values()].sort((a, b) => a.pos - b.pos);
}

// ---------------------------------------------------------------------
// Header and summary
// ---------------------------------------------------------------------
function header(p) {
  const name = p.gene || p.protein_accession;
  document.title = `SAAPedia · ${name}`;
  return `
    <div class="crumb-bar"><nav class="crumbs"><a href="proteins.html">Proteins</a> / <span>${esc(name)}</span></nav>
      <div class="list-nav" id="list-nav"></div></div>
    <h1 class="protein-title">${esc(name)} <span>${esc(p.description || "")}</span></h1>
    <div class="saap-subtitle divided">
      <a href="https://www.uniprot.org/uniprotkb/${esc(p.protein_accession)}" target="_blank" rel="noopener">UniProt ${esc(p.protein_accession)}</a>
      <a href="https://alphafold.ebi.ac.uk/entry/${esc(p.protein_accession)}" target="_blank" rel="noopener">AlphaFold</a>
      ${p.species.map((x) => `<i>${esc(x)}</i>`).join(" ")}
    </div>`;
}

const UNIPROT_HELP = `<p>Function, subcellular location and organism come from the protein's
  <b>UniProtKB</b> entry (rest.uniprot.org), downloaded when the page is first opened and cached.</p>
  <p>Domains, regions, topology, modified residues and active/binding sites on the protein map are UniProt
  sequence features. They are drawn only when UniProt's current sequence is identical to the sequence the SAAPs
  were mapped to, so positions always agree.</p>
  <p>Length, SAAPs and AAS sites are SAAPedia's own counts for this sequence.</p>`;

function functionCard() {
  const u = page.uniprot, p = page.protein;
  const rows = [];
  if (!u) rows.push(["Function", `<span class="muted">Loading UniProt…</span>`]);
  else if (u.error) rows.push(["Function", `<span class="muted">${esc(u.error)}</span>`]);
  else if (!u.available) rows.push(["Function", `<span class="muted">No UniProt entry</span>`]);
  else {
    // UniProt lists location paths ("Cytoplasm, myofibril", "Cytoplasm, myofibril, sarcomere");
    // keep only the most specific, dropping any that another one extends
    const unique = [...new Set(u.locations)];
    const locations = unique.filter((l) => !unique.some((other) => other.startsWith(`${l}, `)));
    rows.push(["Function", u.function.length ? speciesText(u.function.map((x) => (/[.!?]$/.test(x) ? x : `${x}.`)).join(" ")) : DASH]);
    rows.push(["Subcellular location", locations.length ? locations.map((l) => `<span class="chip">${esc(l)}</span>`).join(" ") : DASH]);
    rows.push(["Organism", u.organism ? `<i>${esc(u.organism)}</i>` : DASH]);
  }
  rows.push(["Length", p.length ? `${p.length.toLocaleString()} aa` : DASH]);
  rows.push(["SAAPs", p.n_saaps.toLocaleString()]);
  rows.push(["Residues with AAS sites", p.length
    ? `${((100 * p.n_sites) / p.length).toFixed(1)}% <span class="muted">(${p.n_sites.toLocaleString()} of ${p.length.toLocaleString()})</span>` : DASH]);
  return `<h2>Function${help(UNIPROT_HELP)}</h2>
    <dl class="info-rows">${rows.map(([k, v]) => `<div><dt>${k}</dt><dd>${v}</dd></div>`).join("")}</dl>
    <div id="sequence-block">${sequenceBlock()}</div>`;
}

// ---------------------------------------------------------------------
// Protein map: SAAP sites as lollipops (height ~ TMT sets/tissues) above the
// sequence, UniProt features and AlphaFold pLDDT; drag to zoom.
// ---------------------------------------------------------------------
const GUTTER = 168, RIGHT = 16;
const map = { v0: 0, v1: 1, x: null, k: 1, height: 0, brushFrom: null };

const fitLabel = (text, px) => {
  const n = Math.floor(px / 6.6);
  return text.length <= n ? text : text.slice(0, Math.max(1, n - 1)) + "…";
};

function niceStep(span, px) {
  const raw = span / Math.max(2, px / 90);
  const mag = 10 ** Math.floor(Math.log10(raw));
  return [1, 2, 5, 10].map((m) => m * mag).find((s) => s >= raw);
}

// Greedy interval packing: a row index per item (items sorted by start)
function packRows(items) {
  const ends = [];
  return items.map((it) => {
    let row = ends.findIndex((end) => it.x0 > end + 2);
    if (row < 0) { row = ends.length; ends.push(0); }
    ends[row] = it.x1;
    return row;
  });
}

function drawMap() {
  const box = $("map-svg");
  if (!box) return;
  const length = page.protein.length;
  const width = box.clientWidth;
  const plotW = Math.max(10, width - GUTTER - RIGHT);
  const { v0, v1 } = map;
  const k = plotW / (v1 - v0);
  const x = (p) => GUTTER + (p - v0) * k;            // residue i spans i-1..i
  const visible = (a, b) => b >= v0 && a - 1 <= v1;
  Object.assign(map, { x, k, plotW });

  let y = 0;
  const labels = [], parts = [];
  const track = (label, h, draw, helpKey) => { if (label) labels.push([label, y + h / 2 + 4, helpKey]); parts.push(draw(y)); y += h; };

  // Axis
  track("", 28, (ty) => {
    const step = niceStep(v1 - v0, plotW);
    let out = "";
    for (let t = Math.ceil((v0 + 0.5) / step) * step || step; t - 0.5 <= v1; t += step) {
      out += `<line class="tick" x1="${x(t - 0.5)}" x2="${x(t - 0.5)}" y1="${ty + 19}" y2="${ty + 27}"/>` +
             `<text class="axis" x="${x(t - 0.5)}" y="${ty + 14}">${t}</text>`;
    }
    return out;
  });

  // SAAP sites
  const groups = siteGroups();
  const maxSaaps = Math.max(1, ...groups.map((g) => g.saaps.length));
  track("SAAP sites", 170, (ty) => {
    const base = ty + 164;
    let out = `<line class="grid" x1="${GUTTER}" x2="${GUTTER + plotW}" y1="${base}" y2="${base}"/>`;
    for (const g of groups) {
      if (!visible(g.pos, g.pos)) continue;
      const cx = x(g.pos - 0.5);
      const h = 16 + (128 * g.saaps.length) / maxSaaps;   // higher = more SAAPs at the site
      const r = 4.5;
      const cls = page.position === g.pos ? " focus" : page.position ? " dim" : "";
      out += `<line class="stem${cls}" x1="${cx}" x2="${cx}" y1="${base}" y2="${base - h}"/>` +
             `<circle class="head${cls}" data-pos="${g.pos}" cx="${cx}" cy="${base - h}" r="${r}"/>`;
    }
    return out;
  });

  // Sequence backbone; residues once zoomed in far enough to read them
  track("Sequence", 30, (ty) => {
    const seq = page.protein.sequence || "";
    const showResidues = k >= 9 && seq;
    const a = Math.max(0, v0), b = Math.min(length, v1);
    let out = `<rect class="backbone${showResidues ? " faint" : ""}" x="${x(a)}" width="${x(b) - x(a)}" y="${ty + 4}" height="22"/>`;
    if (showResidues) {
      for (let i = Math.max(1, Math.floor(v0) + 1); i <= Math.min(length, Math.ceil(v1)); i++) {
        out += `<text class="res${i === page.position ? " focus" : ""}" x="${x(i - 0.5)}" y="${ty + 19.5}">${seq[i - 1]}</text>`;
      }
    }
    return out;
  });

  // UniProt span features, one packed track per kind
  for (const [kind, label] of [["domain", "Domains"], ["region", "Regions"], ["topology", "Topology"]]) {
    const items = features().filter((f) => f.track === kind && f.end > f.start && visible(f.start, f.end))
      .map((f) => ({ ...f, x0: x(f.start - 1), x1: x(f.end) }));
    if (!items.length) continue;
    const rows = packRows(items);
    track(label, (Math.max(...rows) + 1) * 24 + 6, (ty) => items.map((f, i) => {
      const w = Math.max(1, f.x1 - f.x0), fy = ty + 3 + rows[i] * 24;
      // Label the part of the feature that is in view
      const lx0 = Math.max(f.x0, GUTTER), lw = Math.min(f.x1, GUTTER + plotW) - lx0;
      const name = f.description || f.type;
      return `<rect class="feat ${kind}" x="${f.x0}" y="${fy}" width="${w}" height="20"/>` +
        (lw > 24 ? `<text class="feat-label ${kind}" x="${lx0 + 5}" y="${fy + 14}">${esc(fitLabel(name, lw - 10))}</text>` : "");
    }).join(""));
  }

  // UniProt point features: PTMs and active/binding sites
  const points = features().filter((f) => (f.track === "ptm" || f.track === "site") && visible(f.start, f.start));
  if (points.length) {
    track("PTMs & sites", 24, (ty) => points.map((f) =>
      `<path class="point ${f.track}" d="M${x(f.start - 0.5)},${ty + 4} l5,12 h-10 z"/>`).join(""));
  }

  // AlphaFold pLDDT, binned to about 2 px when zoomed out
  if (page.plddt) {
    track("AlphaFold pLDDT", 26, (ty) => {
      const lo = Math.max(0, Math.floor(v0)), hi = Math.min(length, Math.ceil(v1));
      const per = Math.max(1, Math.ceil((hi - lo) / (plotW / 2)));
      let out = "";
      for (let i = lo; i < hi; i += per) {
        const vals = page.plddt.slice(i, i + per);
        const mean = vals.reduce((a, b) => a + b, 0) / vals.length;
        out += `<rect x="${x(i)}" width="${Math.max(1, per * k) + 0.3}" y="${ty + 4}" height="18" fill="${plddtBand(mean)[1]}"/>`;
      }
      return out;
    }, "plddt");
  }

  map.height = y + 4;
  // Everything but the track labels is clipped to the plot, so zoomed-in
  // features, ticks and residues cannot spill over the labels or the page
  box.innerHTML = `<svg width="${width}" height="${map.height}">` +
    `<defs><clipPath id="map-plot"><rect x="${GUTTER}" y="0" width="${plotW}" height="${map.height}"/></clipPath></defs>` +
    labels.map(([label, ly, helpKey]) => `<text class="track-label" x="0" y="${ly}">${label}</text>` +
      (helpKey ? `<g class="svg-help" data-help="${helpKey}" transform="translate(${GUTTER - 26},${ly - 12})">` +
        `<rect width="15" height="15"/><text x="7.5" y="11.5">?</text></g>` : "")).join("") +
    `<g clip-path="url(#map-plot)">${parts.join("")}</g></svg>`;

  const zoomed = v0 > 0 || v1 < length;
  $("map-out").disabled = $("map-reset").disabled = !zoomed;
}

function zoomTo(a, b) {
  const length = page.protein.length;
  const span = Math.min(length, Math.max(30, b - a));
  const lo = Math.max(0, Math.min(length - span, (a + b) / 2 - span / 2));
  map.v0 = lo;
  map.v1 = lo + span;
  drawMap();
}
const zoomBy = (f) => zoomTo(map.v0 + ((map.v1 - map.v0) * (1 - f)) / 2, map.v1 - ((map.v1 - map.v0) * (1 - f)) / 2);

const MAP_HELP = `<p><b>SAAP sites:</b> one lollipop per substituted position; higher means more SAAPs at that site.</p>
  <p><b>Sequence:</b> the protein the SAAPs were mapped to; residues appear once you zoom in far enough.</p>
  <p><b>Domains, Regions, Topology, PTMs &amp; sites:</b> UniProt sequence features, drawn only when UniProt's
  sequence matches this one. Click a row in the Features tab to zoom to it.</p>
  <p><b>AlphaFold pLDDT:</b> per-residue model confidence from the AlphaFold Protein Structure Database.</p>
  <p><b>Drag</b> across the map to zoom in; <b>double-click</b> or Reset to show the whole protein; +/− zoom around
  the center. <b>Click a site</b> to list its SAAPs in the SAAPs tab (click again to show all).</p>`;

function mapLegend() {
  const items = [`<span><i class="swatch dot" style="background:var(--color-substitution)"></i>SAAP site</span>`,
    `<span><i class="swatch" style="background:var(--color-protein)"></i>Sequence</span>`];
  const kinds = new Set(features().map((f) => f.track));
  for (const [kind, label] of [["domain", "Domain"], ["region", "Region"], ["topology", "Topology"]]) {
    if (kinds.has(kind)) items.push(`<span><i class="swatch feat-${kind}"></i>${label}</span>`);
  }
  if (kinds.has("ptm")) items.push(`<span><i class="swatch point-ptm"></i>PTM</span>`);
  if (kinds.has("site")) items.push(`<span><i class="swatch point-site"></i>Active/binding site</span>`);
  if (page.plddt) items.push(plddtLegendItems());
  const notes = [];
  if (!page.uniprot) notes.push("Loading UniProt features…");
  else if (page.uniprot.issue) notes.push(`UniProt features not shown: ${esc(page.uniprot.issue)}`);
  if (!page.plddt && page.structureIssue) notes.push(`AlphaFold: ${esc(page.structureIssue)}`);
  $("map-legend").innerHTML = `<div class="map-legend"><span class="legend-title">Legend:</span>${items.join("")}</div>` +
    (notes.length ? `<p class="muted small">${notes.join("<br>")}</p>` : "");
}

const SVG_HELP = { plddt: PLDDT_HELP };

// Crosshair, tooltip and brush, drawn over the map without redrawing it
function wireMap() {
  const box = $("map-box");
  const residueAt = (mx) => Math.min(page.protein.length, Math.max(1, Math.floor(map.v0 + (mx - GUTTER) / map.k) + 1));
  const localX = (e) => e.clientX - box.getBoundingClientRect().left;

  box.addEventListener("mousemove", (e) => {
    const mx = localX(e), cross = $("map-cross"), tip = $("map-tip");
    const helpGlyph = e.target.closest && e.target.closest("[data-help]");
    if (helpGlyph && map.brushFrom == null) {
      cross.hidden = true;
      tip.innerHTML = SVG_HELP[helpGlyph.dataset.help];
      tip.classList.add("wide");
      tip.hidden = false;
      tip.style.left = `${Math.max(0, Math.min(mx + 12, box.clientWidth - tip.offsetWidth))}px`;
      tip.style.top = `${e.clientY - box.getBoundingClientRect().top + 14}px`;
      return;
    }
    if (map.brushFrom != null) {
      const brush = $("map-brush");
      brush.hidden = false;
      brush.style.left = `${Math.min(map.brushFrom, mx)}px`;
      brush.style.width = `${Math.abs(mx - map.brushFrom)}px`;
      brush.style.height = `${map.height}px`;
    }
    if (mx < GUTTER || mx > GUTTER + map.plotW) { cross.hidden = tip.hidden = true; return; }
    const p = residueAt(mx);
    cross.hidden = false;
    cross.style.left = `${map.x(p - 0.5)}px`;
    cross.style.height = `${map.height - 20}px`;

    const seq = page.protein.sequence || "";
    const here = siteGroups().find((g) => g.pos === p);
    const feats = features().filter((f) => f.start <= p && p <= f.end).slice(0, 4);
    tip.classList.remove("wide");
    tip.innerHTML = `<b>${esc(seq[p - 1] || "")}${p}</b>` +
      (page.plddt ? ` <span class="muted">pLDDT ${page.plddt[p - 1].toFixed(1)}</span>` : "") +
      (here ? here.saaps.slice(0, 6).map((s) => `<div class="divided"><span>${esc(s.aa_sub)}</span><span class="mono">${esc(s.mtp_seq)}</span><span>${s.n_samples ? plural(s.n_samples, "sample") : tmtSets(s.n_observations)}</span></div>`).join("") : "") +
      (here && here.saaps.length > 6 ? `<div class="muted">+${here.saaps.length - 6} more</div>` : "") +
      feats.map((f) => `<div class="muted">${esc(f.type)}: ${f.description ? speciesText(f.description) : "–"}</div>`).join("");
    tip.hidden = false;
    tip.style.left = `${Math.min(mx + 12, box.clientWidth - 280)}px`;
    tip.style.top = `${e.clientY - box.getBoundingClientRect().top + 14}px`;
  });
  box.addEventListener("mouseleave", () => {
    $("map-cross").hidden = $("map-tip").hidden = $("map-brush").hidden = true;
    map.brushFrom = null;
  });
  box.addEventListener("mousedown", (e) => {
    const mx = localX(e);
    if (mx >= GUTTER) { map.brushFrom = mx; e.preventDefault(); }
  });
  box.addEventListener("mouseup", (e) => {
    const from = map.brushFrom, mx = localX(e);
    map.brushFrom = null;
    $("map-brush").hidden = true;
    if (from == null) return;
    if (Math.abs(mx - from) > 4) {
      zoomTo(residueAt(Math.min(from, mx)) - 1, residueAt(Math.max(from, mx)));
    } else if (e.target.dataset.pos) {
      selectPosition(Number(e.target.dataset.pos));
    }
  });
  box.addEventListener("dblclick", () => zoomTo(0, page.protein.length));
  $("map-in").addEventListener("click", () => zoomBy(0.5));
  $("map-out").addEventListener("click", () => zoomBy(2));
  $("map-reset").addEventListener("click", () => zoomTo(0, page.protein.length));
  new ResizeObserver(() => drawMap()).observe($("map-svg"));
}

// ---------------------------------------------------------------------
// Sequence: blocks of 10 residues that wrap to fill the card, each headed by
// the number of its last residue; peptides shaded, sites in the accent color
// ---------------------------------------------------------------------
function sequenceBlock() {
  const seq = page.protein.sequence || "";
  const marks = new Array(seq.length).fill("");
  for (const s of page.protein.saaps) {
    for (const [a, b] of peptideSpans(s)) for (let i = a; i <= b; i++) if (i >= 1 && i <= seq.length && !marks[i - 1]) marks[i - 1] = "pep";
  }
  for (const s of page.protein.saaps) for (const p of s.positions) if (p <= seq.length) marks[p - 1] = "site";

  const byPlddt = page.sequenceMode === "plddt" && page.plddt;
  let blocks = "";
  for (let b = 0; b < seq.length; b += 10) {
    const end = Math.min(b + 10, seq.length);
    let residues = "";
    for (let i = b; i < end; i++) {
      // In pLDDT mode every residue is shaded by confidence; substituted sites get a red letter
      const cls = byPlddt ? (marks[i] === "site" ? "site-letter" : "") : marks[i];
      const style = byPlddt ? ` style="background:${plddtBand(page.plddt[i])[1]}66"` : "";
      residues += `<span class="${cls}"${style} title="${seq[i]}${i + 1}${page.plddt ? ` pLDDT ${page.plddt[i].toFixed(1)}` : ""}">${seq[i]}</span>`;
    }
    blocks += `<span class="seq-block"><span class="seq-n">${end}</span>${residues}</span>`;
  }
  const modes = [["sites", "SAAP sites"], ...(page.plddt ? [["plddt", "pLDDT"]] : [])];
  return `<div class="card-head seq-head"><h3>Sequence</h3>
      <span class="toolbar-spacer"></span>
      <span class="map-legend seq-legend">${byPlddt
        ? `<span><span class="seq-key site-letter">X</span>Substituted site</span>`
        : `<span><span class="seq-key site">X</span>Substituted site</span><span><span class="seq-key pep">X</span>Peptide covering a site</span>`}</span>
      ${modes.length > 1 ? `<div class="segmented" id="sequence-mode">${modes.map(([v, label]) =>
        `<label><input type="radio" name="sequence-mode" value="${v}" ${page.sequenceMode === v ? "checked" : ""}><span>${label}</span></label>`).join("")}</div>` : ""}
    </div>
    <div class="sequence-view">${blocks || '<span class="muted">No sequence</span>'}</div>`;
}

// ---------------------------------------------------------------------
// Tabs: SAAPs, Features, Structure
// ---------------------------------------------------------------------
function saapsTab() {
  const rows = page.position ? page.protein.saaps.filter((s) => s.positions.includes(page.position)) : page.protein.saaps;
  const filter = page.position
    ? `<div class="tab-toolbar"><span><span class="chip">Position ${page.position}</span>
         <button type="button" class="text-button" id="clear-position">Show all ${page.protein.saaps.length.toLocaleString()} SAAPs</button></span></div>`
    : "";
  // Region and nearby sites at each of the SAAP's positions; blank until UniProt arrives
  const context = (s) => {
    if (!page.uniprot) return ['<span class="muted">…</span>', '<span class="muted">…</span>'];
    if (!s.positions.length || !features().length) return [DASH, DASH];
    return siteContextHtml(features(), s.positions, page.uniprot.sequence, { detail: true }).map((html) => html || DASH);
  };
  const body = rows.map((s, i) => {
    const v = variantLabel(s);
    const [region, nearby] = context(s);
    return `<tr>
      <td class="num row-n">${i + 1}</td>
      <td class="mono">${v ? esc(v) : DASH}${s.positions.length > 1 ? ` <span class="muted" title="Repeated peptide: ${s.positions.join(", ")}">+${s.positions.length - 1}</span>` : ""}</td>
      <td class="seq"><a class="saap-link" href="saap.html?id=${s.id}">${highlight(s.mtp_seq, s.sub_index, "sub-residue")}</a></td>
      <td>${esc(s.aa_sub)}</td>
      <td class="context">${region}</td>
      <td class="context">${nearby}</td>
      <td class="num">${s.n_samples ? s.n_samples.toLocaleString() : DASH}</td>
      <td class="num">${s.n_observations.toLocaleString()}</td>
      <td>${s.datasets.map((d) => `<span class="chip">${esc(d)}</span>`).join(" ")}</td>
      <td class="num">${sci(s.best_pep)}</td>
      <td class="num">${fixed(s.max_positional_probability, 2)}</td>
      <td class="num">${fixed(s.raas_median, 2)}</td>
    </tr>`;
  }).join("");
  return `${filter}<div class="table-wrap"><table class="data-table"><thead><tr>
      <th class="num row-n">#</th><th>Variant</th><th>SAAP</th><th>AAS</th>
      <th>Protein region${help(HELP.region)}</th>
      <th>Nearby sites${help(HELP.nearby)}</th>
      <th class="num" title="Samples with per-sample quantification">Samples</th>
      <th class="num" title="Distinct dataset/TMT set or tissue pairs">TMT sets/tissues</th><th>Datasets</th>
      <th class="num">Best PEP${help(HELP.pep)}</th>
      <th class="num">Best PosProb${help(HELP.posprob)}</th>
      <th class="num">Median RAAS${help(HELP.raasMedian)}</th>
    </tr></thead><tbody>${body}</tbody></table></div>`;
}

const SAMPLE_COLUMNS = [
  ["position", "Variant", (v, r) => (r.variant ? `<a class="saap-link mono" href="saap.html?id=${r.saap_id}">${esc(r.variant)}</a>` : DASH)],
  ["mtp_seq", "SAAP", (v, r) => `<a class="saap-link seq" href="saap.html?id=${r.saap_id}">${highlight(r.mtp_seq, r.sub_index, "sub-residue")}</a>`],
  ["aa_sub", "AAS"], ["dataset", "Dataset"], ["sample", "Sample ID"], ["tmt_set", "TMT Set"], ["acquisition_type", "Acquisition"],
  ["group", "Group"], ["tissue", "Tissue"], ["species", "Species"], ["digest", "Digest"],
  ["precursor_raas", "Precursor_RAAS", (v) => fixed(v, 2)], ["reporter_raas", "Reporter_RAAS", (v) => fixed(v, 2)], ["saap_pep", "PEP", sci],
  ["positional_probability", "PosProb", (v) => fixed(v, 2)],
];

function samplesTab() {
  if (!page.samples) return `<p class="muted">Loading samples…</p>`;
  if (!page.samples.length) return `<p class="muted">No sample-level quantification for this protein's SAAPs.</p>`;
  const n = page.samples.length;
  const pages = Math.ceil(n / SAMPLES_PER_PAGE);
  page.samplesPage = Math.min(page.samplesPage, pages - 1);
  const offset = page.samplesPage * SAMPLES_PER_PAGE;
  return `<div class="tab-toolbar">
      <span class="muted">Every sample-level quantification of every SAAP on this protein</span>
      <a class="button small" href="${API}/proteins/${encodeURIComponent(accession)}/samples.csv" download>Download CSV</a></div>
    <div class="table-wrap">${dataTable(page.samples, SAMPLE_COLUMNS, page.samplesSort, { offset, limit: SAMPLES_PER_PAGE })}</div>
    ${pages > 1 ? `<div class="pager">
      <button type="button" data-samples-page="${page.samplesPage - 1}" ${page.samplesPage ? "" : "disabled"}>‹</button>
      <span>${(offset + 1).toLocaleString()}–${Math.min(n, offset + SAMPLES_PER_PAGE).toLocaleString()} of ${n.toLocaleString()}</span>
      <button type="button" data-samples-page="${page.samplesPage + 1}" ${page.samplesPage < pages - 1 ? "" : "disabled"}>›</button>
    </div>` : ""}`;
}

function featuresTab() {
  if (!page.uniprot) return `<p class="muted">Loading UniProt…</p>`;
  if (page.uniprot.issue) return `<p class="muted">${esc(page.uniprot.issue)}.</p>`;
  if (!features().length) return `<p class="muted">No UniProt features.</p>`;
  const sites = siteGroups().map((g) => g.pos);
  const rows = features().map((f, i) => {
    const n = sites.filter((p) => f.start <= p && p <= f.end).length;
    return `<tr class="clickable" data-zoom="${f.start},${f.end}" title="Show on the protein map">
      <td class="num row-n">${i + 1}</td><td>${esc(f.type)}</td><td>${f.description ? speciesText(f.description) : DASH}</td>
      <td class="num">${f.start}</td><td class="num">${f.end}</td><td class="num">${n || DASH}</td></tr>`;
  }).join("");
  return `<div class="table-wrap"><table class="data-table"><thead><tr>
      <th class="num row-n">#</th><th>Type</th><th>Description</th><th class="num">Start</th><th class="num">End</th>
      <th class="num" title="Substituted positions inside this feature">SAAP sites</th>
    </tr></thead><tbody>${rows}</tbody></table></div>`;
}

function showStructure(panel) {
  if (!page.pdb) {
    panel.innerHTML = `<p class="muted">${esc(page.structureIssue || "Loading the AlphaFold model…")}</p>`;
    return;
  }
  const groups = siteGroups();
  const sites = groups.map((g) => g.pos);
  // e.g. "C94S/Y | Globin": the reference residue, position, every substituted residue, and the domain
  const hoverLabels = Object.fromEntries(groups.map((g) => {
    const ref = page.protein.sequence[g.pos - 1];
    const alts = [...new Set(g.saaps.map((s) => s.mtp_seq[s.sub_index]))].join("/");
    return [g.pos, siteHoverText(`${ref}${g.pos}${alts}`, domainsAt(features(), g.pos))];
  }));
  structurePanel(panel, { pdb: page.pdb, accession, sites, siteText: plural(sites.length, "site"), hoverLabels,
    sphereSize: 1.6, spinSpeed: 0.3, state: page.structure });
}

const TABS = [
  ["saaps", "SAAPs", () => (page.position ? page.protein.saaps.filter((s) => s.positions.includes(page.position)) : page.protein.saaps).length],
  ["samples", "Samples", () => (page.samples ? page.samples.length : null)],
  ["features", "Features", () => (page.uniprot && !page.uniprot.issue ? features().length : null)],
  ["structure", "Structure", () => null],
];

function showTab(name) {
  page.tab = name;
  $("tabs").innerHTML = TABS.map(([key, label, count]) => {
    const n = count();
    return `<button type="button" data-tab="${key}" class="${key === name ? "active" : ""}">${label}${n != null ? ` <span class="muted">${n.toLocaleString()}</span>` : ""}</button>`;
  }).join("");
  const panel = $("tab-panel");
  if (name === "saaps") panel.innerHTML = saapsTab();
  if (name === "samples") panel.innerHTML = samplesTab();
  if (name === "features") panel.innerHTML = featuresTab();
  if (name === "structure") showStructure(panel);
}

function selectPosition(pos) {
  page.position = page.position === pos ? null : pos;
  drawMap();
  showTab("saaps");
  if (page.position) $("tabs").scrollIntoView({ behavior: "smooth", block: "start" });
}

// ---------------------------------------------------------------------
// UniProt and AlphaFold, loaded after the page shows
// ---------------------------------------------------------------------
async function loadUniprot() {
  const response = await fetch(`${API}/proteins/${encodeURIComponent(accession)}/uniprot`);
  const u = await response.json();
  if (!response.ok) page.uniprot = { error: u.detail || "UniProt unavailable", issue: "UniProt unavailable" };
  else if (!u.available) page.uniprot = { ...u, issue: "No UniProt entry" };
  else page.uniprot = u;
}

// Per-residue pLDDT from the B-factor column of each alpha carbon
function readModel(pdb) {
  const residues = new Map();
  for (const line of pdb.split("\n")) {
    if (!line.startsWith("ATOM") || line.slice(12, 16).trim() !== "CA") continue;
    residues.set(Number(line.slice(22, 26)), [AA1[line.slice(17, 20)] || "X", Number(line.slice(60, 66))]);
  }
  const seq = [...residues.keys()].sort((a, b) => a - b).map((n) => residues.get(n)[0]).join("");
  return { seq, plddt: [...residues.keys()].sort((a, b) => a - b).map((n) => residues.get(n)[1]) };
}

async function loadStructure() {
  const response = await fetch(`${API}/structure/${encodeURIComponent(accession)}`);
  if (!response.ok) {
    page.structureIssue = (await response.json().catch(() => ({}))).detail || "No AlphaFold model";
    return;
  }
  const pdb = await response.text();
  const model = readModel(pdb);
  if (model.seq !== page.protein.sequence) {
    page.structureIssue = "The AlphaFold model's sequence differs from this protein's";
    return;
  }
  page.pdb = pdb;
  page.plddt = model.plddt;
}

// ---------------------------------------------------------------------
// Start
// ---------------------------------------------------------------------
async function init() {
  const root = $("protein-page");
  const response = accession ? await fetch(`${API}/proteins/${encodeURIComponent(accession)}`) : null;
  if (!response || !response.ok) {
    root.innerHTML = `<p>Protein not found. <a href="proteins.html">Back to Proteins</a></p>`;
    return;
  }
  page.protein = await response.json();
  map.v1 = page.protein.length || 1;

  root.innerHTML = header(page.protein) +
    `<section class="card" id="function-card">${functionCard()}</section>
    <section class="card">
      <div class="card-head"><h2>Protein map${help(MAP_HELP)}</h2>
        <span class="toolbar-spacer"></span>
        <button type="button" class="button small" id="map-in" title="Zoom in">+</button>
        <button type="button" class="button small" id="map-out" title="Zoom out">−</button>
        <button type="button" class="button small" id="map-reset">Reset</button>
      </div>
      <div class="protein-map" id="map-box">
        <div id="map-svg"></div>
        <div class="map-cross" id="map-cross" hidden></div>
        <div class="map-brush" id="map-brush" hidden></div>
        <div class="map-tip" id="map-tip" hidden></div>
      </div>
      <div class="legend-block" id="map-legend"></div>
    </section>
    <section class="card">
      <div class="tabs" id="tabs"></div>
      <div id="tab-panel" class="tab-panel"></div>
    </section>`;

  listNav($("list-nav"), { name: "proteins", idsUrl: "proteins/ids", current: accession, href: proteinUrl, noun: "protein" });
  wireMap();
  drawMap();
  mapLegend();
  // A link ending in #samples, #features or #structure opens that tab
  const requested = location.hash.slice(1);
  showTab(TABS.some(([key]) => key === requested) ? requested : "saaps");

  root.addEventListener("click", (e) => {
    const tab = e.target.closest("[data-tab]");
    if (tab) return showTab(tab.dataset.tab);
    if (e.target.closest(".help")) return;
    const th = e.target.closest("th[data-sort]");
    if (th && page.tab === "samples") {
      const sort = page.samplesSort;
      sort.dir = sort.key === th.dataset.sort && sort.dir === "asc" ? "desc" : "asc";
      sort.key = th.dataset.sort;
      page.samplesPage = 0;
      return showTab("samples");
    }
    const pager = e.target.closest("[data-samples-page]");
    if (pager) {
      page.samplesPage = Number(pager.dataset.samplesPage);
      showTab("samples");
      return $("tab-panel").querySelector(".table-wrap").scrollTo(0, 0);
    }
    if (e.target.id === "clear-position") return selectPosition(page.position);
    const feature = e.target.closest("[data-zoom]");
    if (feature) {
      const [a, b] = feature.dataset.zoom.split(",").map(Number);
      zoomTo(a - 1 - 10, b + 10);
      $("map-box").scrollIntoView({ behavior: "smooth", block: "center" });
    }
  });
  root.addEventListener("change", (e) => {
    if (e.target.name !== "sequence-mode") return;
    page.sequenceMode = e.target.value;
    $("sequence-block").innerHTML = sequenceBlock();
  });

  // Each refreshes what depends on it once it arrives
  loadUniprot().catch(() => { page.uniprot = { error: "UniProt unavailable", issue: "UniProt unavailable" }; }).then(() => {
    $("function-card").innerHTML = functionCard();
    drawMap();
    mapLegend();
    showTab(page.tab);
  });
  fetch(`${API}/proteins/${encodeURIComponent(accession)}/samples`).then((r) => (r.ok ? r.json() : []))
    .catch(() => []).then((rows) => {
      page.samples = rows;
      showTab(page.tab);
    });
  loadStructure().catch(() => { page.structureIssue = "Could not load the AlphaFold model"; }).then(() => {
    $("sequence-block").innerHTML = sequenceBlock();
    drawMap();
    mapLegend();
    if (page.tab === "structure") showTab("structure");
  });
}

init();
