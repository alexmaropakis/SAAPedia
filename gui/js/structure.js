// 3D protein structures (3Dmol.js), shared by the home, SAAP and protein pages.

// Read a color defined in css/style.css, e.g. cssColor("--color-protein")
function cssColor(name) {
  return getComputedStyle(document.documentElement).getPropertyValue(name).trim();
}

// AlphaFold confidence bands: [lowest pLDDT, color, name]
const PLDDT_BANDS = [[90, "#0053d6", "Very high"], [70, "#65cbf3", "Confident"], [50, "#ffdb13", "Low"], [0, "#ff7d45", "Very low"]];
const plddtBand = (v) => PLDDT_BANDS.find(([min]) => v >= min);

// Draw `pdbText` in the element with id `elementId`, marking residue numbers
// in `sites` with the substitution color. With `plddt`, the ribbon is colored
// by AlphaFold confidence (stored in the B-factor column). `labels` maps a
// residue number to text always shown beside it; `hoverLabels` maps one to
// text shown while the pointer is over that site. With `axes`, a small x/y/z
// indicator follows the rotation. Any drag, scroll or touch stops the spin.
// Returns the 3Dmol viewer.
function drawProtein(elementId, pdbText, sites, { sphereSize = 1.3, rainbow = false, plddt = false, labels = {},
                                                  hoverLabels = {}, axes = false, spinSpeed = 0 } = {}) {
  const viewer = $3Dmol.createViewer(elementId, { backgroundColor: "white" });
  viewer.addModel(pdbText, "pdb");

  const siteColor = cssColor("--color-substitution");
  const ribbon = plddt ? { colorfunc: (atom) => plddtBand(atom.b)[1] }
    : { color: rainbow ? "spectrum" : cssColor("--color-protein") };
  viewer.setStyle({}, { cartoon: ribbon });

  // Substitution sites: a ball on each alpha carbon, and a colored ribbon
  // unless the ribbon already shows confidence
  const selection = { resi: sites };
  if (!plddt) viewer.setStyle(selection, { cartoon: { color: siteColor } });
  viewer.addStyle({ ...selection, atom: "CA" }, { sphere: { color: siteColor, radius: sphereSize } });
  const labelStyle = (atom) => ({ position: { x: atom.x, y: atom.y, z: atom.z }, fontSize: 13, fontColor: "white",
    backgroundColor: siteColor, backgroundOpacity: 0.92, inFront: true, alignment: "bottomLeft" });
  for (const [resi, text] of Object.entries(labels)) {
    const ca = viewer.getModel().selectedAtoms({ resi: Number(resi), atom: "CA" })[0];
    if (ca) viewer.addLabel(text, labelStyle(ca));
  }

  // Label a site while the pointer is over its ball
  if (Object.keys(hoverLabels).length) {
    viewer.setHoverDuration(60);
    viewer.setHoverable({ ...selection, atom: "CA" }, true,
      (atom, v) => {
        const text = hoverLabels[atom.resi];
        if (text && !atom.hoverLabel) { atom.hoverLabel = v.addLabel(text, labelStyle(atom)); v.render(); }
      },
      (atom, v) => {
        if (atom.hoverLabel) { v.removeLabel(atom.hoverLabel); delete atom.hoverLabel; v.render(); }
      });
  }

  const box = document.getElementById(elementId);
  fitWhileSpinning(viewer, box, sphereSize);
  viewer.render();
  if (spinSpeed > 0) {
    viewer.spin("y", spinSpeed);
    const stop = () => viewer.spin(false);
    for (const type of ["pointerdown", "wheel", "touchstart"]) box.addEventListener(type, stop, { passive: true });
  }
  if (axes) showAxes(viewer, box);
  return viewer;
}

// Rotate vector v by unit quaternion q = [x, y, z, w]
function rotateByQuaternion([x, y, z], [qx, qy, qz, qw]) {
  const tx = 2 * (qy * z - qz * y), ty = 2 * (qz * x - qx * z), tz = 2 * (qx * y - qy * x);
  return [x + qw * tx + (qy * tz - qz * ty), y + qw * ty + (qz * tx - qx * tz), z + qw * tz + (qx * ty - qy * tx)];
}

// A corner widget showing the model's x, y and z axes as currently rotated
function showAxes(viewer, box) {
  const svg = document.createElementNS("http://www.w3.org/2000/svg", "svg");
  svg.setAttribute("class", "axes-gizmo");
  svg.setAttribute("viewBox", "-40 -40 80 80");
  box.appendChild(svg);
  const AXES = [["X", [1, 0, 0], "#e10600"], ["Y", [0, 1, 0], "#00a14b"], ["Z", [0, 0, 1], "#0038ff"]];
  let last = "";
  const draw = () => {
    if (!svg.isConnected) return;                     // panel was replaced
    const q = viewer.getView().slice(4, 8);
    const key = q.map((v) => v.toFixed(4)).join();
    if (key !== last) {
      last = key;
      const ends = AXES.map(([name, v, color]) => ({ name, color, p: rotateByQuaternion(v, q) }))
        .sort((a, b) => a.p[2] - b.p[2]);             // farthest first
      svg.innerHTML = `<circle r="3" fill="#0a0a0a"/>` + ends.map(({ name, color, p }) => {
        const x = p[0] * 26, y = -p[1] * 26;
        return `<line x1="0" y1="0" x2="${x.toFixed(1)}" y2="${y.toFixed(1)}" stroke="${color}" stroke-width="3" opacity="${p[2] < -0.2 ? 0.45 : 1}"/>` +
          `<text x="${(x * 1.3).toFixed(1)}" y="${(y * 1.3 + 4).toFixed(1)}" fill="${color}">${name}</text>`;
      }).join("");
    }
    requestAnimationFrame(draw);
  };
  draw();
}

// Zoom so the protein fills `box` without being clipped at any point in
// its spin about the y axis: fit its height and the circle it sweeps in x-z.
function fitWhileSpinning(viewer, box, padding) {
  const atoms = viewer.getModel().selectedAtoms({});

  // Bounding-box center, which is where zoomTo() centers the view
  const min = { x: Infinity, y: Infinity, z: Infinity };
  const max = { x: -Infinity, y: -Infinity, z: -Infinity };
  for (const a of atoms) {
    for (const k of ["x", "y", "z"]) {
      min[k] = Math.min(min[k], a[k]);
      max[k] = Math.max(max[k], a[k]);
    }
  }
  const c = { x: (min.x + max.x) / 2, y: (min.y + max.y) / 2, z: (min.z + max.z) / 2 };

  let sphere = 0, sweep = 0, height = 0;
  for (const a of atoms) {
    const dx = a.x - c.x, dy = a.y - c.y, dz = a.z - c.z;
    sphere = Math.max(sphere, Math.hypot(dx, dy, dz));  // what zoomTo() fits
    sweep  = Math.max(sweep, Math.hypot(dx, dz));       // half-width while spinning
    height = Math.max(height, Math.abs(dy));            // half-height
  }
  sweep += padding;
  height += padding;

  // After zoomTo(), the visible half-height equals `sphere`
  const aspect = box.clientWidth / box.clientHeight;
  const perspectiveMargin = 0.96;   // near parts appear up to ~3% larger (20° FOV)
  const zoom = Math.min(sphere / height, (sphere * aspect) / sweep) * perspectiveMargin;

  viewer.zoomTo();
  viewer.zoom(zoom);
}

// What pLDDT means, after the AlphaFold Protein Structure Database's description
const PLDDT_HELP = `<p><b>pLDDT</b> (predicted local distance difference test) is AlphaFold's per-residue estimate of its
  confidence in the model, on a scale from 0 to 100. It estimates how well the prediction would agree with an
  experimental structure, based on the lDDT-Cα metric.</p>
  <p><b>Very high (&gt; 90):</b> expected to be modelled to high accuracy, including side chains.<br>
  <b>Confident (70–90):</b> generally a correct backbone prediction.<br>
  <b>Low (50–70):</b> treat with caution.<br>
  <b>Very low (&lt; 50):</b> often unstructured in isolation, or not predictable without partners.</p>`;

const plddtLegendItems = () => PLDDT_BANDS.map(([min, color, name], i) =>
  `<span><i class="swatch" style="background:${color}"></i>${name} (${i ? `${min}–${PLDDT_BANDS[i - 1][0]}` : `&gt; ${min}`})</span>`).join("");

// Legend for a pLDDT-colored structure: the model, the color key and the marked residues
function structureLegend(accession, siteText) {
  return `<div class="structure-legend">
    <div class="legend-title">Legend:</div>
    <div><span class="legend-key">AlphaFold Model:</span> ${esc(accession)}</div>
    <div class="map-legend"><span class="legend-key">pLDDT Per-Residue Confidence:${help(PLDDT_HELP)}</span>${plddtLegendItems()}</div>
    <div class="map-legend"><span class="legend-key">Substituted Residue:</span>
      <span><i class="swatch" style="background:var(--color-substitution);border-radius:50%"></i>${esc(siteText)}</span></div>
  </div>`;
}

// Structure panel with a pLDDT / Plain switch; `state.color` remembers the choice
function structurePanel(panel, { pdb, accession, sites, siteText, labels = {}, hoverLabels = {}, sphereSize = 2, spinSpeed = 0.4, state }) {
  const byPlddt = state.color === "plddt";
  panel.innerHTML = `<div class="tab-toolbar structure-toolbar">${byPlddt ? structureLegend(accession, siteText) : "<span></span>"}
      <div class="segmented">${[["plddt", "pLDDT"], ["plain", "Plain"]].map(([key, label]) =>
        `<label><input type="radio" name="structure-color" value="${key}" ${key === state.color ? "checked" : ""}><span>${label}</span></label>`).join("")}</div>
    </div>
    <div id="structure-view" class="saap-structure"></div>`;
  drawProtein("structure-view", pdb, sites, { sphereSize, spinSpeed, plddt: byPlddt, labels, hoverLabels, axes: true });
  panel.querySelectorAll("input[name=structure-color]").forEach((input) => input.addEventListener("change", () => {
    state.color = input.value;
    structurePanel(panel, { pdb, accession, sites, siteText, labels, hoverLabels, sphereSize, spinSpeed, state });
  }));
}

// Names of the UniProt domains covering residue `pos` ("Globin"), or ""
function domainsAt(features, pos) {
  return [...new Set(features.filter((f) => f.track === "domain" && f.start <= pos && pos <= f.end)
    .map((f) => f.description || f.type))].join(", ");
}

// ---------------------------------------------------------------------
// Protein context of a SAAP site, from UniProt features (uniprot.py tracks).
// ---------------------------------------------------------------------
const NEARBY_WINDOW = 5;   // residues either side of the site
const SPAN_TRACKS = ["domain", "region", "topology"];
const POINT_TRACKS = ["site", "ptm"];
const NAMED_TYPES = ["Domain", "Region", "Topological domain", "Modified residue", "Glycosylation", "Lipidation"];

// "Protein kinase", "Transmembrane: Helical", "Binding site: ATP", "Coiled coil"
const featureLabel = (f) => (!f.description ? f.type : NAMED_TYPES.includes(f.type) ? f.description : `${f.type}: ${f.description}`);

// { regions: [{ label, type }], nearby: [{ label, description, type, residue, offset }] } at residue `pos`.
// offset is feature position minus `pos` (0 = the substituted residue); a span feature
// takes its residue closest to `pos`; a cross-link is two residues, not a span.
function siteContext(features, pos, sequence) {
  const regions = [], nearby = [], seen = new Set();
  for (const f of features || []) {
    if (SPAN_TRACKS.includes(f.track) && f.start <= pos && pos <= f.end) {
      const label = featureLabel(f);
      if (!seen.has(label)) regions.push({ label, type: f.type });
      seen.add(label);
    }
    if (!POINT_TRACKS.includes(f.track)) continue;
    const residues = f.type === "Cross-link" && f.end !== f.start ? [f.start, f.end]
      : [Math.min(Math.max(pos, f.start), f.end)];
    for (const r of residues) {
      if (Math.abs(r - pos) > NEARBY_WINDOW) continue;
      const aa = sequence ? sequence[r - 1] || "" : "";
      nearby.push({ label: featureLabel(f), description: f.description, type: f.type, residue: `${aa}${r}`, offset: r - pos });
    }
  }
  nearby.sort((a, b) => Math.abs(a.offset) - Math.abs(b.offset) || a.offset - b.offset);
  const unique = nearby.filter((n, i) => nearby.findIndex((m) => m.label === n.label && m.residue === n.residue) === i);
  return { regions, nearby: unique };
}

// HTML for the two context columns. Regions are short names joined by `regionSep`.
// Nearby sites are a list, one site per line, aligned: residue, offset, then what the
// site is; with `detail` the UniProt feature type follows in muted text (else on hover).
const offsetText = (o) => (o === 0 ? "at site" : o > 0 ? `+${o}` : `\u2212${-o}`);
function regionHtml(ctx, regionSep) {
  return ctx.regions.length ? ctx.regions.map((r) => `<span title="${esc(r.type)}">${speciesText(r.label)}</span>`).join(regionSep) : null;
}
function nearbyItems(ctx, detail) {
  return ctx.nearby.map((n) => {
    const what = n.description || n.type;
    const type = n.description && detail ? ` <span class="muted">${esc(n.type)}</span>` : "";
    return `<li title="${esc(n.type)}"><span class="mono site-res${n.offset === 0 ? " at-site" : ""}">${n.residue}</span>` +
      `<span class="site-offset">${offsetText(n.offset)}</span><span>${speciesText(what)}${type}</span></li>`;
  }).join("");
}

// [region HTML, nearby-sites HTML] for a SAAP at `positions` (several when its base
// peptide occurs more than once in the protein: each position is listed with its own
// context). `sequence` is UniProt's, whose numbering the features use. null = none.
function siteContextHtml(features, positions, sequence, { regionSep = "<br>", detail = false } = {}) {
  const blocks = positions.map((pos) => [pos, siteContext(features, pos, sequence)]);
  const many = positions.length > 1;
  const regions = blocks.map(([pos, ctx]) => {
    const html = regionHtml(ctx, regionSep);
    return many ? `<span class="muted">At ${pos}:</span> ${html || "none"}` : html;
  });
  const items = blocks.map(([pos, ctx]) => {
    const html = nearbyItems(ctx, detail);
    return many ? `<li class="site-list-head">At ${pos}${html ? "" : ": none"}</li>${html}` : html;
  }).join("");
  return [many || regions[0] ? regions.join("<br>") : null, items ? `<ul class="site-list">${items}</ul>` : null];
}

// Hover text for a site: the substitution(s), then the domain if any
const siteHoverText = (variant, domain) => (domain ? `${variant} | ${domain}` : variant);
