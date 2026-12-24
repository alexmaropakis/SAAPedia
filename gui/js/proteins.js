// Proteins page: every protein with SAAPs, searchable and sortable.
// Each change asks the server (/api/proteins) for one page. Uses common.js.

const COLUMNS = [
  { key: "gene", label: "Gene", render: (p) => `<a href="${proteinUrl(p.protein_accession)}"><b>${esc(p.gene || p.protein_accession)}</b></a>` },
  { key: "protein_accession", label: "UniProt Accession", render: (p) => uniprotLinks(p.protein_accession) },
  { key: "description", label: "Protein", cls: "truncate", sortable: false },
  { key: "length", label: "Length", num: true, render: (p) => (p.length ?? DASH).toLocaleString() },
  { key: "n_saaps", label: "SAAPs", num: true },
  { key: "n_sites", label: "Sites", num: true, title: "Distinct substituted positions" },
  { key: "n_samples", label: "Samples", num: true, title: "Samples with any of its SAAPs quantified" },
  { key: "n_observations", label: "TMT sets/tissues", num: true, title: "Distinct dataset/TMT set or tissue pairs with any of its SAAPs" },
  { key: "n_datasets", label: "Datasets", num: true },
  { key: "map", label: "Site map", sortable: false, render: (p) => miniMap(p.length, p.positions) },
];

const state = { query: new URLSearchParams(location.search).get("q") || "", sort: { key: "n_saaps", dir: "desc" },
                page: 1, pageSize: 50, total: 0, items: [] };

// Sites as ticks along a bar the length of the protein
function miniMap(length, positions, width = 160) {
  if (!length) return DASH;
  const ticks = positions.map((p) => {
    const x = ((p - 0.5) / length) * width;
    return `<line x1="${x.toFixed(1)}" x2="${x.toFixed(1)}" y1="1" y2="13" />`;
  }).join("");
  return `<svg class="mini-map" width="${width}" height="14" viewBox="0 0 ${width} 14" aria-hidden="true">
    <rect x="0" y="5" width="${width}" height="4" />${ticks}</svg>`;
}

let latestRequest = 0;
async function load() {
  const request = ++latestRequest;
  const params = new URLSearchParams({ sort: state.sort.key, order: state.sort.dir, page: state.page, page_size: state.pageSize });
  if (state.query.trim()) params.set("q", state.query.trim());
  rememberList("proteins", new URLSearchParams({ q: state.query.trim(), sort: state.sort.key, order: state.sort.dir }));
  const response = await fetch(`${API}/proteins?${params}`);
  if (request !== latestRequest) return;
  if (!response.ok) {
    $("table-body").innerHTML = `<tr><td class="table-message" colspan="${COLUMNS.length + 1}">Could not load proteins (${response.status})</td></tr>`;
    return;
  }
  const data = await response.json();
  state.total = data.total;
  state.items = data.items;
  render();
}

function render() {
  const pages = Math.max(1, Math.ceil(state.total / state.pageSize));
  $("table-head").innerHTML = `<tr><th class="num row-n">#</th>` + COLUMNS.map((c) => {
    const arrow = state.sort.key === c.key ? (state.sort.dir === "asc" ? " ▲" : " ▼") : "";
    const sortAttr = c.sortable === false ? "" : `data-sort="${c.key}"`;
    return `<th ${sortAttr} class="${c.num ? "num" : ""}" title="${esc(c.title || "")}">${c.label}${arrow}</th>`;
  }).join("") + "</tr>";

  $("table-body").innerHTML = state.items.length
    ? state.items.map((p, i) => `<tr><td class="num row-n">${(state.page - 1) * state.pageSize + i + 1}</td>` + COLUMNS.map((c) => {
        const html = c.render ? c.render(p) : p[c.key] == null ? DASH : esc(p[c.key].toLocaleString());
        return `<td class="${c.cls || ""} ${c.num ? "num" : ""}" ${c.cls === "truncate" ? `title="${esc(p[c.key] || "")}"` : ""}>${html}</td>`;
      }).join("") + "</tr>").join("")
    : `<tr><td class="table-message" colspan="${COLUMNS.length + 1}">No proteins match</td></tr>`;

  $("result-count").textContent = `${state.total.toLocaleString()} proteins`;
  $("page-info").textContent = `${state.page} / ${pages}`;
  $("prev-page").disabled = state.page <= 1;
  $("next-page").disabled = state.page >= pages;
}

function wireEvents() {
  const search = $("protein-search");
  search.value = state.query;
  let timer;
  search.addEventListener("input", () => {
    clearTimeout(timer);
    timer = setTimeout(() => { state.query = search.value; state.page = 1; load(); }, 250);
  });
  $("table-head").addEventListener("click", (e) => {
    const th = e.target.closest("th[data-sort]");
    if (!th) return;
    const key = th.dataset.sort;
    state.sort = state.sort.key === key
      ? { key, dir: state.sort.dir === "asc" ? "desc" : "asc" }
      : { key, dir: COLUMNS.find((c) => c.key === key).num ? "desc" : "asc" };
    state.page = 1;
    load();
  });
  $("page-size").addEventListener("change", (e) => { state.pageSize = Number(e.target.value); state.page = 1; load(); });
  $("prev-page").addEventListener("click", () => { state.page--; load(); });
  $("next-page").addEventListener("click", () => { state.page++; load(); });
}

wireEvents();
load();
