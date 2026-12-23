// Helpers shared by the data pages (Browse, SAAP).

const API = "api";
const $ = (id) => document.getElementById(id);

const AM_CLASSES = { LPath: "Likely Pathogenic", Amb: "Ambiguous", LBen: "Likely Benign" };
const AA3 = { A: "Ala", R: "Arg", N: "Asn", D: "Asp", C: "Cys", Q: "Gln", E: "Glu", G: "Gly", H: "His", I: "Ile",
  L: "Leu", K: "Lys", M: "Met", F: "Phe", P: "Pro", S: "Ser", T: "Thr", W: "Trp", Y: "Tyr", V: "Val" };

// Formatting; empty values show as a dash
const DASH = '<span class="muted">–</span>';
const esc = (s) => String(s).replace(/[&<>"]/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" }[c]));
const fixed = (x, digits) => (x == null ? DASH : x.toFixed(digits));
const sci = (x) => (x == null ? DASH : x === 0 ? "0" : x < 0.001 ? x.toExponential(1) : x.toPrecision(2));
const yesNo = (x) => (x == null ? DASH : x ? "Yes" : "No");
const signed = (x, digits) => (x == null ? DASH : (x > 0 ? "+" : x < 0 ? "−" : "") + Math.abs(x).toFixed(digits));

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

// Simple table: columns are [key, label, format?]; formatted columns get class "num"
function dataTable(rows, columns) {
  const head = columns.map(([, label, format]) => `<th class="${format ? "num" : ""}">${label}</th>`).join("");
  const body = rows.map((r) => "<tr>" + columns.map(([key, , format]) => {
    const html = format ? format(r[key]) : r[key] == null || r[key] === "" ? DASH : esc(r[key]);
    return `<td class="${format ? "num" : ""}">${html}</td>`;
  }).join("") + "</tr>").join("");
  return `<table class="data-table"><thead><tr>${head}</tr></thead><tbody>${body}</tbody></table>`;
}
