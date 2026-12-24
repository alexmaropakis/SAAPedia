"""Export SAAPs as UniProt-style FASTA, a full CSV, or SAAP-BP pairs (as in SAAPedia v1).

FASTA headers keep UniProt's layout, so search engines parse them as usual:
    >sp|P68871-SAAP1|HBB_C94S Hemoglobin subunit beta C94S SAAP OS=Homo sapiens OX=9606 GN=HBB PE=1 SV=1
    db|accession    |entry name|description                     |OS, OX, GN, PE, SV
The accession is the protein's plus SAAP{n} ({n}: 1-based export order, so ids are
unique within a file); the entry name is GENE_VARIANT. With a reference proteome,
the reference entries come first and the SAAP entries are appended after them.
"""

from __future__ import annotations

import re

DEFAULT_HEADER = (">sp|{accession}-{mid}|{gene}_{variant} {protein_description} {variant} SAAP "
                  "OS={species} OX={taxid} GN={gene} PE=1 SV=1")
BASE_HEADER = (">sp|{accession}-{bid}|{gene}_{variant}_BP {protein_description} {variant} base peptide "
               "OS={species} OX={taxid} GN={gene} PE=1 SV=1")
# Full-length protein with the substitution applied in place (multi-protease searches);
# the unmodified proteins come from the user's reference proteome.
PROTEIN_HEADER = (">sp|{accession}-{mid}|{gene}_{variant} {protein_description} {variant} substituted protein "
                  "OS={species} OX={taxid} GN={gene} PE=1 SV=1")

SPECIES = {"homo sapiens": ("Homo sapiens", "9606"), "mus musculus": ("Mus musculus", "10090")}

# CSV columns: (database column, header)
CSV_COLUMNS = [
    ("mtp_seq", "SAAP"), ("bp_seq", "BP"), ("aa_sub", "AAS"),
    ("source_gene", "Gene"), ("source_accession", "UniProt"), ("ref_proteins", "RefProteins"),
    ("protein_accession", "Protein accession"), ("positions_all", "Position in protein"),
    ("n_samples", "N Samples"), ("n_observations", "N TMT sets/tissues"), ("n_datasets", "N Datasets"), ("raas_median", "Median RAAS"),
    ("datasets", "Datasets"), ("digests", "Digests"), ("species", "Species"),
    ("acquisition", "Data acquisition"),
    ("best_pep", "Best PEP"), ("max_positional_probability", "Max positional probability"),
    ("max_evidence_fragments", "Max evidence fragments"),
    ("missed_cleavage", "Missed cleavage"), ("aas_at_peptide_terminus", "AAS at peptide terminus"),
    ("aas_terminus", "AAS terminus (N/C)"),
]

PAIR_COLUMNS = [
    ("mtp_seq", "SAAP"), ("bp_seq", "BP"), ("aa_sub", "Substitution"), ("swap", "Swap (BP>SAAP)"),
    ("positions", "Position in protein"), ("peptide_starts", "Peptide start"),
    ("n_positions", "Occurrences"),
    ("source_gene", "Gene"), ("source_accession", "Protein accession"),
    ("description", "Protein description"), ("protein_length", "Protein length"),
]


def pair_row(r: dict) -> dict:
    i = r["sub_index"]
    return {
        **r,
        "swap": f"{r['bp_seq'][i]}>{r['mtp_seq'][i]}",
        "positions": r["positions_all"] or r["position_in_protein"],
        "peptide_starts": r["peptide_starts_all"] or r["peptide_start"],
        "description": r["protein_description"] or r["ref_proteins"],
    }


# ---------------------------------------------------------------------
# FASTA
# ---------------------------------------------------------------------
def first_value(value: str | None) -> str:
    """First non-empty entry of a ';'-separated field (a header names one gene)."""
    for part in (value or "").split(";"):
        if part.strip():
            return part.strip()
    return ""


def compact_sub(aa_sub: str) -> str:
    """'V to P' -> 'V2P'."""
    frm, _, to = aa_sub.partition(" to ")
    return f"{frm}2{to}".replace("/", "")


def sanitize_token(token: str) -> str:
    return re.sub(r"[^A-Za-z0-9]+", "_", token.strip().lower()).strip("_")


def gene_species(gene: str) -> str | None:
    """Species implied by a gene symbol's casing: human SPTAN1, mouse Sptan1."""
    if re.fullmatch(r"C(\d+|X|Y)orf\d+[A-Z]?", gene):
        return "homo sapiens"
    if re.fullmatch(r"[A-Z0-9][A-Z0-9-]*", gene):
        return "homo sapiens"
    if re.fullmatch(r"[A-Z][a-z0-9][A-Za-z0-9-]*", gene):
        return "mus musculus"
    return None


def block_reason(r: dict, species: str) -> str | None:
    """Why a SAAP must not be written: an entry without a gene, or with a gene of
    another species, would misidentify the protein in a search database."""
    gene = first_value(r["source_gene"])
    if not gene:
        return "no gene, so no protein identity to assert"
    implied = gene_species(gene)
    if implied and implied != species.lower():
        return f"gene {gene!r} does not match species {species}"
    return None


def substituted_proteins(r: dict) -> tuple[list[tuple[int, str]], str | None]:
    """[(position, full protein with the substitution applied)], one per candidate site."""
    seq = r["protein_sequence"]
    if not seq:
        return [], "no protein sequence"
    positions = [int(p) for p in (r["positions_all"] or "").split(",") if p.strip().isdigit()]
    if not positions and r["position_in_protein"]:
        positions = [r["position_in_protein"]]
    if not positions:
        return [], "no position in protein"
    frm, to = r["bp_seq"][r["sub_index"]], r["mtp_seq"][r["sub_index"]]
    out, problems = [], []
    for pos in positions:
        if not 1 <= pos <= len(seq):
            problems.append(f"position {pos} outside protein (length {len(seq)})")
            continue
        actual = seq[pos - 1]
        if actual != frm and not (actual in "IL" and frm in "IL"):
            problems.append(f"residue at {pos} is {actual!r}, substitution expects {frm!r}")
            continue
        out.append((pos, seq[:pos - 1] + to + seq[pos:]))
    return (out, None) if out else ([], problems[0])


def parse_fasta(text: str) -> list[tuple[str, str]]:
    entries, header, seq = [], None, []
    for line in text.splitlines():
        line = line.rstrip()
        if line.startswith(">"):
            if header is not None:
                entries.append((header, "".join(seq)))
            header, seq = line, []
        elif header is not None:
            seq.append(line.strip())
    if header is not None:
        entries.append((header, "".join(seq)))
    return entries


def generate_fasta(rows: list[dict], *, token: str = "", species: str = "Homo sapiens",
                   entry_mode: str = "peptide", include_base_peptides: bool = False,
                   include_decoys: bool = False, reference_fasta: str | None = None,
                   header_template: str | None = None, base_header_template: str | None = None,
                   line_width: int = 60, skipped: list[str] | None = None) -> str:
    """FASTA text for `rows`: the reference proteome (if given), then the SAAP entries
    appended after it, then reversed '>rev_' decoys of every entry (if asked).
    {tok} (the dataset labels) stays available to custom header templates."""
    skipped = skipped if skipped is not None else []
    protein_mode = entry_mode == "protein"
    header_template = header_template or (PROTEIN_HEADER if protein_mode else DEFAULT_HEADER)
    base_header_template = base_header_template or BASE_HEADER
    os_name, taxid = SPECIES.get(species.lower(), (species, ""))

    def render(template, fields, fallback):
        try:
            header = template.format(**fields)
        except (KeyError, IndexError, ValueError):
            header = fallback.format(**fields)    # a bad custom template never breaks export
        header = re.sub(r" {2,}", " ", header).strip()          # an empty field leaves no gap
        return header if header.startswith(">") else ">" + header

    entries: list[tuple[str, str]] = []
    seen_base: set[str] = set()
    for n, r in enumerate(rows, start=1):
        reason = block_reason(r, species)
        if reason:
            skipped.append(f"SAAP {r['id']} ({r['mtp_seq']}): {reason}")
            continue
        gene = first_value(r["source_gene"])
        fields = {
            "id": n, "mid": f"SAAP{n}", "bid": f"BP{n}",
            "accession": first_value(r["source_accession"]) or f"SAAP{n}",
            "tok": sanitize_token(token or "_".join(r["datasets"])),
            "gene": gene, "species": os_name, "taxid": taxid,
            "sub_compact": compact_sub(r["aa_sub"]), "aa_sub": r["aa_sub"],
            "mtp_seq": r["mtp_seq"], "bp_seq": r["bp_seq"],
            "protein": first_value(r["ref_proteins"]),
            "position": r["position_in_protein"] or "",
            # C94S, or C2S when the site is unknown
            "variant": (f"{r['bp_seq'][r['sub_index']]}{r['position_in_protein']}{r['mtp_seq'][r['sub_index']]}"
                        if r["position_in_protein"] else compact_sub(r["aa_sub"])),
            "protein_description": r["protein_description"] or "",
        }
        if protein_mode:
            variants, error = substituted_proteins(r)
            if error:
                skipped.append(f"SAAP {r['id']} ({r['mtp_seq']}): {error}")
                continue
            for pos, seq in variants:
                vfields = {**fields, "position": pos,
                           "variant": f"{r['bp_seq'][r['sub_index']]}{pos}{r['mtp_seq'][r['sub_index']]}"}
                if len(variants) > 1:       # repeated peptide: one entry per candidate site
                    vfields["mid"] = f"{fields['mid']}-p{pos}"
                entries.append((render(header_template, vfields, PROTEIN_HEADER), seq))
        else:
            entries.append((render(header_template, fields, DEFAULT_HEADER), r["mtp_seq"]))
            # Several SAAPs can share a base peptide; duplicate entries break protein inference
            if include_base_peptides and r["bp_seq"] not in seen_base:
                seen_base.add(r["bp_seq"])
                entries.append((render(base_header_template, fields, BASE_HEADER), r["bp_seq"]))

    # The SAAPs are appended to the reference proteome
    if reference_fasta:
        entries = parse_fasta(reference_fasta) + entries

    def wrap(seq):
        return "\n".join(seq[i:i + line_width] for i in range(0, len(seq), line_width)) if line_width > 0 else seq

    out = [line for header, seq in entries for line in (header, wrap(seq))]
    if include_decoys:
        out += [line for header, seq in entries for line in (">rev_" + header[1:], wrap(seq[::-1]))]
    return "\n".join(out) + ("\n" if out else "")
