"""Build backend/saap.db from the Tsour et al. sheet.

Peptides come ONLY from the Tsour et al. sheet: every row from a dataset in
DATASET_CATEGORIES becomes an
`observation`, and each unique (SAAP, BP, AAS) becomes one `saap` row whose
counts and evidence summaries are computed from those observations alone.
Functional annotations, and per-sample RAAS for the Tsour datasets (from
Tsour et al. Supplementary Data 3-5), are copied from the SAAPedia v1
database by (SAAP, BP, AAS); peptides not found there keep empty columns.
Each tumor sample's TMT set comes from Tsour et al. Supplementary Data 4.

For maintainers only: backend/saap.db is committed to the repository, so
users never run this. Rerun it after changing the source data, then commit
the new database.

Usage (defaults point at the v1 project folder next to this one):
    python3 scripts/build_database.py \
        --tsour ../SAAPedia/utility/tsour_et_al.csv \
        --v1-db ../SAAPedia/backend/saap.db \
        --tmt-sets ../SAAPedia/utility/tsour_2026/Supplementary_Data_4.SAAP_reporter_quant.xlsx
"""

import argparse
import csv
import sqlite3
from collections import defaultdict
from pathlib import Path

import openpyxl

ROOT = Path(__file__).resolve().parent.parent

TSOUR_DOI = "https://www.nature.com/articles/s41586-026-10678-2"
DATASET_CATEGORIES = {
    "Tumor": ["BRCA", "CCRCC", "LSCC", "LUAD", "PDAC", "UCEC"],
    "Healthy tissue": ["Healthy"],
}
# The primary-cell datasets (Bcells, Hepatocytes, Monocytes, NKcells) are left
# out: the sheet reports no PEP, positional probability or acquisition for them.

# Annotation columns copied from the v1 `saap` table
V1_COLUMNS = [
    "protein_accession", "protein_description", "protein_length", "protein_sequence",
    "positions_all", "peptide_start", "peptide_starts_all", "n_positions",
    "ensembl_gene", "ensembl_transcript", "ensembl_protein", "annotation_source",
    "gnomad_status", "gnomad_af", "am_pathogenicity", "am_class", "esm1b_llr",
    "rasp_ddg", "disordered",
]
SAMPLE_COLUMNS = ["sample", "group", "tissue", "species", "digest", "raas", "raas_method",
                  "saap_pep", "positional_probability"]

SCHEMA = """
CREATE TABLE dataset_info (
    id       INTEGER PRIMARY KEY,
    name     TEXT NOT NULL UNIQUE,
    category TEXT,
    doi      TEXT
);

CREATE TABLE saap (
    id                         INTEGER PRIMARY KEY,
    mtp_seq                    TEXT NOT NULL,   -- substituted peptide (SAAP)
    bp_seq                     TEXT NOT NULL,   -- base peptide
    aa_sub                     TEXT NOT NULL,   -- e.g. "S to N"
    aa_from                    TEXT,            -- e.g. "S"
    aa_to                      TEXT,            -- e.g. "N"
    sub_index                  INTEGER,         -- 0-based substituted position in the peptide
    source_gene                TEXT,
    ref_proteins               TEXT,
    source_accession           TEXT,
    position_in_protein        INTEGER,
    missed_cleavage            INTEGER,
    aas_at_peptide_terminus    INTEGER,
    aas_terminus               TEXT,            -- "N" or "C" when aas_at_peptide_terminus
    -- summaries of this SAAP's observations
    datasets                   TEXT,            -- ";"-separated
    acquisition                TEXT,            -- "DDA", "DIA" or "DDA;DIA"
    n_datasets                 INTEGER,
    n_samples                  INTEGER,         -- distinct (dataset, TMT/Tissue)
    n_observations             INTEGER,
    best_pep                   REAL,
    max_positional_probability REAL,
    max_evidence_fragments     INTEGER,
    raas_median                REAL,            -- median per-sample RAAS
    -- annotations from SAAPedia v1
    protein_accession          TEXT,
    protein_description        TEXT,
    protein_length             INTEGER,
    protein_sequence           TEXT,
    positions_all              TEXT,            -- ","-separated candidate sites
    peptide_start              INTEGER,
    peptide_starts_all         TEXT,
    n_positions                INTEGER,
    ensembl_gene               TEXT,
    ensembl_transcript         TEXT,
    ensembl_protein            TEXT,
    annotation_source          TEXT,
    gnomad_status              TEXT,
    gnomad_af                  REAL,
    am_pathogenicity           REAL,
    am_class                   TEXT,
    esm1b_llr                  REAL,
    rasp_ddg                   REAL,
    disordered                 INTEGER,
    UNIQUE (mtp_seq, bp_seq, aa_sub)
);

CREATE TABLE observation (
    id                     INTEGER PRIMARY KEY,
    saap_id                INTEGER NOT NULL REFERENCES saap (id),
    dataset                TEXT NOT NULL,
    tmt_tissue             TEXT,
    digest                 TEXT,
    species                TEXT,
    acquisition_type       TEXT,
    saap_pep               REAL,
    positional_probability REAL,
    n_evidence_fragments   INTEGER
);

-- Per-sample quantification; RAAS = log10(SAAP / base peptide abundance)
CREATE TABLE sample (
    id                     INTEGER PRIMARY KEY,
    saap_id                INTEGER NOT NULL REFERENCES saap (id),
    dataset                TEXT NOT NULL,
    sample                 TEXT NOT NULL,
    tmt_set                TEXT,            -- TMT set of a reporter-quantified sample
    acquisition_type       TEXT,            -- DDA or DIA, from the sample's dataset
    "group"                TEXT,
    tissue                 TEXT,
    species                TEXT,
    digest                 TEXT,
    raas                   REAL,
    raas_method            TEXT,
    saap_pep               REAL,
    positional_probability REAL
);

CREATE INDEX ix_sample_saap_id ON sample (saap_id);
CREATE INDEX ix_observation_saap_id ON observation (saap_id);
CREATE INDEX ix_observation_dataset ON observation (dataset);
CREATE INDEX ix_saap_source_gene ON saap (source_gene);
CREATE INDEX ix_saap_n_samples ON saap (n_samples);
"""


def number(value, kind=float):
    return kind(value) if value not in ("", None) else None


def yes_no(values):
    """1 if any row says YES, 0 if rows say only NO, None if all blank."""
    values = {v for v in values if v}
    if "YES" in values:
        return 1
    return 0 if values else None


def load_tsour(path, datasets):
    groups = defaultdict(list)
    with open(path, newline="") as f:
        for row in csv.DictReader(f):
            if row["Dataset"] not in datasets:
                continue
            groups[(row["SAAP"], row["BP"], row["AAS"])].append(row)
    return groups


def dataset_acquisition(groups):
    """{dataset: DDA or DIA}; each dataset in the sheet uses a single acquisition type."""
    types = defaultdict(set)
    for rows in groups.values():
        for r in rows:
            if r["Data Acquisition Type"]:
                types[r["Dataset"]].add(r["Data Acquisition Type"])
    mixed = [d for d, t in types.items() if len(t) > 1]
    if mixed:
        raise SystemExit(f"Datasets with more than one acquisition type: {mixed}")
    return {d: t.pop() for d, t in types.items()}


def load_tmt_sets(path):
    """{(dataset, sample): TMT set} from Supplementary Data 4 (each sample is in one set)."""
    sheet = openpyxl.load_workbook(path, read_only=True)["Sheet1"]
    rows = sheet.iter_rows(values_only=True)
    header = next(rows)
    dataset, sample, tmt_set = (header.index(c) for c in ("Dataset", "Sample name", "TMT set"))
    return {(r[dataset], r[sample]): r[tmt_set] for r in rows}


def load_v1(path, datasets):
    """(annotations, samples) keyed by (SAAP, BP, AAS); samples only for `datasets`."""
    v1 = sqlite3.connect(path)
    v1.row_factory = sqlite3.Row
    cols = ", ".join(V1_COLUMNS)
    rows = v1.execute(f"SELECT id, mtp_seq, bp_seq, aa_sub, {cols} FROM saap").fetchall()
    annotations = {(r["mtp_seq"], r["bp_seq"], r["aa_sub"]): dict(r) for r in rows}
    key_by_id = {r["id"]: (r["mtp_seq"], r["bp_seq"], r["aa_sub"]) for r in rows}

    samples = defaultdict(list)
    marks = ", ".join("?" for _ in datasets)
    sample_cols = ", ".join(f'"{c}"' for c in SAMPLE_COLUMNS)
    for r in v1.execute(f"SELECT saap_id, dataset, {sample_cols} FROM sample "
                        f"WHERE dataset IN ({marks}) ORDER BY dataset, sample", datasets):
        samples[key_by_id[r["saap_id"]]].append(dict(r))
    v1.close()
    return annotations, samples


def median(values):
    values = sorted(values)
    n = len(values)
    if not n:
        return None
    return values[n // 2] if n % 2 else (values[n // 2 - 1] + values[n // 2]) / 2


def terminus(saap, sub_index):
    """'N' or 'C' if the substitution is within two residues of that peptide end.

    This reproduces the sheet's AAS_at_peptide_terminus flag exactly wherever the
    sheet gives one, and fills it in where the sheet leaves it blank.
    """
    if sub_index <= 1:
        return "N"
    if len(saap) - 1 - sub_index <= 1:
        return "C"
    return None


def saap_row(key, rows, annotation, samples):
    saap, bp, aas = key
    first = rows[0]
    aa_from, aa_to = aas.split(" to ")
    peps = [number(r["PEP"]) for r in rows if r["PEP"]]
    probs = [number(r["Positional Probability"]) for r in rows if r["Positional Probability"]]
    frags = [number(r["N Evidence Fragments"], int) for r in rows if r["N Evidence Fragments"]]
    datasets = sorted({r["Dataset"] for r in rows})
    acquisition = sorted({r["Data Acquisition Type"] for r in rows if r["Data Acquisition Type"]})
    sub_index = next(i for i, (a, b) in enumerate(zip(saap, bp)) if a != b)
    end = terminus(saap, sub_index)
    return {
        "mtp_seq": saap,
        "bp_seq": bp,
        "aa_sub": aas,
        "aa_from": aa_from,
        "aa_to": aa_to,
        "sub_index": sub_index,
        "source_gene": first["Genes"] or None,
        "ref_proteins": first["RefProteins"] or None,
        "source_accession": first["UniProt"] or None,
        "position_in_protein": number(first["Position in protein"], int),
        "missed_cleavage": yes_no(r["missed_cleavage"] for r in rows),
        "aas_at_peptide_terminus": int(end is not None),
        "aas_terminus": end,
        "datasets": ";".join(datasets),
        "acquisition": ";".join(acquisition) or None,
        "n_datasets": len(datasets),
        "n_samples": len({(r["Dataset"], r["TMT/Tissue"]) for r in rows}),
        "n_observations": len(rows),
        "best_pep": min(peps) if peps else None,
        "max_positional_probability": max(probs) if probs else None,
        "max_evidence_fragments": max(frags) if frags else None,
        "raas_median": median([s["raas"] for s in samples if s["raas"] is not None]),
        **{col: annotation.get(col) for col in V1_COLUMNS},
    }


def observation_row(saap_id, r):
    return {
        "saap_id": saap_id,
        "dataset": r["Dataset"],
        "tmt_tissue": r["TMT/Tissue"] or None,
        "digest": r["Digest"] or None,
        "species": r["Species"].capitalize() or None,     # "homo sapiens" -> "Homo sapiens"
        "acquisition_type": r["Data Acquisition Type"] or None,
        "saap_pep": number(r["PEP"]),
        "positional_probability": number(r["Positional Probability"]),
        "n_evidence_fragments": number(r["N Evidence Fragments"], int),
    }


def insert(db, table, row):
    cols = ", ".join(f'"{c}"' for c in row)
    marks = ", ".join("?" for _ in row)
    return db.execute(f"INSERT INTO {table} ({cols}) VALUES ({marks})", list(row.values())).lastrowid


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--tsour", type=Path, default=ROOT.parent / "SAAPedia/utility/tsour_et_al.csv")
    parser.add_argument("--v1-db", type=Path, default=ROOT.parent / "SAAPedia/backend/saap.db")
    parser.add_argument("--tmt-sets", type=Path, default=ROOT.parent /
                        "SAAPedia/utility/tsour_2026/Supplementary_Data_4.SAAP_reporter_quant.xlsx")
    parser.add_argument("--out", type=Path, default=ROOT / "backend/saap.db")
    args = parser.parse_args()

    datasets = [name for names in DATASET_CATEGORIES.values() for name in names]
    groups = load_tsour(args.tsour, datasets)
    annotations, samples = load_v1(args.v1_db, datasets)
    tmt_sets = load_tmt_sets(args.tmt_sets)
    acquisition = dataset_acquisition(groups)

    args.out.unlink(missing_ok=True)
    db = sqlite3.connect(args.out)
    db.executescript(SCHEMA)
    n_annotated = 0
    with db:
        for category, names in DATASET_CATEGORIES.items():
            for name in names:
                insert(db, "dataset_info", {"name": name, "category": category, "doi": TSOUR_DOI})
        for key, rows in sorted(groups.items()):
            n_annotated += key in annotations
            saap_samples = samples.get(key, [])
            saap_id = insert(db, "saap", saap_row(key, rows, annotations.get(key, {}), saap_samples))
            for r in rows:
                insert(db, "observation", observation_row(saap_id, r))
            for sample in saap_samples:
                del sample["saap_id"]
                sample["tmt_set"] = tmt_sets.get((sample["dataset"], sample["sample"]))
                sample["acquisition_type"] = acquisition.get(sample["dataset"])
                insert(db, "sample", {"saap_id": saap_id, **sample})

    n_saap = db.execute("SELECT COUNT(*) FROM saap").fetchone()[0]
    n_obs = db.execute("SELECT COUNT(*) FROM observation").fetchone()[0]
    n_samples, n_tmt = db.execute("SELECT COUNT(*), COUNT(tmt_set) FROM sample").fetchone()
    db.close()
    print(f"Wrote {args.out}: {n_saap} SAAPs ({n_annotated} with v1 annotations), "
          f"{n_obs} observations, {n_samples} sample rows ({n_tmt} with a TMT set)")


if __name__ == "__main__":
    main()
