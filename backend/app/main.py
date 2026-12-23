"""SAAPedia server: the REST API under /api, and the web pages from gui/.

Start it with ./run.sh, or from the backend folder:  uvicorn app.main:app
Interactive API docs are then at http://127.0.0.1:8000/docs
"""

import csv
import io
import json
import os
import re
import sqlite3
import urllib.error
import urllib.request
from contextlib import closing
from pathlib import Path
from typing import Annotated, Literal

from fastapi import FastAPI, File, Form, HTTPException, Query, UploadFile
from fastapi.responses import Response
from fastapi.staticfiles import StaticFiles
from pydantic import BaseModel, Field, ValidationError

from . import export as exporter

BACKEND = Path(__file__).resolve().parent.parent
DB_PATH = Path(os.environ.get("SAAP_DB_PATH", BACKEND / "saap.db"))
GUI = BACKEND.parent / "gui"
STRUCTURE_CACHE = BACKEND / ".cache" / "alphafold"
UNIPROT_ACCESSION = re.compile(r"[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2}")

if not DB_PATH.exists():
    raise RuntimeError(f"{DB_PATH} not found. Build it with: python3 scripts/build_database.py")

BOOLEAN_COLUMNS = {"missed_cleavage", "aas_at_peptide_terminus", "disordered"}
BOOLEAN_FILTERS = {"missed_cleavage", "disordered"}
SORTABLE = {
    "mtp_seq", "bp_seq", "aa_sub", "source_gene", "ref_proteins", "source_accession",
    "position_in_protein", "n_datasets", "n_samples", "n_observations", "best_pep",
    "max_positional_probability", "max_evidence_fragments", "am_pathogenicity",
    "esm1b_llr", "rasp_ddg", "gnomad_af",
}

app = FastAPI(title="SAAPedia API", description="Amino acid substitutions from alternate RNA decoding.")


def connect():
    db = sqlite3.connect(f"file:{DB_PATH}?mode=ro", uri=True)
    db.row_factory = sqlite3.Row
    return db


def to_dict(row):
    """Database row -> JSON-friendly dict (lists and booleans instead of strings and 0/1)."""
    d = dict(row)
    if "datasets" in d:
        d["datasets"] = d["datasets"].split(";") if d["datasets"] else []
    for col in BOOLEAN_COLUMNS & d.keys():
        if d[col] is not None:
            d[col] = bool(d[col])
    return d


# ---------------------------------------------------------------------
# Filters shared by listing and export
# ---------------------------------------------------------------------
class Filters(BaseModel):
    q: str = Field("", description="Text in the peptide, base peptide, gene, protein or accession")
    dataset: list[str] = Field([], description="Observed in any of these datasets")
    dataset_only: bool = Field(False, description="Observed in no datasets other than `dataset`")
    min_datasets: int | None = Field(None, ge=1)
    aa_from: str | None = Field(None, description='Original residue, e.g. "S" or "I/L"')
    aa_to: str | None = Field(None, description="Substituted residue")
    max_pep: float | None = Field(None, ge=0, description="Best PEP at most")
    min_pos_prob: float | None = Field(None, ge=0, le=1, description="Best positional probability at least")
    acquisition: Literal["DDA", "DIA", "both"] | None = Field(None, description="Observed only by DDA, only by DIA, or by both")
    missed_cleavage: bool | None = None
    terminus: Literal["N", "C", "none"] | None = Field(None, description="Substitution within two residues of the N or C terminus")
    am_class: Literal["LPath", "Amb", "LBen"] | None = None
    gnomad_status: Literal["present", "absent", "unmapped"] | None = None
    disordered: bool | None = None


class ListParams(Filters):
    sort: str = "n_samples"
    order: Literal["asc", "desc"] = "desc"
    page: int = Field(1, ge=1)
    page_size: int = Field(50, ge=1, le=1000)


def where_clause(f: Filters):
    """Filters -> (SQL WHERE text, parameters)."""
    parts, args = [], []
    if f.q.strip():
        pattern = "%" + f.q.strip().replace("\\", "\\\\").replace("%", "\\%").replace("_", "\\_") + "%"
        fields = ["mtp_seq", "bp_seq", "source_gene", "ref_proteins", "source_accession"]
        parts.append("(" + " OR ".join(f"{c} LIKE ? ESCAPE '\\'" for c in fields) + ")")
        args += [pattern] * len(fields)
    if f.dataset:
        marks = ", ".join("?" for _ in f.dataset)
        parts.append(f"id IN (SELECT saap_id FROM observation WHERE dataset IN ({marks}))")
        args += f.dataset
        if f.dataset_only:
            parts.append(f"id NOT IN (SELECT saap_id FROM observation WHERE dataset NOT IN ({marks}))")
            args += f.dataset
    if f.acquisition:
        parts.append("acquisition = ?")
        args.append({"DDA": "DDA", "DIA": "DIA", "both": "DDA;DIA"}[f.acquisition])
    if f.terminus:
        parts.append("aas_terminus IS NULL" if f.terminus == "none" else "aas_terminus = ?")
        args += [] if f.terminus == "none" else [f.terminus]
    for col in ("aa_from", "aa_to", "am_class", "gnomad_status"):
        if getattr(f, col) is not None:
            parts.append(f"{col} = ?")
            args.append(getattr(f, col))
    for col in BOOLEAN_FILTERS:
        if getattr(f, col) is not None:
            parts.append(f"{col} = ?")
            args.append(int(getattr(f, col)))
    for sql, value in [("n_datasets >= ?", f.min_datasets),
                       ("best_pep <= ?", f.max_pep),
                       ("max_positional_probability >= ?", f.min_pos_prob)]:
        if value is not None:
            parts.append(sql)
            args.append(value)
    return ("WHERE " + " AND ".join(parts)) if parts else "", args


def order_clause(sort: str, order: str):
    if sort not in SORTABLE:
        raise HTTPException(400, f"Cannot sort by {sort!r}")
    # Empty values last, then a stable tie-break on id
    return f"ORDER BY ({sort} IS NULL), {sort} {order.upper()}, id"


# ---------------------------------------------------------------------
# Endpoints
# ---------------------------------------------------------------------
@app.get("/api/saaps", summary="List SAAPs (filtered, sorted, paged)")
def list_saaps(params: Annotated[ListParams, Query()]):
    where, args = where_clause(params)
    with closing(connect()) as db:
        total = db.execute(f"SELECT COUNT(*) FROM saap {where}", args).fetchone()[0]
        rows = db.execute(
            f"SELECT * FROM saap {where} {order_clause(params.sort, params.order)} LIMIT ? OFFSET ?",
            [*args, params.page_size, (params.page - 1) * params.page_size],
        ).fetchall()
    return {"total": total, "page": params.page, "page_size": params.page_size,
            "items": [to_dict(r) for r in rows]}


def tmt_order(column):
    """ORDER BY terms: dataset, then TMT set by number (S2 before S11), then tissue name."""
    return (f"dataset, CASE WHEN {column} GLOB 'S[0-9]*' THEN CAST(SUBSTR({column}, 2) AS INTEGER) END, "
            f"{column}")


@app.get("/api/saaps/{saap_id}", summary="One SAAP with its observations and per-sample quantification")
def get_saap(saap_id: int):
    with closing(connect()) as db:
        row = db.execute("SELECT * FROM saap WHERE id = ?", [saap_id]).fetchone()
        if row is None:
            raise HTTPException(404, "SAAP not found")
        observations = db.execute(
            f"SELECT * FROM observation WHERE saap_id = ? ORDER BY {tmt_order('tmt_tissue')}", [saap_id]).fetchall()
        samples = db.execute(
            f"SELECT * FROM sample WHERE saap_id = ? ORDER BY {tmt_order('tmt_set')}, sample", [saap_id]).fetchall()
    return {**to_dict(row), "observations": [dict(o) for o in observations],
            "samples": [dict(x) for x in samples]}


@app.get("/api/saaps/{saap_id}/samples.csv", summary="Per-sample quantification of one SAAP as CSV")
def saap_samples_csv(saap_id: int):
    columns = ["dataset", "sample", "tmt_set", "acquisition_type", "group", "tissue", "species", "digest", "raas", "raas_method",
               "saap_pep", "positional_probability"]
    with closing(connect()) as db:
        quoted = ", ".join(f'"{c}"' for c in columns)      # "group" is an SQL keyword
        rows = db.execute(f"SELECT {quoted} FROM sample WHERE saap_id = ? ORDER BY {tmt_order('tmt_set')}, sample",
                          [saap_id]).fetchall()
    return csv_response([(c, c) for c in columns], [dict(r) for r in rows], f"saap_{saap_id}_samples.csv")


@app.get("/api/facets", summary="Values available for filtering")
def facets():
    with closing(connect()) as db:
        datasets = db.execute("""
            SELECT d.name, d.category, d.doi, COUNT(DISTINCT o.saap_id) AS n_saaps
            FROM dataset_info d LEFT JOIN observation o ON o.dataset = d.name
            GROUP BY d.id ORDER BY d.id""").fetchall()
        aa_from = [r[0] for r in db.execute("SELECT DISTINCT aa_from FROM saap ORDER BY aa_from")]
        aa_to = [r[0] for r in db.execute("SELECT DISTINCT aa_to FROM saap ORDER BY aa_to")]
        total = db.execute("SELECT COUNT(*) FROM saap").fetchone()[0]
    return {"total": total, "datasets": [dict(d) for d in datasets], "aa_from": aa_from, "aa_to": aa_to}


class ExportRequest(BaseModel):
    ids: list[int] | None = Field(None, description="Export these SAAPs; otherwise everything matching filters")
    filters: Filters = Filters()
    sort: str = "n_samples"
    order: Literal["asc", "desc"] = "desc"


class FastaRequest(ExportRequest):
    entry_mode: Literal["peptide", "protein"] = "peptide"
    base_peptides: bool = False
    decoys: bool = False
    header_template: str | None = None
    base_header_template: str | None = None
    line_width: int = 60


def rows_for_export(request: ExportRequest):
    """The SAAPs an export covers, with their observations' digests and species joined in."""
    if request.ids:
        where, args = f"WHERE id IN ({', '.join('?' for _ in request.ids)})", request.ids
    else:
        where, args = where_clause(request.filters)
    with closing(connect()) as db:
        rows = [to_dict(r) for r in db.execute(
            f"SELECT * FROM saap {where} {order_clause(request.sort, request.order)}", args)]
        joined = {r[0]: r[1:] for r in db.execute("""
            SELECT saap_id, GROUP_CONCAT(DISTINCT digest), GROUP_CONCAT(DISTINCT species)
            FROM observation GROUP BY saap_id""")}
    for r in rows:
        digests, species = joined.get(r["id"], (None, None))
        r.update(digests=digests, species=species)
    if not rows:
        raise HTTPException(400, "Nothing to export.")
    return rows


def csv_response(columns, rows, filename):
    buffer = io.StringIO()
    writer = csv.writer(buffer, lineterminator="\n")
    writer.writerow(header for _, header in columns)
    for r in rows:
        writer.writerow(";".join(v) if isinstance(v, list) else ("" if v is None else v)
                        for v in (r.get(key) for key, _ in columns))
    return Response(buffer.getvalue(), media_type="text/csv",
                    headers={"Content-Disposition": f'attachment; filename="{filename}"'})


@app.post("/api/export/csv", summary="Download SAAPs as CSV")
def export_csv(request: ExportRequest):
    rows = rows_for_export(request)
    return csv_response(exporter.CSV_COLUMNS, rows, f"saap_export_{len(rows)}.csv")


@app.post("/api/export/pairs", summary="Download SAAP-base peptide pairs as CSV")
def export_pairs(request: ExportRequest):
    rows = [exporter.pair_row(r) for r in rows_for_export(request)]
    return csv_response(exporter.PAIR_COLUMNS, rows, f"saap_bp_pairs_{len(rows)}.csv")


@app.post("/api/export/fasta", summary="Download SAAPs as UniProt-style FASTA")
def export_fasta(payload: str = Form(..., description="FastaRequest as JSON"),
                 reference: UploadFile | None = File(None, description="Optional proteome FASTA to append")):
    try:
        request = FastaRequest(**json.loads(payload))
    except (json.JSONDecodeError, ValidationError) as exc:
        raise HTTPException(400, f"Bad export request: {exc}") from exc
    rows = rows_for_export(request)
    reference_text = reference.file.read().decode("utf-8", errors="replace") if reference and reference.filename else None

    # One filtered dataset labels every header; otherwise each SAAP gets its own datasets
    datasets = request.filters.dataset
    skipped: list[str] = []
    fasta = exporter.generate_fasta(
        rows, token=datasets[0] if len(datasets) == 1 else "",
        entry_mode=request.entry_mode, include_base_peptides=request.base_peptides,
        include_decoys=request.decoys, reference_fasta=reference_text,
        header_template=request.header_template, base_header_template=request.base_header_template,
        line_width=request.line_width, skipped=skipped)
    if not fasta.strip():
        raise HTTPException(400, "No SAAP could be written." + (f" Example: {skipped[0]}" if skipped else ""))

    protein_mode = request.entry_mode == "protein"
    filename = (f"saap_{'proteins' if protein_mode else 'peptides'}_{len(rows)}"
                f"{'_bp' if request.base_peptides and not protein_mode else ''}"
                f"{'_ref' if reference_text else ''}{'_decoys' if request.decoys else ''}.fasta")
    return Response(fasta, media_type="text/x-fasta",
                    headers={"Content-Disposition": f'attachment; filename="{filename}"',
                             "X-SAAP-Skipped": str(len(skipped))})


@app.get("/api/export/header-templates", summary="Default FASTA header templates")
def header_templates():
    return {"peptide": exporter.DEFAULT_HEADER, "protein": exporter.PROTEIN_HEADER, "base": exporter.BASE_HEADER}


@app.get("/api/structure/{accession}", summary="AlphaFold model (PDB text) for a UniProt accession")
def structure(accession: str):
    """Downloaded from the AlphaFold database on first request, then served from backend/.cache."""
    if not UNIPROT_ACCESSION.fullmatch(accession):
        raise HTTPException(400, "Not a UniProt accession")
    cached = STRUCTURE_CACHE / f"{accession}.pdb"
    if not cached.exists():
        try:
            def fetch(url):
                request = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 (compatible; SAAPedia)"})
                with urllib.request.urlopen(request, timeout=30) as response:
                    return response.read()
            prediction = json.loads(fetch(f"https://alphafold.ebi.ac.uk/api/prediction/{accession}"))[0]
            pdb = fetch(prediction["pdbUrl"])
        except urllib.error.HTTPError as exc:
            raise HTTPException(404 if exc.code == 404 else 502, "No AlphaFold model available") from exc
        except (urllib.error.URLError, TimeoutError, KeyError, IndexError, ValueError) as exc:
            raise HTTPException(502, "Could not reach the AlphaFold database") from exc
        STRUCTURE_CACHE.mkdir(parents=True, exist_ok=True)
        cached.write_bytes(pdb)
    return Response(cached.read_bytes(), media_type="text/plain")


# Web pages (mounted last so /api routes take priority)
class GuiFiles(StaticFiles):
    """Serves gui/, asking browsers to recheck files so edits show on reload."""

    async def get_response(self, path, scope):
        response = await super().get_response(path, scope)
        response.headers["Cache-Control"] = "no-cache"
        return response


app.mount("/", GuiFiles(directory=GUI, html=True), name="gui")
