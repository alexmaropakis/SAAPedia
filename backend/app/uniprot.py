"""UniProt entry for a protein page: organism, function, subcellular location and
sequence features, fetched from the UniProt REST API once and cached in
backend/.cache/uniprot/.

Feature track mapping as in SAAPedia v1. Natural variants are left out for now.

Reference: The UniProt Consortium (2023). UniProt: the Universal Protein
    Knowledgebase in 2023. Nucleic Acids Research, 51(D1), D523-D531.
    https://doi.org/10.1093/nar/gkac1052
"""

import json
import urllib.error
from pathlib import Path

from .util import fetch_url

CACHE = Path(__file__).resolve().parent.parent / ".cache" / "uniprot"
URL = "https://rest.uniprot.org/uniprotkb/{}.json"
VERSION = 1   # bump to rebuild cached entries after changing what is kept

# UniProt feature type -> protein map track. Types not listed are dropped.
FEATURE_TRACKS = {
    "Domain": "domain", "Repeat": "domain", "Zinc finger": "domain",
    "Region": "region", "Motif": "region", "Coiled coil": "region", "Compositional bias": "region",
    "Signal": "topology", "Transit peptide": "topology", "Propeptide": "topology",
    "Topological domain": "topology", "Transmembrane": "topology", "Intramembrane": "topology",
    "Modified residue": "ptm", "Glycosylation": "ptm", "Lipidation": "ptm",
    "Cross-link": "ptm", "Disulfide bond": "ptm",
    "Active site": "site", "Binding site": "site", "Site": "site",
}


class UniProtError(Exception):
    """UniProt could not be reached or answered with an error."""


def _features(entry):
    out = []
    for f in entry.get("features") or []:
        track = FEATURE_TRACKS.get(f.get("type"))
        loc = f.get("location") or {}
        start, end = (loc.get("start") or {}).get("value"), (loc.get("end") or {}).get("value")
        if not track or start is None or end is None:
            continue
        description = f.get("description") or (f.get("ligand") or {}).get("name") or ""
        base = {"type": f["type"], "track": track, "description": description}
        if f["type"] == "Disulfide bond":          # two bonded residues, not a span
            out += [{**base, "start": p, "end": p} for p in sorted({start, end})]
        else:
            out.append({**base, "start": start, "end": end})
    return out


def _parse(entry):
    comments = entry.get("comments") or []
    texts = lambda kind: [t["value"] for c in comments if c.get("commentType") == kind for t in c.get("texts", [])]
    locations = [l["location"]["value"] for c in comments if c.get("commentType") == "SUBCELLULAR LOCATION"
                 for l in c.get("subcellularLocations", []) if l.get("location")]
    return {
        "v": VERSION,
        "available": True,
        "reviewed": "Swiss-Prot" in (entry.get("entryType") or ""),
        "organism": (entry.get("organism") or {}).get("scientificName"),
        "sequence": (entry.get("sequence") or {}).get("value"),
        "function": texts("FUNCTION"),
        "locations": list(dict.fromkeys(locations)),
        "features": _features(entry),
    }


def entry(accession):
    """Parsed UniProt entry, or {"available": False} if UniProt has none."""
    cached = CACHE / f"{accession}.json"
    if cached.exists():
        data = json.loads(cached.read_text())
        if data.get("v") == VERSION:
            return data
    try:
        data = _parse(json.loads(fetch_url(URL.format(accession), Accept="application/json")))
    except urllib.error.HTTPError as exc:
        if exc.code not in (400, 404):
            raise UniProtError(f"HTTP {exc.code}") from exc
        data = {"v": VERSION, "available": False}
    except (urllib.error.URLError, TimeoutError, ValueError) as exc:
        raise UniProtError(str(exc)) from exc
    CACHE.mkdir(parents=True, exist_ok=True)
    cached.write_text(json.dumps(data, separators=(",", ":")))
    return data
