# Utility functions 

from __future__ import annotations 
from typing import Iterator
import re 

def iter_find(haystack: str, needle: str) -> Iterator[int]:
    # Find all 0-based indices of needle in haystack 
    # Return starting indices of each match 
    if not needle:
        return
    i = haystack.find(needle)
    while i >= 0:
        yield i 
        i = haystack.find(needle, i+1)

# Database formatting functions 
def normalize_dataset(name: str | None) -> str | None:
    # Normalize dataset name formatting 
    if name is None:
        return None
    cleaned = str(name).strip()
    if not cleaned:
        return None 
    return cleaned[0].upper() + cleaned[1:]

def normalize_species(name: str | None) -> str | None:
    # Normalize species name formatting 
    if name is None:
        return None
    cleaned = str(name).strip()
    if not cleaned:
        return None
    lowered = cleaned.lower()
    return lowered[0].upper() + lowered[1:]

# Find immunoglobulins
_IG_GENE = re.compile(
    r"^(IG[HKL][VDJ]\d[\w-]*|IGHG[1-4P]?|IGHG2[ABC]|IGHA[12]?|IGHM|IGHD|IGHE|IGKC|IGLC\d*|IGLL\d|JCHAIN|IGJ)$",
    re.IGNORECASE)
_IG_DESCRIPTION = re.compile(r"^(Immunoglobulin (heavy|kappa|lambda|J)\b|Ig (gamma|kappa|lambda|mu|alpha)\b)", re.IGNORECASE)

def is_immunoglobulin(gene: str | None, description: str | None = None) -> bool:
    genes = [g.strip() for g in (gene or "").replace(",", ";").split(";") if g.strip()]
    return any(_IG_GENE.match(g) for g in genes) or bool(_IG_DESCRIPTION.match((description or "").strip()))