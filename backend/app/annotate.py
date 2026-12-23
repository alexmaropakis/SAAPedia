"""
Annotation for SAAP records keyed off UniProt accession and amino acid position

1. Cross reference Enzembl gene (ENSG), transcript (ENST), protein IDs (ENSP), protein description, length
2. Position is 1-based index of substituted residue within full protein, 
    found by locating bp_seq in canonical sequence and adding offset of substituted residue

Dyer, S. C., Austine-Orimoloye, O., Azov, A. G., Barba, M., Barnes, I.,
    Barrera-Enriquez, V. P., Becker, A., Bennett, R., Beracochea, M., Berry,
    A., Bhai, J., Bhurji, S. K., Boddu, S., Branco Lins, P. R., Brooks, L.,
    Ramaraju, S. B., Campbell, L. I., Martinez, M. C., Charkhchi, M., . . .
    Yates, A. D. (2025). Ensembl 2025. Nucleic Acids Research, 53(D1),
    D948–D957. https://doi.org/10.1093/nar/gkae1071

The UniProt Consortium. (2025). UniProt: The Universal Protein Knowledgebase in
    2025. Nucleic Acids Research, 53(D1), D609–D617.
    https://doi.org/10.1093/nar/gkae1010

"""

from __future__ import annotations
import re
import time
from collections import Counter
from dataclasses import dataclass, field
from typing import Iterable, Optional
from sqlalchemy import and_, or_, select
from sqlalchemy.orm import Session
from .models import SAAP
from .util import iter_find 

# Retrieval standards
UNIPROT = "https://rest.uniprot.org/uniprotkb"
UNIPROT_FIELDS = "accession,id,protein_name,gene_names,length,sequence,xref_ensembl"
BATCH_SIZE = 100   # accessions per UniProt search query
TIMEOUT = 30       # seconds per HTTP request
PAUSE = 0.2        # delay between batches

# Does a SAAP need annotation or not upon import?
NEEDS_ANNOTATION = and_(
    or_(SAAP.ensembl_gene.is_(None),
        SAAP.position_in_protein.is_(None),
        SAAP.protein_sequence.is_(None),
        SAAP.source_accession.is_(None),
        SAAP.source_accession == "",
        SAAP.aa_sub.is_(None),
        SAAP.aa_sub == ""),
    or_(SAAP.annotation_source.is_(None),
        SAAP.annotation_source == "",
        SAAP.annotation_source.in_(("peptide-match", "reference-match", "fragpipe-razor")),
        SAAP.annotation_source.like("%-error")),
)

# "V to P" / "V->P" / "V/P" / "V2P" -> ("V", "P")
_SUB_SPLIT = re.compile(r"\s*(?:to|->|>|/|→|2)\s*", re.IGNORECASE)
_ENS_RE = re.compile(r"^ENS[A-Z]*[GTP]\d+", re.IGNORECASE)

# Data containers 
@dataclass
class ProteinRecord:
    # UniProt entry subsets 
    accession: str
    description: Optional[str] = None
    gene: Optional[str] = None
    sequence: Optional[str] = None
    length: Optional[int] = None
    ensembl_gene: Optional[str] = None
    ensembl_transcript: Optional[str] = None
    ensembl_protein: Optional[str] = None

@dataclass
class AnnotationResult:
    requested: int = 0
    resolved: int = 0            # got a UniProt record back
    positioned: int = 0          # base peptide located -> position computed
    unmatched_peptide: int = 0   # record found, but bp_seq not in the sequence
    not_found: int = 0           # accession returned nothing
    failed: int = 0              # network/parse error
    resolved_by_gene: int = 0    # had no accession; found via gene symbol
    no_identifier: int = 0       # neither accession nor gene -> unresolvable
    resolved_by_peptide: int = 0 # identifiers copied from a known base peptide
    resolved_by_sequence: int = 0 # protein found by searching the peptide sequence
    resolved_by_reference: int = 0  # base peptide located in the local reference proteome
    species_corrected: int = 0   # annotation re-resolved into the right species
    aas_filled: int = 0          # AAS string derived from the peptide pair
    merged_duplicates: int = 0   # empty shells folded into an existing SAAP
    curation: dict = field(default_factory=dict)  # rows removed by curate.prune
    gnomad: dict = field(default_factory=dict)    # gnomad.check_all summary
    unmatched_examples: list[str] = field(default_factory=list)
    errors: list[str] = field(default_factory=list)

    def as_dict(self) -> dict:
        d = self.__dict__.copy()
        d["errors"] = self.errors[:10]  # cap: this goes to the UI
        d["unmatched_examples"] = self.unmatched_examples[:10]
        return d

def parse_substitution(aa_sub: str | None) -> tuple[Optional[str], Optional[str]]:
    # "V to P" / "V->P" / "V/P" / "V2P" -> ("V", "P")
    # Parse a substitution string into its "from" and "to" components
    if not aa_sub:
        return (None, None)
    parts = [p.strip().upper() for p in _SUB_SPLIT.split(aa_sub.strip()) if p.strip()]
    if len(parts) == 2 and all(len(p) == 1 and p.isalpha() for p in parts):
        return (parts[0], parts[1])
    return (None, None)

def substitution_offset(bp_seq: str | None, mtp_seq: str | None) -> Optional[int]:
    # Return the 0-based index of the substituted residue in the base peptide sequence, 
    # if exactly one mismatch exists between the two sequences
    if not bp_seq or not mtp_seq or len(bp_seq) != len(mtp_seq):
        return None
    diffs = [i for i, (a, b) in enumerate(zip(bp_seq, mtp_seq)) if a != b]
    return diffs[0] if len(diffs) == 1 else None

def locate_base_peptide(protein_seq: str | None, bp_seq: str | None) -> list[int]:
    # Return 1-based indices of all occurrences of bp_seq in protein_seq
    # If no matches, try replacing I with L in both sequences and search again
    if not protein_seq or not bp_seq:
        return []
    prot = protein_seq.upper()
    pep = bp_seq.upper()
    hits = [i + 1 for i in iter_find(prot, pep)]

    if hits:
        return hits

    return [i + 1 for i in iter_find(prot.replace("I", "L"), pep.replace("I", "L"))]

