"""
Digest-aware cleavage site prediction for substitution 

Derives if aas_at_peptide_terminus or missed_cleavage from:
* full protein sequence
* substituted residue location 
* which protease(s) generated peptide 

Substituted is "at cleavage site" for given enzyme when 
the residue at that position is one the enzyme cuts on & 
neighboring residue does not block the cut 
(e.g. trypsin does not cut before proline)

"""

import re 
from __future__ import annotations 
from .annotate import parse_substitution
from typing import Optional 

""" 
Enzyme rules for cleavage site prediction

Side:
* "C" = enzyme cuts C-termianl to 'cut' residue (bond between it and next residue)
* "N" = enzyme cuts N-terminal to 'cut' residue (bond between previous residue and it)

"Cut" = residues that the enzyme cuts on

"Block" = residues on fair side of bond prevent cut
"""
ENZYME_RULES: dict[str, dict] = {
    "trypsin":      {"side": "C", "cut": set("KR"),   "block": set("P")},
    "lysc":         {"side": "C", "cut": set("K"),    "block": set()},
    "lysn":         {"side": "N", "cut": set("K"),    "block": set()},
    "argc":         {"side": "C", "cut": set("R"),    "block": set()},
    "chymotrypsin": {"side": "C", "cut": set("FYWL"), "block": set("P")},
    "gluc":         {"side": "C", "cut": set("E"),    "block": set()},
    "aspn":         {"side": "N", "cut": set("D"),    "block": set()},
}

# Formatting cases 
def digest_names(digest: str | None) -> list[str]:
    # Split digest string into list of digest names, handling delimiters and whitespace
    return [d.strip() for d in re.split(r"[/,+&;]", digest or "") if d.strip()]

def _normalize_digest(digest: str | None) -> Optional[str]:
    # Normalize digest string by removing non-alphanumeric characters and converting to lowercase
    if not digest:
        return None
    key = "".join(ch for ch in digest.lower() if ch.isalnum())
    return key or None 

# Cleavage site prediction logic
def _cuts_here(protein_seq: str, idx0: int, residue: str, rule: dict) -> bool:
    # Determine if the enzyme cuts at the given position in the protein sequence based on the enzyme rule
    if residue not in rule["cut"]: # residue is not a cut site for this enzyme
        return False 
    if rule["side"] == "C": # enzyme cuts C-terminal to the residue
        neighbor = protein_seq[idx0 + 1] if idx0 + 1 < len(protein_seq) else None # get the next residue if it exists
    else: # enzyme cuts N-terminal to the residue
        neighbor = protein_seq[idx0 - 1] if idx0 - 1 >= 0 else None # get the previous residue if it exists
    return not (neighbor and neighbor in rule["block"]) # return True if neighbor is not blocking the cut, False otherwise

def is_cleavage_position(
        protein_seq: str | None,
        position_in_protein: int | None,
        digest: str | None,
        ref_aa: str | None,
        sub_aa: str | None,
) -> Optional[bool]:
    """
    Determine if the given position in the protein sequence is a cleavage site for the specified enzyme digest.
    """
    # Normalize the digest name and retrieve the corresponding enzyme rule
    rule = ENZYME_RULES.get(_normalize_digest(digest))

    # Check for valid inputs and determine if the position is a cleavage site based on the enzyme rule
    if rule is None or not protein_seq or not position_in_protein:
        return None 
    
    # Convert 1-based position to 0-based index for string access
    idx0 = position_in_protein - 1
    if not (0 <= idx0 < len(protein_seq)): # Check if index is within bounds of the protein sequence
        return None
    ref_aa = (ref_aa or protein_seq[idx0]).upper() # Use the reference amino acid at the position if not provided
    hits_as_ref = _cuts_here(protein_seq, idx0, ref_aa, rule) # Check if the reference amino acid is a cleavage site
    hits_as_sub = bool(sub_aa) and _cuts_here(protein_seq, idx0, sub_aa.upper(), rule) # Check if the substituted amino acid is a cleavage site
    return hits_as_ref or hits_as_sub # Return True if either the reference or substituted amino acid is a cleavage site, False otherwise

def is_cleavage_position_any(
    protein_seq: str | None,
    position_in_protein: int | None,
    digests_csv: str | None,
    aa_sub: str | None,
) -> Optional[bool]:
    # Determine if the given position in the protein sequence is a cleavage site for any of the specified enzyme digests.

    if not digests_csv: # If no digests are provided, return None as we cannot determine cleavage without enzyme information
        return None
    
    # Parse the amino acid substitution to get the reference and substituted amino acids
    ref_aa, sub_aa = parse_substitution(aa_sub)
    evaluated = False # Flag to track if any digest was evaluated

    # Iterate through each digest name and check if the position is a cleavage site for that digest
    for digest in digest_names(digests_csv):
        result = is_cleavage_position(protein_seq, position_in_protein, digest, ref_aa, sub_aa) # Check if the position is a cleavage site for the current digest
        if result is None:
            continue
        evaluated = True
        if result:
            return True
    return False if evaluated else None # Return False if at least one digest was evaluated and none were cleavage sites, otherwise return None if no digests were evaluated