"""Conserved acetyl-lysine-binding asparagine detector (design decision 6).

The conserved KAc asparagine of a bromodomain is the Asn immediately
preceded by a Tyr (YN dipeptide) in the BC loop, which on the seeded
canonical bromodomains lies between ~0.39 and ~0.78 of the domain
sequence (observed on the seeded domains: fungal CaBdf1 BD1 0.402,
CaBdf1 BD2 0.393; ATAD2 Asn at 85/115 = 0.739 → UniProt N1064; BET
family at 0.766-0.774). The rule window ``KAC_ASN_WINDOW`` — the middle
fraction of the domain by sequence position as stated in design decision
6 — is widened by ``KAC_ASN_TOLERANCE`` so the canonical BET-family Asn
at 0.774 is covered (the bounds and this motivation are the documented
rule bounds; window 0.35-0.75, tolerance 0.05, effective 0.30-0.80 — the
lower bound sits between the fungal Asn at ~0.39-0.40 and the non-BC-loop
YN dipeptides actually observed in the seeded domains at 0.277 and below
(BRDT BD2 Q58F21:267-378 second YN at 0.277; S. cerevisiae Bdf1 BD2
P35817:312-423 sole YN at 0.232; CaBdf1 BD2 Q5A4W8:383-494 decoys at
0.214/0.232; PBRM1 BD1 Q86U86:41-153 sole YN at 0.133 — all reproducible
from data/targets/targets_seed.json), so specificity is preserved).

Detection is anchored on the spec scenario: 5R4Z GWA contacts nine domain
residues including Asn1064 — the anchor is a NORMATIVE acceptance test and
any live-data contradiction halts the miner rather than silently editing
this rule (design decision 6). All other detections carry
``kac_asn_basis="heuristic"``; detection failures (no YN dipeptide in the
tolerance-widened window, e.g. TRIM/PHIP/BRWD atypical pockets, or an
ambiguous residue set) contribute a per-target failure count to the miner
report and leave ``kac_asn_position``/``contacts_kac_asn`` null on the
affected records — never guessed (design risk section).
"""

from __future__ import annotations

#: Core window: the Asn's fractional position ((i+2)/len over the domain
#: sequence) must lie inside it — the middle fraction of the domain by
#: sequence position (design decision 6). Lower bound 0.35: just below
#: the seeded fungal CaBdf1 YN asparagines (0.393-0.402) yet above every
#: NON-BC-loop YN dipeptide observed in the seeded domains (BRDT BD2
#: Q58F21:267-378 second YN at 0.277, S. cerevisiae Bdf1 BD2
#: P35817:312-423 at 0.232, CaBdf1 BD2 Q5A4W8:383-494 at 0.214/0.232;
#: bounds inclusive). Upper bound 0.75 covers the ATAD2 anchor Asn
#: (0.739) inside the core window.
KAC_ASN_WINDOW = (0.35, 0.75)

#: Explicit tolerance widening the window (design decision 6): covers the
#: canonical BET-family Asn observed at 0.766-0.774 at first build
#: (effective window 0.30-0.80, inclusive). Every seeded-domain YN below
#: the bound sits at 0.277 or lower (BRDT BD2), and PBRM1 BD4's second YN
#: at 0.839 stays above the upper bound, keeping those detections
#: unambiguous.
KAC_ASN_TOLERANCE = 0.05

#: ``kac_asn_basis`` recorded when the detector assigns a position
#: (design decision 6: non-anchor detections are heuristic).
KAC_ASN_BASIS_HEURISTIC = "heuristic"

#: Basis recorded when detection fails (position/contacts left null).
KAC_ASN_BASIS_UNDETECTED = "yn_window_undetected"
KAC_ASN_BASIS_AMBIGUOUS = "yn_window_ambiguous"


def locate_kac_asn(domain_sequence: str) -> tuple[int | None, str]:
    """Locate the conserved KAc Asn in a seeded domain sequence.

    Returns ``(index, basis)`` where ``index`` is the 0-based position of
    the Asn in ``domain_sequence`` (the UniProt position is
    ``domain.start + index``) or None when detection fails, and ``basis``
    is one of the module basis constants.

    Rule (module docstring): YN dipeptides whose Asn fractional position
    lies in ``KAC_ASN_WINDOW`` widened by ``KAC_ASN_TOLERANCE``; exactly
    one candidate assigns the position. Multiple candidates are the
    documented ambiguous failure mode (the candidate closest to the
    window's centre is NOT picked silently — atypical pockets must be
    reviewable, design decision 6); none is the documented undetected
    failure mode.
    """
    n = len(domain_sequence)
    lo = KAC_ASN_WINDOW[0] - KAC_ASN_TOLERANCE
    hi = KAC_ASN_WINDOW[1] + KAC_ASN_TOLERANCE
    hits = [
        i + 1
        for i in range(n - 1)
        if domain_sequence[i : i + 2] == "YN" and lo <= (i + 2) / n <= hi
    ]
    if not hits:
        return (None, KAC_ASN_BASIS_UNDETECTED)
    if len(hits) > 1:
        return (None, KAC_ASN_BASIS_AMBIGUOUS)
    return (hits[0], KAC_ASN_BASIS_HEURISTIC)
