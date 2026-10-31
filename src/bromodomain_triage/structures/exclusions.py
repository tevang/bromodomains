"""Additive exclusion engine (design decision 5).

Crystallisation additives, cryoprotectants, PEG polymer families, buffer
components, inorganic ions and cofactors are excluded by a maintained,
versioned class list PLUS a heavy-atom floor that catches unlisted junk.
Exclusion is a recorded flag, never a silent filter (design decision 2):
:func:`exclusion_reason` returns the reason string recorded on the mined
record — ``list:<CCD>`` for the class lists, ``cofactor:<CCD>`` for the
cofactor class (excluded regardless of size), or ``heavy_atom_floor:<n>``
(with ``n`` the observed heavy-atom count) for unlisted sub-floor ligands.
The floor applies ONLY to ligands not in the class lists, so an unlisted
3-atom junk molecule is still caught while a listed 100-atom cofactor is
excluded by its class reason (design decision 5).

The lists are module constants; ``ADDITIVE_LIST_VERSION`` is bumped on
every list change so exclusions are reviewable diffs (design decision 5).
"""

from __future__ import annotations

import re

#: Version of the additive-exclusion class lists; bump on every change.
#: v2 (review round 1): redox/transfer agents DTT/TCE/BME/TFA added;
#: PEG pattern extended to the ``[0-9]{1,2}PG`` family (e.g. 1PG).
ADDITIVE_LIST_VERSION = 2

#: Heavy-atom floor applied to ligands NOT in the class lists (design
#: decision 5): unlisted ligands with fewer heavy atoms are excluded as
#: unassignable junk (solvent molecules, fragments of broken modelling).
HEAVY_ATOM_FLOOR = 5

#: Monoatomic ions and small inorganic salts used as precipitants or ionic
#: strength components. CCD codes, canonical upper-case form.
IONS = frozenset(
    {
        "NA", "CL", "K", "LI", "RB", "CS", "MG", "CA", "SR", "BA", "MN",
        "FE", "FE2", "CO", "NI", "CU", "CU1", "ZN", "CD", "HG", "PB", "AL",
        "AG", "AU", "AU3", "PT", "OS", "IR", "MO", "W", "V", "YB", "SM",
        "EU", "GD", "TB", "CR", "SE", "F", "BR", "IOD", "NO3", "SO4",
        "PO4", "CO3", "NH4", "NCO", "AZI", "CYN", "SCN", "P6G",
    }
)

#: Biological buffers and common solution additives (salts/organic acids).
BUFFERS = frozenset(
    {
        "EPE",  # HEPES
        "MES",  "TRS",  "PIP",  "MOP",  "TCN",  "BCN",  "CHS",  "CPS",
        "CAC",  "CIT",  "ACT",  "FMT",  "OXC",  "TLA",  "MLI",  "SIN",
        "BCT",  "TCL",  "IMD",  "ACY",  "EDT",  "EGT",
        "TFA",  # trifluoroacetate counter-ion (review round 1)
    }
)

#: Redox agents and thiol/cryo additives used in crystallisation buffers
#: (review round 1: DTT observed retained with kac_asn=true in deposited
#: entries — a crystallisation reagent, never pocket evidence).
REDOX = frozenset(
    {
        "DTT",  # dithiothreitol
        "TCE",  # TCEP
        "BME",  # beta-mercaptoethanol
        "DTE",  # dithioerythritol (DTT stereoisomer)
    }
)

#: Cryoprotectants and small organic additives (glycerol, glycols, DMSO,
#: MPD, sugars/precipitant organics).
CRYOPROTECTANTS = frozenset(
    {
        "GOL",  # glycerol
        "EDO",  # ethylene glycol
        "DMS",  # DMSO
        "PDO",  "MPD",  "BDO",  "DIO",  "PEG",  "PGE",  "PG4",  "PG0",
        "1PE",  "2PE",  "3PE",  "PEE",  "P33",  "PG5",  "P4G",  "PAG",
        "P6U",  "12P",  "PE3",  "PE4",  "PE5",  "PE7",  "PE8",  "15P",
        "2PN",  "SRT",  "SUC",  "GLC",  "FRU",  "GAL",  "XLS",  "MLA",
        "IMO",  "TRE",  "DHE",  "B3P",
        "PEO",  # PEG-continuum generic
        "XP4",
    }
)

#: Detergents and lipids used in membrane-protein work.
DETERGENTS = frozenset(
    {
        "BOG",  "DDM",  "DM",  "OG",  "NG",  "LDA",  "C8E",  "FOS",
        "DXC",  "LMV",  "LMP",  "LMT",  "LPP",  "CY5",  "CH8",  "CHT",
        "B35",  "B3F",  "DET",  "GEN",  "UMQ",  "P6J",
    }
)

#: Cofactors / obligate ligands — excluded by class reason regardless of
#: size (design decision 5): they are not fragment evidence.
COFACTORS = frozenset(
    {
        "ADP",  "ATP",  "AMP",  "ANP",  "ACP",  "GDP",  "GTP",  "GNP",
        "ADN",  "NAD",  "NAI",  "NAP",  "NDP",  "FAD",  "FMN",  "PLP",
        "PMP",  "SAM",  "SAH",  "5AM",  "MTH",  "COA",  "ACO",  "FDC",
        "HEM",  "HEC",  "HEA",  "HAS",  "THB",  "TPP",  "BCL",  "BCB",
        "PQN",  "F43",  "COB",
    }
)

#: Pattern family for PEG polymer variants not enumerated above — the
#: ``(P)EG(n)`` continuum (e.g. PE1-U, PG1-PG9, 1PG-style ids share the
#: P/G/E digit pattern; review round 1 added ``[0-9]{1,2}PG`` after 1PG
#: was retained in 6Z8P). Applied as a LAST class resort before the floor.
_PEG_PATTERN = re.compile(
    r"^(PEG|PEG\d+|PG\d+|PGE|P[0-9]{1,2}G|PE\d+P?|[0-9]{1,2}PE|[0-9]{1,2}PG|PGM)$"
)

#: All non-cofactor list classes; membership is excluded with reason
#: ``list:<CCD>`` (design decision 5 / spec "Additive exclusion").
LIST_CLASSES: dict[str, frozenset[str]] = {
    "ion": IONS,
    "buffer": BUFFERS,
    "cryoprotectant": CRYOPROTECTANTS,
    "detergent": DETERGENTS,
    "redox": REDOX,
}


def exclusion_reason(comp_id: str, heavy_atom_count: int) -> tuple[str, str] | None:
    """Return ``(reason, klass)`` when the ligand is excluded, else None.

    ``reason`` is the exact token recorded on the mined record:
    ``list:<CCD>`` for the ion/buffer/cryoprotectant/detergent classes and
    the PEG pattern family, ``cofactor:<CCD>`` for cofactors (regardless of
    size, per design decision 5), or ``heavy_atom_floor:<n>`` (``n`` = the
    observed heavy-atom count) for unlisted ligands below
    :data:`HEAVY_ATOM_FLOOR`. Everything else is retained (None).
    """
    ccd = (comp_id or "").strip().upper()
    if not ccd:
        return ("heavy_atom_floor:0", "heavy_atom_floor")
    if ccd in COFACTORS:
        return (f"cofactor:{ccd}", "cofactor")
    for klass, members in LIST_CLASSES.items():
        if ccd in members:
            return (f"list:{ccd}", klass)
    if _PEG_PATTERN.match(ccd):
        return (f"list:{ccd}", "peg_family")
    if heavy_atom_count < HEAVY_ATOM_FLOOR:
        return (f"heavy_atom_floor:{heavy_atom_count}", "heavy_atom_floor")
    return None
