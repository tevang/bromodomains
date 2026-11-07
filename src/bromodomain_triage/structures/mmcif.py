"""mmCIF parsing and the gemmi-based contact engine (design decisions 1, 4).

gemmi is the mmCIF substrate (design decision 1). Parsing works directly
on the mmCIF category tables — deterministic label/auth numbering without
relying on gemmi's chain grouping — via :mod:`gemmi.cif` only; no
structure refinement, no symmetry expansion.

What is extracted per entry:

- polymer chains (``_entity.type = 'polymer'``) with per-residue heavy
  atom coordinates on ``label_asym_id``/``label_seq_id`` plus the auth
  chain id used in provenance (``<pdb_id>/<ccd>/<chain>``, decision 10);
- non-polymer ligand instances (``_entity.type = 'non-polymer'``; waters
  are entity type ``'water'`` and are NEVER ligand instances), keyed by
  ``(label_asym_id, auth_asym_id, auth_seq_id)`` with heavy-atom
  coordinates, the instance's CCD id and its non-polymer entity id;
- the ``_struct_ref_seq`` UniProt alignment segments per chain
  (``seq_align`` ↔ ``db_align``, step +1 only; segments carrying insertion
  codes flag the chain unmapped — numbering edge cases are recorded, never
  guessed, design risk section / decision 4);
- the verbatim ``_struct.title`` for campaign derivation (decision 7).

Only the FIRST model (``pdbx_PDB_model_num``) is used; for polymer
residues only the primary (unset / ``A`` / ``1``) alt id is kept, while a
ligand instance with NO primary-alt atoms at all keeps exactly one of its
own alternate conformer sets (the sorted-first non-empty alt id — never a
union of mutually exclusive conformers, review round 3 H3), so each
instance still yields one record (decision 2).

Contact engine: per ligand instance, heavy-atom distances to every polymer
chain residue; a residue contacts the ligand when the minimum heavy-atom
distance is <= :data:`CONTACT_CUTOFF_A` (4.5 Å, spec). Contact residues
are reported in UniProt numbering via the struct_ref_seq segments
(decision 4); unmapped residues stay out of the UniProt set.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import gemmi

from .errors import StructureMiningError

#: Heavy-atom contact cutoff (spec: "contacting domain residues within
#: 4.5 Å").
CONTACT_CUTOFF_A = 4.5

#: ``_entity.type`` of non-polymer ligand instances (waters use 'water').
NON_POLYMER_TYPE = "non-polymer"


class MmcifParseError(StructureMiningError):
    """An mmCIF document could not be parsed as expected."""


@dataclass(frozen=True)
class RefSeqSegment:
    """One ``_struct_ref_seq`` alignment row (step +1 only).

    ``label_begin``/``label_end`` are ``label_seq_id`` bounds;
    ``db_begin``/``db_end`` the UniProt bounds (``uniprot = label -
    label_begin + db_begin``). ``has_insertion`` flags segments carrying
    ins codes; such chains are left unmapped, never guessed.
    """

    strand_id: str  # pdbx_strand_id the segment was recorded under (auth chain id)
    label_begin: int
    label_end: int
    db_begin: int
    db_end: int
    accession: str
    has_insertion: bool


@dataclass(frozen=True)
class AtomRecord:
    """One selected heavy atom, retaining its deposited name and altloc.

    ``atom_name`` uses auth naming when supplied and label naming otherwise.
    The original coordinate tuples remain available on chains and ligands so
    existing contact calculations are byte-for-byte compatible.
    """

    atom_name: str
    xyz: tuple[float, float, float]
    alt_id: str = ""
    b_factor: float | None = None


@dataclass(frozen=True)
class LigandInstance:
    """One non-polymer instance in the first model of the entry."""

    label_asym: str
    auth_asym: str
    auth_seq: str
    comp_id: str
    entity_id: str
    atoms: tuple[tuple[float, float, float], ...]  # heavy atoms only
    atom_records: tuple[AtomRecord, ...] = ()

    @property
    def heavy_atom_count(self) -> int:
        return len(self.atoms)

    @property
    def instance_id(self) -> str:
        """Stable per-entry instance identifier ``<label_asym>/<comp>``."""
        return f"{self.label_asym}/{self.comp_id}"


@dataclass
class PolymerChain:
    """One polymer chain of the first model; residues keyed by label_seq."""

    label_asym: str
    auth_asym: str
    entity_id: str
    residues: dict[int, tuple[str, list[tuple[float, float, float]]]] = field(
        default_factory=dict
    )  # label_seq -> (comp_id, heavy atoms)
    #: The same selected atoms with names/altlocs, keyed identically.
    residue_atom_records: dict[int, list[AtomRecord]] = field(default_factory=dict)

    def named_atoms(self, label_seq: int) -> tuple[AtomRecord, ...]:
        """Selected heavy atoms of one residue in deposition order."""
        return tuple(self.residue_atom_records.get(label_seq, ()))


@dataclass
class ParsedEntry:
    """The mined mmCIF model: chains, ligands, UniProt segments, title.

    ``ref_seq_segments`` is keyed by ``label_asym_id`` — resolved at parse
    time from the ``pdbx_strand_id`` (AUTH chain id) used by
    ``_struct_ref_seq`` rows: deposits are free to use either id space for
    the strand (e.g. several XChem/FragLite depositions have
    ``label_asym`` A,B,C,D with ``pdbx_strand_id`` A,B,D,E), so each
    chain's segments are those recorded under its ``auth_asym_id``,
    falling back to its own ``label_asym_id``.
    """

    pdb_id: str
    title: str
    chains: dict[str, PolymerChain] = field(default_factory=dict)  # by label_asym
    ligands: list[LigandInstance] = field(default_factory=list)
    ref_seq_segments: dict[str, list[RefSeqSegment]] = field(default_factory=dict)


def _cell(row: list[str | None], idx: dict[str, int], key: str) -> str:
    if key not in idx:
        return ""
    value = row[idx[key]]
    return "" if value in (None, "?", ".") else str(value)


def _int_or_none(value: str) -> int | None:
    try:
        return int(value)
    except (TypeError, ValueError):
        return None


def parse_mmcif(pdb_id: str, text: str) -> ParsedEntry:
    """Parse one entry's mmCIF text into a :class:`ParsedEntry`."""
    try:
        block = gemmi.cif.read_string(text).sole_block()
    except Exception as exc:  # gemmi raises ValueError on bad cif
        raise MmcifParseError(f"{pdb_id}: mmCIF parse failed: {exc}") from exc

    title = ""
    struct_table = block.find_mmcif_category("_struct.")
    if len(struct_table):
        stags = {t.split(".")[1]: i for i, t in enumerate(struct_table.tags)}
        title = _cell(struct_table[0], stags, "title").replace("\n", " ")

    # Entity types: id -> type ('polymer' / 'non-polymer' / 'water' / ...)
#    UniProt alignment segments are recorded under ``pdbx_strand_id``
#    (auth chain id); they are resolved onto label_asym ids once chains
#    are known (see ParsedEntry).
    entity_types: dict[str, str] = {}
    entity_table = block.find_mmcif_category("_entity.")
    if len(entity_table):
        etags = {t.split(".")[1]: i for i, t in enumerate(entity_table.tags)}
        for row in entity_table:
            entity_types[_cell(row, etags, "id")] = _cell(row, etags, "type")

    # UniProt alignment segments per AUTH strand (pdbx_strand_id);
    # resolved onto label_asym ids at the end of this function.
    segments_by_strand: dict[str, list[RefSeqSegment]] = {}
    seg_table = block.find_mmcif_category("_struct_ref_seq.")
    if len(seg_table):
        gtags = {t.split(".")[1]: i for i, t in enumerate(seg_table.tags)}
        for row in seg_table:
            strand = _cell(row, gtags, "pdbx_strand_id")
            label_begin = _int_or_none(
                _cell(row, gtags, "pdbx_seq_align_beg") or _cell(row, gtags, "seq_align_beg")
            )
            label_end = _int_or_none(
                _cell(row, gtags, "pdbx_seq_align_end") or _cell(row, gtags, "seq_align_end")
            )
            db_begin = _int_or_none(_cell(row, gtags, "db_align_beg"))
            db_end = _int_or_none(_cell(row, gtags, "db_align_end"))
            accession = _cell(row, gtags, "pdbx_db_accession")
            has_insertion = any(
                _cell(row, gtags, key)
                for key in (
                    "pdbx_seq_align_beg_ins_code",
                    "pdbx_seq_align_end_ins_code",
                    "pdbx_db_align_beg_ins_code",
                    "pdbx_db_align_end_ins_code",
                )
            )
            if not strand or None in (label_begin, label_end, db_begin, db_end):
                continue
            segments_by_strand.setdefault(strand, []).append(
                RefSeqSegment(
                    strand_id=strand,
                    label_begin=int(label_begin),
                    label_end=int(label_end),
                    db_begin=int(db_begin),
                    db_end=int(db_end),
                    accession=accession,
                    has_insertion=has_insertion,
                )
            )

    # Atom table: split first-model heavy atoms into chains and ligands.
    atom_table = block.find_mmcif_category("_atom_site.")
    if not len(atom_table):
        raise MmcifParseError(f"{pdb_id}: no atom_site category in mmCIF")
    tags = {t.split(".")[1]: i for i, t in enumerate(atom_table.tags)}
    chains: dict[str, PolymerChain] = {}
    # Ligand atoms per instance, bucketed by conformer: ``""`` collects
    # the primary alt (unset/A/1), every other key is one alternate
    # conformer id. The alt-loc filter is applied PER INSTANCE: an
    # instance fully modelled in alternate conformers (no primary atoms
    # at all) keeps exactly ONE of its alt sets — the sorted-first
    # non-empty alt id — so the instance still yields exactly one record
    # (decision 2) but never a non-physical UNION of mutually exclusive
    # conformers (review round 3, H3).
    ligand_atoms: dict[
        tuple[str, str, str, str, str],
        dict[str, list[AtomRecord]],
    ] = {}
    for row in atom_table:
        model_num = _cell(row, tags, "pdbx_PDB_model_num")
        if model_num and model_num != "1":
            continue
        alt = _cell(row, tags, "label_alt_id")
        if _cell(row, tags, "type_symbol").upper() == "H":
            continue  # heavy-atom contacts only
        try:
            xyz = (
                float(_cell(row, tags, "Cartn_x")),
                float(_cell(row, tags, "Cartn_y")),
                float(_cell(row, tags, "Cartn_z")),
            )
        except ValueError:
            continue
        entity_id = _cell(row, tags, "label_entity_id")
        label_asym = _cell(row, tags, "label_asym_id")
        primary = alt in ("", "A", "1")
        b_factor_text = _cell(row, tags, "B_iso_or_equiv")
        try:
            b_factor = float(b_factor_text) if b_factor_text else None
        except ValueError:
            b_factor = None
        atom_record = AtomRecord(
            atom_name=(
                _cell(row, tags, "auth_atom_id")
                or _cell(row, tags, "label_atom_id")
            ),
            xyz=xyz,
            alt_id=alt,
            b_factor=b_factor,
        )
        if not atom_record.atom_name:
            raise MmcifParseError(f"{pdb_id}: atom_site row has no atom name")
        if entity_types.get(entity_id) == "polymer":
            if not primary:
                continue  # primary conformer only for polymer chains
            chain = chains.setdefault(
                label_asym,
                PolymerChain(
                    label_asym=label_asym,
                    auth_asym=_cell(row, tags, "auth_asym_id"),
                    entity_id=entity_id,
                ),
            )
            seq = _int_or_none(_cell(row, tags, "label_seq_id"))
            if seq is None:
                continue
            slot = chain.residues.setdefault(
                seq, (_cell(row, tags, "label_comp_id"), [])
            )
            slot[1].append(xyz)
            chain.residue_atom_records.setdefault(seq, []).append(atom_record)
        elif entity_types.get(entity_id) == NON_POLYMER_TYPE:
            key = (
                label_asym,
                _cell(row, tags, "auth_asym_id"),
                _cell(row, tags, "auth_seq_id") or "?",
                _cell(row, tags, "label_comp_id"),
                entity_id,
            )
            bucket = ligand_atoms.setdefault(key, {})
            bucket.setdefault("" if primary else alt, []).append(atom_record)
        # waters (entity type 'water') and branched entities are not ligands

    def _instance_atoms(
        buckets: dict[str, list[AtomRecord]],
    ) -> tuple[AtomRecord, ...]:
        """One conformer per ligand instance (H3): the primary alt when
        present, otherwise the sorted-first non-empty alternate id —
        deterministic, and never a union of exclusive conformers."""
        if buckets.get(""):
            return tuple(buckets[""])
        for alt_id in sorted(k for k in buckets if k):
            if buckets[alt_id]:
                return tuple(buckets[alt_id])
        return ()

    ligands: list[LigandInstance] = []
    for (label_asym, auth_asym, auth_seq, comp, entity_id), buckets in sorted(
        ligand_atoms.items()
    ):
        # No primary-alt atoms → ONE of the instance's own alt sets (fully
        # alt-modelled instances are still one record).
        atom_records = _instance_atoms(buckets)
        ligands.append(
            LigandInstance(
                label_asym=label_asym,
                auth_asym=auth_asym,
                auth_seq=auth_seq,
                comp_id=comp,
                entity_id=entity_id,
                atoms=tuple(atom.xyz for atom in atom_records),
                atom_records=atom_records,
            )
        )

    # Resolve segments from their recorded AUTH strand id onto the chain
    # label ids used everywhere below (contacts/provenance). A chain's
    # segments are those keyed by its auth strand; entries whose strand id
    # already IS the label id fall back to that key.
    segments: dict[str, list[RefSeqSegment]] = {}
    for label_asym, chain in chains.items():
        chain_segments = segments_by_strand.get(chain.auth_asym)
        if chain_segments is None:
            chain_segments = segments_by_strand.get(label_asym)
        if chain_segments:
            segments[label_asym] = chain_segments

    return ParsedEntry(
        pdb_id=pdb_id.upper(),
        title=title.strip(),
        chains=chains,
        ligands=ligands,
        ref_seq_segments=segments,
    )


@dataclass(frozen=True)
class ChainContact:
    """UniProt-mapped contact result of one ligand against one chain."""

    label_asym: str
    auth_asym: str
    accession: str | None  # None when the chain has no UniProt alignment
    mapped: bool  # False: no segments or insertion-coded segments
    contacts_label: tuple[int, ...]  # contacted label_seq positions
    contacts_uniprot: dict[int, int]  # label_seq -> UniProt position (mapped only)


def compute_chain_contacts(
    entry: ParsedEntry,
    ligand: LigandInstance,
    chain: PolymerChain,
    *,
    cutoff: float = CONTACT_CUTOFF_A,
) -> ChainContact:
    """Heavy-atom contacts of ``ligand`` against one polymer ``chain``.

    A residue contacts the ligand when any heavy-atom pair is within the
    4.5 Å cutoff (decision: contact engine). Contacted residues are mapped
    through the chain's struct_ref_seq segments (step +1); residues outside
    the segments stay unmapped and are absent from ``contacts_uniprot`` —
    never guessed (design risk section).
    """
    cutoff2 = cutoff * cutoff
    contacts_label: list[int] = []
    for seq, (_comp, atoms) in chain.residues.items():
        if any(
            (x1 - x2) ** 2 + (y1 - y2) ** 2 + (z1 - z2) ** 2 <= cutoff2
            for (x1, y1, z1) in ligand.atoms
            for (x2, y2, z2) in atoms
        ):
            contacts_label.append(seq)
    contacts_label.sort()

    segments = entry.ref_seq_segments.get(chain.label_asym, [])
    mapped = bool(segments) and not any(seg.has_insertion for seg in segments)
    accession = segments[0].accession if segments else None
    contacts_uniprot: dict[int, int] = {}
    if mapped:
        for seq in contacts_label:
            for seg in segments:
                if seg.label_begin <= seq <= seg.label_end:
                    contacts_uniprot[seq] = seg.db_begin + (seq - seg.label_begin)
                    break
    return ChainContact(
        label_asym=chain.label_asym,
        auth_asym=chain.auth_asym,
        accession=accession,
        mapped=mapped,
        contacts_label=tuple(contacts_label),
        contacts_uniprot=contacts_uniprot,
    )
