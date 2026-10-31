"""Affinity math: KD free energy and ligand efficiency (design decision 4).

Ligand efficiency is computed at ingest from the measured KD as
|DeltaG| / heavy-atom count, with the constants fixed at module level so
the spec's reference anchor is testable exactly:

    DeltaG = R T ln KD   (KD in molar units)
    LE     = |DeltaG| / HA
    sigma(LE) = R T (sigma_KD / KD) / HA      (analytical propagation)

Reference anchor (spec scenario, fragment 11D6): KD 1.138 +/- 0.124 mM,
14 heavy atoms, T = 298.15 K gives DeltaG = -4.017 kcal/mol and
LE = 0.287 +/- 0.005 kcal/mol/HA.
"""

from __future__ import annotations

import math

#: Gas constant in kcal/mol/K (design decision 4; tested against the anchor).
R_KCAL_PER_MOL_K = 1.9872e-3

#: Reference temperature for the screen's affinity calculations (K).
LE_TEMPERATURE_K = 298.15

#: Canonical provenance token recording the LE derivation basis.
LE_BASIS_TOKEN = "le_basis=|dG|/HA"

#: Canonical units of a ligand-efficiency ledger row.
LE_UNITS = "kcal/mol/HA"


def delta_g_kcal_per_mol(kd_mm: float) -> float:
    """Standard binding free energy of a KD given in millimolar."""
    if not math.isfinite(kd_mm) or kd_mm <= 0:
        raise ValueError(f"kd_mm must be a positive finite number, got {kd_mm!r}")
    return R_KCAL_PER_MOL_K * LE_TEMPERATURE_K * math.log(kd_mm * 1e-3)


def ligand_efficiency(
    kd_mm: float,
    heavy_atom_count: int,
    kd_uncertainty_mm: float | None = None,
) -> tuple[float, float | None]:
    """Ligand efficiency |DeltaG|/HA and its propagated uncertainty.

    Returns ``(le, sigma_le)`` in kcal/mol/HA; ``sigma_le`` is ``None``
    when no KD uncertainty was measured (the LE value itself never needs
    the uncertainty). Fails loudly on a non-positive KD or heavy-atom
    count — a silent non-number must never reach the ledger.
    """
    if isinstance(heavy_atom_count, bool) or int(heavy_atom_count) != heavy_atom_count or heavy_atom_count < 1:
        raise ValueError(
            f"heavy_atom_count must be a positive integer, got {heavy_atom_count!r}"
        )
    if kd_uncertainty_mm is not None and (
        not math.isfinite(kd_uncertainty_mm) or kd_uncertainty_mm < 0
    ):
        raise ValueError(
            f"kd_uncertainty_mm must be a finite number >= 0, got {kd_uncertainty_mm!r}"
        )
    delta_g = delta_g_kcal_per_mol(kd_mm)
    le = abs(delta_g) / heavy_atom_count
    sigma_le = None
    if kd_uncertainty_mm is not None:
        # d|DG|/dKD = RT/KD, so sigma_LE = RT * (sigma_KD / KD) / HA.
        sigma_le = (
            R_KCAL_PER_MOL_K
            * LE_TEMPERATURE_K
            * (kd_uncertainty_mm / kd_mm)
            / heavy_atom_count
        )
    return le, sigma_le
