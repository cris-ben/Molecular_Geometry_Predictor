"""VSEPR prediction engine separated from UI and visualization layers.

This module resolves user queries against the curated chemistry database,
derives structured VSEPR predictions (AXE notation, electron-domain geometry,
molecular geometry, bond angles, and chemical rationale), and safely rejects
unsupported or ambiguous molecular formulas.
"""

from __future__ import annotations

from dataclasses import dataclass, asdict
from typing import Dict, List, Optional

from database import (
    MoleculeRecord,
    get_molecule_record,
    get_supported_formulas,
    normalize_formula,
)


@dataclass(frozen=True)
class PredictionResult:
    """Structured outcome of a VSEPR molecular geometry prediction."""

    success: bool
    query: str
    normalized_query: str
    formula: str = ""
    display_formula: str = ""
    name: str = ""
    central_atom: str = ""
    bonded_atoms: int = 0
    bonding_pairs: int = 0
    lone_pairs: int = 0
    steric_number: int = 0
    vsepr_notation: str = ""
    electron_geometry: str = ""
    molecular_geometry: str = ""
    bond_angles: str = ""
    primary_bond_angle_deg: float = 0.0
    smiles: str = ""
    hybridization_model: str = ""
    polarity: str = ""
    is_expanded_octet: bool = False
    has_multiple_bonds: bool = False
    explanation: str = ""
    scientific_note: str = ""
    error_message: str = ""
    suggested_formulas: tuple[str, ...] = ()

    def to_dict(self) -> Dict[str, object]:
        """Convert prediction result into a flat dictionary for export/tables."""
        return asdict(self)


def build_vsepr_notation(bonding_pairs: int, lone_pairs: int) -> str:
    """Construct standard AXmEn VSEPR notation from bonding and lone pair counts."""
    if bonding_pairs < 1:
        raise ValueError("bonding_pairs must be at least 1.")
    if lone_pairs < 0:
        raise ValueError("lone_pairs cannot be negative.")

    a_part = "A"
    x_part = f"X{bonding_pairs}" if bonding_pairs > 1 else "X"
    if lone_pairs == 0:
        e_part = ""
    elif lone_pairs == 1:
        e_part = "E"
    else:
        e_part = f"E{lone_pairs}"
    return f"{a_part}{x_part}{e_part}"


def generate_explanation(record: MoleculeRecord) -> str:
    """Generate a clear, scientifically accurate VSEPR explanation for a molecule."""
    domain_word = "domain" if record.steric_number == 1 else "domains"
    lone_phrase = (
        "no lone pairs"
        if record.lone_pairs == 0
        else f"{record.lone_pairs} lone pair"
        if record.lone_pairs == 1
        else f"{record.lone_pairs} lone pairs"
    )

    distinction = (
        "Because there are no lone pairs on the central atom, the molecular geometry "
        "is identical to the electron-pair geometry."
        if record.lone_pairs == 0
        else (
            f"Note the distinction between electron-domain geometry ({record.electron_geometry}) "
            f"and molecular geometry ({record.molecular_geometry}): lone pairs contribute to the "
            "repulsion arrangement of all electron domains, whereas molecular geometry describes "
            "only the spatial positions of the bonded atoms."
        )
    )

    return (
        f"In {record.name} ({record.formula}), the central atom is {record.central_atom}, "
        f"bonded to {record.bonded_atoms} terminal atoms. Under VSEPR theory, this corresponds to "
        f"{record.bonding_pairs} bonding electron {domain_word} and {lone_phrase} on "
        f"{record.central_atom} (steric number = {record.steric_number}), giving the AXE notation "
        f"{record.vsepr_notation}. Minimizing repulsion among {record.steric_number} electron "
        f"domains establishes a {record.electron_geometry} electron-pair geometry, resulting in a "
        f"{record.molecular_geometry} molecular geometry with bond angle(s) of {record.bond_angles}. "
        f"{record.repulsion_notes} {distinction}"
    )


def _diagnose_unsupported_formula(raw_query: str, normalized: str) -> str:
    """Provide a helpful, scientifically honest message for unsupported or ambiguous formulas."""
    if not normalized:
        return (
            "Please enter a molecular formula (for example: H2O, NH3, CH4, CO2, or SF4) "
            "or select one from the supported list."
        )

    if any(ch in normalized for ch in ("=", "#", "(", ")", "[", "]")) and normalized.upper() not in {
        "O=C=O",
        "O=S=O",
    }:
        return (
            f"'{raw_query}' looks like a SMILES string or structural notation rather than a "
            "supported molecular formula. Please enter a supported chemical formula such as "
            "H2O, CH4, NH3, CO2, BF3, PCl5, SF6, SF4, ClF3, XeF2, XeF4, or SO2."
        )

    if not any(ch.isalpha() for ch in normalized):
        return (
            f"'{raw_query}' is not a valid chemical formula. A molecular formula must contain "
            "element symbols (e.g., H2O, CH4, SF6)."
        )

    return (
        f"'{raw_query}' is not in the curated VSEPR dataset. Importantly, a bare molecular "
        "formula alone does not always uniquely determine atomic connectivity, central atom "
        "assignment, or isomeric structure (for example, C2H6O can represent ethanol or dimethyl "
        "ether). To preserve scientific accuracy, this tool only predicts geometries for validated "
        "single-central-atom molecules in its curated database."
    )


def predict_geometry(formula_or_name: str) -> PredictionResult:
    """Predict VSEPR geometry from a supported molecular formula or name."""
    raw_query = formula_or_name or ""
    normalized = normalize_formula(raw_query)

    record: Optional[MoleculeRecord] = get_molecule_record(raw_query)
    if record is None:
        return PredictionResult(
            success=False,
            query=raw_query,
            normalized_query=normalized,
            error_message=_diagnose_unsupported_formula(raw_query, normalized),
            suggested_formulas=tuple(get_supported_formulas()),
        )

    computed_axe = build_vsepr_notation(record.bonding_pairs, record.lone_pairs)
    if computed_axe != record.vsepr_notation:
        raise ValueError(
            f"Dataset integrity error for {record.formula}: "
            f"expected {computed_axe}, found {record.vsepr_notation}."
        )

    scientific_note = (
        "All VSEPR electron-domain and molecular geometries are retrieved from the curated "
        "computational chemistry dataset rather than inferred from molecular mechanics force fields."
    )
    if record.has_multiple_bonds:
        scientific_note += (
            " Multiple bonds are treated as single electron domains in VSEPR counting."
        )
    if record.is_expanded_octet:
        scientific_note += (
            " This molecule features a hypervalent (expanded-octet) central atom."
        )

    return PredictionResult(
        success=True,
        query=raw_query,
        normalized_query=normalized,
        formula=record.formula,
        display_formula=record.display_formula,
        name=record.name,
        central_atom=record.central_atom,
        bonded_atoms=record.bonded_atoms,
        bonding_pairs=record.bonding_pairs,
        lone_pairs=record.lone_pairs,
        steric_number=record.steric_number,
        vsepr_notation=computed_axe,
        electron_geometry=record.electron_geometry,
        molecular_geometry=record.molecular_geometry,
        bond_angles=record.bond_angles,
        primary_bond_angle_deg=record.primary_bond_angle_deg,
        smiles=record.smiles,
        hybridization_model=record.hybridization_model,
        polarity=record.polarity,
        is_expanded_octet=record.is_expanded_octet,
        has_multiple_bonds=record.has_multiple_bonds,
        explanation=generate_explanation(record),
        scientific_note=scientific_note,
        suggested_formulas=tuple(get_supported_formulas()),
    )


def compare_molecules(formula_a: str, formula_b: str) -> Dict[str, PredictionResult]:
    """Run predictions for two molecules for side-by-side comparison."""
    return {
        "first": predict_geometry(formula_a),
        "second": predict_geometry(formula_b),
    }


def list_all_predictions() -> List[PredictionResult]:
    """Return validated predictions for every molecule in the curated database."""
    return [predict_geometry(formula) for formula in get_supported_formulas()]
