"""Curated and validated molecular chemistry dataset for VSEPR geometry prediction.

All entries are grounded in validated Valence Shell Electron Pair Repulsion (VSEPR)
theory and experimental structural chemistry. Formulas are intentionally curated rather
than parsed heuristically because a chemical formula alone does not uniquely determine
connectivity, central atom identity, or stereochemistry.
"""

from __future__ import annotations

from dataclasses import dataclass, asdict
from typing import Dict, List, Optional


@dataclass(frozen=True)
class MoleculeRecord:
    """Validated VSEPR and structural metadata for a curated molecule."""

    formula: str
    display_formula: str
    name: str
    central_atom: str
    bonded_atoms: int
    bonding_pairs: int
    lone_pairs: int
    steric_number: int
    vsepr_notation: str
    electron_geometry: str
    molecular_geometry: str
    bond_angles: str
    primary_bond_angle_deg: float
    smiles: str
    hybridization_model: str
    polarity: str
    bond_length_angstrom: float
    is_expanded_octet: bool
    has_multiple_bonds: bool
    summary: str
    repulsion_notes: str
    aliases: tuple[str, ...] = ()

    def to_dict(self) -> Dict[str, object]:
        """Return a serializable dictionary representation of the record."""
        return asdict(self)


# Reference mapping from AXE notation to VSEPR electron & molecular geometries.
VSEPR_REFERENCE_TABLE: List[Dict[str, str]] = [
    {
        "vsepr_notation": "AX2",
        "steric_number": "2",
        "bonding_pairs": "2",
        "lone_pairs": "0",
        "electron_geometry": "Linear",
        "molecular_geometry": "Linear",
        "ideal_angles": "180°",
        "examples": "CO2, BeCl2",
    },
    {
        "vsepr_notation": "AX3",
        "steric_number": "3",
        "bonding_pairs": "3",
        "lone_pairs": "0",
        "electron_geometry": "Trigonal Planar",
        "molecular_geometry": "Trigonal Planar",
        "ideal_angles": "120°",
        "examples": "BF3, BCl3",
    },
    {
        "vsepr_notation": "AX2E",
        "steric_number": "3",
        "bonding_pairs": "2",
        "lone_pairs": "1",
        "electron_geometry": "Trigonal Planar",
        "molecular_geometry": "Bent",
        "ideal_angles": "<120° (~119° in SO2)",
        "examples": "SO2, O3",
    },
    {
        "vsepr_notation": "AX4",
        "steric_number": "4",
        "bonding_pairs": "4",
        "lone_pairs": "0",
        "electron_geometry": "Tetrahedral",
        "molecular_geometry": "Tetrahedral",
        "ideal_angles": "109.5°",
        "examples": "CH4, CCl4",
    },
    {
        "vsepr_notation": "AX3E",
        "steric_number": "4",
        "bonding_pairs": "3",
        "lone_pairs": "1",
        "electron_geometry": "Tetrahedral",
        "molecular_geometry": "Trigonal Pyramidal",
        "ideal_angles": "<109.5° (~107° in NH3)",
        "examples": "NH3, PCl3",
    },
    {
        "vsepr_notation": "AX2E2",
        "steric_number": "4",
        "bonding_pairs": "2",
        "lone_pairs": "2",
        "electron_geometry": "Tetrahedral",
        "molecular_geometry": "Bent",
        "ideal_angles": "<109.5° (~104.5° in H2O)",
        "examples": "H2O, H2S",
    },
    {
        "vsepr_notation": "AX5",
        "steric_number": "5",
        "bonding_pairs": "5",
        "lone_pairs": "0",
        "electron_geometry": "Trigonal Bipyramidal",
        "molecular_geometry": "Trigonal Bipyramidal",
        "ideal_angles": "90°, 120°, 180°",
        "examples": "PCl5, PF5",
    },
    {
        "vsepr_notation": "AX4E",
        "steric_number": "5",
        "bonding_pairs": "4",
        "lone_pairs": "1",
        "electron_geometry": "Trigonal Bipyramidal",
        "molecular_geometry": "Seesaw",
        "ideal_angles": "~90°, ~120°, ~180°",
        "examples": "SF4, TeCl4",
    },
    {
        "vsepr_notation": "AX3E2",
        "steric_number": "5",
        "bonding_pairs": "3",
        "lone_pairs": "2",
        "electron_geometry": "Trigonal Bipyramidal",
        "molecular_geometry": "T-shaped",
        "ideal_angles": "~90°, ~180°",
        "examples": "ClF3, BrF3",
    },
    {
        "vsepr_notation": "AX2E3",
        "steric_number": "5",
        "bonding_pairs": "2",
        "lone_pairs": "3",
        "electron_geometry": "Trigonal Bipyramidal",
        "molecular_geometry": "Linear",
        "ideal_angles": "180°",
        "examples": "XeF2, I3-",
    },
    {
        "vsepr_notation": "AX6",
        "steric_number": "6",
        "bonding_pairs": "6",
        "lone_pairs": "0",
        "electron_geometry": "Octahedral",
        "molecular_geometry": "Octahedral",
        "ideal_angles": "90°, 180°",
        "examples": "SF6, SeF6",
    },
    {
        "vsepr_notation": "AX4E2",
        "steric_number": "6",
        "bonding_pairs": "4",
        "lone_pairs": "2",
        "electron_geometry": "Octahedral",
        "molecular_geometry": "Square Planar",
        "ideal_angles": "90°, 180°",
        "examples": "XeF4, ICl4-",
    },
]


CURATED_MOLECULES: Dict[str, MoleculeRecord] = {
    "CO2": MoleculeRecord(
        formula="CO2",
        display_formula="CO₂",
        name="Carbon Dioxide",
        central_atom="C",
        bonded_atoms=2,
        bonding_pairs=2,
        lone_pairs=0,
        steric_number=2,
        vsepr_notation="AX2",
        electron_geometry="Linear",
        molecular_geometry="Linear",
        bond_angles="180 degrees",
        primary_bond_angle_deg=180.0,
        smiles="O=C=O",
        hybridization_model="sp",
        polarity="Nonpolar (symmetric dipole cancellation)",
        bond_length_angstrom=1.16,
        is_expanded_octet=False,
        has_multiple_bonds=True,
        summary="Linear triatomic molecule with two double-bond electron domains around carbon.",
        repulsion_notes=(
            "In VSEPR theory, each C=O double bond acts as a single bonding electron domain. "
            "With two bonding domains and zero lone pairs on carbon, mutual repulsion places the "
            "oxygen atoms on opposite sides at exactly 180°."
        ),
        aliases=("CARBON DIOXIDE", "O=C=O", "OCO"),
    ),
    "BF3": MoleculeRecord(
        formula="BF3",
        display_formula="BF₃",
        name="Boron Trifluoride",
        central_atom="B",
        bonded_atoms=3,
        bonding_pairs=3,
        lone_pairs=0,
        steric_number=3,
        vsepr_notation="AX3",
        electron_geometry="Trigonal Planar",
        molecular_geometry="Trigonal Planar",
        bond_angles="120 degrees",
        primary_bond_angle_deg=120.0,
        smiles="FB(F)F",
        hybridization_model="sp2",
        polarity="Nonpolar (D3h symmetry)",
        bond_length_angstrom=1.31,
        is_expanded_octet=False,
        has_multiple_bonds=False,
        summary="Electron-deficient planar molecule with three equivalent B-F bonding domains.",
        repulsion_notes=(
            "Boron possesses three valence electrons and forms three single bonds with fluorine, "
            "leaving zero lone pairs on the central atom. Equal repulsion among the three bonding "
            "pairs yields a flat equilateral triangle with 120° F-B-F angles."
        ),
        aliases=("BORON TRIFLUORIDE",),
    ),
    "CH4": MoleculeRecord(
        formula="CH4",
        display_formula="CH₄",
        name="Methane",
        central_atom="C",
        bonded_atoms=4,
        bonding_pairs=4,
        lone_pairs=0,
        steric_number=4,
        vsepr_notation="AX4",
        electron_geometry="Tetrahedral",
        molecular_geometry="Tetrahedral",
        bond_angles="109.5 degrees",
        primary_bond_angle_deg=109.5,
        smiles="C",
        hybridization_model="sp3",
        polarity="Nonpolar (Td symmetry)",
        bond_length_angstrom=1.09,
        is_expanded_octet=False,
        has_multiple_bonds=False,
        summary="Archetypal tetrahedral hydrocarbon with four equivalent C-H single bonds.",
        repulsion_notes=(
            "Four equivalent C-H bonding pairs around carbon maximize their 3D separation by "
            "pointing toward the vertices of a regular tetrahedron, producing identical 109.5° "
            "H-C-H bond angles."
        ),
        aliases=("METHANE",),
    ),
    "NH3": MoleculeRecord(
        formula="NH3",
        display_formula="NH₃",
        name="Ammonia",
        central_atom="N",
        bonded_atoms=3,
        bonding_pairs=3,
        lone_pairs=1,
        steric_number=4,
        vsepr_notation="AX3E",
        electron_geometry="Tetrahedral",
        molecular_geometry="Trigonal Pyramidal",
        bond_angles="approximately 107 degrees",
        primary_bond_angle_deg=107.0,
        smiles="N",
        hybridization_model="sp3",
        polarity="Polar",
        bond_length_angstrom=1.01,
        is_expanded_octet=False,
        has_multiple_bonds=False,
        summary="Pyramidal molecule where one lone pair compresses the three N-H bonds.",
        repulsion_notes=(
            "Nitrogen has four electron domains (3 bonding pairs + 1 lone pair), giving a tetrahedral "
            "electron-pair geometry. Because a lone pair occupies more angular volume than a bonding pair, "
            "lone-pair-bonding-pair repulsion compresses the H-N-H angle from 109.5° down to ~107°."
        ),
        aliases=("AMMONIA",),
    ),
    "H2O": MoleculeRecord(
        formula="H2O",
        display_formula="H₂O",
        name="Water",
        central_atom="O",
        bonded_atoms=2,
        bonding_pairs=2,
        lone_pairs=2,
        steric_number=4,
        vsepr_notation="AX2E2",
        electron_geometry="Tetrahedral",
        molecular_geometry="Bent",
        bond_angles="approximately 104.5 degrees",
        primary_bond_angle_deg=104.5,
        smiles="O",
        hybridization_model="sp3",
        polarity="Polar",
        bond_length_angstrom=0.96,
        is_expanded_octet=False,
        has_multiple_bonds=False,
        summary="Bent polar molecule shaped by two lone pairs on oxygen.",
        repulsion_notes=(
            "Oxygen has four electron domains (2 bonding pairs + 2 lone pairs), so its electron-pair "
            "geometry is tetrahedral. Strong repulsion from the two lone pairs pushes the two O-H bonds "
            "closer together, reducing the H-O-H angle from 109.5° to ~104.5°."
        ),
        aliases=("WATER", "OXIDANE", "H2O"),
    ),
    "PCl5": MoleculeRecord(
        formula="PCl5",
        display_formula="PCl₅",
        name="Phosphorus Pentachloride",
        central_atom="P",
        bonded_atoms=5,
        bonding_pairs=5,
        lone_pairs=0,
        steric_number=5,
        vsepr_notation="AX5",
        electron_geometry="Trigonal Bipyramidal",
        molecular_geometry="Trigonal Bipyramidal",
        bond_angles="90, 120 and 180 degrees",
        primary_bond_angle_deg=90.0,
        smiles="ClP(Cl)(Cl)(Cl)Cl",
        hybridization_model="Hypervalent (3c-4e / trigonal bipyramidal)",
        polarity="Nonpolar (D3h symmetry)",
        bond_length_angstrom=2.04,
        is_expanded_octet=True,
        has_multiple_bonds=False,
        summary="Gas-phase trigonal bipyramidal molecule with distinct axial and equatorial P-Cl sites.",
        repulsion_notes=(
            "Five bonding pairs around phosphorus adopt a trigonal bipyramidal arrangement: three "
            "equatorial chlorines separated by 120° in a plane and two axial chlorines 180° apart "
            "perpendicular to that plane (90° to each equatorial bond)."
        ),
        aliases=("PHOSPHORUS PENTACHLORIDE", "PCL5"),
    ),
    "SF6": MoleculeRecord(
        formula="SF6",
        display_formula="SF₆",
        name="Sulfur Hexafluoride",
        central_atom="S",
        bonded_atoms=6,
        bonding_pairs=6,
        lone_pairs=0,
        steric_number=6,
        vsepr_notation="AX6",
        electron_geometry="Octahedral",
        molecular_geometry="Octahedral",
        bond_angles="90 and 180 degrees",
        primary_bond_angle_deg=90.0,
        smiles="FS(F)(F)(F)(F)F",
        hybridization_model="Hypervalent (octahedral)",
        polarity="Nonpolar (Oh symmetry)",
        bond_length_angstrom=1.56,
        is_expanded_octet=True,
        has_multiple_bonds=False,
        summary="Highly symmetric octahedral molecule with six equivalent S-F bonds.",
        repulsion_notes=(
            "Six bonding electron domains around sulfur minimize mutual repulsion by pointing toward "
            "the vertices of a regular octahedron, yielding 90° angles between adjacent bonds and "
            "180° angles between opposite bonds."
        ),
        aliases=("SULFUR HEXAFLUORIDE",),
    ),
    "SF4": MoleculeRecord(
        formula="SF4",
        display_formula="SF₄",
        name="Sulfur Tetrafluoride",
        central_atom="S",
        bonded_atoms=4,
        bonding_pairs=4,
        lone_pairs=1,
        steric_number=5,
        vsepr_notation="AX4E",
        electron_geometry="Trigonal Bipyramidal",
        molecular_geometry="Seesaw",
        bond_angles="approximately 90, 120 and 180 degrees",
        primary_bond_angle_deg=101.6,
        smiles="FS(F)(F)F",
        hybridization_model="Hypervalent (trigonal bipyramidal domain)",
        polarity="Polar",
        bond_length_angstrom=1.59,
        is_expanded_octet=True,
        has_multiple_bonds=False,
        summary="Seesaw-shaped molecule with one equatorial lone pair on sulfur.",
        repulsion_notes=(
            "Sulfur has five electron domains (4 bonding pairs + 1 lone pair), giving a trigonal "
            "bipyramidal electron geometry. The lone pair occupies an equatorial site (only two 90° "
            "interactions vs three if axial), leaving two axial (~173° vs ideal 180°) and two "
            "equatorial (~102° vs ideal 120°) bonds in a seesaw shape."
        ),
        aliases=("SULFUR TETRAFLUORIDE",),
    ),
    "ClF3": MoleculeRecord(
        formula="ClF3",
        display_formula="ClF₃",
        name="Chlorine Trifluoride",
        central_atom="Cl",
        bonded_atoms=3,
        bonding_pairs=3,
        lone_pairs=2,
        steric_number=5,
        vsepr_notation="AX3E2",
        electron_geometry="Trigonal Bipyramidal",
        molecular_geometry="T-shaped",
        bond_angles="approximately 90 and 180 degrees",
        primary_bond_angle_deg=87.5,
        smiles="FCl(F)F",
        hybridization_model="Hypervalent (trigonal bipyramidal domain)",
        polarity="Polar",
        bond_length_angstrom=1.65,
        is_expanded_octet=True,
        has_multiple_bonds=False,
        summary="Planar T-shaped interhalogen molecule with two equatorial lone pairs on chlorine.",
        repulsion_notes=(
            "Chlorine carries five electron domains (3 bonding pairs + 2 lone pairs). Both lone pairs "
            "prefer equatorial positions in the trigonal bipyramid to minimize 90° repulsions, leaving "
            "two axial fluorines and one equatorial fluorine in a T-shaped geometry (~87.5° and ~175°)."
        ),
        aliases=("CHLORINE TRIFLUORIDE", "CLF3"),
    ),
    "XeF2": MoleculeRecord(
        formula="XeF2",
        display_formula="XeF₂",
        name="Xenon Difluoride",
        central_atom="Xe",
        bonded_atoms=2,
        bonding_pairs=2,
        lone_pairs=3,
        steric_number=5,
        vsepr_notation="AX2E3",
        electron_geometry="Trigonal Bipyramidal",
        molecular_geometry="Linear",
        bond_angles="180 degrees",
        primary_bond_angle_deg=180.0,
        smiles="F[Xe]F",
        hybridization_model="Hypervalent (3c-4e linear)",
        polarity="Nonpolar (D∞h symmetry)",
        bond_length_angstrom=2.00,
        is_expanded_octet=True,
        has_multiple_bonds=False,
        summary="Linear noble-gas fluoride whose three lone pairs occupy the equatorial belt.",
        repulsion_notes=(
            "Xenon has five electron domains (2 bonding pairs + 3 lone pairs) in a trigonal "
            "bipyramidal electron arrangement. All three lone pairs sit symmetrically in the "
            "equatorial plane at 120° to each other, forcing the two fluorine atoms into axial "
            "positions 180° apart."
        ),
        aliases=("XENON DIFLUORIDE", "XEF2"),
    ),
    "XeF4": MoleculeRecord(
        formula="XeF4",
        display_formula="XeF₄",
        name="Xenon Tetrafluoride",
        central_atom="Xe",
        bonded_atoms=4,
        bonding_pairs=4,
        lone_pairs=2,
        steric_number=6,
        vsepr_notation="AX4E2",
        electron_geometry="Octahedral",
        molecular_geometry="Square Planar",
        bond_angles="90 and 180 degrees",
        primary_bond_angle_deg=90.0,
        smiles="F[Xe](F)(F)F",
        hybridization_model="Hypervalent (octahedral domain)",
        polarity="Nonpolar (D4h symmetry)",
        bond_length_angstrom=1.95,
        is_expanded_octet=True,
        has_multiple_bonds=False,
        summary="Square planar noble-gas compound with two trans-axial lone pairs.",
        repulsion_notes=(
            "Xenon has six electron domains (4 bonding pairs + 2 lone pairs), corresponding to an "
            "octahedral electron geometry. To minimize lone-pair-lone-pair repulsion, the two lone "
            "pairs occupy opposite (180° trans) vertices, leaving the four fluorines in a flat square "
            "plane with 90° and 180° F-Xe-F angles."
        ),
        aliases=("XENON TETRAFLUORIDE", "XEF4"),
    ),
    "SO2": MoleculeRecord(
        formula="SO2",
        display_formula="SO₂",
        name="Sulfur Dioxide",
        central_atom="S",
        bonded_atoms=2,
        bonding_pairs=2,
        lone_pairs=1,
        steric_number=3,
        vsepr_notation="AX2E",
        electron_geometry="Trigonal Planar",
        molecular_geometry="Bent",
        bond_angles="approximately 119 degrees",
        primary_bond_angle_deg=119.0,
        smiles="O=S=O",
        hybridization_model="sp2 (resonance-stabilized)",
        polarity="Polar",
        bond_length_angstrom=1.43,
        is_expanded_octet=False,
        has_multiple_bonds=True,
        summary="Bent molecule with two S=O bonding domains and one lone pair on sulfur.",
        repulsion_notes=(
            "Each S-O bond order (>1 due to resonance) counts as one bonding electron domain in "
            "VSEPR theory. Together with one lone pair on sulfur, there are three electron domains "
            "(trigonal planar electron geometry). Lone-pair repulsion slightly narrows the O-S-O angle "
            "from the ideal 120° to ~119°."
        ),
        aliases=("SULFUR DIOXIDE", "O=S=O"),
    ),
}


# Canonical lookup table supporting case-insensitive formulas, subscripts, and common names.
_SUBSCRIPT_MAP = str.maketrans("₀₁₂₃₄₅₆₇₈₉", "0123456789")

_LOOKUP_INDEX: Dict[str, str] = {}
for _formula, _record in CURATED_MOLECULES.items():
    _LOOKUP_INDEX[_formula.upper()] = _formula
    _LOOKUP_INDEX[_record.name.upper()] = _formula
    for _alias in _record.aliases:
        _LOOKUP_INDEX[_alias.upper()] = _formula


def normalize_formula(raw_input: str) -> str:
    """Normalize user formula input (whitespace, Unicode subscripts, case)."""
    cleaned = raw_input.strip().translate(_SUBSCRIPT_MAP)
    return "".join(cleaned.split())


def get_supported_formulas() -> List[str]:
    """Return all supported molecular formulas in curated order."""
    return list(CURATED_MOLECULES.keys())


def get_molecule_record(query: str) -> Optional[MoleculeRecord]:
    """Look up a curated molecule record by formula, alias, or chemical name."""
    normalized = normalize_formula(query)
    if not normalized:
        return None

    canonical = _LOOKUP_INDEX.get(normalized.upper())
    if canonical is None:
        # Also try matching with spaces intact for multi-word names like "Carbon Dioxide"
        canonical = _LOOKUP_INDEX.get(query.strip().upper())
    if canonical is None:
        return None
    return CURATED_MOLECULES[canonical]


def search_molecules(keyword: str) -> List[MoleculeRecord]:
    """Filter curated molecules by formula, name, geometry, or VSEPR notation."""
    term = normalize_formula(keyword).lower()
    raw_term = keyword.strip().lower()
    if not raw_term:
        return list(CURATED_MOLECULES.values())

    matches: List[MoleculeRecord] = []
    for record in CURATED_MOLECULES.values():
        haystack = " ".join(
            [
                record.formula,
                record.name,
                record.central_atom,
                record.vsepr_notation,
                record.electron_geometry,
                record.molecular_geometry,
            ]
        ).lower()
        if raw_term in haystack or (term and term in haystack):
            matches.append(record)
    return matches
