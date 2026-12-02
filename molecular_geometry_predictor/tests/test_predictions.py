"""Automated unit and validation tests for the VSEPR prediction engine and 3D visualizer."""

from __future__ import annotations

import math
from pathlib import Path
import sys

import pytest

# Ensure project root is importable regardless of pytest working directory
PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from database import get_supported_formulas, search_molecules
from prediction_engine import (
    build_vsepr_notation,
    compare_molecules,
    predict_geometry,
)
from utils import format_prediction_csv, format_prediction_text
from visualization import generate_3d_conformer, render_3d_viewer_html


EXPECTED_VSEPR_CASES = [
    ("CO2", "C", 2, 2, 0, "AX2", "Linear", "Linear", "180 degrees"),
    ("BF3", "B", 3, 3, 0, "AX3", "Trigonal Planar", "Trigonal Planar", "120 degrees"),
    ("CH4", "C", 4, 4, 0, "AX4", "Tetrahedral", "Tetrahedral", "109.5 degrees"),
    ("NH3", "N", 3, 3, 1, "AX3E", "Tetrahedral", "Trigonal Pyramidal", "approximately 107 degrees"),
    ("H2O", "O", 2, 2, 2, "AX2E2", "Tetrahedral", "Bent", "approximately 104.5 degrees"),
    ("PCl5", "P", 5, 5, 0, "AX5", "Trigonal Bipyramidal", "Trigonal Bipyramidal", "90, 120 and 180 degrees"),
    ("SF6", "S", 6, 6, 0, "AX6", "Octahedral", "Octahedral", "90 and 180 degrees"),
    ("SF4", "S", 4, 4, 1, "AX4E", "Trigonal Bipyramidal", "Seesaw", "approximately 90, 120 and 180 degrees"),
    ("ClF3", "Cl", 3, 3, 2, "AX3E2", "Trigonal Bipyramidal", "T-shaped", "approximately 90 and 180 degrees"),
    ("XeF2", "Xe", 2, 2, 3, "AX2E3", "Trigonal Bipyramidal", "Linear", "180 degrees"),
    ("XeF4", "Xe", 4, 4, 2, "AX4E2", "Octahedral", "Square Planar", "90 and 180 degrees"),
    ("SO2", "S", 2, 2, 1, "AX2E", "Trigonal Planar", "Bent", "approximately 119 degrees"),
]


@pytest.mark.parametrize(
    "formula,central,bonded,bp,lp,axe,elec_geom,mol_geom,angles",
    EXPECTED_VSEPR_CASES,
)
def test_curated_vsepr_predictions(
    formula: str,
    central: str,
    bonded: int,
    bp: int,
    lp: int,
    axe: str,
    elec_geom: str,
    mol_geom: str,
    angles: str,
) -> None:
    """Verify exact VSEPR predictions for all 12 curated molecules."""
    res = predict_geometry(formula)
    assert res.success is True
    assert res.formula == formula
    assert res.central_atom == central
    assert res.bonded_atoms == bonded
    assert res.bonding_pairs == bp
    assert res.lone_pairs == lp
    assert res.steric_number == bp + lp
    assert res.vsepr_notation == axe
    assert res.electron_geometry == elec_geom
    assert res.molecular_geometry == mol_geom
    assert res.bond_angles == angles
    assert len(res.explanation) > 40


@pytest.mark.parametrize(
    "raw_input,expected_formula",
    [
        ("h2o", "H2O"),
        ("  H₂O  ", "H2O"),
        ("water", "H2O"),
        ("pcl5", "PCl5"),
        ("xef4", "XeF4"),
        ("Carbon Dioxide", "CO2"),
        ("clf3", "ClF3"),
    ],
)
def test_formula_normalization_and_aliases(raw_input: str, expected_formula: str) -> None:
    """Verify case-insensitive, subscript, whitespace, and chemical name resolution."""
    res = predict_geometry(raw_input)
    assert res.success is True
    assert res.formula == expected_formula


@pytest.mark.parametrize(
    "invalid_input",
    [
        "",
        "   ",
        "12345",
        "C2H6O",
        "H2SO4",
        "XYZ99",
        "CC(=O)O",
    ],
)
def test_invalid_and_unsupported_formulas_handled_safely(invalid_input: str) -> None:
    """Unsupported or ambiguous inputs must fail safely without inventing predictions."""
    res = predict_geometry(invalid_input)
    assert res.success is False
    assert res.error_message != ""
    assert len(res.suggested_formulas) >= 12


def test_build_vsepr_notation() -> None:
    """Validate AXE notation construction and input bounds."""
    assert build_vsepr_notation(2, 0) == "AX2"
    assert build_vsepr_notation(3, 1) == "AX3E"
    assert build_vsepr_notation(2, 2) == "AX2E2"
    assert build_vsepr_notation(4, 2) == "AX4E2"

    with pytest.raises(ValueError):
        build_vsepr_notation(0, 1)
    with pytest.raises(ValueError):
        build_vsepr_notation(2, -1)


def test_compare_and_search_and_export() -> None:
    """Verify molecule comparison, database search, and CSV/TXT export formatting."""
    comp = compare_molecules("CH4", "H2O")
    assert comp["first"].molecular_geometry == "Tetrahedral"
    assert comp["second"].molecular_geometry == "Bent"

    bent_matches = search_molecules("Bent")
    assert {m.formula for m in bent_matches} == {"H2O", "SO2"}

    h2o = predict_geometry("H2O")
    csv_text = format_prediction_csv(h2o)
    txt_text = format_prediction_text(h2o)
    assert "H2O" in csv_text and "AX2E2" in csv_text
    assert "Bent" in txt_text and "Tetrahedral" in txt_text


@pytest.mark.parametrize("formula", get_supported_formulas())
def test_3d_conformer_generation_and_viewer_html(formula: str) -> None:
    """Verify RDKit 3D conformer generation and py3Dmol HTML rendering for all molecules."""
    conf = generate_3d_conformer(formula)
    assert conf.success is True
    assert conf.mol_block != ""
    assert conf.atom_count >= 3
    assert conf.bond_count >= 2
    assert len(conf.atom_coordinates) == conf.atom_count

    html = render_3d_viewer_html(conf, style_mode="Ball & Stick", show_labels=True)
    assert "<div" in html
    assert "3Dmol" in html or "glviewer" in html.lower()


def test_xef4_3d_conformer_is_planar() -> None:
    """Verify hypervalent XeF4 conformer places all atoms in a square plane."""
    conf = generate_3d_conformer("XeF4")
    assert conf.success is True
    z_coords = [z for _, _, _, z in conf.atom_coordinates]
    assert all(math.isclose(z, 0.0, abs_tol=1e-4) for z in z_coords)


def test_3d_conformer_rejects_unsupported_formula() -> None:
    """Unsupported molecules should return a clear error in 3D conformer generation."""
    conf = generate_3d_conformer("UNKNOWN_MOL")
    assert conf.success is False
    assert "not in the curated" in conf.error_message
