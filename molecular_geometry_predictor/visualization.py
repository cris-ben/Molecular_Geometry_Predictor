"""3D molecular conformer generation (RDKit) and interactive viewer rendering (py3Dmol).

Standard-valence molecules use RDKit ETKDGv3 distance-geometry embedding (with UFF
refinement), while hypervalent/expanded-octet molecules use curated RDKit molecular
connectivity paired with VSEPR-consistent 3D coordinates inside an RDKit Conformer so
that lone-pair-driven geometries (seesaw, T-shaped, square planar, linear AX2E3) are
accurately represented without claiming force-field geometries are experimental truth.
"""

from __future__ import annotations

from dataclasses import dataclass
import math
from typing import Dict, List, Optional, Tuple

from rdkit import Chem, RDLogger
from rdkit.Chem import AllChem
from rdkit.Geometry import Point3D
import py3Dmol

from database import MoleculeRecord, get_molecule_record


CPK_COLORS: Dict[str, str] = {
    "H": "#f8fafc",
    "B": "#f472b6",
    "C": "#64748b",
    "N": "#3b82f6",
    "O": "#ef4444",
    "F": "#22c55e",
    "P": "#f97316",
    "S": "#eab308",
    "Cl": "#10b981",
    "Xe": "#06b6d4",
}


@dataclass(frozen=True)
class ConformerResult:
    """Container for an RDKit-generated 3D molecular structure."""

    success: bool
    formula: str
    display_formula: str
    name: str
    mol_block: str = ""
    atom_coordinates: Tuple[Tuple[str, float, float, float], ...] = ()
    atom_count: int = 0
    bond_count: int = 0
    conformer_method: str = ""
    disclaimer: str = ""
    error_message: str = ""


def _unit_vector(x: float, y: float, z: float) -> Tuple[float, float, float]:
    norm = math.sqrt(x * x + y * y + z * z)
    if norm == 0:
        return (0.0, 0.0, 1.0)
    return (x / norm, y / norm, z / norm)


def _vsepr_ligand_directions(vsepr_notation: str) -> Optional[List[Tuple[float, float, float]]]:
    """Return unit direction vectors around (0,0,0) for curated VSEPR geometries."""
    if vsepr_notation in ("AX2", "AX2E3"):
        return [(1.0, 0.0, 0.0), (-1.0, 0.0, 0.0)]

    if vsepr_notation == "AX3":
        return [
            (1.0, 0.0, 0.0),
            (-0.5, math.sqrt(3) / 2.0, 0.0),
            (-0.5, -math.sqrt(3) / 2.0, 0.0),
        ]

    if vsepr_notation == "AX2E":
        half = math.radians(119.0 / 2.0)
        return [(math.sin(half), math.cos(half), 0.0), (-math.sin(half), math.cos(half), 0.0)]

    if vsepr_notation == "AX4":
        s = 1.0 / math.sqrt(3.0)
        return [(s, s, s), (s, -s, -s), (-s, s, -s), (-s, -s, s)]

    if vsepr_notation == "AX5":
        # 2 axial along +/-z, 3 equatorial in xy-plane at 120 deg
        return [
            (0.0, 0.0, 1.0),
            (0.0, 0.0, -1.0),
            (1.0, 0.0, 0.0),
            (-0.5, math.sqrt(3) / 2.0, 0.0),
            (-0.5, -math.sqrt(3) / 2.0, 0.0),
        ]

    if vsepr_notation == "AX6":
        return [
            (1.0, 0.0, 0.0),
            (-1.0, 0.0, 0.0),
            (0.0, 1.0, 0.0),
            (0.0, -1.0, 0.0),
            (0.0, 0.0, 1.0),
            (0.0, 0.0, -1.0),
        ]

    if vsepr_notation == "AX4E":
        # Seesaw: axial slightly bent away from equatorial lone pair (~173 deg), eq-eq ~101.6 deg
        ax_tilt = math.radians(3.5)
        eq_half = math.radians(101.6 / 2.0)
        return [
            (-math.sin(ax_tilt), 0.0, math.cos(ax_tilt)),
            (-math.sin(ax_tilt), 0.0, -math.cos(ax_tilt)),
            (math.cos(eq_half), math.sin(eq_half), 0.0),
            (math.cos(eq_half), -math.sin(eq_half), 0.0),
        ]

    if vsepr_notation == "AX3E2":
        # T-shaped: two axial slightly bent (~175 deg) toward one equatorial bond
        ax_tilt = math.radians(2.5)
        return [
            (-math.sin(ax_tilt), 0.0, math.cos(ax_tilt)),
            (-math.sin(ax_tilt), 0.0, -math.cos(ax_tilt)),
            (1.0, 0.0, 0.0),
        ]

    if vsepr_notation == "AX4E2":
        # Square planar in xy-plane
        return [
            (1.0, 0.0, 0.0),
            (-1.0, 0.0, 0.0),
            (0.0, 1.0, 0.0),
            (0.0, -1.0, 0.0),
        ]

    return None


def _build_mol_from_smiles(smiles: str) -> Optional[Chem.Mol]:
    """Parse curated SMILES into an RDKit Mol with explicit hydrogens."""
    RDLogger.DisableLog("rdApp.*")
    try:
        mol = Chem.MolFromSmiles(smiles, sanitize=False)
        if mol is None:
            return None
        try:
            Chem.SanitizeMol(mol)
        except Exception:
            # Some hypervalent SMILES may still embed cleanly with partial sanitization
            mol.UpdatePropertyCache(strict=False)
        mol = Chem.AddHs(mol)
        return mol
    finally:
        RDLogger.EnableLog("rdApp.*")


def _attach_vsepr_conformer(mol: Chem.Mol, record: MoleculeRecord) -> bool:
    """Populate an RDKit Conformer using curated central-atom VSEPR coordinates."""
    directions = _vsepr_ligand_directions(record.vsepr_notation)
    if directions is None:
        return False

    central_indices = [
        atom.GetIdx()
        for atom in mol.GetAtoms()
        if atom.GetSymbol() == record.central_atom
    ]
    if not central_indices:
        return False
    central_idx = central_indices[0]
    ligand_indices = [atom.GetIdx() for atom in mol.GetAtoms() if atom.GetIdx() != central_idx]
    if len(ligand_indices) != len(directions):
        return False

    conf = Chem.Conformer(mol.GetNumAtoms())
    conf.SetAtomPosition(central_idx, Point3D(0.0, 0.0, 0.0))

    bond_len = record.bond_length_angstrom
    for atom_idx, (dx, dy, dz) in zip(ligand_indices, directions):
        ux, uy, uz = _unit_vector(dx, dy, dz)
        conf.SetAtomPosition(atom_idx, Point3D(ux * bond_len, uy * bond_len, uz * bond_len))

    mol.RemoveAllConformers()
    mol.AddConformer(conf, assignId=True)
    return True


def generate_3d_conformer(formula_or_name: str) -> ConformerResult:
    """Generate a 3D RDKit conformer and MolBlock for a supported molecule."""
    record = get_molecule_record(formula_or_name)
    if record is None:
        return ConformerResult(
            success=False,
            formula=formula_or_name,
            display_formula=formula_or_name,
            name="",
            error_message=(
                f"Cannot generate 3D structure: '{formula_or_name}' is not in the curated "
                "molecule dataset."
            ),
        )

    mol = _build_mol_from_smiles(record.smiles)
    if mol is None:
        return ConformerResult(
            success=False,
            formula=record.formula,
            display_formula=record.display_formula,
            name=record.name,
            error_message=f"RDKit failed to parse curated connectivity for {record.formula}.",
        )

    method = ""
    if record.is_expanded_octet:
        ok = _attach_vsepr_conformer(mol, record)
        if not ok:
            return ConformerResult(
                success=False,
                formula=record.formula,
                display_formula=record.display_formula,
                name=record.name,
                error_message=f"Failed to construct VSEPR 3D conformer for {record.formula}.",
            )
        method = "RDKit Molecular Graph + Curated VSEPR-Templated 3D Coordinates"
    else:
        params = AllChem.ETKDGv3()
        params.randomSeed = 42
        status = AllChem.EmbedMolecule(mol, params)
        if status != 0:
            params.useRandomCoords = True
            status = AllChem.EmbedMolecule(mol, params)

        if status == 0:
            try:
                if AllChem.UFFHasAllMoleculeParams(mol):
                    AllChem.UFFOptimizeMolecule(mol, maxIters=200)
                    method = "RDKit ETKDGv3 Embedding + UFF Force-Field Refinement"
                else:
                    method = "RDKit ETKDGv3 Distance-Geometry Embedding"
            except Exception:
                method = "RDKit ETKDGv3 Distance-Geometry Embedding"
        else:
            ok = _attach_vsepr_conformer(mol, record)
            if not ok:
                return ConformerResult(
                    success=False,
                    formula=record.formula,
                    display_formula=record.display_formula,
                    name=record.name,
                    error_message=f"RDKit could not embed a 3D conformer for {record.formula}.",
                )
            method = "RDKit Molecular Graph + Curated VSEPR-Templated 3D Coordinates"

    conf = mol.GetConformer()
    coords: List[Tuple[str, float, float, float]] = []
    for atom in mol.GetAtoms():
        pos = conf.GetAtomPosition(atom.GetIdx())
        coords.append((atom.GetSymbol(), round(pos.x, 4), round(pos.y, 4), round(pos.z, 4)))

    mol_block = Chem.MolToMolBlock(mol)
    disclaimer = (
        "Educational 3D model generated via RDKit connectivity. Force-field or templated "
        "coordinates are visual approximations and not exact quantum-mechanical or experimental "
        "gas-phase geometries."
    )

    return ConformerResult(
        success=True,
        formula=record.formula,
        display_formula=record.display_formula,
        name=record.name,
        mol_block=mol_block,
        atom_coordinates=tuple(coords),
        atom_count=mol.GetNumAtoms(),
        bond_count=mol.GetNumBonds(),
        conformer_method=method,
        disclaimer=disclaimer,
    )


def render_3d_viewer_html(
    conformer: ConformerResult,
    style_mode: str = "Ball & Stick",
    show_labels: bool = True,
    spin: bool = False,
    width: int = 760,
    height: int = 470,
) -> str:
    """Create interactive py3Dmol HTML for embedding inside Streamlit."""
    view = py3Dmol.view(width=width, height=height)
    view.addModel(conformer.mol_block, "mol")

    if style_mode == "Space-Filling (VDW)":
        view.setStyle({"sphere": {"scale": 0.78, "colorscheme": "Jmol"}})
    elif style_mode == "Stick Only":
        view.setStyle({"stick": {"radius": 0.2, "colorscheme": "Jmol"}})
    else:
        view.setStyle(
            {
                "stick": {"radius": 0.16, "colorscheme": "Jmol"},
                "sphere": {"scale": 0.34, "colorscheme": "Jmol"},
            }
        )

    if show_labels:
        for idx, (symbol, x, y, z) in enumerate(conformer.atom_coordinates, start=1):
            view.addLabel(
                f"{symbol}{idx}",
                {
                    "position": {"x": x, "y": y, "z": z},
                    "font": "Inter, Arial, sans-serif",
                    "fontSize": 13,
                    "fontColor": "#f8fafc",
                    "backgroundColor": "rgba(15, 23, 42, 0.72)",
                    "borderThickness": 1,
                    "borderColor": "#38bdf8",
                    "backgroundOpacity": 0.8,
                    "inFront": True,
                },
            )

    view.setBackgroundColor("#071226")
    view.zoomTo()
    if spin:
        view.spin(True)

    return view._make_html()
