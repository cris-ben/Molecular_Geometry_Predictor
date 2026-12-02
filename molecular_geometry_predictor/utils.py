"""Utility helpers for data formatting, export generation, CSS loading, and Plotly charts."""

from __future__ import annotations

from pathlib import Path
from typing import Iterable, List
import pandas as pd
import plotly.graph_objects as go

from database import CURATED_MOLECULES, VSEPR_REFERENCE_TABLE, MoleculeRecord
from prediction_engine import PredictionResult


def load_css(css_path: str | Path) -> str:
    """Read a CSS file and return a <style> tag block for Streamlit injection."""
    path = Path(css_path)
    if not path.exists():
        return ""
    css_text = path.read_text(encoding="utf-8")
    return f"<style>{css_text}</style>"


def database_to_dataframe(records: Iterable[MoleculeRecord] | None = None) -> pd.DataFrame:
    """Convert curated molecule records into a clean pandas DataFrame."""
    source = list(records) if records is not None else list(CURATED_MOLECULES.values())
    rows: List[dict] = []
    for rec in source:
        rows.append(
            {
                "Formula": rec.formula,
                "Name": rec.name,
                "Central Atom": rec.central_atom,
                "Bonded Atoms": rec.bonded_atoms,
                "Bonding Pairs": rec.bonding_pairs,
                "Lone Pairs": rec.lone_pairs,
                "VSEPR Notation": rec.vsepr_notation,
                "Electron Geometry": rec.electron_geometry,
                "Molecular Geometry": rec.molecular_geometry,
                "Bond Angles": rec.bond_angles,
                "SMILES": rec.smiles,
            }
        )
    return pd.DataFrame(rows)


def reference_table_to_dataframe() -> pd.DataFrame:
    """Convert the VSEPR AXE reference table to a pandas DataFrame."""
    df = pd.DataFrame(VSEPR_REFERENCE_TABLE)
    return df.rename(
        columns={
            "vsepr_notation": "VSEPR (AXE)",
            "steric_number": "Steric No.",
            "bonding_pairs": "Bonding Pairs",
            "lone_pairs": "Lone Pairs",
            "electron_geometry": "Electron Geometry",
            "molecular_geometry": "Molecular Geometry",
            "ideal_angles": "Approximate Angles",
            "examples": "Examples",
        }
    )


def prediction_to_dataframe(result: PredictionResult) -> pd.DataFrame:
    """Create a structured single-row or key-value DataFrame from a PredictionResult."""
    data = {
        "Formula": [result.formula],
        "Name": [result.name],
        "Central Atom": [result.central_atom],
        "Bonded Atoms": [result.bonded_atoms],
        "Bonding Electron Pairs": [result.bonding_pairs],
        "Lone Pairs on Central Atom": [result.lone_pairs],
        "Steric Number": [result.steric_number],
        "VSEPR Notation": [result.vsepr_notation],
        "Electron Pair Geometry": [result.electron_geometry],
        "Molecular Geometry": [result.molecular_geometry],
        "Approximate Bond Angles": [result.bond_angles],
        "Polarity": [result.polarity],
        "SMILES": [result.smiles],
        "Explanation": [result.explanation],
    }
    return pd.DataFrame(data)


def format_prediction_csv(result: PredictionResult) -> str:
    """Serialize a PredictionResult to CSV text."""
    return prediction_to_dataframe(result).to_csv(index=False)


def format_prediction_text(result: PredictionResult) -> str:
    """Format a human-readable scientific report for TXT download."""
    lines = [
        "============================================================",
        "MOLECULAR GEOMETRY PREDICTOR — VSEPR PREDICTION REPORT",
        "============================================================",
        f"Molecular Formula          : {result.formula} ({result.name})",
        f"Central Atom               : {result.central_atom}",
        f"Number of Bonded Atoms     : {result.bonded_atoms}",
        f"Bonding Electron Pairs     : {result.bonding_pairs}",
        f"Lone Pairs on Central Atom : {result.lone_pairs}",
        f"Steric Number              : {result.steric_number}",
        f"VSEPR Notation (AXE)       : {result.vsepr_notation}",
        f"Electron Pair Geometry     : {result.electron_geometry}",
        f"Molecular Geometry         : {result.molecular_geometry}",
        f"Approximate Bond Angles    : {result.bond_angles}",
        f"Molecular Polarity         : {result.polarity}",
        f"Curated SMILES             : {result.smiles}",
        "",
        "Chemical Explanation:",
        result.explanation,
        "",
        "Scientific Methodology Note:",
        result.scientific_note,
        "============================================================",
    ]
    return "\n".join(lines)


def build_comparison_dataframe(first: PredictionResult, second: PredictionResult) -> pd.DataFrame:
    """Create a comparison DataFrame between two valid PredictionResult objects."""
    rows = [
        ("Molecular Formula", first.formula, second.formula),
        ("Compound Name", first.name, second.name),
        ("Central Atom", first.central_atom, second.central_atom),
        ("Bonded Atoms", str(first.bonded_atoms), str(second.bonded_atoms)),
        ("Bonding Electron Pairs", str(first.bonding_pairs), str(second.bonding_pairs)),
        ("Lone Pairs on Central Atom", str(first.lone_pairs), str(second.lone_pairs)),
        ("Steric Number", str(first.steric_number), str(second.steric_number)),
        ("VSEPR Notation", first.vsepr_notation, second.vsepr_notation),
        ("Electron Pair Geometry", first.electron_geometry, second.electron_geometry),
        ("Molecular Geometry", first.molecular_geometry, second.molecular_geometry),
        ("Approximate Bond Angles", first.bond_angles, second.bond_angles),
        ("Polarity", first.polarity, second.polarity),
    ]
    return pd.DataFrame(rows, columns=["Property", first.formula, second.formula])


def build_electron_domain_chart(result: PredictionResult) -> go.Figure:
    """Build a Plotly donut chart showing bonding pairs vs lone pairs around central atom."""
    fig = go.Figure(
        data=[
            go.Pie(
                labels=["Bonding Domains (X)", "Lone Pairs (E)"],
                values=[result.bonding_pairs, result.lone_pairs],
                hole=0.62,
                marker=dict(
                    colors=["#38bdf8", "#818cf8"],
                    line=dict(color="#0b1630", width=2),
                ),
                textinfo="label+value",
                textfont=dict(color="#e2e8f0", size=12),
                hovertemplate="%{label}: %{value}<extra></extra>",
            )
        ]
    )
    fig.update_layout(
        title=dict(
            text=f"Central Atom Electron Domains ({result.vsepr_notation})",
            font=dict(color="#e2e8f0", size=14),
            x=0.5,
        ),
        paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)",
        font=dict(color="#cbd5e1"),
        showlegend=True,
        legend=dict(
            orientation="h",
            yanchor="bottom",
            y=-0.15,
            xanchor="center",
            x=0.5,
            font=dict(color="#cbd5e1", size=11),
        ),
        margin=dict(t=45, b=35, l=15, r=15),
        height=280,
        annotations=[
            dict(
                text=f"SN = {result.steric_number}",
                x=0.5,
                y=0.5,
                font=dict(size=16, color="#38bdf8"),
                showarrow=False,
            )
        ],
    )
    return fig


def build_dataset_overview_chart() -> go.Figure:
    """Create a Plotly bar chart summarizing bond angles & lone pairs across curated molecules."""
    records = list(CURATED_MOLECULES.values())
    formulas = [r.formula for r in records]
    angles = [r.primary_bond_angle_deg for r in records]
    lone_pairs = [r.lone_pairs for r in records]
    geometries = [r.molecular_geometry for r in records]

    fig = go.Figure()
    fig.add_trace(
        go.Bar(
            x=formulas,
            y=angles,
            name="Primary Bond Angle (°)",
            marker=dict(
                color=lone_pairs,
                colorscale=[[0.0, "#38bdf8"], [0.5, "#6366f1"], [1.0, "#a855f7"]],
                showscale=True,
                colorbar=dict(
                    title=dict(text="Lone Pairs", font=dict(color="#cbd5e1")),
                    tickfont=dict(color="#cbd5e1"),
                ),
            ),
            customdata=list(zip(geometries, lone_pairs)),
            hovertemplate=(
                "<b>%{x}</b><br>"
                "Molecular Geometry: %{customdata[0]}<br>"
                "Primary Angle: %{y}°<br>"
                "Lone Pairs: %{customdata[1]}<extra></extra>"
            ),
        )
    )
    fig.update_layout(
        title=dict(
            text="Curated Dataset: Primary Bond Angles & Lone Pair Count",
            font=dict(color="#f1f5f9", size=15),
            x=0.02,
        ),
        xaxis=dict(title="Molecule", color="#cbd5e1", gridcolor="rgba(148,163,184,0.12)"),
        yaxis=dict(
            title="Primary Bond Angle (degrees)",
            color="#cbd5e1",
            gridcolor="rgba(148,163,184,0.12)",
            range=[0, 200],
        ),
        paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(15, 23, 42, 0.35)",
        font=dict(color="#cbd5e1"),
        margin=dict(t=50, b=40, l=50, r=20),
        height=340,
    )
    return fig


def build_comparison_bar_chart(first: PredictionResult, second: PredictionResult) -> go.Figure:
    """Create a grouped bar chart comparing steric composition and primary angles."""
    categories = ["Bonded Atoms", "Bonding Pairs", "Lone Pairs", "Steric Number"]
    vals_a = [first.bonded_atoms, first.bonding_pairs, first.lone_pairs, first.steric_number]
    vals_b = [second.bonded_atoms, second.bonding_pairs, second.lone_pairs, second.steric_number]

    fig = go.Figure(
        data=[
            go.Bar(
                name=first.formula,
                x=categories,
                y=vals_a,
                marker_color="#38bdf8",
            ),
            go.Bar(
                name=second.formula,
                x=categories,
                y=vals_b,
                marker_color="#818cf8",
            ),
        ]
    )
    fig.update_layout(
        barmode="group",
        title=dict(
            text=f"Electron Domain Profile: {first.formula} vs {second.formula}",
            font=dict(color="#f1f5f9", size=15),
            x=0.02,
        ),
        xaxis=dict(color="#cbd5e1", gridcolor="rgba(148,163,184,0.12)"),
        yaxis=dict(title="Count", color="#cbd5e1", gridcolor="rgba(148,163,184,0.12)", dtick=1),
        paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(15, 23, 42, 0.35)",
        font=dict(color="#cbd5e1"),
        legend=dict(font=dict(color="#e2e8f0")),
        margin=dict(t=50, b=40, l=45, r=20),
        height=320,
    )
    return fig
