"""Interactive Molecular Geometry Predictor Using VSEPR Theory.

Streamlit multipage scientific dashboard built on top of a curated VSEPR chemistry
database, deterministic prediction engine, RDKit 3D conformer builder, py3Dmol viewer,
and Plotly interactive analytics.
"""

from __future__ import annotations

from pathlib import Path
import pandas as pd
import streamlit as st
import streamlit.components.v1 as components

from database import (
    CURATED_MOLECULES,
    get_supported_formulas,
    search_molecules,
)
from prediction_engine import (
    PredictionResult,
    compare_molecules,
    predict_geometry,
)
from utils import (
    build_comparison_bar_chart,
    build_comparison_dataframe,
    build_dataset_overview_chart,
    build_electron_domain_chart,
    database_to_dataframe,
    format_prediction_csv,
    format_prediction_text,
    load_css,
    reference_table_to_dataframe,
)
from visualization import (
    CPK_COLORS,
    generate_3d_conformer,
    render_3d_viewer_html,
)


APP_DIR = Path(__file__).resolve().parent
CSS_PATH = APP_DIR / "assets" / "style.css"

NAV_PAGES = [
    "🏠 Home Dashboard",
    "🔬 Molecular Geometry Predictor",
    "🧬 3D Molecular Visualizer",
    "📘 VSEPR Theory",
    "⚖️ Molecule Comparison",
    "ℹ️ About Project",
]


def _init_session_state() -> None:
    """Initialize persistent Streamlit session state keys."""
    defaults = {
        "nav_page": "🏠 Home Dashboard",
        "formula_input": "H2O",
        "selected_dropdown": "H2O",
        "active_prediction": predict_geometry("H2O"),
        "visualizer_formula": "H2O",
        "compare_a": "CH4",
        "compare_b": "H2O",
    }
    for key, value in defaults.items():
        if key not in st.session_state:
            st.session_state[key] = value


def _render_hero(badge_text: str = "Computational Chemistry • VSEPR Platform") -> None:
    """Render the consistent top application header banner."""
    st.markdown(
        f"""
        <div class="hero-banner">
            <div class="hero-badge">{badge_text}</div>
            <h1 class="hero-title">MOLECULAR GEOMETRY PREDICTOR</h1>
            <p class="hero-subtitle">
                An Interactive Computational Chemistry Tool Based on VSEPR Theory.
            </p>
        </div>
        """,
        unsafe_allow_html=True,
    )


def _metric_tile(label: str, value: str, subtext: str = "", mono: bool = False) -> str:
    """Return HTML markup for a styled metric card."""
    val_class = "metric-value metric-mono" if mono else "metric-value"
    sub_html = f'<div class="metric-sub">{subtext}</div>' if subtext else ""
    return (
        f'<div class="metric-tile">'
        f'<div class="metric-label">{label}</div>'
        f'<div class="{val_class}">{value}</div>'
        f"{sub_html}"
        f"</div>"
    )


def _geometry_svg_gallery() -> str:
    """Return crisp inline SVG molecular geometry illustrations for the Home Dashboard."""
    return """
    <div style="display:grid; grid-template-columns: repeat(auto-fit, minmax(175px, 1fr)); gap: 12px; margin-top: 8px;">
      <div class="sci-card" style="text-align:center; padding: 14px;">
        <svg width="130" height="86" viewBox="0 0 130 86">
          <line x1="25" y1="43" x2="105" y2="43" stroke="#38bdf8" stroke-width="4"/>
          <circle cx="25" cy="43" r="10" fill="#ef4444"/>
          <circle cx="65" cy="43" r="12" fill="#64748b" stroke="#38bdf8" stroke-width="2"/>
          <circle cx="105" cy="43" r="10" fill="#ef4444"/>
          <text x="65" y="76" fill="#94a3b8" font-size="11" text-anchor="middle">AX2 • Linear (180°)</text>
        </svg>
        <div style="font-weight:700; color:#e0f2fe; font-size:0.9rem;">CO₂</div>
      </div>

      <div class="sci-card" style="text-align:center; padding: 14px;">
        <svg width="130" height="86" viewBox="0 0 130 86">
          <line x1="65" y1="44" x2="65" y2="14" stroke="#38bdf8" stroke-width="3.5"/>
          <line x1="65" y1="44" x2="36" y2="60" stroke="#38bdf8" stroke-width="3.5"/>
          <line x1="65" y1="44" x2="94" y2="60" stroke="#38bdf8" stroke-width="3.5"/>
          <circle cx="65" cy="14" r="8.5" fill="#22c55e"/>
          <circle cx="36" cy="60" r="8.5" fill="#22c55e"/>
          <circle cx="94" cy="60" r="8.5" fill="#22c55e"/>
          <circle cx="65" cy="44" r="11" fill="#f472b6" stroke="#38bdf8" stroke-width="2"/>
          <text x="65" y="79" fill="#94a3b8" font-size="11" text-anchor="middle">AX3 • Trigonal Planar (120°)</text>
        </svg>
        <div style="font-weight:700; color:#e0f2fe; font-size:0.9rem;">BF₃</div>
      </div>

      <div class="sci-card" style="text-align:center; padding: 14px;">
        <svg width="130" height="86" viewBox="0 0 130 86">
          <line x1="65" y1="42" x2="65" y2="12" stroke="#38bdf8" stroke-width="3.5"/>
          <line x1="65" y1="42" x2="35" y2="57" stroke="#38bdf8" stroke-width="3.5"/>
          <line x1="65" y1="42" x2="95" y2="57" stroke="#38bdf8" stroke-width="3.5"/>
          <line x1="65" y1="42" x2="80" y2="63" stroke="#818cf8" stroke-width="2.5" stroke-dasharray="3,2"/>
          <circle cx="65" cy="12" r="7.5" fill="#f8fafc"/>
          <circle cx="35" cy="57" r="7.5" fill="#f8fafc"/>
          <circle cx="95" cy="57" r="7.5" fill="#f8fafc"/>
          <circle cx="80" cy="63" r="6.5" fill="#cbd5e1"/>
          <circle cx="65" cy="42" r="11" fill="#64748b" stroke="#38bdf8" stroke-width="2"/>
          <text x="65" y="80" fill="#94a3b8" font-size="11" text-anchor="middle">AX4 • Tetrahedral (109.5°)</text>
        </svg>
        <div style="font-weight:700; color:#e0f2fe; font-size:0.9rem;">CH₄</div>
      </div>

      <div class="sci-card" style="text-align:center; padding: 14px;">
        <svg width="130" height="86" viewBox="0 0 130 86">
          <ellipse cx="65" cy="21" rx="11" ry="8" fill="rgba(129,140,248,0.35)" stroke="#818cf8" stroke-width="1.5"/>
          <circle cx="61" cy="21" r="2.2" fill="#c7d2fe"/>
          <circle cx="69" cy="21" r="2.2" fill="#c7d2fe"/>
          <line x1="65" y1="44" x2="36" y2="61" stroke="#38bdf8" stroke-width="3.5"/>
          <line x1="65" y1="44" x2="94" y2="61" stroke="#38bdf8" stroke-width="3.5"/>
          <circle cx="36" cy="61" r="7.5" fill="#f8fafc"/>
          <circle cx="94" cy="61" r="7.5" fill="#f8fafc"/>
          <circle cx="65" cy="44" r="11" fill="#ef4444" stroke="#38bdf8" stroke-width="2"/>
          <text x="65" y="80" fill="#94a3b8" font-size="11" text-anchor="middle">AX2E2 • Bent (~104.5°)</text>
        </svg>
        <div style="font-weight:700; color:#e0f2fe; font-size:0.9rem;">H₂O</div>
      </div>

      <div class="sci-card" style="text-align:center; padding: 14px;">
        <svg width="130" height="86" viewBox="0 0 130 86">
          <line x1="65" y1="12" x2="65" y2="68" stroke="#38bdf8" stroke-width="3"/>
          <line x1="33" y1="40" x2="97" y2="40" stroke="#38bdf8" stroke-width="3"/>
          <line x1="45" y1="53" x2="85" y2="27" stroke="#818cf8" stroke-width="2.5"/>
          <circle cx="65" cy="12" r="6.5" fill="#22c55e"/>
          <circle cx="65" cy="68" r="6.5" fill="#22c55e"/>
          <circle cx="33" cy="40" r="6.5" fill="#22c55e"/>
          <circle cx="97" cy="40" r="6.5" fill="#22c55e"/>
          <circle cx="45" cy="53" r="5.5" fill="#22c55e"/>
          <circle cx="85" cy="27" r="5.5" fill="#22c55e"/>
          <circle cx="65" cy="40" r="10.5" fill="#eab308" stroke="#38bdf8" stroke-width="2"/>
          <text x="65" y="81" fill="#94a3b8" font-size="11" text-anchor="middle">AX6 • Octahedral (90°)</text>
        </svg>
        <div style="font-weight:700; color:#e0f2fe; font-size:0.9rem;">SF₆</div>
      </div>
    </div>
    """


def render_home_page() -> None:
    """Page 1: Home Dashboard."""
    _render_hero("BTech CSE (AI & ML) Computational Chemistry Project")

    col_intro, col_cta = st.columns([2.2, 1.0], gap="large")
    with col_intro:
        st.markdown(
            """
            <div class="sci-card">
                <h3>🧪 Development of an Interactive Molecular Geometry Predictor Using VSEPR Theory</h3>
                <p>
                    Understanding three-dimensional molecular shape is fundamental to chemistry,
                    biochemistry, materials science, and drug discovery. A molecule's 3D arrangement
                    governs its dipole moment, reactivity, intermolecular forces, and biological binding.
                    This platform combines a <strong>curated VSEPR chemical knowledge base</strong> with
                    <strong>RDKit molecular graph modeling</strong> and <strong>interactive 3D visualization</strong>
                    to predict, explain, and inspect molecular geometries accurately.
                </p>
            </div>
            """,
            unsafe_allow_html=True,
        )

    with col_cta:
        st.markdown(
            """
            <div class="sci-card">
                <h4>🚀 Quick Launch</h4>
                <p>Jump straight into the VSEPR Geometry Predictor or explore 3D conformers.</p>
            </div>
            """,
            unsafe_allow_html=True,
        )
        if st.button("🔬 Start Prediction", type="primary", use_container_width=True):
            st.session_state["nav_page"] = "🔬 Molecular Geometry Predictor"
            st.rerun()
        if st.button("🧬 Open 3D Visualizer", use_container_width=True):
            st.session_state["nav_page"] = "🧬 3D Molecular Visualizer"
            st.rerun()

    col_a, col_b, col_c = st.columns(3, gap="medium")
    with col_a:
        st.markdown(
            """
            <div class="sci-card">
                <h4>📐 What Is Molecular Geometry?</h4>
                <p>
                    Molecular geometry describes the three-dimensional spatial arrangement of atomic
                    nuclei within a molecule. It is characterized by bond lengths and bond angles
                    between atoms bonded to a central atom, ignoring non-bonding lone pairs in the
                    final shape name while still accounting for their repulsive influence.
                </p>
            </div>
            """,
            unsafe_allow_html=True,
        )
    with col_b:
        st.markdown(
            """
            <div class="sci-card">
                <h4>⚡ Introduction to VSEPR Theory</h4>
                <p>
                    <strong>Valence Shell Electron Pair Repulsion (VSEPR)</strong> theory states that
                    electron domains (bonding pairs and lone pairs) around a central atom arrange
                    themselves as far apart as possible to minimize electrostatic repulsion,
                    producing predictable electron-domain and molecular geometries.
                </p>
            </div>
            """,
            unsafe_allow_html=True,
        )
    with col_c:
        st.markdown(
            """
            <div class="sci-card">
                <h4>⚙️ How This Application Works</h4>
                <p>
                    1. Enter or select a validated molecular formula.<br/>
                    2. The prediction engine retrieves curated AXE parameters.<br/>
                    3. Electron-pair &amp; molecular geometries are differentiated.<br/>
                    4. RDKit + py3Dmol render an interactive 3D structure.
                </p>
            </div>
            """,
            unsafe_allow_html=True,
        )

    st.markdown("### 🧊 Representative Molecular Geometry Illustrations")
    st.markdown(_geometry_svg_gallery(), unsafe_allow_html=True)

    st.markdown("### 📚 Supported Curated Molecules")
    pills = "".join(
        f'<span class="formula-pill">{rec.formula} ({rec.vsepr_notation} • {rec.molecular_geometry})</span>'
        for rec in CURATED_MOLECULES.values()
    )
    st.markdown(f'<div class="sci-card">{pills}</div>', unsafe_allow_html=True)

    st.plotly_chart(build_dataset_overview_chart(), use_container_width=True)


def _render_prediction_details(result: PredictionResult) -> None:
    """Render all 10 required VSEPR outputs, charts, downloads, and 3D preview."""
    st.markdown(
        f"""
        <div class="sci-card" style="border-color: rgba(56, 189, 248, 0.5);">
            <div style="display:flex; justify-content:space-between; align-items:center; flex-wrap:wrap; gap:8px;">
                <div>
                    <span class="hero-badge" style="margin-bottom:0.25rem;">Validated VSEPR Prediction</span>
                    <h2 style="margin:0; color:#f8fafc;">{result.display_formula} — {result.name}</h2>
                </div>
                <div class="axe-pill">VSEPR Notation: {result.vsepr_notation}</div>
            </div>
        </div>
        """,
        unsafe_allow_html=True,
    )

    # Row 1: Core atomic & electron counts (1-5)
    c1, c2, c3, c4, c5 = st.columns(5)
    with c1:
        st.markdown(_metric_tile("1. Molecular Formula", result.display_formula, result.name, mono=True), unsafe_allow_html=True)
    with c2:
        st.markdown(_metric_tile("2. Central Atom", result.central_atom, f"Model: {result.hybridization_model}", mono=True), unsafe_allow_html=True)
    with c3:
        st.markdown(_metric_tile("3. Bonded Atoms", str(result.bonded_atoms), "Terminal ligands", mono=True), unsafe_allow_html=True)
    with c4:
        st.markdown(_metric_tile("4. Bonding Pairs", str(result.bonding_pairs), "Bonding electron domains", mono=True), unsafe_allow_html=True)
    with c5:
        st.markdown(_metric_tile("5. Lone Pairs", str(result.lone_pairs), f"On central {result.central_atom}", mono=True), unsafe_allow_html=True)

    # Row 2: VSEPR Notation, Electron Geometry, Molecular Geometry, Bond Angles (6-9)
    g1, g2, g3, g4 = st.columns(4)
    with g1:
        st.markdown(_metric_tile("6. VSEPR Notation", result.vsepr_notation, f"Steric Number = {result.steric_number}", mono=True), unsafe_allow_html=True)
    with g2:
        st.markdown(_metric_tile("7. Electron Pair Geometry", result.electron_geometry, "All valence electron domains"), unsafe_allow_html=True)
    with g3:
        st.markdown(_metric_tile("8. Molecular Geometry", result.molecular_geometry, "Spatial arrangement of atoms"), unsafe_allow_html=True)
    with g4:
        st.markdown(_metric_tile("9. Approximate Bond Angle", result.bond_angles, f"Polarity: {result.polarity}"), unsafe_allow_html=True)

    # Explicit distinction banner when lone pairs exist
    if result.lone_pairs > 0:
        st.info(
            f"**Electron-Domain vs. Molecular Geometry:** Because **{result.formula}** has "
            f"**{result.lone_pairs} lone pair(s)** on **{result.central_atom}**, its "
            f"**electron-pair geometry** is **{result.electron_geometry}**, whereas its "
            f"**molecular geometry** (positions of bonded atoms only) is **{result.molecular_geometry}**."
        )
    else:
        st.success(
            f"**Electron-Domain vs. Molecular Geometry:** With **0 lone pairs** on **{result.central_atom}**, "
            f"the electron-pair geometry and molecular geometry are both **{result.molecular_geometry}**."
        )

    # Row 3: Explanation (10) + Electron Domain Chart
    exp_col, chart_col = st.columns([1.65, 1.0], gap="large")
    with exp_col:
        st.markdown("#### 10. Chemical Explanation of Predicted Geometry")
        st.markdown(
            f'<div class="explanation-box">{result.explanation}</div>',
            unsafe_allow_html=True,
        )
        st.caption(f"🔬 {result.scientific_note}")

        # Download buttons
        dl1, dl2, dl3 = st.columns(3)
        with dl1:
            st.download_button(
                label="⬇️ Download CSV",
                data=format_prediction_csv(result),
                file_name=f"{result.formula}_vsepr_prediction.csv",
                mime="text/csv",
                use_container_width=True,
            )
        with dl2:
            st.download_button(
                label="📄 Download TXT Report",
                data=format_prediction_text(result),
                file_name=f"{result.formula}_vsepr_report.txt",
                mime="text/plain",
                use_container_width=True,
            )
        with dl3:
            if st.button("🧬 Inspect in 3D Page", use_container_width=True):
                st.session_state["visualizer_formula"] = result.formula
                st.session_state["nav_page"] = "🧬 3D Molecular Visualizer"
                st.rerun()

    with chart_col:
        st.plotly_chart(build_electron_domain_chart(result), use_container_width=True)

    # Inline 3D Preview
    st.markdown(f"#### 🧊 Interactive 3D Molecular Structure — {result.display_formula}")
    conformer = generate_3d_conformer(result.formula)
    if conformer.success:
        html_3d = render_3d_viewer_html(conformer, style_mode="Ball & Stick", show_labels=True, height=390, width=820)
        components.html(html_3d, height=405, scrolling=False)
        st.caption(f"Method: {conformer.conformer_method} — {conformer.disclaimer}")
    else:
        st.warning(conformer.error_message)


def _apply_sample_molecule(formula: str) -> None:
    """Callback to populate formula input and run prediction for a sample molecule."""
    st.session_state["formula_input"] = formula
    st.session_state["selected_dropdown"] = formula
    st.session_state["visualizer_formula"] = formula
    st.session_state["active_prediction"] = predict_geometry(formula)


def _predict_from_dropdown() -> None:
    """Callback to predict geometry from the currently selected dropdown molecule."""
    selected = st.session_state.get("selected_dropdown", "H2O")
    _apply_sample_molecule(selected)


def _reset_predictor() -> None:
    """Callback to clear formula input and reset active prediction."""
    st.session_state["formula_input"] = ""
    st.session_state["active_prediction"] = None


def _apply_comparison_preset(mol_a: str, mol_b: str) -> None:
    """Callback to apply a molecule comparison preset."""
    st.session_state["compare_a"] = mol_a
    st.session_state["compare_b"] = mol_b


def render_predictor_page() -> None:
    """Page 2: Molecular Geometry Predictor."""
    _render_hero("VSEPR Prediction Engine • Curated Structural Chemistry")

    supported = get_supported_formulas()

    st.markdown("### 🔍 Enter or Select a Molecule")
    col_in, col_dd = st.columns([1.3, 1.0], gap="medium")

    with col_in:
        typed_formula = st.text_input(
            "Enter Molecular Formula (e.g., H2O, NH3, CH4, SF4, XeF4)",
            key="formula_input",
            placeholder="Type a molecular formula such as H2O, CO2, ClF3...",
        )

    with col_dd:
        st.selectbox(
            "Or Select from Validated Molecules",
            options=supported,
            key="selected_dropdown",
            format_func=lambda f: f"{f} — {CURATED_MOLECULES[f].name}",
        )

    btn_col1, btn_col2, btn_col3 = st.columns([1.2, 1.2, 1.0])
    with btn_col1:
        predict_typed_clicked = st.button("🔬 Predict Geometry", type="primary", use_container_width=True)
    with btn_col2:
        st.button(
            "📋 Predict Selected Dropdown",
            on_click=_predict_from_dropdown,
            use_container_width=True,
        )
    with btn_col3:
        st.button("🔄 Clear / Reset", on_click=_reset_predictor, use_container_width=True)

    st.markdown("**Quick Sample Molecule Buttons:**")
    sample_cols_1 = st.columns(6)
    sample_cols_2 = st.columns(6)
    all_sample_cols = sample_cols_1 + sample_cols_2
    for idx, formula in enumerate(supported):
        with all_sample_cols[idx]:
            st.button(
                formula,
                key=f"sample_btn_{formula}",
                on_click=_apply_sample_molecule,
                args=(formula,),
                use_container_width=True,
            )

    if predict_typed_clicked:
        result = predict_geometry(typed_formula)
        st.session_state["active_prediction"] = result
        if result.success:
            st.session_state["visualizer_formula"] = result.formula

    active: PredictionResult | None = st.session_state.get("active_prediction")
    if active is None:
        st.info("Enter a supported formula or click one of the sample molecule buttons above to begin.")
    elif not active.success:
        st.error(f"**Unsupported or Ambiguous Input:** {active.error_message}")
        st.markdown(
            "**Supported molecules in the curated dataset:** "
            + ", ".join(f"`{f}`" for f in active.suggested_formulas)
        )
    else:
        _render_prediction_details(active)

    with st.expander("🔎 Search Curated Molecular Database", expanded=False):
        search_term = st.text_input(
            "Filter by formula, name, central atom, AXE notation, or geometry",
            placeholder="e.g., Bent, AX4E, Xenon, Tetrahedral...",
            key="db_search_input",
        )
        matches = search_molecules(search_term)
        if matches:
            st.dataframe(database_to_dataframe(matches), use_container_width=True, hide_index=True)
        else:
            st.warning(f"No curated molecules matched '{search_term}'.")


def render_visualizer_page() -> None:
    """Page 3: 3D Molecular Visualizer."""
    _render_hero("RDKit + 3Dmol.js • Interactive 3D Conformer Inspection")

    supported = get_supported_formulas()
    default_f = st.session_state.get("visualizer_formula", "H2O")
    default_idx = supported.index(default_f) if default_f in supported else 0

    ctrl1, ctrl2, ctrl3, ctrl4 = st.columns([1.4, 1.1, 0.8, 0.7])
    with ctrl1:
        selected_formula = st.selectbox(
            "Select Supported Molecule",
            options=supported,
            index=default_idx,
            format_func=lambda f: f"{f} — {CURATED_MOLECULES[f].name} ({CURATED_MOLECULES[f].molecular_geometry})",
        )
    with ctrl2:
        style_mode = st.selectbox(
            "Rendering Style",
            options=["Ball & Stick", "Stick Only", "Space-Filling (VDW)"],
        )
    with ctrl3:
        show_labels = st.checkbox("Show Atom Labels", value=True)
    with ctrl4:
        spin_mode = st.checkbox("Auto-Spin", value=False)

    custom_test = st.text_input(
        "Optional: Test Custom Formula Lookup in 3D Viewer",
        placeholder="Leave blank to view selected molecule, or enter a formula to validate...",
    )
    target_query = custom_test.strip() if custom_test.strip() else selected_formula
    if target_query in supported:
        st.session_state["visualizer_formula"] = target_query

    pred = predict_geometry(target_query)
    conformer = generate_3d_conformer(target_query)

    if not pred.success or not conformer.success:
        msg = conformer.error_message or pred.error_message
        st.error(f"**Visualization Unavailable:** {msg}")
        st.info("Supported formulas for 3D visualization: " + ", ".join(f"`{f}`" for f in supported))
        return

    # Display molecular formula prominently above the 3D viewer
    st.markdown(
        f"""
        <div class="viewer-header">
            <div>
                <span style="color:#7dd3fc; font-size:0.78rem; text-transform:uppercase; letter-spacing:0.08em; font-weight:700;">
                    Interactive 3D Molecular Structure
                </span>
                <h2 style="margin:0.1rem 0 0 0; color:#f8fafc;">
                    {conformer.display_formula} ({conformer.name}) — {pred.molecular_geometry}
                </h2>
            </div>
            <div style="text-align:right;">
                <span class="axe-pill">{pred.vsepr_notation}</span>
                <div style="color:#94a3b8; font-size:0.8rem; margin-top:4px;">
                    Bond Angles: {pred.bond_angles}
                </div>
            </div>
        </div>
        """,
        unsafe_allow_html=True,
    )

    viewer_col, info_col = st.columns([2.1, 1.0], gap="large")
    with viewer_col:
        html_3d = render_3d_viewer_html(
            conformer,
            style_mode=style_mode,
            show_labels=show_labels,
            spin=spin_mode,
            width=760,
            height=480,
        )
        components.html(html_3d, height=495, scrolling=False)
        st.caption(
            "Controls: Left-click + drag to rotate • Scroll wheel to zoom • Right-click + drag to pan."
        )
        st.info(f"**Conformer Method:** {conformer.conformer_method}\n\n{conformer.disclaimer}")

    with info_col:
        st.markdown(
            f"""
            <div class="sci-card">
                <h4>🔬 Structural Summary</h4>
                <p>
                    <strong>Formula:</strong> {pred.formula}<br/>
                    <strong>Central Atom:</strong> {pred.central_atom}<br/>
                    <strong>Atoms in Model:</strong> {conformer.atom_count}<br/>
                    <strong>Bonds in Model:</strong> {conformer.bond_count}<br/>
                    <strong>Electron Geometry:</strong> {pred.electron_geometry}<br/>
                    <strong>Molecular Geometry:</strong> {pred.molecular_geometry}<br/>
                    <strong>Curated SMILES:</strong> <code>{pred.smiles}</code>
                </p>
            </div>
            """,
            unsafe_allow_html=True,
        )

        # CPK element color legend for atoms present in this molecule
        present_elements = sorted({el for el, _, _, _ in conformer.atom_coordinates})
        legend_items = "".join(
            f'<div style="display:flex; align-items:center; gap:8px; margin:4px 0;">'
            f'<span style="width:14px; height:14px; border-radius:50%; background:{CPK_COLORS.get(el, "#94a3b8")}; '
            f'display:inline-block; border:1px solid #cbd5e1;"></span>'
            f'<span style="color:#e2e8f0; font-size:0.88rem;"><strong>{el}</strong></span></div>'
            for el in present_elements
        )
        st.markdown(
            f'<div class="sci-card"><h4>🎨 Atom Color Legend</h4>{legend_items}</div>',
            unsafe_allow_html=True,
        )

        coord_df = pd.DataFrame(
            conformer.atom_coordinates,
            columns=["Atom", "X (Å)", "Y (Å)", "Z (Å)"],
        )
        st.markdown("**3D Cartesian Coordinates (Å)**")
        st.dataframe(coord_df, use_container_width=True, hide_index=True)


def render_vsepr_theory_page() -> None:
    """Page 4: VSEPR Theory Educational Guide."""
    _render_hero("Valence Shell Electron Pair Repulsion • Theoretical Foundations")

    c1, c2 = st.columns(2, gap="medium")
    with c1:
        st.markdown(
            """
            <div class="sci-card">
                <h3>📘 What Is VSEPR Theory?</h3>
                <p>
                    <strong>Valence Shell Electron Pair Repulsion (VSEPR)</strong> theory is a
                    fundamental chemical model used to predict the three-dimensional geometry of
                    molecules from the number of electron pairs surrounding their central atom.
                    Because negatively charged electron domains repel one another electrostatically,
                    they adopt spatial orientations that maximize angular separation.
                </p>
            </div>
            """,
            unsafe_allow_html=True,
        )
        st.markdown(
            """
            <div class="sci-card">
                <h3>🔗 Bonding Pairs vs. Lone Pairs</h3>
                <p>
                    <strong>Bonding Pairs (X):</strong> Electron pairs shared between the central atom
                    and a bonded ligand. Single, double, and triple bonds each count as
                    <em>one bonding electron domain</em> in VSEPR counting (e.g., CO₂ has two double-bond
                    domains → AX₂).<br/><br/>
                    <strong>Lone Pairs (E):</strong> Non-bonding valence electron pairs localized on the
                    central atom. Because a lone pair is attracted by only one nucleus, its electron
                    cloud spreads out over a larger solid angle than a bonding pair.
                </p>
            </div>
            """,
            unsafe_allow_html=True,
        )

    with c2:
        st.markdown(
            """
            <div class="sci-card">
                <h3>⚡ Electron Pair Repulsion Hierarchy</h3>
                <p>
                    Repulsion strength decreases in the following order:<br/>
                    <strong>Lone Pair – Lone Pair &gt; Lone Pair – Bonding Pair &gt; Bonding Pair – Bonding Pair</strong><br/><br/>
                    This explains bond-angle compression across the steric-number-4 series:
                    CH₄ (0 lone pairs, 109.5°) → NH₃ (1 lone pair, ~107°) → H₂O (2 lone pairs, ~104.5°).
                    In trigonal bipyramidal systems (SN = 5), lone pairs preferentially occupy
                    <em>equatorial</em> positions because equatorial sites experience only two 90°
                    interactions instead of three.
                </p>
            </div>
            """,
            unsafe_allow_html=True,
        )
        st.markdown(
            """
            <div class="sci-card">
                <h3>🏷️ AXE Notation &amp; Electron vs. Molecular Geometry</h3>
                <p>
                    VSEPR summarizes a central atom's environment as <strong>AX<sub>m</sub>E<sub>n</sub></strong>:
                    <br/>• <strong>A</strong> = Central atom
                    <br/>• <strong>X<sub>m</sub></strong> = Number of bonded atoms / bonding domains (m)
                    <br/>• <strong>E<sub>n</sub></strong> = Number of lone pairs on the central atom (n)
                    <br/><br/>
                    <strong>Electron Geometry</strong> depends on the steric number (<em>m + n</em>),
                    whereas <strong>Molecular Geometry</strong> describes only the positions of the
                    bonded atoms (<em>X</em>).
                </p>
            </div>
            """,
            unsafe_allow_html=True,
        )

    st.markdown("### 📊 Complete VSEPR AXE Reference Table")
    st.dataframe(reference_table_to_dataframe(), use_container_width=True, hide_index=True)


def render_comparison_page() -> None:
    """Page 5: Side-by-Side Molecule Comparison."""
    _render_hero("Comparative Structural Analysis • Side-by-Side VSEPR Inspector")

    supported = get_supported_formulas()

    st.markdown("**Quick Presets:**")
    p1, p2, p3, p4 = st.columns(4)
    p1.button(
        "CH₄ vs H₂O (SN=4)",
        on_click=_apply_comparison_preset,
        args=("CH4", "H2O"),
        use_container_width=True,
    )
    p2.button(
        "CO₂ vs SO₂ (Dioxide)",
        on_click=_apply_comparison_preset,
        args=("CO2", "SO2"),
        use_container_width=True,
    )
    p3.button(
        "PCl₅ vs SF₄ (SN=5)",
        on_click=_apply_comparison_preset,
        args=("PCl5", "SF4"),
        use_container_width=True,
    )
    p4.button(
        "SF₆ vs XeF₄ (SN=6)",
        on_click=_apply_comparison_preset,
        args=("SF6", "XeF4"),
        use_container_width=True,
    )

    sel1, sel2 = st.columns(2, gap="large")
    with sel1:
        mol_a = st.selectbox(
            "Select First Molecule",
            options=supported,
            key="compare_a",
            format_func=lambda f: f"{f} — {CURATED_MOLECULES[f].name}",
        )
    with sel2:
        mol_b = st.selectbox(
            "Select Second Molecule",
            options=supported,
            key="compare_b",
            format_func=lambda f: f"{f} — {CURATED_MOLECULES[f].name}",
        )

    comp = compare_molecules(mol_a, mol_b)
    res_a, res_b = comp["first"], comp["second"]

    card_a, card_b = st.columns(2, gap="large")
    for col, res, accent in ((card_a, res_a, "#38bdf8"), (card_b, res_b, "#818cf8")):
        with col:
            st.markdown(
                f"""
                <div class="sci-card" style="border-top: 3px solid {accent};">
                    <div style="display:flex; justify-content:space-between; align-items:center;">
                        <h3 style="margin:0;">{res.display_formula} — {res.name}</h3>
                        <span class="axe-pill">{res.vsepr_notation}</span>
                    </div>
                    <p style="margin-top:0.75rem;">
                        <strong>Central Atom:</strong> {res.central_atom}<br/>
                        <strong>Electron Geometry:</strong> {res.electron_geometry}<br/>
                        <strong>Molecular Geometry:</strong> {res.molecular_geometry}<br/>
                        <strong>Bond Angles:</strong> {res.bond_angles}<br/>
                        <strong>Bonding Pairs:</strong> {res.bonding_pairs} |
                        <strong>Lone Pairs:</strong> {res.lone_pairs}<br/>
                        <strong>Polarity:</strong> {res.polarity}
                    </p>
                </div>
                """,
                unsafe_allow_html=True,
            )

    st.markdown("### 📋 Side-by-Side Property Table")
    st.dataframe(build_comparison_dataframe(res_a, res_b), use_container_width=True, hide_index=True)

    st.plotly_chart(build_comparison_bar_chart(res_a, res_b), use_container_width=True)

    st.markdown("### 🧬 Side-by-Side 3D Structure Comparison")
    vcol1, vcol2 = st.columns(2, gap="large")
    for vcol, res in ((vcol1, res_a), (vcol2, res_b)):
        with vcol:
            st.markdown(f"**{res.display_formula} ({res.molecular_geometry})**")
            conf = generate_3d_conformer(res.formula)
            if conf.success:
                components.html(
                    render_3d_viewer_html(conf, style_mode="Ball & Stick", show_labels=True, width=420, height=340),
                    height=355,
                    scrolling=False,
                )
            else:
                st.warning(conf.error_message)


def render_about_page() -> None:
    """Page 6: About Project."""
    _render_hero("Project Documentation • Academic & Technical Overview")

    st.info(
        "**Educational Computational Chemistry Tool:** This application is an educational "
        "computational chemistry tool based on Valence Shell Electron Pair Repulsion (VSEPR) theory, "
        "designed to demonstrate rigorous scientific software engineering for BTech CSE (AI & ML)."
    )

    col1, col2 = st.columns(2, gap="medium")
    with col1:
        st.markdown(
            """
            <div class="sci-card">
                <h3>📄 Project Abstract</h3>
                <p>
                    <em>Development of an Interactive Molecular Geometry Predictor Using VSEPR Theory</em>
                    is a Python-based scientific web platform that predicts and visualizes the
                    three-dimensional shapes of inorganic and simple organic molecules. Rather than
                    relying on error-prone heuristic formula parsing or raw force-field approximations,
                    the system pairs a curated, validated VSEPR chemical database with an independent
                    prediction engine and interactive RDKit/3Dmol.js molecular visualization.
                </p>
            </div>
            """,
            unsafe_allow_html=True,
        )
        st.markdown(
            """
            <div class="sci-card">
                <h3>🎯 Objectives</h3>
                <ul>
                    <li>Accurately predict electron-pair and molecular geometries via AXE notation.</li>
                    <li>Explicitly distinguish electron-domain geometry from molecular geometry.</li>
                    <li>Visualize molecules interactively in 3D with accurate connectivity and atom labels.</li>
                    <li>Provide educational explanations, molecule comparisons, and exportable reports.</li>
                    <li>Enforce scientific honesty by rejecting ambiguous or unsupported bare formulas.</li>
                </ul>
            </div>
            """,
            unsafe_allow_html=True,
        )
        st.markdown(
            """
            <div class="sci-card">
                <h3>🛠️ Technologies Used</h3>
                <ul>
                    <li><strong>Python 3</strong> — Core logic, modular architecture, and unit testing.</li>
                    <li><strong>Streamlit</strong> — Interactive multipage scientific web interface.</li>
                    <li><strong>RDKit</strong> — Molecular graph construction and 3D conformer generation.</li>
                    <li><strong>py3Dmol / 3Dmol.js</strong> — Hardware-accelerated interactive 3D rendering.</li>
                    <li><strong>Plotly &amp; Pandas</strong> — Interactive data charts and structured tables.</li>
                    <li><strong>Pytest</strong> — Automated verification of VSEPR predictions and edge cases.</li>
                </ul>
            </div>
            """,
            unsafe_allow_html=True,
        )

    with col2:
        st.markdown(
            """
            <div class="sci-card">
                <h3>❓ Problem Statement</h3>
                <p>
                    Students and early-stage researchers often struggle to connect 2D Lewis formulas
                    to 3D molecular shapes—especially when lone pairs distort bond angles or when
                    expanded-octet central atoms produce seesaw, T-shaped, or square-planar geometries.
                    Generic formula-to-shape tools frequently fabricate predictions for ambiguous
                    formulas or conflate force-field energy minimization with VSEPR theory.
                </p>
            </div>
            """,
            unsafe_allow_html=True,
        )
        st.markdown(
            """
            <div class="sci-card">
                <h3>🔬 Methodology</h3>
                <p>
                    <strong>1. Curated Knowledge Base:</strong> Validated records store central atom,
                    bonding/lone pairs, steric number, AXE notation, bond angles, and SMILES.<br/>
                    <strong>2. Decoupled Prediction Engine:</strong> Normalizes inputs, resolves curated
                    records, builds AXE notation, and generates chemical explanations.<br/>
                    <strong>3. 3D Conformer Pipeline:</strong> Uses RDKit ETKDGv3 + UFF for standard-valence
                    molecules and VSEPR-templated RDKit conformers for hypervalent species.
                </p>
            </div>
            """,
            unsafe_allow_html=True,
        )
        st.markdown(
            """
            <div class="sci-card">
                <h3>🌍 Applications, Limitations &amp; Future Scope</h3>
                <p>
                    <strong>Applications:</strong> Chemistry education, structural intuition building,
                    computational chemistry prototyping, and cheminformatics demonstrations.<br/>
                    <strong>Limitations:</strong> Restricted to curated single-central-atom molecules;
                    VSEPR does not model transition-metal d-orbital ligand field splitting, solid-state
                    crystal packing, or exact quantum-mechanical bond angles.<br/>
                    <strong>Future Scope:</strong> Arbitrary SMILES/InChI parsing, automatic point-group
                    symmetry classification, DFT/xTB quantum geometry optimization, and ML-assisted
                    bond-angle refinement.
                </p>
            </div>
            """,
            unsafe_allow_html=True,
        )


def main() -> None:
    """Configure page, inject CSS theme, render sidebar navigation, and route pages."""
    st.set_page_config(
        page_title="Molecular Geometry Predictor | VSEPR",
        page_icon="🧪",
        layout="wide",
        initial_sidebar_state="expanded",
    )
    _init_session_state()

    css_block = load_css(CSS_PATH)
    if css_block:
        st.markdown(css_block, unsafe_allow_html=True)

    with st.sidebar:
        st.markdown(
            """
            <div style="padding: 0.4rem 0.2rem 0.9rem 0.2rem;">
                <div style="font-size: 1.15rem; font-weight: 800; color: #f8fafc; letter-spacing: 0.02em;">
                    🧪 VSEPR Studio
                </div>
                <div style="font-size: 0.78rem; color: #7dd3fc;">
                    Computational Chemistry Platform
                </div>
            </div>
            """,
            unsafe_allow_html=True,
        )
        selected_page = st.radio(
            "Navigation",
            options=NAV_PAGES,
            index=NAV_PAGES.index(st.session_state["nav_page"]),
            label_visibility="collapsed",
        )
        st.session_state["nav_page"] = selected_page

        st.markdown("---")
        st.markdown(
            f"""
            <div style="font-size: 0.82rem; color: #94a3b8; line-height: 1.5;">
                <strong style="color:#e2e8f0;">Validated Dataset:</strong> {len(CURATED_MOLECULES)} molecules<br/>
                <strong style="color:#e2e8f0;">AXE Classes:</strong> Linear to Octahedral<br/>
                <strong style="color:#e2e8f0;">3D Engine:</strong> RDKit + 3Dmol.js
            </div>
            """,
            unsafe_allow_html=True,
        )

    page = st.session_state["nav_page"]
    if page == "🏠 Home Dashboard":
        render_home_page()
    elif page == "🔬 Molecular Geometry Predictor":
        render_predictor_page()
    elif page == "🧬 3D Molecular Visualizer":
        render_visualizer_page()
    elif page == "📘 VSEPR Theory":
        render_vsepr_theory_page()
    elif page == "⚖️ Molecule Comparison":
        render_comparison_page()
    elif page == "ℹ️ About Project":
        render_about_page()


if __name__ == "__main__":
    main()
