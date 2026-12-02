"""Integration tests for all 6 Streamlit pages and interactive controls via AppTest."""

from __future__ import annotations

from pathlib import Path
from streamlit.testing.v1 import AppTest

APP_PATH = str(Path(__file__).resolve().parents[1] / "app.py")


def test_all_pages_render_without_exceptions() -> None:
    """Verify every sidebar navigation page renders cleanly with zero Streamlit errors."""
    at = AppTest.from_file(APP_PATH, default_timeout=20)
    at.run()
    assert not at.exception

    pages = [
        "🏠 Home Dashboard",
        "🔬 Molecular Geometry Predictor",
        "🧬 3D Molecular Visualizer",
        "📘 VSEPR Theory",
        "⚖️ Molecule Comparison",
        "ℹ️ About Project",
    ]
    for page in pages:
        at.sidebar.radio[0].set_value(page).run()
        assert not at.exception, f"Exception on page {page}: {at.exception}"


def test_predictor_workflow_valid_and_invalid_inputs() -> None:
    """Test typing valid and invalid formulas on the Predictor page."""
    at = AppTest.from_file(APP_PATH, default_timeout=20)
    at.run()

    # Click Start Prediction on Home Dashboard
    start_btn = [b for b in at.button if "Start Prediction" in b.label][0]
    start_btn.click().run()
    assert not at.exception
    assert at.session_state["nav_page"] == "🔬 Molecular Geometry Predictor"

    # Predict XeF4 via text input
    formula_box = [t for t in at.text_input if "Enter Molecular Formula" in t.label][0]
    formula_box.set_value("XeF4").run()
    predict_btn = [b for b in at.button if "Predict Geometry" in b.label][0]
    predict_btn.click().run()
    assert not at.exception
    assert at.session_state["active_prediction"].formula == "XeF4"
    assert at.session_state["active_prediction"].molecular_geometry == "Square Planar"

    # Test invalid/ambiguous formula
    formula_box = [t for t in at.text_input if "Enter Molecular Formula" in t.label][0]
    formula_box.set_value("C2H6O").run()
    predict_btn = [b for b in at.button if "Predict Geometry" in b.label][0]
    predict_btn.click().run()
    assert not at.exception
    assert at.session_state["active_prediction"].success is False
    assert len(at.error) >= 1
