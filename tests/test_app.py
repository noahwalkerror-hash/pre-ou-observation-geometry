"""Exercise the angle controls and plots through actual Streamlit reruns."""
from pathlib import Path

import pytest
from streamlit.testing.v1 import AppTest

from pre_ou.model import CRITICAL_DEG

APP = Path(__file__).resolve().parents[1] / "app.py"


def _assert_clean(at):
    assert not at.exception, [x.message for x in at.exception]
    assert len(at.get("plotly_chart")) >= 2
    assert any("sin θ" == x.label for x in at.metric)


@pytest.mark.parametrize("angle,label", [
    (0.0, "Marginal"), (15.0, "Overdamped"), (24.27, "Overdamped"),
    (45.0, "Underdamped"), (90.0, "Undamped"),
])
def test_slider_updates_response_and_regime(angle, label):
    at = AppTest.from_file(str(APP), default_timeout=20).run()
    at.slider(key="theta_deg").set_value(angle).run()
    _assert_clean(at)
    assert label in at.metric[-1].value
    assert at.session_state["theta_deg"] == angle


def test_exact_critical_preset_retains_precision_and_reruns():
    at = AppTest.from_file(str(APP), default_timeout=20).run()
    at.button(key="critical_preset").click().run()
    _assert_clean(at)
    assert at.session_state["theta_deg"] == CRITICAL_DEG
    assert "Critical" in at.metric[-1].value
    at.slider(key="tmax").set_value(100).run()
    _assert_clean(at)
    assert at.session_state["theta_deg"] == CRITICAL_DEG
    assert "Critical" in at.metric[-1].value
    assert any("Exact critical angle" in x.value for x in at.success)


def test_boundary_presets_and_derivative_overlay():
    at = AppTest.from_file(str(APP), default_timeout=20).run()
    for key, angle in [("preset_0", 0), ("nearcritical_preset", 24.27), ("preset_90", 90)]:
        at.button(key=key).click().run()
        _assert_clean(at)
        assert at.session_state["theta_deg"] == angle
    at.checkbox(key="show_derivative").check().run()
    _assert_clean(at)
    assert "sin t" in at.info[0].value
