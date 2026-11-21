"""Exercise the angle controls and plots through actual Streamlit reruns."""
from pathlib import Path

import numpy as np
import pytest
import streamlit as st
from numpy.testing import assert_allclose
from streamlit.testing.v1 import AppTest

from pre_ou.model import CRITICAL_DEG, coordinate_memory, green, hidden_poles, velocity_memory

APP = Path(__file__).resolve().parents[1] / "app.py"


@pytest.fixture
def displayed_figures(monkeypatch):
    """Keep the Plotly figures passed to the real chart renderer on each rerun."""
    figures = {}
    render = st.plotly_chart

    def capture(figure, **options):
        figures[options["key"]] = figure
        return render(figure, **options)

    monkeypatch.setattr(st, "plotly_chart", capture)
    return figures


def _assert_main_plots(at):
    assert not at.exception, [x.message for x in at.exception]
    assert [chart.key for chart in at.get("plotly_chart")] == [
        "poles_plot", "green_plot", "memory_plot",
    ]
    assert all(not group.get("plotly_chart") for group in at.expander)
    assert any(metric.label == "sin θ" for metric in at.metric)


def _assert_plotted_data(figures, theta, tmax):
    poles = next(trace for trace in figures["poles_plot"].data if trace.name == "Hidden poles")
    assert_allclose(np.asarray(poles.x) + 1j * np.asarray(poles.y), hidden_poles(theta))
    response = figures["green_plot"].data[0]
    memory = figures["memory_plot"].data[0]
    times = np.asarray(response.x)
    assert times[0] == 0 and times[-1] == tmax
    assert_allclose(memory.x, times)
    assert_allclose(response.y, green(times, theta))
    assert_allclose(memory.y, velocity_memory(times, theta))


@pytest.mark.parametrize("angle,label", [
    (0.0, "Marginal"), (15.0, "Overdamped"),
    (45.0, "Underdamped"), (90.0, "Undamped"),
])
def test_slider_updates_three_main_plots_and_regime(angle, label, displayed_figures):
    at = AppTest.from_file(str(APP), default_timeout=20).run()
    at.slider(key="theta_deg").set_value(angle).run()
    _assert_main_plots(at)
    _assert_plotted_data(displayed_figures, angle, at.slider(key="tmax").value)
    assert label in at.metric[-1].value
    assert at.session_state["theta_deg"] == angle


def test_exact_critical_preset_retains_precision_and_reruns(displayed_figures):
    at = AppTest.from_file(str(APP), default_timeout=20).run()
    at.button(key="critical_preset").click().run()
    _assert_main_plots(at)
    assert at.session_state["theta_deg"] == CRITICAL_DEG
    assert "Critical" in at.metric[-1].value
    at.slider(key="tmax").set_value(100).run()
    _assert_main_plots(at)
    _assert_plotted_data(displayed_figures, CRITICAL_DEG, 100)
    assert at.session_state["theta_deg"] == CRITICAL_DEG
    assert "Critical" in at.metric[-1].value
    assert any("Exact critical angle" in x.value for x in at.success)


def test_boundary_presets_and_optional_overlays(displayed_figures):
    at = AppTest.from_file(str(APP), default_timeout=20).run()
    for key, angle in [("preset_0", 0), ("preset_90", 90)]:
        at.button(key=key).click().run()
        _assert_main_plots(at)
        assert at.session_state["theta_deg"] == angle
    at.checkbox(key="show_derivative").check().run()
    at.checkbox(key="compare_velocity").check().run()
    _assert_main_plots(at)
    assert "sin t" in at.info[0].value
    response, derivative = displayed_figures["green_plot"].data
    assert_allclose(derivative.y, np.cos(derivative.x), atol=2e-15)
    velocity, coordinate, hidden = displayed_figures["memory_plot"].data
    assert_allclose(velocity.y, np.cos(velocity.x), atol=2e-15)
    assert_allclose(coordinate.y, coordinate_memory(coordinate.x, 90))
    assert_allclose(hidden.y, response.y)


def test_rotated_operator_displays_named_blocks():
    at = AppTest.from_file(str(APP), default_timeout=20).run()
    operator = next(group for group in at.expander if "Rotated operator" in group.label)
    block_labels = ["_{QQ}", "_{QH}", "_{HQ}", "_{HH}"]
    assert any(r"\begin{pmatrix}" in equation.value
               and all(label in equation.value for label in block_labels)
               for equation in operator.get("latex"))
