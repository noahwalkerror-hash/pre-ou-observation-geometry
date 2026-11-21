"""Exercise the angle controls and plots through actual Streamlit reruns."""
import csv
import io
import json
import re
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pytest
import streamlit as st
from numpy.testing import assert_allclose
from streamlit.testing.v1 import AppTest

from pre_ou.model import CRITICAL_DEG, green, green_derivative, hidden_poles, velocity_memory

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
    assert [chart.key for chart in at.get("plotly_chart")] == ["poles_plot", "green_plot"]
    assert all(not group.get("plotly_chart") for group in at.expander)
    assert any(metric.label == "sin θ" for metric in at.metric)


def _frame_settings(at):
    frame, = (element.proto for element in at.sidebar.get("bidi_component")
              if element.proto.component_name == "observation_frame")
    assert "<svg" in frame.html_content
    return json.loads(frame.json)


def test_sidebar_schematic_follows_the_shared_angle():
    at = AppTest.from_file(str(APP), default_timeout=20).run()

    def check_frame(expected):
        assert not at.exception, [error.message for error in at.exception]
        settings = _frame_settings(at)
        assert settings["angle"] == expected
        assert settings["eliminate"] == "h"
        assert at.sidebar.slider(key="theta_deg").value == expected

    check_frame(45.0)
    at.sidebar.slider(key="theta_deg").set_value(72.34).run()
    check_frame(72.34)
    for button, expected in [("preset_0", 0.0), ("preset_90", 90.0),
                             ("preset_45", 45.0), ("critical_preset", CRITICAL_DEG)]:
        at.button(key=button).click().run()
        check_frame(expected)
    at.sidebar.slider(key="tmax").set_value(60).run()
    check_frame(CRITICAL_DEG)


@pytest.mark.skipif(shutil.which("node") is None, reason="Node.js is required for the frontend test")
def test_schematic_rotates_on_uncommitted_slider_updates():
    subprocess.run(["node", str(Path(__file__).with_name("frame_client.mjs"))], check=True)


def _assert_plotted_data(figures, theta, tmax):
    poles = next(trace for trace in figures["poles_plot"].data if trace.name == "Hidden poles")
    assert_allclose(np.asarray(poles.x) + 1j * np.asarray(poles.y), hidden_poles(theta))
    response = figures["green_plot"].data[0]
    times = np.asarray(response.x)
    assert times[0] == 0 and times[-1] == tmax
    assert_allclose(response.y, green(times, theta))


def _assert_interior_overlays(figure, theta):
    response, memory, derivative = figure.data
    assert "Kθ" in memory.name
    assert "dG/dt" in derivative.name
    assert_allclose(memory.x, response.x)
    assert_allclose(derivative.x, response.x)
    assert_allclose(memory.y, velocity_memory(memory.x, theta))
    assert_allclose(derivative.y, green_derivative(derivative.x, theta))
    assert not np.allclose(memory.y, derivative.y)


def _displayed_equations(at):
    panel = next(group for group in at.get("flex_container") if group.key == "angle_equations")
    return [item.value.strip("$\n ") for item in panel.get("latex")]


def test_fixed_xy_reduction_and_restoration_of_rotated_view(displayed_figures):
    at = AppTest.from_file(str(APP), default_timeout=20).run()
    assert at.radio(key="eliminate").value == "h"
    at.checkbox(key="show_memory").check().run()
    at.radio(key="eliminate").set_value("y").run()
    for angle in (0.0, CRITICAL_DEG, 90.0):
        if angle == CRITICAL_DEG:
            at.button(key="critical_preset").click().run()
        else:
            at.slider(key="theta_deg").set_value(angle).run()
        assert not at.exception
        settings = _frame_settings(at)
        assert (settings["angle"], settings["eliminate"]) == (angle, "y")
        assert at.metric[-1].value == "Marginal"
        _assert_plotted_data(displayed_figures, 0.0, 20)
        response, memory = displayed_figures["green_plot"].data
        times = np.asarray(response.x)
        assert "K₀" in memory.name
        assert_allclose(response.y, -np.expm1(-times), atol=1e-15)
        assert_allclose(memory.y, np.exp(-times), atol=1e-15)
        gle, kernel, force = _displayed_equations(at)
        assert r"\ddot x+x" in gle and r"\dot x(\tau)" in gle
        assert "K_0" in gle and "K_0" in kernel and "e^{-t}" in kernel
        assert r"\frac{1}{z+1}" in force and r"\xi" in force
        work = " ".join(eq.value for eq in at.sidebar.latex)
        assert r"\delta W" in work and r"\delta y" in work
    at.slider(key="tmax").set_value(45).run()
    _assert_plotted_data(displayed_figures, 0.0, 45)
    at.radio(key="eliminate").set_value("h").run()
    _assert_plotted_data(displayed_figures, 90.0, 45)
    assert at.metric[-1].value == "Undamped"
    assert r"=\widetilde\xi(z)" in _displayed_equations(at)[2]
    assert "Kθ" in displayed_figures["green_plot"].data[1].name
    work = " ".join(eq.value for eq in at.sidebar.latex)
    assert r"\delta q" in work and r"\delta h" in work


def test_downloaded_curves_use_the_selected_reduction(monkeypatch):
    exports = []
    download_button = st.download_button

    def capture(label, data, **kwargs):
        exports.append(list(csv.DictReader(io.StringIO(data))))
        return download_button(label, data, **kwargs)

    monkeypatch.setattr(st, "download_button", capture)
    at = AppTest.from_file(str(APP), default_timeout=20).run()
    at.slider(key="theta_deg").set_value(36.25).run()
    for mode, retained, effective_angle in [("h", "q", 36.25), ("y", "x", 0.0)]:
        at.radio(key="eliminate").set_value(mode).run()
        assert not at.exception
        rows = exports[-1]
        assert {(float(row["theta_deg"]), row["eliminated"], row["retained"],
                 float(row["reduction_angle_deg"])) for row in rows} == {
            (36.25, mode, retained, effective_angle)}
        t = np.array([float(row["t"]) for row in rows])
        expected_kernel = np.exp(-t) if mode == "y" else velocity_memory(t, effective_angle)
        assert_allclose([float(row["K_theta_velocity"]) for row in rows], expected_kernel)
        assert_allclose([float(row["G_hidden"]) for row in rows], green(t, effective_angle))


@pytest.mark.parametrize("angle,label", [
    (0.0, "Marginal"), (15.0, "Overdamped"),
    (45.0, "Underdamped"), (90.0, "Undamped"),
])
def test_slider_updates_both_main_plots_and_regime(angle, label, displayed_figures):
    at = AppTest.from_file(str(APP), default_timeout=20).run()
    at.slider(key="theta_deg").set_value(angle).run()
    _assert_main_plots(at)
    _assert_plotted_data(displayed_figures, angle, at.slider(key="tmax").value)
    assert len(displayed_figures["green_plot"].data) == 1
    assert label in at.metric[-1].value
    assert at.session_state["theta_deg"] == angle


def test_exact_critical_preset_retains_precision_and_reruns(displayed_figures):
    at = AppTest.from_file(str(APP), default_timeout=20).run()
    at.button(key="critical_preset").click().run()
    _assert_main_plots(at)
    assert at.session_state["theta_deg"] == CRITICAL_DEG
    assert "Critical" in at.metric[-1].value
    at.checkbox(key="show_memory").check().run()
    at.slider(key="tmax").set_value(100).run()
    _assert_main_plots(at)
    _assert_plotted_data(displayed_figures, CRITICAL_DEG, 100)
    _assert_interior_overlays(displayed_figures["green_plot"], CRITICAL_DEG)
    assert at.session_state["theta_deg"] == CRITICAL_DEG
    assert "Critical" in at.metric[-1].value
    assert any("Exact critical angle" in x.value for x in at.success)


def test_single_overlay_switch_tracks_interior_and_endpoint_presets(displayed_figures):
    at = AppTest.from_file(str(APP), default_timeout=20).run()
    overlay, = at.checkbox
    assert overlay.key == "show_memory"
    assert overlay.label.lower().index("memory kernel") < overlay.label.index("dG/dt")
    assert not overlay.value
    overlay.check().run()
    _assert_interior_overlays(displayed_figures["green_plot"], at.slider(key="theta_deg").value)
    for key, angle in [("preset_0", 0), ("preset_90", 90)]:
        at.button(key=key).click().run()
        _assert_main_plots(at)
        assert at.session_state["theta_deg"] == angle
        response, combined = displayed_figures["green_plot"].data
        assert "memory kernel" in combined.name.lower() and "dG/dt" in combined.name
        assert_allclose(combined.x, response.x)
        times = np.asarray(combined.x)
        expected = np.exp(-times) if angle == 0 else np.cos(times)
        assert_allclose(combined.y, expected, atol=2e-15)
    assert "sin t" in at.info[0].value
    at.checkbox(key="show_memory").uncheck().run()
    assert len(displayed_figures["green_plot"].data) == 1
    _assert_plotted_data(displayed_figures, 90, at.slider(key="tmax").value)


def test_derivation_follows_the_coordinates_from_lagrangian_to_gle():
    at = AppTest.from_file(str(APP), default_timeout=20).run()
    assert [group.label for group in at.expander] == [
        "1. Total Lagrangian in x and y", "2. Observation Lagrangian in q and h",
        "3. Equations of motion for q and h", "4. Laplace operator, memory kernel and GLE",
    ]
    original, rotated, equations, reduction = at.expander
    original_tex = " ".join(element.value for element in original.get("latex"))
    rotated_tex = " ".join(element.value for element in rotated.get("latex"))
    equations_tex = " ".join(element.value for element in equations.get("latex"))
    assert r"\pi" in original_tex and r"\dot x-y" in original_tex
    assert r"\rho_q" in rotated_tex and r"\rho_h" in rotated_tex
    for term in (r"\ddot q", r"\ddot h", r"s\xi", r"c\xi"):
        assert term in equations_tex
    block_labels = ["_{qq}", "_{qh}", "_{hq}", "_{hh}"]
    assert any(r"\begin{pmatrix}" in equation.value
               and all(label in equation.value for label in block_labels)
               for equation in reduction.get("latex"))


@pytest.mark.parametrize("angle", [0.0, 15.0, CRITICAL_DEG, 60.0, 90.0])
def test_visible_gle_kernel_and_noise_equations_follow_the_angle(angle):
    at = AppTest.from_file(str(APP), default_timeout=20).run()
    if angle == CRITICAL_DEG:
        at.button(key="critical_preset").click().run()
    else:
        at.slider(key="theta_deg").set_value(angle).run()
    assert not at.exception
    panel = next(group for group in at.get("flex_container") if group.key == "angle_equations")
    assert not any(panel in section.get("flex_container") for section in at.expander)
    gle, kernel, force = _displayed_equations(at)
    assert r"K_\theta" in gle and r"K_\theta" in kernel
    local_terms, convolution = gle.split(r"+\int_0^t")
    assert r"\dot q(\tau)" in convolution and r"=\eta_\theta(t)" in convolution
    if angle == 0:
        assert local_terms == r"\ddot q+q"
        assert r"=e^{-t}" in kernel
        assert r"\frac{1}{z+1}\,\widetilde\xi(z)" in force
        return
    if angle == 90:
        assert local_terms == r"\ddot q+\dot q"
        assert r"=\cos t" in kernel
        assert force.endswith(r"=\widetilde\xi(z)")
        return

    c, s = np.cos(np.radians(angle)), np.sin(np.radians(angle))
    numbers = re.compile(r"-?\d+(?:\.\d+)?")
    assert_allclose(np.array(numbers.findall(local_terms), dtype=float), [s**2, c**2], rtol=5e-6)
    # Read the actual rounded coefficients in the displayed single-source filter.
    force_terms = force.replace("z^2", "Z").replace("(Z+1)", "P")
    assert_allclose(np.array(numbers.findall(force_terms), dtype=float), [s, c, c**2, s**2], rtol=5e-6)

    kernel_rhs = kernel.partition(r",\qquad")[0]
    coefficients = np.array(numbers.findall(kernel_rhs), dtype=float)
    t = np.array([0.0, 0.2, 1.0, 3.0, 10.0])
    if angle == CRITICAL_DEG:
        offset, rate, a, b = coefficients
        shape = a + b * t
    else:
        offset, rate, a, w, b, w_sin, w_divisor = coefficients
        if angle < CRITICAL_DEG:
            assert r"\cosh" in kernel and r"\sinh" in kernel
            shape = a * np.cosh(w * t) + b * np.sinh(w_sin * t) / w_divisor
        else:
            assert r"\cos\!" in kernel and r"\sin\!" in kernel
            shape = a * np.cos(w * t) + b * np.sin(w_sin * t) / w_divisor
    assert_allclose(offset + np.exp(rate * t) * shape, velocity_memory(t, angle), atol=2e-5)
