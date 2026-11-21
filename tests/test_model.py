"""Independent algebraic and numerical checks for the fixed single-bath model.

The impulse responses are checked against a matrix exponential rather than
another implementation of the closed-form root formula. Laplace quadrature
then checks the causal response and memory conventions in the frequency domain.
"""

import numpy as np
import pytest
from numpy.testing import assert_allclose
from scipy.integrate import quad
from scipy.linalg import expm

from pre_ou.model import (
    CRITICAL_DEG,
    boundary_derivative,
    coordinate_memory,
    effective_operator,
    full_system_poles,
    green,
    green_derivative,
    hidden_poles,
    lagrangian,
    memory_coefficients,
    noise_covariance,
    noise_filter,
    original_operator,
    parameters,
    rotated_operator,
    rotation,
    simplified_lagrangian,
    velocity_memory,
)


ANGLES = [0.0, 0.001, 12.0, CRITICAL_DEG - 1e-7,
          CRITICAL_DEG, CRITICAL_DEG + 1e-7, 45.0, 89.999, 90.0]


def independent_trig(theta):
    """Use exact endpoint geometry independently of the production dataclass."""
    if theta == 0:
        return 1.0, 0.0
    if theta == 90:
        return 0.0, 1.0
    radians = np.deg2rad(theta)
    return np.cos(radians), np.sin(radians)


def hidden_reference(theta, times):
    c, s = independent_trig(theta)
    generator = np.array([[0.0, 1.0], [-s * s, -c * c]])
    initial = np.array([0.0, 1.0])
    return np.array([expm(generator * t) @ initial for t in times])


def test_exact_critical_angle_and_discriminant():
    expected = np.degrees(np.arcsin(np.sqrt(2.0) - 1.0))
    assert CRITICAL_DEG == pytest.approx(expected, abs=1e-13)
    assert CRITICAL_DEG == pytest.approx(24.46980052070219, abs=1e-12)
    assert abs(parameters(CRITICAL_DEG).discriminant) < 2e-15
    assert parameters(CRITICAL_DEG - 1e-7).discriminant > 0
    assert parameters(CRITICAL_DEG + 1e-7).discriminant < 0


@pytest.mark.parametrize("theta,regime", [
    (0.0, "marginal"), (12.0, "overdamped"),
    (CRITICAL_DEG - 1e-7, "overdamped"),
    (CRITICAL_DEG, "critical"),
    (CRITICAL_DEG + 1e-7, "underdamped"),
    (45.0, "underdamped"), (90.0, "undamped"),
])
def test_hidden_damping_classification(theta, regime):
    p = parameters(theta)
    assert p.regime == regime
    assert p.gamma == pytest.approx(p.c ** 2)
    assert p.kappa == pytest.approx(p.s ** 2)
    assert p.alpha == pytest.approx(p.gamma / 2)
    assert p.discriminant == pytest.approx(p.c ** 4 - 4 * p.s ** 2,
                                          abs=2e-15)


@pytest.mark.parametrize("theta", ANGLES)
def test_rotation_similarity_and_determinant(theta):
    c, s = independent_trig(theta)
    expected_rotation = np.array([[c, s], [-s, c]])
    r = rotation(theta)
    assert_allclose(r, expected_rotation, atol=2e-15)
    assert_allclose(r @ r.T, np.eye(2), atol=2e-15)
    assert np.linalg.det(r) == pytest.approx(1.0)
    for z in [0.0, 0.3, 1.1 + 0.7j, -0.4 + 1.3j]:
        d = np.array([[z ** 2 + 1, -z], [z, z ** 2 + z]])
        assert_allclose(original_operator(z), d, atol=2e-15)
        rotated = rotated_operator(z, theta)
        assert_allclose(rotated, r @ d @ r.T, rtol=2e-14, atol=2e-15)
        assert_allclose(rotated[1, 1], z ** 2 + c * c * z + s * s,
                        rtol=2e-14, atol=2e-15)
        assert_allclose(np.linalg.det(rotated),
                        z * (z ** 3 + z ** 2 + 2 * z + 1),
                        rtol=2e-13, atol=2e-14)


@pytest.mark.parametrize("theta", ANGLES)
def test_hidden_poles_solve_hidden_block(theta):
    c, s = independent_trig(theta)
    roots = np.asarray(hidden_poles(theta))
    assert roots.shape == (2,)
    assert_allclose(roots ** 2 + c * c * roots + s * s, 0.0, atol=4e-15)
    assert_allclose(np.sum(roots), -c * c, atol=3e-15)
    assert_allclose(np.prod(roots), s * s, atol=3e-15)
    assert np.all(roots.real <= 1e-15)


def test_full_system_poles_and_endpoint_hidden_roots():
    roots = np.asarray(full_system_poles())
    assert roots.shape == (4,)
    assert_allclose(np.polyval([1, 1, 2, 1, 0], roots), 0, atol=2e-14)
    assert np.count_nonzero(np.abs(roots) < 1e-14) == 1
    assert np.all(roots.real <= 1e-14)
    assert_allclose(np.sort_complex(hidden_poles(0)), [-1, 0], atol=1e-15)
    assert_allclose(np.sort_complex(hidden_poles(90)), [-1j, 1j], atol=1e-15)
    assert_allclose(hidden_poles(CRITICAL_DEG),
                    -(np.sqrt(2) - 1) * np.ones(2), atol=2e-15)


@pytest.mark.parametrize("theta", ANGLES)
def test_green_and_derivative_against_matrix_exponential(theta):
    times = np.array([0.0, 1e-10, 1e-5, 0.1, 1.0, 3.0, 10.0, 50.0])
    reference = hidden_reference(theta, times)
    assert_allclose(green(times, theta), reference[:, 0], rtol=2e-11, atol=1e-13)
    assert_allclose(green_derivative(times, theta), reference[:, 1],
                    rtol=2e-11, atol=1e-13)


def test_critical_expression_and_continuity():
    times = np.linspace(0.0, 100.0, 1001)
    alpha = np.sqrt(2.0) - 1.0
    expected = times * np.exp(-alpha * times)
    assert_allclose(green(times, CRITICAL_DEG), expected,
                    rtol=3e-14, atol=3e-15)
    assert_allclose(green_derivative(times, CRITICAL_DEG),
                    (1 - alpha * times) * np.exp(-alpha * times),
                    rtol=3e-14, atol=3e-15)
    for offset in [-1e-8, 1e-8]:
        assert_allclose(green(times, CRITICAL_DEG + offset), expected,
                        rtol=0, atol=3e-9)


def test_endpoint_green_and_velocity_memory_limits():
    times = np.linspace(0, 25, 501)
    assert_allclose(green(times, 0), -np.expm1(-times), atol=2e-15)
    assert_allclose(green_derivative(times, 0), np.exp(-times), atol=2e-15)
    assert_allclose(velocity_memory(times, 0), np.exp(-times), atol=2e-15)
    assert_allclose(green(times, 90), np.sin(times), atol=2e-15)
    assert_allclose(green_derivative(times, 90), np.cos(times), atol=2e-15)
    assert_allclose(velocity_memory(times, 90), np.cos(times), atol=2e-15)
    assert_allclose(coordinate_memory(times, 0), -np.exp(-times), atol=2e-15)
    assert_allclose(coordinate_memory(times, 90), -np.sin(times), atol=2e-15)


def test_velocity_memory_preserves_the_ou_tail():
    times = np.array([40.0, 80.0, 100.0])
    assert_allclose(velocity_memory(times, 0), np.exp(-times), rtol=2e-14, atol=0)
    assert_allclose(velocity_memory(-times, 0), 0.0, rtol=0, atol=0)


@pytest.mark.parametrize("theta", [0.0, 1e-9, 0.001, CRITICAL_DEG, 45.0, 90.0])
def test_large_time_and_small_time_stability(theta):
    times = np.array([0.0, 1e-15, 1e-10, 1.0, 1e3, 1e6])
    with np.errstate(over="raise", invalid="raise", divide="raise"):
        values = green(times, theta)
        derivatives = green_derivative(times, theta)
    assert np.all(np.isfinite(values))
    assert np.all(np.isfinite(derivatives))
    assert_allclose(values[1:3], times[1:3], rtol=2e-10, atol=1e-25)
    if theta < 0.01:
        reference = hidden_reference(theta, [1e3, 1e6])
        assert_allclose(values[-2:], reference[:, 0], rtol=3e-9, atol=2e-12)


@pytest.mark.parametrize("response", [green, green_derivative,
                                       coordinate_memory, velocity_memory])
def test_causal_shape_and_time_domain(response):
    times = np.array([[-3.0, -1e-12, 0.0], [0.1, 1.0, 3.0]])
    values = response(times, 45)
    assert np.asarray(values).shape == times.shape
    assert_allclose(values[0, :2], 0.0, atol=0)
    assert np.isfinite(response(0.1, 45))
    assert np.asarray(response([], 45)).shape == (0,)


def test_causal_impulse_jump_conditions():
    for theta in ANGLES:
        assert green(0, theta) == pytest.approx(0, abs=1e-15)
        assert green_derivative(0, theta) == pytest.approx(1, abs=1e-15)
        assert green(-1e-15, theta) == 0
        assert green_derivative(-1e-15, theta) == 0


@pytest.mark.parametrize("theta", [0, 12, CRITICAL_DEG, 45, 90])
def test_laplace_transform_by_quadrature(theta):
    c, s = independent_trig(theta)
    z = 1.7
    denominator = z ** 2 + c * c * z + s * s
    for response, expected in [
        (green, 1 / denominator),
        (green_derivative, z / denominator),
        (coordinate_memory, None),
        (velocity_memory, None),
    ]:
        d = np.array([[z ** 2 + c * c + s * s * z,
                       (c * s - 1) * z - c * s],
                      [(c * s + 1) * z - c * s, denominator]])
        feedback = -d[0, 1] * d[1, 0] / denominator
        if response is coordinate_memory:
            expected = feedback - (1 - (c * s) ** 2)
        if response is velocity_memory:
            expected = feedback / z
        integral, error = quad(lambda t: np.exp(-z * t) * response(t, theta),
                               0, np.inf, epsabs=2e-11, epsrel=2e-11)
        assert error < 1e-9
        assert integral == pytest.approx(expected, abs=3e-10)


@pytest.mark.parametrize("theta", ANGLES)
def test_schur_complement_and_coordinate_memory_split(theta):
    c, s = independent_trig(theta)
    m, a, b = memory_coefficients(theta)
    for z in [0.7, 1.2 + 0.4j, -0.2 + 1.7j]:
        d = rotated_operator(z, theta)
        expected = d[0, 0] - d[0, 1] * d[1, 0] / d[1, 1]
        split = z ** 2 + s * s * z + c * c + m + (a * z + b) / d[1, 1]
        assert_allclose(effective_operator(z, theta), expected, rtol=2e-13,
                        atol=3e-14)
        assert_allclose(split, expected, rtol=2e-13, atol=3e-14)


def test_45_degree_memory_matches_explicit_benchmark():
    times = np.linspace(0, 30, 601)
    omega = np.sqrt(7) / 4
    expected = np.exp(-times / 4) / 8 * (
        np.cos(omega * times) - 3 * np.sqrt(7) * np.sin(omega * times))
    assert_allclose(coordinate_memory(times, 45), expected, atol=4e-15)


def test_filtered_force_at_cancelled_hidden_poles():
    freq = np.array([0, 1j, -1j])
    assert_allclose(noise_filter(freq, 0), 1 / (freq + 1))
    assert_allclose(noise_filter(freq, 90), np.ones(freq.shape))


@pytest.mark.parametrize("theta", ANGLES)
def test_one_noise_source_and_effective_filter(theta):
    c, s = independent_trig(theta)
    vector = np.array([s, c])
    covariance = noise_covariance(theta)
    assert_allclose(covariance, np.outer(vector, vector), atol=2e-15)
    assert_allclose(np.linalg.eigvalsh(covariance), [0, 1], atol=2e-15)
    assert np.linalg.matrix_rank(covariance, tol=1e-12) == 1
    for z in [1.1, 1 + 0.6j]:
        d = rotated_operator(z, theta)
        expected = s - c * d[0, 1] / d[1, 1]
        assert_allclose(noise_filter(z, theta), expected, atol=2e-15)


@pytest.mark.parametrize("theta", [0, 18, CRITICAL_DEG, 45, 90])
def test_total_gle_and_initial_preparation_match_original_equations(theta):
    c, s = independent_trig(theta)
    rotation_qh = np.array([[c, s], [-s, c]])
    damping_xy = np.array([[0, -1], [1, 1]])
    for z in (0.45, 1.1 + 0.7j):
        d_xy = np.array([[z**2 + 1, -z], [z, z**2 + z]])
        d_hh = z**2 + c**2 * z + s**2
        d_qh = (s * c - 1) * z - s * c
        d_hq = (s * c + 1) * z - s * c
        gamma = -d_qh * d_hq / (z * d_hh)
        for initial in [np.zeros(4), *np.eye(4)]:
            xy0, velocity0 = initial[:2], initial[2:]
            rhs_xy = [0, 1] + (z * np.eye(2) + damping_xy) @ xy0 + velocity0
            q = (rotation_qh @ np.linalg.solve(d_xy, rhs_xy))[0]

            q0, h0 = rotation_qh @ xy0
            dq0, dh0 = rotation_qh @ velocity0
            j_q = (z + s**2) * q0 + (s * c - 1) * h0 + dq0
            j_h = (s * c + 1) * q0 + (z + c**2) * h0 + dh0
            prep = j_q - (d_qh / d_hh) * j_h - (z + s**2 + gamma) * q0 - dq0
            velocity = z * q - q0
            gle_lhs = (z * velocity - dq0) + (s**2 + gamma) * velocity + c**2 * q
            assert_allclose(gle_lhs, noise_filter(z, theta) + prep, rtol=2e-14, atol=2e-15)


@pytest.mark.parametrize("theta", ANGLES)
def test_lagrangian_rotation_and_total_derivative(theta):
    rng = np.random.default_rng(431)
    c, s = independent_trig(theta)
    for q, h, dq, dh, thermal in rng.normal(size=(8, 5)):
        x, y = c * q - s * h, s * q + c * h
        dx, dy = c * dq - s * dh, s * dq + c * dh
        original = 0.5 * (dx * dx + dy * dy) - 0.5 * x * x - y * dx - thermal
        simplified = (0.5 * (dq * dq + dh * dh) - 0.5 * x * x
                      + 0.5 * (q * dh - h * dq) - thermal)
        boundary = -0.5 * (dx * y + x * dy)
        actual = lagrangian(q, h, dq, dh, theta, u_th=thermal)
        actual_simple = simplified_lagrangian(q, h, dq, dh, theta, u_th=thermal)
        actual_boundary = boundary_derivative(q, h, dq, dh, theta)
        assert actual == pytest.approx(original, abs=5e-14)
        assert actual_simple == pytest.approx(simplified, abs=5e-14)
        assert actual_boundary == pytest.approx(boundary, abs=5e-14)
        assert actual == pytest.approx(actual_simple + actual_boundary,
                                       abs=5e-14)


@pytest.mark.parametrize("theta", [-1, 90.00001, np.nan, np.inf, -np.inf])
def test_reject_invalid_angles(theta):
    for function in [parameters, rotation, hidden_poles, memory_coefficients,
                     noise_covariance]:
        with pytest.raises(ValueError):
            function(theta)
    for function in [green, green_derivative, coordinate_memory, velocity_memory]:
        with pytest.raises(ValueError):
            function([0.0, 1.0], theta)


@pytest.mark.parametrize("response", [green, green_derivative,
                                       coordinate_memory, velocity_memory])
@pytest.mark.parametrize("times", [[0, np.nan], [np.inf], [-np.inf]])
def test_reject_nonfinite_times(response, times):
    with pytest.raises(ValueError):
        response(times, 45)
