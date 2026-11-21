"""Analytic, causal responses for the dimensionless fixed single-bath model.

Angles are in degrees; times are dimensionless. Unilateral Laplace-domain
transfer functions assume zero initial data. See docs/mathematics.md for
initial-data and memory-kernel conventions.
"""

from dataclasses import dataclass

import numpy as np
from scipy.special import exprel


CRITICAL_DEG = float(np.degrees(np.arcsin(np.sqrt(2.0) - 1.0)))
_ROUND_OFF = 8.0 * np.finfo(float).eps


@dataclass(frozen=True)
class Parameters:
    theta_deg: float
    c: float
    s: float
    gamma: float
    kappa: float
    alpha: float
    discriminant: float
    regime: str


def parameters(theta_deg: float) -> Parameters:
    """Return coefficients of h(z)=z²+gamma*z+kappa.

    Discriminants within the roundoff tolerance are treated as a double root.
    Endpoints are set exactly to preserve the zero pole and undamped limit.
    """
    theta_deg = float(theta_deg)
    if not np.isfinite(theta_deg) or not 0.0 <= theta_deg <= 90.0:
        raise ValueError("theta_deg must be finite and in [0, 90].")
    if theta_deg == 0.0:
        c, s = 1.0, 0.0
    elif theta_deg == 90.0:
        c, s = 0.0, 1.0
    else:
        theta = np.radians(theta_deg)
        c, s = float(np.cos(theta)), float(np.sin(theta))
    gamma, kappa = c * c, s * s
    delta = gamma * gamma - 4.0 * kappa
    if abs(delta) <= _ROUND_OFF:
        delta = 0.0
    if theta_deg == 0.0:
        regime = "marginal"
    elif theta_deg == 90.0:
        regime = "undamped"
    elif delta == 0.0:
        regime = "critical"
    else:
        regime = "overdamped" if delta > 0.0 else "underdamped"
    return Parameters(theta_deg, c, s, gamma, kappa, gamma / 2.0, delta, regime)


def rotation(theta_deg: float) -> np.ndarray:
    """[Q,H]^T=R[X,Y]^T, a real SO(2) observation rotation."""
    p = parameters(theta_deg)
    return np.array([[p.c, p.s], [-p.s, p.c]])


def reduction_angle(theta_deg: float, eliminate: str) -> float:
    """Angle of the retained axis: q follows the slider, x stays at zero."""
    if eliminate == "h":
        return theta_deg
    if eliminate == "y":
        return 0.0
    raise ValueError("eliminate must be 'h' or 'y'")


def original_operator(z: complex) -> np.ndarray:
    return np.array([[z * z + 1.0, -z], [z, z * z + z]], dtype=complex)


def rotated_operator(z: complex, theta_deg: float) -> np.ndarray:
    """Closed form of R D(z) R.T, including the fixed bath damping."""
    p = parameters(theta_deg)
    b = p.s * p.c
    return np.array([
        [z * z + p.kappa * z + p.gamma, (b - 1.0) * z - b],
        [(b + 1.0) * z - b, z * z + p.gamma * z + p.kappa],
    ], dtype=complex)


def hidden_poles(theta_deg: float) -> np.ndarray:
    """Hidden-block zeros, not the full-system characteristic roots."""
    p = parameters(theta_deg)
    if p.discriminant > 0:
        d = np.sqrt(p.discriminant)
        fast = -(p.gamma + d) / 2.0
        # Product-of-roots form avoids cancellation near theta=0.
        slow = -p.kappa / (-fast)
        return np.array([slow, fast], dtype=complex)
    d = np.sqrt(complex(p.discriminant)) / 2.0
    return np.array([-p.alpha + d, -p.alpha - d], dtype=complex)


def full_system_poles() -> np.ndarray:
    """Roots of det D=z(z³+z²+2z+1), independent of theta."""
    return np.concatenate(([0.0j], np.roots([1.0, 1.0, 2.0, 1.0])))


def _times(t):
    times = np.asarray(t, dtype=float)
    if not np.all(np.isfinite(times)):
        raise ValueError("Times must be finite.")
    return times, np.maximum(times, 0.0)


def _response(t, theta_deg: float):
    p = parameters(theta_deg)
    times, positive = _times(t)
    if p.discriminant > 0.0:
        d = np.sqrt(p.discriminant)
        fast = -(p.gamma + d) / 2.0
        slow = -p.kappa / (-fast)
        # No sinh overflow, no subtraction of nearly equal exponentials.
        # exprel(-d*t)=(1-exp(-d*t))/(d*t), including the double-root limit.
        envelope = np.exp(slow * positive)
        g = envelope * positive * exprel(-d * positive)
        gd = slow * g + np.exp(fast * positive)
    elif p.discriminant < 0.0:
        beta = np.sqrt(-p.discriminant) / 2.0
        envelope = np.exp(-p.alpha * positive)
        g = envelope * positive * np.sinc(beta * positive / np.pi)
        gd = envelope * np.cos(beta * positive) - p.alpha * g
    else:
        envelope = np.exp(-p.alpha * positive)
        g = positive * envelope
        gd = (1.0 - p.alpha * positive) * envelope
    return np.where(times >= 0.0, g, 0.0), np.where(times >= 0.0, gd, 0.0)


def green(t, theta_deg: float):
    """Retarded impulse response L^-1[1/h], G(0)=0, G'(0+)=1."""
    return _response(t, theta_deg)[0]


def green_derivative(t, theta_deg: float):
    """Ordinary right derivative for t>=0, zero for t<0 (no delta)."""
    return _response(t, theta_deg)[1]


def memory_coefficients(theta_deg: float) -> tuple[float, float, float]:
    """D_eff=z²+s²z+c²+m+(Az+B)/h. m is a local contact term."""
    p = parameters(theta_deg)
    b2 = (p.s * p.c) ** 2
    m = 1.0 - b2
    return m, 2.0 * b2 - m * p.gamma, -b2 - m * p.kappa


def coordinate_memory(t, theta_deg: float):
    """Strictly proper coordinate-memory part A*G'+B*G; excludes m*delta."""
    _, a, b = memory_coefficients(theta_deg)
    g, gd = _response(t, theta_deg)
    return a * gd + b * g


def velocity_memory(t, theta_deg: float):
    """Feedback velocity kernel, keeping bare c²Q and local s²Qdot.

    Laplace transform -D_QH D_HQ/(z*h). For nonzero initial Q,
    moving zQ into Qdot requires an initial-slip correction.
    """
    p = parameters(theta_deg)
    times, positive = _times(t)
    # At zero angle the general formula subtracts terms of order one and
    # can erase the exponential tail. Use both endpoint limits directly.
    if p.theta_deg == 0.0:
        return np.where(times >= 0.0, np.exp(-positive), 0.0)
    if p.theta_deg == 90.0:
        return np.where(times >= 0.0, np.cos(positive), 0.0)
    g, gd = _response(t, theta_deg)
    value = -p.gamma + (1.0 + p.gamma**2) * gd + p.gamma * (1.0 + p.kappa) * g
    return np.where(times >= 0, value, 0.0)


def effective_operator(z: complex, theta_deg: float):
    d = rotated_operator(z, theta_deg)
    return d[0, 0] - d[0, 1] * d[1, 0] / d[1, 1]


def noise_filter(z: complex, theta_deg: float):
    """Transfer from the same scalar sigma*xi to effective Q forcing."""
    p = parameters(theta_deg)
    # The effective-force transfer has removable singularities at hidden poles.
    if p.theta_deg == 0.0:
        return 1 / (z + 1)
    if p.theta_deg == 90.0:
        return np.ones_like(z, dtype=np.result_type(z, float))[()]
    return (p.s * z * z + p.c * z + p.s) / (z * z + p.gamma * z + p.kappa)


def noise_covariance(theta_deg: float) -> np.ndarray:
    """Instantaneous rotated forcing covariance divided by sigma²."""
    p = parameters(theta_deg)
    b = np.array([p.s, p.c])
    return np.outer(b, b)


def lagrangian(Q, H, Qdot, Hdot, theta_deg: float, u_th=0.0):
    p = parameters(theta_deg)
    return (0.5 * (Qdot**2 + Hdot**2) - 0.5 * (p.c * Q - p.s * H)**2
            - (p.s * Q + p.c * H) * (p.c * Qdot - p.s * Hdot) - u_th)


def simplified_lagrangian(Q, H, Qdot, Hdot, theta_deg: float, u_th=0.0):
    p = parameters(theta_deg)
    return (0.5 * (Qdot**2 + Hdot**2) - 0.5 * (p.c * Q - p.s * H)**2
            + 0.5 * (Q * Hdot - H * Qdot) - u_th)


def boundary_derivative(Q, H, Qdot, Hdot, theta_deg: float, u_th=0.0):
    """dF/dt for F=-sc Q²/2+sc H²/2+(s²-c²)QH/2, theta fixed."""
    p = parameters(theta_deg)
    return (-p.s * p.c * Q * Qdot + p.s * p.c * H * Hdot
            + 0.5 * (p.kappa - p.gamma) * (Qdot * H + Q * Hdot))
