"""Exact symbolic checks of the variational and fixed-bath formulation.

The observation angle is constant in time. A moving frame would introduce
additional terms and is deliberately outside this benchmark.
"""

import pytest
import sympy as sp


@pytest.fixture(scope="module")
def symbolic_model():
    theta, z = sp.symbols("theta z", real=True)
    q, h, dq, dh, ddq, ddh = sp.symbols("Q H Qdot Hdot Qddot Hddot")
    u_th = sp.symbols("U_th")
    c, s = sp.cos(theta), sp.sin(theta)
    x, y = c * q - s * h, s * q + c * h
    dx, dy = c * dq - s * dh, s * dq + c * dh
    half = sp.Rational(1, 2)
    original_rotated = half * (dx**2 + dy**2) - half * x**2 - y * dx - u_th
    full = half * (dq**2 + dh**2) - half * x**2 - y * dx - u_th
    symmetric = (half * (dq**2 + dh**2) - half * x**2
                 + half * (q * dh - h * dq) - u_th)
    boundary = -half * x * y
    rayleigh = half * (s * dq + c * dh)**2

    def time_derivative(expression):
        return (sp.diff(expression, q) * dq + sp.diff(expression, h) * dh
                + sp.diff(expression, dq) * ddq + sp.diff(expression, dh) * ddh)

    def variational_rows(lagrangian, dissipation=0):
        return sp.Matrix([
            time_derivative(sp.diff(lagrangian, velocity))
            - sp.diff(lagrangian, coordinate)
            + sp.diff(dissipation, velocity)
            for coordinate, velocity in [(q, dq), (h, dh)]
        ])

    def operator_from_rows(rows):
        modal = rows.subs({ddq: z**2 * q, ddh: z**2 * h,
                           dq: z * q, dh: z * h}, simultaneous=True)
        return modal.jacobian([q, h]).applyfunc(sp.trigsimp)

    rotation = sp.Matrix([[c, s], [-s, c]])
    original_operator = sp.Matrix([[z**2 + 1, -z], [z, z**2 + z]])
    return dict(theta=theta, z=z, q=q, h=h, dq=dq, dh=dh, c=c, s=s,
                original_rotated=original_rotated, full=full,
                symmetric=symmetric, boundary=boundary, rayleigh=rayleigh,
                time_derivative=time_derivative, variational_rows=variational_rows,
                operator_from_rows=operator_from_rows, rotation=rotation,
                original_operator=original_operator)


def assert_symbolic_zero(expression):
    if isinstance(expression, sp.MatrixBase):
        assert all(sp.trigsimp(sp.expand(item)) == 0 for item in expression)
    else:
        assert sp.trigsimp(sp.expand(expression)) == 0


def test_kinetic_rotation_preserves_full_lagrangian(symbolic_model):
    m = symbolic_model
    assert_symbolic_zero(m["original_rotated"] - m["full"])


def test_canonical_momenta_in_original_and_rotated_coordinates(symbolic_model):
    m = symbolic_model
    c, s, q, h, dq, dh = (m[key] for key in ("c", "s", "q", "h", "dq", "dh"))
    dx, dy, y = sp.symbols("dx dy y")
    kinetic_and_coupling = (dx**2 + dy**2) / 2 - y * dx
    p, pi = [sp.diff(kinetic_and_coupling, velocity) for velocity in (dx, dy)]
    assert (p, pi) == (dx - y, dy)
    rho = sp.Matrix([sp.diff(m["full"], velocity) for velocity in (dq, dh)])
    rotated_momenta = m["rotation"] * sp.Matrix([p, pi]).subs({
        dx: c * dq - s * dh, dy: s * dq + c * dh, y: s * q + c * h,
    })
    assert_symbolic_zero(rho - rotated_momenta)
    y_rotated = s * q + c * h
    assert_symbolic_zero(rho - sp.Matrix([dq - c * y_rotated, dh + s * y_rotated]))


def test_exact_total_derivative_identity(symbolic_model):
    m = symbolic_model
    derivative = m["time_derivative"](m["boundary"])
    assert_symbolic_zero(m["full"] - m["symmetric"] - derivative)
    c, s, q, h = (m[key] for key in ["c", "s", "q", "h"])
    expanded_boundary = (-s * c * q**2 / 2 + s * c * h**2 / 2
                         + (s**2 - c**2) * q * h / 2)
    assert_symbolic_zero(m["boundary"] - expanded_boundary)


@pytest.mark.parametrize("form", ["full", "symmetric"])
def test_euler_lagrange_with_single_bath_equals_rotated_operator(symbolic_model, form):
    m = symbolic_model
    rows = m["variational_rows"](m[form], m["rayleigh"])
    obtained = m["operator_from_rows"](rows)
    expected = m["rotation"] * m["original_operator"] * m["rotation"].T
    assert_symbolic_zero(obtained - expected)
    c, s, z = (m[key] for key in ["c", "s", "z"])
    explicit = sp.Matrix([
        [z**2 + s**2 * z + c**2, (c * s - 1) * z - c * s],
        [(c * s + 1) * z - c * s, z**2 + c**2 * z + s**2],
    ])
    assert_symbolic_zero(obtained - explicit)


def test_diagonal_block_difference(symbolic_model):
    m = symbolic_model
    rotated = m["rotation"] * m["original_operator"] * m["rotation"].T
    expected = (m["c"]**2 - m["s"]**2) * (1 - m["z"])
    assert_symbolic_zero(rotated[0, 0] - rotated[1, 1] - expected)


def test_boundary_term_does_not_change_euler_lagrange_rows(symbolic_model):
    m = symbolic_model
    derivative = m["time_derivative"](m["boundary"])
    assert_symbolic_zero(m["variational_rows"](derivative))


def test_rotated_dissipation_is_the_same_rank_one_bath(symbolic_model):
    m = symbolic_model
    vector = sp.Matrix([m["s"], m["c"]])
    damping = sp.hessian(m["rayleigh"], [m["dq"], m["dh"]])
    assert_symbolic_zero(damping - vector * vector.T)
    assert_symbolic_zero(damping.det())
    assert_symbolic_zero(sp.trace(damping) - 1)
    original_bath = sp.diag(0, 1)
    assert_symbolic_zero(damping - m["rotation"] * original_bath * m["rotation"].T)


def test_eliminating_y_transmits_ou_noise_through_its_velocity(symbolic_model):
    from pre_ou.model import noise_filter

    z = symbolic_model["z"]
    d = symbolic_model["original_operator"]
    retained_gain, hidden_gain = 0, 1
    force_filter = sp.cancel(retained_gain - d[0, 1] * hidden_gain / d[1, 1])
    assert force_filter == 1 / (z + 1)
    assert sp.cancel(force_filter - z / d[1, 1]) == 0
    assert noise_filter(0.0, 0.0) == float(force_filter.subs(z, 0))

    effective_operator = d[0, 0] - d[0, 1] * d[1, 0] / d[1, 1]
    velocity_kernel = sp.cancel((effective_operator - d[0, 0]) / z)
    assert velocity_kernel == force_filter
    t = sp.symbols("t", positive=True)
    assert sp.inverse_laplace_transform(force_filter, z, t) == sp.exp(-t)
