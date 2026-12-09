"""Physical checks of the gravity-stiffness term dG/dq of the soft inverted pendulum (SIP).

dG/dq is the Hessian of the gravitational potential, so it must be symmetric, scale linearly
with mass, match the closed form at the straight upright configuration, and agree with a
finite-difference Hessian of an independently integrated potential.
"""

from types import SimpleNamespace

import numpy as np
import pytest
from scipy.linalg import expm

from models.sip.dg_dq import dG_dq
from models.sip.gvs import hat

GRAVITY = 9.81


def sip_properties(mass: float) -> SimpleNamespace:
    """Same SIP set-up as python/experiments/control_feasibility_regions.py."""
    p = SimpleNamespace()
    p.analytical = 1
    p.L = 1.0
    p.ndof = 2
    p.np = 10
    p.h = 0.01
    p.xi_star = np.array([0.0, 0.0, 0.0, 1.0, 0.0, 0.0])
    p.g_X_init = np.eye(4)
    p.g_X_init[:, 0] = [0.0, 0.0, 1.0, 0.0]
    p.g_X_init[:, 2] = [-1.0, 0.0, 0.0, 0.0]
    p.r = 0.05
    jy = np.pi / 4.0 * p.r**4
    area = np.pi * p.r**2
    p.G_bar = np.array([0.0, 0.0, 0.0, 0.0, 0.0, -GRAVITY])
    p.B = lambda x: np.array([[0, 0], [1, x], [0, 0], [0, 0], [0, 0], [0, 0]], dtype=float)
    p.mass_density = mass / (area * p.L)
    p.M_bar = p.mass_density * np.diag([2 * jy, jy, jy, area, area, area])
    return p


def potential(q: np.ndarray, p: SimpleNamespace, n: int = 300) -> float:
    """Gravitational potential, integrating the rod kinematics with n midpoint steps."""
    mass_per_length = p.mass_density * np.pi * p.r**2
    ds = p.L / n
    g = p.g_X_init.copy()
    u = 0.0
    for i in range(n):
        xi = p.B((i + 0.5) * ds) @ q + p.xi_star
        g_mid = g @ expm(hat(xi) * ds / 2)
        u += mass_per_length * GRAVITY * g_mid[2, 3] * ds
        g = g @ expm(hat(xi) * ds)
    return u


def fd_hessian(f, q: np.ndarray, eps: float = 1e-3) -> np.ndarray:
    n = len(q)
    e = np.eye(n) * eps
    h = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            h[i, j] = (f(q + e[i] + e[j]) - f(q + e[i] - e[j]) - f(q - e[i] + e[j]) + f(q - e[i] - e[j])) / (
                4 * eps * eps
            )
    return h


def test_closed_form_at_upright_equilibrium():
    mass = 3.0
    d = dG_dq(np.zeros(2), sip_properties(mass))
    # Hessian of m*g*int z(s) ds with theta(s) = q1*s + q2*s^2/2 about the straight configuration
    expected = -mass * GRAVITY * np.array([[1 / 12, 1 / 40], [1 / 40, 1 / 120]])
    np.testing.assert_allclose(d, expected, rtol=5e-3)
    # The upright configuration is unstable without elasticity: Hessian is negative definite
    assert np.all(np.linalg.eigvalsh(d) < 0)


@pytest.mark.parametrize("q", [np.array([0.4, -0.7]), np.array([-1.2, 0.9]), np.array([2.0, 1.5])])
def test_symmetric_and_matches_potential_hessian(q):
    p = sip_properties(2.0)
    d = dG_dq(q, p)
    np.testing.assert_allclose(d, d.T, atol=1e-12)
    reference = fd_hessian(lambda x: potential(x, p), q)
    np.testing.assert_allclose(d, reference, rtol=1e-2, atol=1e-3)


def test_scales_linearly_with_mass():
    q = np.array([0.3, -0.2])
    np.testing.assert_allclose(dG_dq(q, sip_properties(4.0)), 2.0 * dG_dq(q, sip_properties(2.0)), rtol=1e-12)
