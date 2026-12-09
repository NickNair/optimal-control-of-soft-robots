"""Identities of the se(3)/SE(3) operators used by the GVS model (python/models/sip/gvs.py)."""

import numpy as np
import pytest
from scipy.linalg import expm

from models.sip.gvs import (
    adj,
    adj_co,
    adj_xi,
    coadj,
    coadjbar,
    exp_map_t_map,
    exp_map_t_map_d,
    gauss_quadrature,
    ginv,
    hat,
)

RNG = np.random.default_rng(1234)


def vee(m: np.ndarray) -> np.ndarray:
    return np.array([m[2, 1], m[0, 2], m[1, 0], m[0, 3], m[1, 3], m[2, 3]])


def random_pose() -> np.ndarray:
    return expm(hat(RNG.normal(size=6)))


@pytest.mark.parametrize("trial", range(10))
def test_adjoint_identities(trial):
    a, b = RNG.normal(size=6), RNG.normal(size=6)
    g = random_pose()

    np.testing.assert_allclose(adj_xi(a) @ b, -adj_xi(b) @ a, atol=1e-12)
    np.testing.assert_allclose(hat(adj_xi(a) @ b), hat(a) @ hat(b) - hat(b) @ hat(a), atol=1e-12)
    np.testing.assert_allclose(ginv(g) @ g, np.eye(4), atol=1e-12)
    np.testing.assert_allclose(adj(g) @ a, vee(g @ hat(a) @ ginv(g)), atol=1e-12)
    np.testing.assert_allclose(coadj(g), np.linalg.inv(adj(g)).T, atol=1e-10)
    np.testing.assert_allclose(adj_co(a), -adj_xi(a).T, atol=1e-12)
    np.testing.assert_allclose(coadjbar(b) @ a, adj_co(a) @ b, atol=1e-12)


@pytest.mark.parametrize("trial", range(10))
def test_exp_and_tangent_map(trial):
    omega = 0.8 * RNG.normal(size=6)
    omegad = RNG.normal(size=6)
    g, tg = exp_map_t_map(omega)
    g2, tg2, tgd = exp_map_t_map_d(omega, omegad)

    np.testing.assert_allclose(g, expm(hat(omega)), atol=1e-10)
    np.testing.assert_allclose(g2, g, atol=1e-14)
    np.testing.assert_allclose(tg2, tg, atol=1e-14)

    # Right-trivialised tangent map: (d/de exp(omega + e*omegad)) g^-1 = hat(Tg omegad)
    eps = 1e-6
    dg = (expm(hat(omega + eps * omegad)) - expm(hat(omega - eps * omegad))) / (2 * eps)
    np.testing.assert_allclose(vee(dg @ ginv(g)), tg @ omegad, atol=1e-7)

    # Tgd is the time derivative of Tg along omegad
    tg_p = exp_map_t_map(omega + eps * omegad)[1]
    tg_m = exp_map_t_map(omega - eps * omegad)[1]
    np.testing.assert_allclose(tgd, (tg_p - tg_m) / (2 * eps), atol=1e-6)


@pytest.mark.parametrize("n_gq", [2, 3, 5, 8])
def test_gauss_quadrature(n_gq):
    xs, ws, n_points = gauss_quadrature(n_gq)
    assert n_points == n_gq + 2 == len(xs) == len(ws)
    assert xs[0] == 0.0 and xs[-1] == 1.0
    assert ws[0] == 0.0 and ws[-1] == 0.0
    assert np.all(np.diff(xs) > 0)
    for k in range(2 * n_gq):
        assert np.dot(ws, xs**k) == pytest.approx(1.0 / (k + 1), abs=1e-12)


def test_gauss_quadrature_rejects_zero_points():
    with pytest.raises(ValueError):
        gauss_quadrature(0)
