from __future__ import annotations

import numpy as np


def hat(a: np.ndarray) -> np.ndarray:
    a = np.asarray(a).reshape(-1)
    if a.size == 3:
        return np.array(
            [
                [0.0, -a[2], a[1]],
                [a[2], 0.0, -a[0]],
                [-a[1], a[0], 0.0],
            ]
        )
    if a.size == 6:
        k = a[:3]
        u = a[3:6]
        k_hat = hat(k)
        out = np.zeros((4, 4))
        out[:3, :3] = k_hat
        out[:3, 3] = u
        return out
    raise ValueError("hat expects a 3- or 6-vector.")


def adj_xi(xi: np.ndarray) -> np.ndarray:
    xi = np.asarray(xi).reshape(6)
    k = xi[:3]
    u = xi[3:6]
    out = np.zeros((6, 6))
    out[:3, :3] = hat(k)
    out[3:, :3] = hat(u)
    out[3:, 3:] = hat(k)
    return out


def adj_co(xi: np.ndarray) -> np.ndarray:
    xi = np.asarray(xi).reshape(6)
    k = xi[:3]
    u = xi[3:6]
    out = np.zeros((6, 6))
    out[:3, :3] = hat(k)
    out[:3, 3:] = hat(u)
    out[3:, 3:] = hat(k)
    return out


def adj(g: np.ndarray) -> np.ndarray:
    g = np.asarray(g).reshape(4, 4)
    r = g[:3, :3]
    t = g[:3, 3]
    t_hat = hat(t)
    out = np.zeros((6, 6))
    out[:3, :3] = r
    out[3:, :3] = t_hat @ r
    out[3:, 3:] = r
    return out


def coadj(g: np.ndarray) -> np.ndarray:
    g = np.asarray(g).reshape(4, 4)
    r = g[:3, :3]
    t = g[:3, 3]
    t_hat = hat(t)
    out = np.zeros((6, 6))
    out[:3, :3] = r
    out[:3, 3:] = t_hat @ r
    out[3:, 3:] = r
    return out


def coadjbar(screw: np.ndarray) -> np.ndarray:
    s = np.asarray(screw).reshape(6)
    return -np.array(
        [
            [0.0, -s[2], s[1], 0.0, -s[5], s[4]],
            [s[2], 0.0, -s[0], s[5], 0.0, -s[3]],
            [-s[1], s[0], 0.0, -s[4], s[3], 0.0],
            [0.0, -s[5], s[4], 0.0, 0.0, 0.0],
            [s[5], 0.0, -s[3], 0.0, 0.0, 0.0],
            [-s[4], s[3], 0.0, 0.0, 0.0, 0.0],
        ]
    )


def ginv(g: np.ndarray) -> np.ndarray:
    g = np.asarray(g).reshape(4, 4)
    r = g[:3, :3]
    p = g[:3, 3]
    out = np.eye(4)
    out[:3, :3] = r.T
    out[:3, 3] = -r.T @ p
    return out


def gauss_quadrature(n_gq: int) -> tuple[np.ndarray, np.ndarray, int]:
    if n_gq < 1:
        raise ValueError("n_gq must be >= 1")
    # Interior nodes from Legendre-Gauss on [-1, 1]
    nodes, weights = np.polynomial.legendre.leggauss(n_gq)
    xs = 0.5 * (nodes + 1.0)  # map to [0, 1]
    ws = 0.5 * weights
    xs = np.concatenate(([0.0], xs, [1.0]))
    ws = np.concatenate(([0.0], ws, [0.0]))
    return xs, ws, n_gq + 2


def exp_map_t_map(omega: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    omega = np.asarray(omega).reshape(6)
    k = omega[:3]
    theta = np.linalg.norm(k)
    omegahat = hat(omega)
    adj_omega = adj_xi(omega)

    if theta <= 1e-6:
        g = np.eye(4) + omegahat
        tg = np.eye(6) + 0.5 * adj_omega
        return g, tg

    omegahat2 = omegahat @ omegahat
    omegahat3 = omegahat2 @ omegahat
    adj2 = adj_omega @ adj_omega
    adj3 = adj2 @ adj_omega
    adj4 = adj3 @ adj_omega

    tp2 = theta**2
    tp3 = theta**3
    tp4 = theta**4
    tp5 = theta**5
    sin_t = np.sin(theta)
    cos_t = np.cos(theta)

    t1 = theta * sin_t
    t2 = theta * cos_t

    g = (
        np.eye(4)
        + omegahat
        + ((1.0 - cos_t) / tp2) * omegahat2
        + ((theta - sin_t) / tp3) * omegahat3
    )

    tg = (
        np.eye(6)
        + ((4.0 - 4.0 * cos_t - t1) / (2.0 * tp2)) * adj_omega
        + ((4.0 * theta - 5.0 * sin_t + t2) / (2.0 * tp3)) * adj2
        + ((2.0 - 2.0 * cos_t - t1) / (2.0 * tp4)) * adj3
        + ((2.0 * theta - 3.0 * sin_t + t2) / (2.0 * tp5)) * adj4
    )
    return g, tg


def exp_map_t_map_d(omega: np.ndarray, omegad: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    omega = np.asarray(omega).reshape(6)
    omegad = np.asarray(omegad).reshape(6)
    k = omega[:3]
    theta = np.linalg.norm(k)
    kd = omegad[:3]
    thetad = float(kd @ k / theta) if theta > 0 else 0.0

    omegahat = hat(omega)
    adj_omega = adj_xi(omega)
    adj_omegad = adj_xi(omegad)

    if theta <= 1e-6:
        g = np.eye(4) + omegahat
        tg = np.eye(6) + 0.5 * adj_omega
        tgd = 0.5 * adj_omegad
        return g, tg, tgd

    omegahat2 = omegahat @ omegahat
    omegahat3 = omegahat2 @ omegahat

    adj2 = adj_omega @ adj_omega
    adj3 = adj2 @ adj_omega
    adj4 = adj3 @ adj_omega

    adjd2 = adj_omegad @ adj_omega + adj_omega @ adj_omegad
    adjd3 = adjd2 @ adj_omega + adj2 @ adj_omegad
    adjd4 = adjd3 @ adj_omega + adj3 @ adj_omegad

    tp2 = theta**2
    tp3 = tp2 * theta
    tp4 = tp3 * theta
    tp5 = tp4 * theta
    tp6 = tp5 * theta

    sin_t = np.sin(theta)
    cos_t = np.cos(theta)

    t1 = theta * sin_t
    t2 = theta * cos_t
    t3 = -8.0 + (8.0 - tp2) * cos_t + 5.0 * t1
    t4 = -8.0 * theta + (15.0 - tp2) * sin_t - 7.0 * t2
    t5 = (4.0 - 4.0 * cos_t - t1) / (2.0 * tp2)
    t6 = (4.0 * theta - 5.0 * sin_t + t2) / (2.0 * tp3)
    t7 = (2.0 - 2.0 * cos_t - t1) / (2.0 * tp4)
    t8 = (2.0 * theta - 3.0 * sin_t + t2) / (2.0 * tp5)

    g = (
        np.eye(4)
        + omegahat
        + ((1.0 - cos_t) / tp2) * omegahat2
        + ((theta - sin_t) / tp3) * omegahat3
    )

    tg = np.eye(6) + t5 * adj_omega + t6 * adj2 + t7 * adj3 + t8 * adj4

    tgd = (
        (thetad * t3 / (2.0 * tp3)) * adj_omega
        + t5 * adj_omegad
        + (thetad * t4 / (2.0 * tp4)) * adj2
        + t6 * adjd2
        + (thetad * t3 / (2.0 * tp5)) * adj3
        + t7 * adjd3
        + (thetad * t4 / (2.0 * tp6)) * adj4
        + t8 * adjd4
    )
    return g, tg, tgd
