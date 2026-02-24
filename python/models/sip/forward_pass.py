from __future__ import annotations

import numpy as np

from .gvs import adj_xi, coadjbar, hat


def compute_forward_pass_terms(
    h: float,
    b_z1: np.ndarray,
    b_z2: np.ndarray,
    q: np.ndarray,
    qd: np.ndarray,
    qdd: np.ndarray,
    xi_star: np.ndarray,
):
    zc = np.sqrt(3.0) / 12.0
    i_theta = np.diag([1.0, 1.0, 1.0, 0.0, 0.0, 0.0])
    hp2 = h * h
    zchp2 = zc * hp2

    xi_z1 = b_z1 @ q + xi_star
    xi_z2 = b_z2 @ q + xi_star
    xid_z1 = b_z1 @ qd
    xid_z2 = b_z2 @ qd
    xidd_z1 = b_z1 @ qdd
    xidd_z2 = b_z2 @ qdd

    omega = h / 2.0 * (xi_z1 + xi_z2) + zchp2 * adj_xi(xi_z1) @ xi_z2
    z = h / 2.0 * (b_z1 + b_z2) + zchp2 * (adj_xi(xi_z1) @ b_z2 - adj_xi(xi_z2) @ b_z1)
    omegad = z @ qd
    zd = zchp2 * (adj_xi(xid_z1) @ b_z2 - adj_xi(xid_z2) @ b_z1)
    zdd = zchp2 * (adj_xi(xidd_z1) @ b_z2 - adj_xi(xidd_z2) @ b_z1)

    f = np.zeros(4)
    fd = np.zeros(4)
    fdd = np.zeros(4)

    adjomegap = np.zeros((24, 6))
    adjomegapd = np.zeros((24, 6))

    k = omega[:3]
    theta = np.linalg.norm(k)
    kd = omegad[:3]
    thetad = float(kd @ k / theta) if theta > 0 else 0.0

    omegahat = hat(omega)
    omegahatp2 = omegahat @ omegahat
    omegahatp3 = omegahatp2 @ omegahat

    adjomegap[0:6, :] = adj_xi(omega)
    adjomegap[6:12, :] = adjomegap[0:6, :] @ adjomegap[0:6, :]
    adjomegap[12:18, :] = adjomegap[6:12, :] @ adjomegap[0:6, :]
    adjomegap[18:24, :] = adjomegap[12:18, :] @ adjomegap[0:6, :]

    adjomegapd[0:6, :] = adj_xi(omegad)
    adjomegapd[6:12, :] = adjomegapd[0:6, :] @ adjomegap[0:6, :] + adjomegap[0:6, :] @ adjomegapd[0:6, :]
    adjomegapd[12:18, :] = adjomegapd[6:12, :] @ adjomegap[0:6, :] + adjomegap[6:12, :] @ adjomegapd[0:6, :]
    adjomegapd[18:24, :] = adjomegapd[12:18, :] @ adjomegap[0:6, :] + adjomegap[12:18, :] @ adjomegapd[0:6, :]

    if theta <= 1e-2:
        g_h = np.eye(4) + omegahat + omegahatp2 / 2.0 + omegahatp3 / 6.0

        f[0] = 1.0 / 2.0
        f[1] = 1.0 / 6.0
        f[2] = 1.0 / 24.0
        f[3] = 1.0 / 120.0

        t = (
            np.eye(6)
            + f[0] * adjomegap[0:6, :]
            + f[1] * adjomegap[6:12, :]
            + f[2] * adjomegap[12:18, :]
            + f[3] * adjomegap[18:24, :]
        )
        td = (
            f[0] * adjomegapd[0:6, :]
            + f[1] * adjomegapd[6:12, :]
            + f[2] * adjomegapd[12:18, :]
            + f[3] * adjomegapd[18:24, :]
        )
    else:
        tp2 = theta * theta
        tp3 = tp2 * theta
        tp4 = tp3 * theta
        tp5 = tp4 * theta
        tp6 = tp5 * theta
        tp7 = tp6 * theta
        sin_t = np.sin(theta)
        cos_t = np.cos(theta)

        t1 = theta * sin_t
        t2 = theta * cos_t
        t3 = -8.0 + (8.0 - tp2) * cos_t + 5.0 * t1
        t4 = -8.0 * theta + (15.0 - tp2) * sin_t - 7.0 * t2
        t3d = 5.0 * sin_t + sin_t * (tp2 - 8.0) + 3.0 * theta * cos_t
        t4d = -8.0 + 5.0 * theta * sin_t + (15.0 - tp2) * cos_t - 7.0 * cos_t

        f[0] = (4.0 - 4.0 * cos_t - t1) / (2.0 * tp2)
        f[1] = (4.0 * theta - 5.0 * sin_t + t2) / (2.0 * tp3)
        f[2] = (2.0 - 2.0 * cos_t - t1) / (2.0 * tp4)
        f[3] = (2.0 * theta - 3.0 * sin_t + t2) / (2.0 * tp5)

        fd[0] = t3 / (2.0 * tp3)
        fd[1] = t4 / (2.0 * tp4)
        fd[2] = t3 / (2.0 * tp5)
        fd[3] = t4 / (2.0 * tp6)

        fdd[0] = (theta * t3d - 3.0 * t3) / (2.0 * tp4)
        fdd[1] = (theta * t4d - 4.0 * t4) / (2.0 * tp5)
        fdd[2] = (theta * t3d - 5.0 * t3) / (2.0 * tp6)
        fdd[3] = (theta * t4d - 6.0 * t4) / (2.0 * tp7)

        g_h = (
            np.eye(4)
            + omegahat
            + ((1.0 - cos_t) / tp2) * omegahatp2
            + ((theta - sin_t) / tp3) * omegahatp3
        )

        t = (
            np.eye(6)
            + f[0] * adjomegap[0:6, :]
            + f[1] * adjomegap[6:12, :]
            + f[2] * adjomegap[12:18, :]
            + f[3] * adjomegap[18:24, :]
        )
        td = (
            fd[0] * thetad * adjomegap[0:6, :]
            + f[0] * adjomegapd[0:6, :]
            + fd[1] * thetad * adjomegap[6:12, :]
            + f[1] * adjomegapd[6:12, :]
            + fd[2] * thetad * adjomegap[12:18, :]
            + f[2] * adjomegapd[12:18, :]
            + fd[3] * thetad * adjomegap[18:24, :]
            + f[3] * adjomegapd[18:24, :]
        )

    s = t @ z
    tzd = t @ zd
    sd = td @ z + tzd

    dsdq_qd = tzd.copy()
    dsdq_qdd = t @ zdd
    dsddq_qd = td @ zd

    zqdd = z @ qdd
    zdqd = zd @ qd

    if theta <= 1e-2:
        for r in range(1, 5):
            for u in range(1, r + 1):
                adj1 = np.eye(6) if u == 1 else adjomegap[(u - 2) * 6 : (u - 1) * 6, :]
                adj2 = np.eye(6) if u == r else adjomegap[(r - u - 1) * 6 : (r - u) * 6, :]
                dsdq_qd -= f[r - 1] * adj1 @ adj_xi(adj2 @ omegad) @ z
                dsdq_qdd -= f[r - 1] * adj1 @ adj_xi(adj2 @ zqdd) @ z
                dsddq_qd -= f[r - 1] * adj1 @ adj_xi(adj2 @ zdqd) @ z
                dsddq_qd -= f[r - 1] * adj1 @ adj_xi(adj2 @ omegad) @ zd

                for p in range(1, u):
                    adj3 = np.eye(6) if p == 1 else adjomegap[(p - 2) * 6 : (p - 1) * 6, :]
                    adj4 = np.eye(6) if p == u - 1 else adjomegap[(u - p - 2) * 6 : (u - p - 1) * 6, :]
                    dsddq_qd -= f[r - 1] * adj3 @ adj_xi(adj4 @ adjomegapd[0:6, :] @ adj2 @ omegad) @ z

                for p in range(1, r - u + 1):
                    adj3 = np.eye(6) if p == 1 else adjomegap[(p - 2) * 6 : (p - 1) * 6, :]
                    adj4 = np.eye(6) if p == r - u else adjomegap[(r - u - p - 1) * 6 : (r - u - p) * 6, :]
                    dsddq_qd -= f[r - 1] * adj1 @ adjomegapd[0:6, :] @ adj3 @ adj_xi(adj4 @ omegad) @ z
    else:
        for r in range(1, 5):
            adj_r = adjomegap[(r - 1) * 6 : r * 6, :]
            omega_term = omega.T @ i_theta @ z
            dsdq_qd += (1.0 / theta) * fd[r - 1] * np.outer(adj_r @ omegad, omega_term)
            dsdq_qdd += (1.0 / theta) * fd[r - 1] * np.outer(adj_r @ zqdd, omega_term)
            dsddq_qd += (1.0 / theta) * fd[r - 1] * np.outer(adj_r @ zdqd, omega_term)
            dsddq_qd += (
                (1.0 / theta)
                * np.outer(
                    (fdd[r - 1] * thetad * adj_r + fd[r - 1] * adjomegapd[(r - 1) * 6 : r * 6, :])
                    @ omegad,
                    omega_term,
                )
            )
            mix_term = (omegad.T - thetad / theta * omega.T) @ i_theta @ z + omega.T @ i_theta @ zd
            dsddq_qd += (1.0 / theta) * fd[r - 1] * np.outer(adj_r @ omegad, mix_term)

            for u in range(1, r + 1):
                adj1 = np.eye(6) if u == 1 else adjomegap[(u - 2) * 6 : (u - 1) * 6, :]
                adj2 = np.eye(6) if u == r else adjomegap[(r - u - 1) * 6 : (r - u) * 6, :]
                dsdq_qd -= f[r - 1] * adj1 @ adj_xi(adj2 @ omegad) @ z
                dsdq_qdd -= f[r - 1] * adj1 @ adj_xi(adj2 @ zqdd) @ z
                dsddq_qd -= f[r - 1] * adj1 @ adj_xi(adj2 @ zdqd) @ z
                dsddq_qd -= fd[r - 1] * thetad * adj1 @ adj_xi(adj2 @ omegad) @ z
                dsddq_qd -= f[r - 1] * adj1 @ adj_xi(adj2 @ omegad) @ zd

                for p in range(1, u):
                    adj3 = np.eye(6) if p == 1 else adjomegap[(p - 2) * 6 : (p - 1) * 6, :]
                    adj4 = np.eye(6) if p == u - 1 else adjomegap[(u - p - 2) * 6 : (u - p - 1) * 6, :]
                    dsddq_qd -= f[r - 1] * adj3 @ adj_xi(adj4 @ adjomegapd[0:6, :] @ adj2 @ omegad) @ z

                for p in range(1, r - u + 1):
                    adj3 = np.eye(6) if p == 1 else adjomegap[(p - 2) * 6 : (p - 1) * 6, :]
                    adj4 = np.eye(6) if p == r - u else adjomegap[(r - u - p - 1) * 6 : (r - u - p) * 6, :]
                    dsddq_qd -= f[r - 1] * adj1 @ adjomegapd[0:6, :] @ adj3 @ adj_xi(adj4 @ omegad) @ z

    return (
        omega,
        z,
        g_h,
        t,
        s,
        sd,
        f,
        fd,
        adjomegap,
        dsdq_qd,
        dsdq_qdd,
        dsddq_qd,
    )


def compute_dstdq_fc(
    h: float,
    omega: np.ndarray,
    phi_z1: np.ndarray,
    phi_z2: np.ndarray,
    z: np.ndarray,
    t: np.ndarray,
    f: np.ndarray,
    fd: np.ndarray,
    adj_omegap: np.ndarray,
    f_c: np.ndarray,
) -> np.ndarray:
    dstdq_fc = np.sqrt(3.0) / 12.0 * h * h * (
        phi_z1.T @ coadjbar(t.T @ f_c) @ phi_z2 - phi_z2.T @ coadjbar(t.T @ f_c) @ phi_z1
    )
    theta = np.linalg.norm(omega[:3])
    coadj_omegap = np.zeros((24, 6))

    if theta <= 1e-2:
        for r in range(1, 5):
            coadj_omegap[(r - 1) * 6 : r * 6, :] = (-1) ** r * adj_omegap[(r - 1) * 6 : r * 6, :].T
            for u in range(1, r + 1):
                co1 = np.eye(6) if u == 1 else coadj_omegap[(u - 2) * 6 : (u - 1) * 6, :]
                co2 = np.eye(6) if u == r else coadj_omegap[(r - u - 1) * 6 : (r - u) * 6, :]
                dstdq_fc += (-1) ** r * f[r - 1] * z.T @ co1 @ coadjbar(co2 @ f_c) @ z
    else:
        i_theta = np.diag([1.0, 1.0, 1.0, 0.0, 0.0, 0.0])
        for r in range(1, 5):
            adj_r = adj_omegap[(r - 1) * 6 : r * 6, :]
            left = z.T @ adj_r.T @ f_c
            right = omega.T @ i_theta @ z
            dstdq_fc += (1.0 / theta) * fd[r - 1] * np.outer(left, right)
            coadj_omegap[(r - 1) * 6 : r * 6, :] = (-1) ** r * adj_r.T
            for u in range(1, r + 1):
                co1 = np.eye(6) if u == 1 else coadj_omegap[(u - 2) * 6 : (u - 1) * 6, :]
                co2 = np.eye(6) if u == r else coadj_omegap[(r - u - 1) * 6 : (r - u) * 6, :]
                dstdq_fc += (-1) ** r * f[r - 1] * z.T @ co1 @ coadjbar(co2 @ f_c) @ z
    return dstdq_fc
