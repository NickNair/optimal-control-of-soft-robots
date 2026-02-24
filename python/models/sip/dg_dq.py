from __future__ import annotations

import numpy as np

from .forward_pass import compute_dstdq_fc, compute_forward_pass_terms
from .gvs import adj, adj_co, adj_xi, coadj, coadjbar, gauss_quadrature, ginv


def dG_dq(q: np.ndarray, prop) -> np.ndarray:
    q = np.asarray(q).reshape(-1)
    ndof = prop.ndof
    qd = np.zeros(ndof)
    qdd = np.zeros(ndof)
    u = 0.0

    xs, ws, np_points = gauss_quadrature(5)

    m = np.zeros((ndof, ndof))

    s = np.zeros((6 * np_points, ndof))
    sd = np.zeros((6 * np_points, ndof))
    j = np.zeros((6 * np_points, ndof))
    jd = np.zeros((6 * np_points, ndof))
    eta = np.zeros((6 * np_points, 1))
    etad = np.zeros((6 * np_points, 1))
    g = np.zeros((4 * np_points, 4))
    adg_hinv = np.zeros((6 * np_points, 6))

    omega = np.zeros((6, np_points))
    z = np.zeros((6 * np_points, ndof))
    t = np.zeros((6 * np_points, 6))
    f = np.zeros((4, np_points))
    fd = np.zeros((4, np_points))
    adj_omegap = np.zeros((24 * np_points, 6))

    r = np.zeros((6 * np_points, ndof))
    qmat = np.zeros((6 * np_points, ndof))
    y = np.zeros((6 * np_points, ndof))

    r_b = np.zeros((6 * np_points, ndof))
    l_b = np.zeros((6 * np_points, ndof))
    q_b = np.zeros((6 * np_points, ndof))
    y_b = np.zeros((6 * np_points, ndof))

    g[:4, :] = prop.g_X_init

    b_z1_all = np.zeros((6 * np_points, ndof))
    b_z2_all = np.zeros((6 * np_points, ndof))

    g_bar = np.asarray(prop.G_bar).reshape(6, 1)

    for i in range(np_points - 1):
        h = xs[i + 1] - xs[i]
        x = xs[i]

        b_z1 = prop.B(x + h * (0.5 - np.sqrt(3.0) / 6.0))
        b_z2 = prop.B(x + h * (0.5 + np.sqrt(3.0) / 6.0))
        b_z1_all[6 * i : 6 * (i + 1), :] = b_z1
        b_z2_all[6 * i : 6 * (i + 1), :] = b_z2

        (
            omega[:, i],
            z_block,
            g_h,
            t_block,
            s_block,
            sd_block,
            f[:, i],
            fd[:, i],
            adj_block,
            dsdq_qd,
            dsdq_qdd,
            dsddq_qd,
        ) = compute_forward_pass_terms(h, b_z1, b_z2, q, qd, qdd, prop.xi_star)

        z[6 * i : 6 * (i + 1), :] = z_block
        t[6 * i : 6 * (i + 1), :] = t_block
        s[6 * i : 6 * (i + 1), :] = s_block
        sd[6 * i : 6 * (i + 1), :] = sd_block
        adj_omegap[24 * i : 24 * (i + 1), :] = adj_block

        g_here = g[4 * i : 4 * (i + 1), :]
        eta_here = eta[6 * i : 6 * (i + 1), :]
        etad_here = etad[6 * i : 6 * (i + 1), :]
        j_here = j[6 * i : 6 * (i + 1), :]
        jd_here = jd[6 * i : 6 * (i + 1), :]

        adg_hinv_here = adj(ginv(g_h))

        eta_p = eta_here + s_block @ qd.reshape(-1, 1)
        etad_p = (
            etad_here
            + s_block @ qdd.reshape(-1, 1)
            + adj_xi(eta_here.reshape(-1)) @ s_block @ qd.reshape(-1, 1)
            + sd_block @ qd.reshape(-1, 1)
        )

        r_here = adj_xi(eta_p.reshape(-1)) @ s_block + dsdq_qd
        l_here = (
            adj_xi(etad_p.reshape(-1)) @ s_block
            + adj_xi(eta_p.reshape(-1)) @ r_here
            + adj_xi(eta_here.reshape(-1)) @ dsdq_qd
            + dsddq_qd
            + dsdq_qdd
        )
        g_term = (adj(ginv(g_here)) @ g_bar).reshape(-1)
        q_here = l_here - adj_xi(g_term) @ s_block
        y_here = r_here + sd_block + adj_xi(eta_here.reshape(-1)) @ s_block

        g[4 * (i + 1) : 4 * (i + 2), :] = g_here @ g_h
        j[6 * (i + 1) : 6 * (i + 2), :] = adg_hinv_here @ (j_here + s_block)
        jd[6 * (i + 1) : 6 * (i + 2), :] = adg_hinv_here @ (
            jd_here + sd_block + adj_xi(eta_here.reshape(-1)) @ s_block
        )
        eta[6 * (i + 1) : 6 * (i + 2), :] = adg_hinv_here @ eta_p
        etad[6 * (i + 1) : 6 * (i + 2), :] = adg_hinv_here @ etad_p

        r[6 * i : 6 * (i + 1), :] = r_here
        qmat[6 * i : 6 * (i + 1), :] = q_here
        y[6 * i : 6 * (i + 1), :] = y_here
        r_b[6 * (i + 1) : 6 * (i + 2), :] = adg_hinv_here @ (
            r_b[6 * i : 6 * (i + 1), :] + r_here
        )
        l_b[6 * (i + 1) : 6 * (i + 2), :] = adg_hinv_here @ (
            l_b[6 * i : 6 * (i + 1), :] + l_here
        )
        q_b[6 * (i + 1) : 6 * (i + 2), :] = adg_hinv_here @ (
            q_b[6 * i : 6 * (i + 1), :] + q_here
        )
        y_b[6 * (i + 1) : 6 * (i + 2), :] = r_b[6 * (i + 1) : 6 * (i + 2), :] + jd[
            6 * (i + 1) : 6 * (i + 2), :
        ]

        adg_hinv[6 * i : 6 * (i + 1), :] = adg_hinv_here

        j_next = j[6 * (i + 1) : 6 * (i + 2), :]
        m += ws[i + 1] * j_next.T @ prop.M_bar @ j_next

    g_tip = g[4 * (np_points - 1) : 4 * np_points, :].copy()
    g_tip[:3, 3] = 0.0
    f_local = coadj(ginv(g_tip))

    d_id_dq = np.zeros((ndof, ndof))

    m_c = np.zeros((6, 6))
    n_c = np.zeros((6, 6))
    f_c = np.zeros((6, 1))
    p_s = np.zeros((6, ndof))
    u_s = np.zeros((6, ndof))
    v_s = np.zeros((6, ndof))
    w_s = np.zeros((6, ndof))

    for i in range(np_points - 2, -1, -1):
        h = xs[i + 1] - xs[i]
        x = xs[i]

        b_z1 = b_z1_all[6 * i : 6 * (i + 1), :]
        b_z2 = b_z2_all[6 * i : 6 * (i + 1), :]

        coadg_hinv_here = adg_hinv[6 * i : 6 * (i + 1), :].T
        adg_hinv_here = coadg_hinv_here.T

        g_here = g[4 * (i + 1) : 4 * (i + 2), :]
        eta_here = eta[6 * (i + 1) : 6 * (i + 2), :]
        etad_here = etad[6 * (i + 1) : 6 * (i + 2), :]

        j_here = j[6 * i : 6 * (i + 1), :]
        s_here = s[6 * i : 6 * (i + 1), :]

        omega_here = omega[:, i]
        z_here = z[6 * i : 6 * (i + 1), :]
        t_here = t[6 * i : 6 * (i + 1), :]
        f_here = f[:, i]
        fd_here = fd[:, i]
        adj_omegap_here = adj_omegap[24 * i : 24 * (i + 1), :]

        r_here = r[6 * i : 6 * (i + 1), :]
        q_here = qmat[6 * i : 6 * (i + 1), :]
        y_here = y[6 * i : 6 * (i + 1), :]

        r_b_here = r_b[6 * i : 6 * (i + 1), :]
        q_b_here = q_b[6 * i : 6 * (i + 1), :]
        y_b_here = y_b[6 * i : 6 * (i + 1), :]

        m_i = ws[i + 1] * prop.M_bar
        f_i = -m_i @ adj(ginv(g_here)) @ g_bar
        n_i = coadjbar(m_i @ eta_here) + adj_co(eta_here.reshape(-1)) @ m_i - m_i @ adj_xi(eta_here.reshape(-1))

        if i == np_points - 2:
            f_i = (
                f_i
                + m_i @ etad_here
                + adj_co(eta_here.reshape(-1)) @ m_i @ eta_here
                - f_local @ np.array([[0.0], [u], [0.0], [0.0], [0.0], [0.0]])
            )
        else:
            f_i = f_i + m_i @ etad_here + adj_co(eta_here.reshape(-1)) @ m_i @ eta_here

        m_c = coadg_hinv_here @ (m_i + m_c) @ adg_hinv_here
        n_c = coadg_hinv_here @ (n_i + n_c) @ adg_hinv_here
        f_c = coadg_hinv_here @ (f_i + f_c)

        p_s = coadg_hinv_here @ p_s
        u_s = coadg_hinv_here @ u_s
        v_s = coadg_hinv_here @ v_s
        w_s = coadg_hinv_here @ w_s

        p_s = p_s + coadjbar(f_c) @ s_here
        u_s = u_s + n_c @ r_here + m_c @ q_here
        v_s = v_s + n_c @ s_here + m_c @ y_here

        dstdq_fc = compute_dstdq_fc(h, omega_here, b_z1, b_z2, z_here, t_here, f_here, fd_here, adj_omegap_here, f_c)
        d_id_dq = d_id_dq + dstdq_fc + s_here.T @ (n_c @ r_b_here + m_c @ q_b_here + u_s + p_s)

    return d_id_dq
