"""Recursive Newton-Euler in the world frame, vectorised over samples. Bodies are given at the zero pose."""
import numpy as np
from .spec import *
from .kin import fk_all

def merge(parts):
    """parts: list of (m, com(3), I_com(3,3)) -> single rigid body"""
    m = sum(p[0] for p in parts)
    if m == 0: return 0.0, np.zeros(3), np.zeros((3, 3))
    c = sum(p[0] * np.asarray(p[1]) for p in parts) / m; I = np.zeros((3, 3))
    for mi, ci, Ii in parts:
        d = np.asarray(ci) - c; I += Ii + mi * (d @ d * np.eye(3) - np.outer(d, d))
    return m, c, I

def rne(bodies, q, qd, qdd, g=G, Jm=None, wrench=False):
    """bodies: 6 tuples (m,c,I). Jm: rotor inertia reflected to the output (6,). Returns tau (...,6);
    with wrench=True also the force and moment each joint bearing carries, at the joint point, in world axes."""
    q, qd, qdd = (np.atleast_2d(np.asarray(a, float)) for a in (q, qd, qdd)); n = q.shape[0]
    T = [(np.broadcast_to(np.eye(3), (n, 3, 3)), np.zeros((n, 3)))] + fk_all(q)
    w = np.zeros((n, 3)); wd = np.zeros((n, 3)); a = np.zeros((n, 3)); a[:, 2] = g; o_prev = np.zeros((n, 3)); st = []
    for j in range(6):
        Rp, pp = T[j]; ax = Rp @ AXES[j]; o = pp + Rp @ PTS[j]; d = o - o_prev
        a = a + np.cross(wd, d) + np.cross(w, np.cross(w, d))
        wd = wd + ax * qdd[:, j:j+1] + np.cross(w, ax * qd[:, j:j+1]); w = w + ax * qd[:, j:j+1]
        R, p = T[j + 1]; m, c0, I0 = bodies[j]; c = p + R @ c0; I = R @ I0 @ np.swapaxes(R, 1, 2); r = c - o
        ac = a + np.cross(wd, r) + np.cross(w, np.cross(w, r)); F = m * ac
        Iw = np.einsum('nij,nj->ni', I, w); N = np.einsum('nij,nj->ni', I, wd) + np.cross(w, Iw)
        st.append((ax, o, c, F, N)); o_prev = o
    f = np.zeros((n, 3)); mo = np.zeros((n, 3)); tau = np.zeros((n, 6)); FW = np.zeros((n, 6, 3)); MW = np.zeros((n, 6, 3)); on = None
    for j in reversed(range(6)):
        ax, o, c, F, N = st[j]
        mo = N + np.cross(c - o, F) + mo + (np.cross(on - o, f) if on is not None else 0); f = f + F; on = o
        tau[:, j] = np.einsum('ni,ni->n', mo, ax); FW[:, j] = f; MW[:, j] = mo - ax * tau[:, j:j+1]
    if Jm is not None: tau = tau + np.asarray(Jm) * qdd
    return (tau, FW, MW) if wrench else tau

def mass_matrix(bodies, q, Jm=None):
    M = np.stack([rne(bodies, q, np.zeros(6), np.eye(6)[j], g=0.0)[0] for j in range(6)], 1)
    return M + (np.diag(Jm) if Jm is not None else 0)
