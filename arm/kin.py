import numpy as np
from .spec import *

def rot(w, q):
    """Rodrigues for a constant unit axis w and array q -> (...,3,3)"""
    q = np.asarray(q, float); c, s = np.cos(q)[..., None, None], np.sin(q)[..., None, None]
    K = np.array([[0, -w[2], w[1]], [w[2], 0, -w[0]], [-w[1], w[0], 0]])
    return np.eye(3) + s * K + (1 - c) * (K @ K)

def fk_all(q):
    """Rotation and translation of each moving body (x_world = R x0 + p, x0 = zero-pose coordinates)."""
    q = np.asarray(q, float); R = np.broadcast_to(np.eye(3), q.shape[:-1] + (3, 3)); p = np.zeros(q.shape[:-1] + (3,))
    out = []
    for j in range(6):
        Rj = rot(AXES[j], q[..., j]); pj = PTS[j] - Rj @ PTS[j]
        p = p + np.einsum('...ij,...j->...i', R, pj); R = R @ Rj
        out.append((R, p))
    return out

def fk(q):
    R, p = fk_all(q)[-1]
    return R, p + R @ P_FL

def jac(q):
    q = np.asarray(q, float); T = [(np.broadcast_to(np.eye(3), q.shape[:-1] + (3, 3)), np.zeros(q.shape[:-1] + (3,)))] + fk_all(q)
    pe = T[6][1] + T[6][0] @ P_FL; J = np.zeros(q.shape[:-1] + (6, 6))
    for j in range(6):
        R, p = T[j]; w = R @ AXES[j]; o = p + R @ PTS[j]
        J[..., :3, j] = np.cross(w, pe - o); J[..., 3:, j] = w
    return J

def ik(R, p):
    """All closed-form solutions (up to 8) for flange pose. Returns (n,6), not limit filtered."""
    pw = p - R @ np.array([D6, 0, 0]); sol = []
    r = np.hypot(pw[0], pw[1]); q1a = np.arctan2(pw[1], pw[0]) if r > 1e-9 else 0.0
    for q1, rr in ((q1a, r), (np.arctan2(np.sin(q1a + np.pi), np.cos(q1a + np.pi)), -r)):
        h = pw[2] - H2; c3 = (rr * rr + h * h - A2**2 - D4**2) / (2 * A2 * D4)
        if abs(c3) > 1 + 1e-9: continue
        for s in (1, -1):
            q3 = s * np.arccos(np.clip(c3, -1, 1))
            q2 = np.arctan2(h, rr) - np.arctan2(D4 * np.sin(q3), A2 + D4 * np.cos(q3))
            R03 = rot(AXES[0], q1) @ rot(AXES[1], q2 + q3); W = R03.T @ R
            # W = Rx(q4) Ry(-q5) Rx(q6)
            c5 = np.clip(W[0, 0], -1, 1)
            for t in (1, -1):
                q5 = t * np.arccos(c5)
                if abs(np.sin(q5)) < 1e-9: q4 = 0.0; q6 = np.arctan2(W[2, 1], W[1, 1])
                else:
                    s5 = np.sin(q5); q4 = np.arctan2(-W[1, 0] / s5, W[2, 0] / s5); q6 = np.arctan2(-W[0, 1] / s5, -W[0, 2] / s5)
                sol.append([q1, q2, q3, q4, q5, q6])
    return np.array(sol)

def wrap_into(q):
    """Shift by 2*pi into the joint range where possible; returns (q, ok)"""
    q = q.copy(); ok = True
    for j in range(6):
        for k in (0, 1, -1):
            v = q[j] + 2 * np.pi * k
            if Q_MIN[j] <= v <= Q_MAX[j]: q[j] = v; break
        else: ok = False
    return q, ok
