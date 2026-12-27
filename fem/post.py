"""Joint-wrench history from the reference duty and the peak moves, superposed on the unit-load stresses."""
import numpy as np, pickle, json; from arm.design import *; from arm.kin import fk_all; from arm.dyn import merge, rne
FY = {'EN AW-7075-T651': 460., 'EN AW-6082-T6': 260., 'S355J2': 345.}; FHAZ = 125.   # MPa: 0.2 % proof, minimum; HAZ of 6082-T6 (EN 1999-1-1)
(Q, D, A, W), (Qp, Dp, Ap), _ = FINE
def wrenches(j):
    """wrench that joint j's output side applies to body j-1, in body axes at the joint point; gear+motor hardware of joint j moves with the interface"""
    P2 = [(n, (j + 1 if (b == j and any(k in n for k in (f'Reducer J{j+1}', f'Servomotor J{j+1}', f'brake J{j+1}', f'J{j+1} motor'))) else b), m, c, I) for n, b, m, c, I in P]
    if j in (0,): P2 = P
    B2 = bodies(P2); out = []
    for q, d, a in ((Q, D, A), (Qp, Dp, Ap)):
        t, f, m = rne(B2, q, d, a, wrench=True); T = [(np.broadcast_to(np.eye(3), (len(q), 3, 3)), 0)] + fk_all(q); R = T[j][0]; ax = R @ AXES[j]; mt = m[:, j] + ax * (t[:, j] + JR[j] * a[:, j])[:, None]
        out.append(-np.c_[np.einsum('nji,nj->ni', R, f[:, j]), np.einsum('nji,nj->ni', R, mt)])        # N, Nm
    return out
def at(w, j, ref):
    """move the wrench from the joint point to the FE reference point (mm) -> N, Nmm"""
    r = PTS[j] - np.asarray(ref, float) * 1e-3; v = w.copy(); v[:, 3:] = w[:, 3:] + np.cross(r, w[:, :3]); v[:, 3:] *= 1e3; return v
def vm(s): return np.sqrt(.5 * ((s[0]-s[1])**2 + (s[1]-s[2])**2 + (s[2]-s[0])**2) + 3 * (s[3]**2 + s[4]**2 + s[5]**2))
def envelope(r, w):
    """largest von Mises stress at every node over all samples: candidate samples = extreme ones in 400 random directions of scaled wrench space"""
    X = w / np.abs(w).max(0); g = np.random.default_rng(0).normal(size=(400, 6)); idx = np.unique(np.argmax(X @ g.T, 0)); mx = np.zeros(r['p'].shape[1]); am = np.zeros(r['p'].shape[1], int)
    for i in idx: s = vm(r['S'] @ w[i]); k = s > mx; mx[k] = s[k]; am[k] = i
    return mx, am, idx
