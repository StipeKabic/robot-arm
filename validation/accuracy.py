"""Positioning accuracy: geometric tolerances and elastic sag, before and after kinematic calibration, Monte Carlo over 200 machines. Repeatability estimate. -> out/accuracy.json"""
import sys, json, numpy as np; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from arm.design import *; from arm.kin import fk_all, jac; from arm import stiff; rng = np.random.default_rng(7)
def sk(v): return np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
def frames(q):
    """small-error map: tip displacement (3) per error twist (dx, rot) of each of the seven interfaces, expressed at the joint point in the body before it"""
    T = [(np.eye(3), np.zeros(3))] + fk_all(q); pe = T[6][1] + T[6][0] @ P_FL; J = []
    for i in range(7): R, p = T[i]; o = p + R @ (PTS[i] if i < 6 else P_FL); J += [R, -sk(pe - o) @ R]
    return np.hstack(J)          # 3 x 42
# tolerances (3 sigma) of position (m) and angle (rad) at each interface, from the drawings: bore position +-0.05, flatness 0.02 to 0.05 over the flange, reducer runout; the joint-zero error uses the mastering gauge
TOL = np.array([[.10, .10, .10], [.08, .05, .08], [.10, .08, .10], [.10, .10, .10], [.05, .08, .08], [.08, .05, .05], [.03, .03, .03]]) * 1e-3
ANG = np.array([[.3, .3, .3], [.25, .35, .25], [.35, .35, .35], [.35, .35, .35], [.35, .35, .35], [.35, .35, .35], [.3, .3, .3]]) * 1e-3
def poses(n):
    q = []
    while len(q) < n:
        x = rng.uniform(Q_MIN, Q_MAX)
        if fk_all(x)[-1][1][2] + (fk_all(x)[-1][0] @ P_FL)[2] > .4: q.append(x)
    return np.array(q)
def sag(q): return stiff.deflect(P, SEL, GEO, q)[:3]
def run(N=200):
    Qc, Qv = poses(60), poses(200); JV = jac(Qv)[:, :3]; Jc = np.vstack([frames(q) for q in Qc]); Jv = np.vstack([frames(q) for q in Qv]); sc, sv = np.array([sag(q) for q in Qc]), np.array([sag(q) for q in Qv]); raw, comp, cal, cz = [], [], [], []
    S = np.concatenate([np.r_[TOL[i], ANG[i]] for i in range(7)]) / 3
    for k in range(N):
        e = rng.normal(size=42) * S; ks = 1 + rng.normal(0, .10)
        ev = (Jv @ e).reshape(-1, 3) + sv * ks; raw.append(np.linalg.norm(ev, axis=1)); comp.append(np.linalg.norm(ev - sv, axis=1)); m = (Jc @ e).reshape(-1, 3) + sc * ks + rng.normal(0, 25e-6, sc.shape)          # laser tracker 25 um per axis
        A = np.hstack([Jc * S, (sc.ravel() * .10)[:, None]]); x = np.linalg.solve(A.T @ A / (30e-6)**2 + np.eye(43), A.T @ (m - sc).ravel() / (30e-6)**2); r = ev - sv - (Jv @ (x[:42] * S)).reshape(-1, 3) - sv * .10 * x[42]
        # what a rigid-link model cannot learn: periodic reducer error (transmission error) of 45 arcsec peak at J1 to J3, 60 at J4 to J6
        te = np.array([45, 45, 45, 60, 60, 60]) / 206265 / 2 * np.sin(rng.uniform(0, 2 * np.pi, (len(Qv), 6))); r = r + np.einsum('nij,nj->ni', JV, te); cal.append(np.linalg.norm(r, axis=1))
    st = lambda a: dict(mean=float(np.mean(a) * 1e3), p95=float(np.percentile(a, 95) * 1e3), max=float(np.max(a) * 1e3))
    # repeatability to ISO 9283, unidirectional approach: joint scatter 1 sigma, 4 arcsec (RV) and 5 arcsec (CSG), encoder and servo 1 arcsec
    s = np.hypot(np.array([4, 4, 4, 5, 5, 5]), 1) / 206265; tp = np.array([[0, 60, -90, 0, -60, 0], [0, 20, -30, 0, -40, 0], [0, 0, 0, 0, 0, 0], [40, 70, -110, 20, -50, 30], [-60, 40, -60, -30, -70, 0]]) * D2R; RP = []
    for q in tp: d = np.einsum('ij,nj->ni', jac(q)[:3], rng.normal(size=(20000, 6)) * s); l = np.linalg.norm(d - d.mean(0), axis=1); RP.append(float((l.mean() + 3 * l.std()) * 1e3))
    return dict(raw=st(raw), comp=st(comp), cal=st(cal), RP=RP, sag=dict(mean=float(np.linalg.norm(sv, axis=1).mean() * 1e3), max=float(np.linalg.norm(sv, axis=1).max() * 1e3), stretched=float(-sag(np.zeros(6))[2] * 1e3)), thermal=dict(per10K=float(23e-6 * 10 * 1.998 * 1e3), column=float(12e-6 * 10 * 1.2 * 1e3)), flex=[float(np.linalg.norm(stiff.deflect(P, SEL, GEO, np.array(q) * D2R, F=[0, 0, -100, 0, 0, 0])[:3]) * 1e3) for q in ([0] * 6, [0, 60, -90, 0, -60, 0])])
if __name__ == '__main__': O = run(); json.dump(O, open(ROOT / 'out/accuracy.json', 'w'), indent=1); print(json.dumps(O, indent=1))
