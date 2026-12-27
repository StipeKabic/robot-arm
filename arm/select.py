"""Tip-to-base drivetrain selection. tau_j depends only on bodies j..6, and gear+motor of joint j sit on body j-1,
so one backward sweep fixes every joint without iterating on the total mass."""
import numpy as np, itertools, json
from .spec import *; from .sizing import *; from .massmodel import *; from . import traj
GEO = dict(ua_h=.160, ua_w=.100, ua_t=.006, fa_D=.130, fa_t=.005)
CAND = {0: list(CAT['rv']), 1: list(CAT['rv']), 2: list(CAT['rv']), 3: list(CAT['csg']), 4: list(CAT['csg']), 5: list(CAT['csg'])}
def grids(fine=True):
    rng = np.random.default_rng(7); Q = rng.uniform(Q_MIN, Q_MAX, (6000 if fine else 600, 6)); Q[0] = 0; Q[1] = [0, 0, 0, np.pi/2, np.pi/2, 0]; Q[2] = [0, 0, 0, 0, 0, np.pi/2]
    return traj.cycle(dt=.004 if fine else .02), traj.single_axis_moves(dt=.004 if fine else .025), Q
FINE = grids(); COARSE = grids(False)
FRAME = {0: 87, 1: 87, 2: 87, 3: 58, 4: 58, 5: 58}   # AM804x (shaft 19 mm takes the safety brake) on J1-J3, AM802x on the wrist

def assembles(g, i, j):
    """the safety-brake hub (bore <= catalogue maximum) must slide over the pinion tip circle"""
    if j + 1 not in EXT: return True
    if g not in CAT['pinion'] or i not in CAT['pinion'][g]: return False
    m, z, x = CAT['pinion'][g][i]; return m * (z + 2 + 2 * x) <= CAT['brake'][EXT[j + 1][0]]['bore']
def worst(u):
    """largest utilisation; the brake speed limit is a hard limit (<=1), everything else carries the design margin"""
    v = {k: x for k, x in u.items() if k != 'ext_speed'}; k = max(v, key=v.get); return (9.0, 'ext_speed') if u.get('ext_speed', 0) > 1 else (float(v[k]), k)

def loads(B, j, gr=None):
    (Q, D, A, W), (Qp, Dp, Ap), QS = gr or FINE; Z = np.zeros_like(QS)
    td, f, m = rne(B, Q, D, A, wrench=True); tp, fp, mp = rne(B, Qp, Dp, Ap, wrench=True); ts, fs, ms = rne(B, QS, Z, Z, wrench=True)
    M = np.linalg.norm(m[:, j], axis=1); w = np.abs(D[:, j]) * W; p = 10/3; Mm = ((w * M**p).sum() / w.sum()) ** (1/p)
    return dict(td=td[:, j], tp=tp[:, j], tst=np.abs(ts[:, j]).max(), Mb=max(Mm, np.linalg.norm(ms[:, j], axis=1).max()), Mbpk=np.linalg.norm(mp[:, j], axis=1).max())

def evaluate(sel, geo, st=STRUCT, P=None):
    P = P or parts(sel, geo, st); B = bodies(P); out = []
    for j in range(6):
        gear, i, mot = sel[f'J{j+1}']; L = loads(B, j); J = rotor(gear, i, mot, j + 1); (Q, D, A, W), (Qp, Dp, Ap), _ = FINE
        out.append(check(gear, i, mot, L['td'] + J * A[:, j], D[:, j], W, L['tp'] + J * Ap[:, j], Dp[:, j], L['tst'], L['Mb'], L['Mbpk'], QD_MAX[j], joint=j + 1))
    return P, B, out

def select(geo=GEO, st=STRUCT, margin=0.93, kmin=(0,)*6, verbose=False, fast=False):
    gr = COARSE if fast else FINE
    sel = {f'J{j}': (g, i, m) for j, (g, i, m) in enumerate([('RV-80N', 101, 'AM8043H'), ('RV-125N', 121, 'AM8044J'), ('RV-42N', 126, 'AM8042F'), ('CSG-25', 100, 'AM8022E'), ('CSG-25', 80, 'AM8022E'), ('CSG-20', 50, 'AM8021D')], 1)}
    log = {}
    for j in reversed(range(6)):
        B = bodies(parts(sel, geo, st)); L = loads(B, j, gr); res = []; (Q, D, A, W), (Qp, Dp, Ap), _ = gr
        for g, i, m in sorted(((g, i, m) for g in CAND[j] for i in gear_ratios(g) for m in CAT['motor']), key=lambda c: gear_m(c[0]) + CAT['motor'][c[2]]['mb']):
                    md = CAT['motor'][m]
                    if md['sq'] != FRAME[j] or gear_k(g, i) < kmin[j] or not assembles(g, i, j): continue
                    J = rotor(g, i, m, j + 1); u, v = check(g, i, m, L['td'] + J * A[:, j], D[:, j], W, L['tp'] + J * Ap[:, j], Dp[:, j], L['tst'], L['Mb'], L['Mbpk'], QD_MAX[j], joint=j + 1)
                    if fast and res and res[-1][1] <= margin and gear_m(g) + md['mb'] > res[-1][0] + 1e-9: break
                    res.append((gear_m(g) + md['mb'], worst(u)[0], g, i, m, worst(u)[1]))
                    if fast and res[-1][1] > margin: res.pop()
        ok = sorted((r for r in res if r[1] <= margin), key=lambda r: (round(r[0], 3), r[1])); log[j] = (len(res), len(ok), ok[:6])
        if verbose: print(f'J{j+1}: {len(res)} candidates, {len(ok)} feasible;', [(round(r[0], 2), round(r[1], 2)) + r[2:] for r in ok[:4]] or sorted(res, key=lambda r: r[1])[:3])
        if ok: sel[f'J{j+1}'] = ok[0][2:5]
    return sel, log
