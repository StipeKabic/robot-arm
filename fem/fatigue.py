"""Weld fatigue of the two weldments: structural stress at the weld zones over the reference duty, rainflow, IIW S-N curve for aluminium. -> out/fatigue.json"""
import json, pickle, numpy as np; from fem.post import *; from arm.spec import LIFE_H
FAT, GM, DLIM = 28.0, 1.25, .5          # MPa at 2e6 cycles: butt weld from one side, root checked by NDT, aluminium, nominal stress; partial factor; allowed damage sum for variable amplitude (IIW-2259-15)
FATP = 71.0                             # parent metal 6082-T6, machined, slope 5
def rainflow(x):
    """ASTM E1049 rainflow of a closed duty: starts at the largest peak so that every range closes"""
    x = np.r_[x[np.argmax(x):], x[:np.argmax(x) + 1]]; d = np.diff(x); k = np.r_[True, d[1:] * d[:-1] < 0, True]; p = x[np.r_[0, np.nonzero(k[1:-1])[0] + 1, len(x) - 1]]; S, R = [], []
    for v in p:
        S.append(v)
        while len(S) >= 3:
            X, Y = abs(S[-1] - S[-2]), abs(S[-2] - S[-3])
            if X < Y: break
            if len(S) == 3: R.append((Y, .5)); S.pop(0)
            else: R.append((Y, 1.)); S[-3:] = [S[-1]]
    return R + [(abs(a - b), .5) for a, b in zip(S[1:], S[:-1])]
def damage(R, n, parent=False):
    if parent: return sum(c * n / (2e6 * (FATP / GM / s)**5) for s, c in R if s > .5)
    S0 = FAT / GM; S7 = S0 * (2e6 / 1e7)**(1 / 3); D = 0
    for s, c in R:
        if s > .5: D += c * n / (2e6 * (S0 / s)**3 if s > S7 else 1e7 * (S7 / s)**5)
    return D
FATT, CV = 36.0, 1.0                     # shear at the weld, slope 5; comparison value for aluminium, proportional and non-proportional (IIW table, reproduced in Ng, Sonsino, Susmel 2024, table 1)
WELD = {'KR-301': [('shoulder nose to box, x = 300', 300.), ('box to elbow nose, x = 830', A2 * 1e3 - 110)], 'KR-401': [('elbow nose to tube, x = 1160', A2 * 1e3 + 220), ('tube to J4 ring, x = 1612', (A2 + D4) * 1e3 - 178 - 58)]}      # the hub forgings carry a nose with the section of the box or tube, so that the weld sits outside the stress concentration of the hub
def dshear(R, n): return sum(c * n / (2e6 * (FATT / GM / s)**5) for s, c in R if s > .5)
def life(Rs, Rt):
    """Stresses are averages over a patch of 12 mm radius on the weld line (wall 5 to 6 mm), because the S-N class applies to the nominal stress and single nodes carry recovery noise. utilisation of the weld after n cycles: normal stress and shear, IIW interaction. Life by bisection to utilisation 1"""
    u = lambda n: (((damage(Rs, n) / DLIM)**(2 / 3) + (dshear(Rt, n) / DLIM)**(2 / 5)) / CV)**.5
    lo, hi = 1., 1e9
    for _ in range(60): m = (lo * hi)**.5; lo, hi = (m, hi) if u(m) < 1 else (lo, m)
    return u, lo
def run():
    T = W.sum(); n = LIFE_H * 3600 / T; O = []
    for part, z in WELD.items():
        r = pickle.load(open(ROOT / f'out/fem_{part}.pkl', 'rb')); j = r['joint']; w = at(wrenches(j)[0], j, r['ref']); srf = np.unique(r['bf']); x = r['p'][0, srf]
        for nm, x0 in z:
            k = srf[np.abs(x - x0) < 15]; H = np.einsum('snk,tk->snt', r['S'][:, k], w); P = r['p'][:, k]; M = (np.linalg.norm(P[:, :, None] - P[:, None], axis=0) < 12).astype(float); M /= M.sum(1, keepdims=True); H = np.einsum('nm,smt->snt', M, H); ok = np.abs(P[0] - x0) < 9; k, H = k[ok], H[:, ok]; sx = H[0]; tau = (H[3], H[5]); best = None
            for i in np.argsort(-(np.ptp(sx, axis=1) + sum(np.ptp(t, axis=1) for t in tau)))[:60]:
                ti = max(tau, key=lambda t: np.ptp(t[i]))[i]; Rs, Rt = rainflow(sx[i]), rainflow(ti); u, N = life(Rs, Rt)
                if best is None or N < best[0]: best = (N, float(u(n)), float(np.ptp(sx[i])), float(np.ptp(ti)), float(damage(Rs, n)), float(dshear(Rt, n)), int(i))
            N, use, rs, rt, ds, dt, i = best; O.append(dict(part=part, weld=nm, x=x0, range=rs, trange=rt, Ds=ds, Dt=dt, use=use, life_h=N * T / 3600, at=r['p'][:, k[i]].round(0).tolist())); print(O[-1])
        k = srf[(x < z[0][1] - 12) | (x > z[1][1] + 12)]; k = k[np.argsort(-envelope(r, w)[0][k])[:400]]; H = np.einsum('snk,tk->snt', r['S'][:, k], w); v = vm(H); sg = np.sign(H[0] + H[1] + H[2]) * v
        D, rg, i = max((float(damage(rainflow(sg[i]), n, True)), float(np.ptp(sg[i])), int(i)) for i in np.argsort(-np.ptp(sg, axis=1))[:40])
        O.append(dict(part=part, weld='parent metal at the hubs', x=0, range=rg, trange=0, Ds=D, Dt=0, use=(D / DLIM)**.2, life_h=LIFE_H * DLIM / D, at=r['p'][:, k[i]].round(0).tolist())); print(O[-1])
    json.dump(dict(rows=O, cycles=n, T=T, FAT=FAT, FATT=FATT, FATP=FATP, GM=GM, DLIM=DLIM, CV=CV), open(ROOT / 'out/fatigue.json', 'w'), indent=1)
if __name__ == '__main__': run()
