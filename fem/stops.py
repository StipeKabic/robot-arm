"""Structure during a full-speed hit of the mechanical stop: the crush or pad force acts on the stop faces of each part. -> out/fem_stops.json, out/fem_<no>_s*.pkl"""
import sys, json, pickle, subprocess, numpy as np; from fem.parts import *; from fem.post import vm, FY, FHAZ; from arm.spec import ROOT
def plane(o, n, r=30): o = np.array(o, float)[:, None]; n = np.array(n, float)[:, None]; return lambda X: (np.abs(((X - o) * n).sum(0)) < tol) & (np.linalg.norm(X - o, axis=0) < r)
v3 = lambda p, y: (float(p[0]), y, float(p[1])); (f2, n2), (f3, n3) = F2[0], F3[0]; fr2 = f2 + n2 * L2S; fr3 = f3 + n3 * 28
CS = {   # case: (part, fixed face, loaded face, reference, force direction, joint, share of the stop force)
 'KR-101_s1': ('KR-101', lambda X: near(X[2], zp + 5) & (rad(X, (0, 1), O) > 105), plane((-RS1, 10, ZS1), (0, 1, 0), 16), (-RS1, 10, ZS1), (0, -1, 0), 1),
 'KR-201_s1': ('KR-201', lambda X: near(X[2], zo1) & (rad(X, (0, 1), O) < 70), plane((RS1, 10, ZS1), (0, 1, 0), 15), (RS1, 10, ZS1), (0, -1, 0), 1),
 'KR-201_s2': ('KR-201', lambda X: near(X[2], zo1) & (rad(X, (0, 1), O) < 70), plane(v3(fr2, 55), v3(n2, 0), 26), v3(fr2, 55), v3(n2, 0), 2),
 'KR-301_s2': ('KR-301', lambda X: near(X[1], yo2) & (rad(X, (0, 2), C2) < 80), plane((R2S, 55, Z - H2S), (0, 0, 1), 26), (R2S, 55, Z - H2S), (0, 0, 1), 2),
 'KR-301_s3': ('KR-301', lambda X: near(X[1], b1) & (rad(X, (0, 2), C3) < 81) & (rad(X, (0, 2), C3) > 67), plane(v3(fr3, 72.5), v3(n3, 0), 19), v3(fr3, 72.5), v3(n3, 0), 3),
 'KR-401_s3': ('KR-401', lambda X: near(X[1], yo3) & (rad(X, (0, 2), C3) < 59), plane((XE - 104, 66.5, Z - 10), (0, 0, 1), 20), (XE - 104, 66.5, Z - 10), (0, 0, 1), 3)}
MESH_ = {'KR-101': (9, 4), 'KR-201': (8, 3.5), 'KR-301': (11, 4), 'KR-401': (9, 3.5)}
def one_(c, k):
    from fem.solve import solve; n, fx, ld, ref, d, j = CS[c]; h, hm = MESH_[n]; sh = S[n]['shape'].fuse(S[WITH[n]]['shape']).clean() if n in WITH else S[n]['shape']; r = solve(c, sh, S[n]['mat'], fx, ld, ref, h * k, hm * k); r['dir'] = d; r['j'] = j; pickle.dump(r, open(ROOT / f'out/fem_{c}.pkl', 'wb'))
if __name__ == '__main__':
    if len(sys.argv) > 1: one_(sys.argv[1], float(sys.argv[2]))
    else:
        [subprocess.run([sys.executable, '-m', 'fem.stops', c, '1.4']) for c in CS]; H = {h['j']: h for h in json.load(open(ROOT / 'out/mech.json'))['hardstops']}; O = []
        for c in CS:
            r = pickle.load(open(ROOT / f'out/fem_{c}.pkl', 'rb')); F = H[r['j']]['F'] * 1.07; s = vm(r['S'] @ np.r_[np.array(r['dir'], float) * F, 0, 0, 0]); k = s.argmax(); O.append(dict(case=c, part=c[:6], j=r['j'], F=F, max=float(s.max()), p999=float(np.percentile(s, 99.9)), at=r['p'][:, k].round(1).tolist(), fy=FY[r['mat']], S=float(FY[r['mat']] / s.max()))); print(O[-1])
        json.dump(O, open(ROOT / 'out/fem_stops.json', 'w'), indent=1)
