"""Load introduction and supports of the seven structural parts, driven by the CAD variables."""
from cad.robot import *; from concurrent.futures import ProcessPoolExecutor; import pickle, sys
S = {p['no']: p for p in PARTS}; tol = .06
rad = lambda X, a, c: np.hypot(X[a[0]] - c[0], X[a[1]] - c[1])
import numpy as np
near = lambda v, w: np.abs(v - w) < tol
CASES = {   # part: (fixed face, loaded face, wrench reference, joint whose wrench loads it, mesh sizes)
 'KR-001': (lambda X: near(X[2], 0) & (np.minimum.reduce([np.hypot(X[0] - a, X[1] - b) for a, b in Pan]) < 45), lambda X: near(X[2], zt) & (rad(X, (0, 1), O) > 95), (0, 0, zt), 0, (22, 9)),
 'KR-101': (lambda X: near(X[2], zp + 5) & (rad(X, (0, 1), O) > 105), lambda X: near(X[2], f1) & (rad(X, (0, 1), O) < 95.1), (0, 0, f1), 0, (9, 4)),
 'KR-201': (lambda X: near(X[2], zo1) & (rad(X, (0, 1), O) < 70), lambda X: near(X[1], a1) & (rad(X, (0, 2), C2) < 115.1) & (rad(X, (0, 2), C2) > 92), (0, a1, Z), 1, (8, 3.5)),
 'KR-301': (lambda X: near(X[1], yo2) & (rad(X, (0, 2), C2) < 80), lambda X: near(X[1], b1) & (rad(X, (0, 2), C3) < 81) & (rad(X, (0, 2), C3) > 67), (XE, b1, Z), 2, (11, 4)),
 'KR-401': (lambda X: near(X[1], yo3) & (rad(X, (0, 2), C3) < 59), lambda X: near(X[0], xfl), (xfl, 0, Z), 3, (9, 3.5)),
 'KR-501': (lambda X: near(X[0], xo4) & (rad(X, (1, 2), CX) < 43), lambda X: near(X[1], ys1) & (rad(X, (0, 2), C5) < 54) & (rad(X, (0, 2), C5) > 42), (XW, ys1, Z), 4, (6, 2.5)),
 'KR-601': (lambda X: near(X[1], yo5) & (rad(X, (0, 2), C5) < 43), lambda X: near(X[0], xg) & (rad(X, (1, 2), CX) < 40) & (rad(X, (1, 2), CX) > 31), (xg, 0, Z), 5, (5, 2.2))}
WITH = {'KR-101': 'KR-102', 'KR-201': 'KR-202', 'KR-301': 'KR-302'}      # bolted motor plates close the housings; slip safety of those joints is above 10
def one(n, k=1.0):
    from fem.solve import solve; fx, ld, ref, j, (h, hm) = CASES[n]; sh = S[n]['shape'].fuse(S[WITH[n]]['shape']).clean() if n in WITH else S[n]['shape']; r = solve(n, sh, S[n]['mat'], fx, ld, ref, h * k, hm * k); r['joint'] = j; pickle.dump(r, open(ROOT_ / f'out/fem_{n}{"_c" if k > 1.9 else ""}.pkl', 'wb')); return n
if __name__ == '__main__':
    import subprocess; a = [x for x in sys.argv[1:]]
    if a and a[0] == '-1': one(a[1], float(a[2]))
    else:
        k = a[0] if a else '1.0'; names = a[1:] or list(CASES); [subprocess.run([sys.executable, '-m', 'fem.parts', '-1', n, k]) for n in names]
