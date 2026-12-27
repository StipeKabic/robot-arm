"""Mechanical range of every axis on the CAD solids: rotate all bodies outward of joint j and look for the first contact with the bodies inward of it.
Reports the free angle on both sides, the contact pair, and the margin to the software limit. -> out/limits.json"""
import sys, json; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from cad.robot import *; from arm.spec import *; import numpy as np
AXP = {1: ((0, 0, 0), (0, 0, 1)), 2: ((0, 0, Z), (0, -1, Z)), 3: ((XE, 0, Z), (XE, -1, Z)), 4: ((0, 0, Z), (1, 0, Z)), 5: ((XW, 0, Z), (XW, -1, Z)), 6: ((0, 0, Z), (1, 0, Z))}
BB = lambda s: (lambda b: (b.xmin, b.xmax, b.ymin, b.ymax, b.zmin, b.zmax))(s.BoundingBox())
def hit(A, Bs, th, ax):
    r = []
    for b in Bs:
        s = b['shape'].rotate(cq.Vector(*ax[0]), cq.Vector(*ax[1]), th); u = BB(s)
        for a, w in A:
            if u[0] > w[1] or w[0] > u[1] or u[2] > w[3] or w[2] > u[3] or u[4] > w[5] or w[4] > u[5]: continue
            v = a['shape'].intersect(s).Volume()
            if v > 3: r.append((a['no'], b['no'], round(v, 1)))
    return r
def joint(j):
    """bodies next to the joint only (j-1 against j); the pairs that touch in the joint itself are excluded by their overlap in the zero pose"""
    A = [(p, BB(p['shape'])) for p in PARTS if p['body'] == j - 1 and p['make'] != 'F']; Bs = [p for p in PARTS if p['body'] == j and p['make'] != 'F']; ax = AXP[j]; base = {(a, b) for a, b, _ in hit(A, Bs, 0, ax)}; res = {}
    lim = {-1: np.degrees(Q_MIN[j - 1]), 1: np.degrees(Q_MAX[j - 1])}
    for sg in (-1, 1):
        L = lim[sg]; free = [h for th in np.linspace(L * .04, L, 16) for h in hit(A, Bs, th, ax) if (h[0], h[1]) not in base]; first = None
        for d in np.arange(.5, 26, .5):
            h = [x for x in hit(A, Bs, L + sg * d, ax) if (x[0], x[1]) not in base]
            if h: first = (d, h); break
        res[sg] = dict(limit=L, clear=not free, conflict=free[:4], stop=L + sg * first[0] if first else None, pair=first[1] if first else None)
    return j, res
if __name__ == '__main__':
    from concurrent.futures import ProcessPoolExecutor; import subprocess
    if len(sys.argv) > 1: j, r = joint(int(sys.argv[1])); print(json.dumps({str(k): v for k, v in r.items()}))
    else:
        P = [subprocess.Popen([sys.executable, __file__, str(j)], stdout=subprocess.PIPE, text=True) for j in range(1, 7)]; O = {j: json.loads(p.communicate()[0]) for j, p in enumerate(P, 1)}; json.dump(O, open(ROOT / 'out/limits.json', 'w'), indent=1)
        for j, r in O.items():
            for s, v in r.items(): print(f"J{j} limit {v['limit']:+.0f} clear {v['clear']} {v['conflict'] or ''} first contact {v['stop']} {v['pair']}")
