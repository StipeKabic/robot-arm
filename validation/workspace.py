"""Self-collision and floor collision of non-adjacent bodies, workspace and singularity study. Adjacent bodies are checked on the exact solids in limits.py. -> out/workspace.json, out/workspace.npz"""
import sys, json, numpy as np; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from arm.design import *; from arm.kin import fk, fk_all, jac; from cad.render import meshes; from concurrent.futures import ProcessPoolExecutor
CELLS = {'KR-201': (4, 4, 5), 'KR-301': (12, 4, 2), 'KR-401': (8, 2, 1), 'KR-501': (3, 3, 2), 'KR-601': (3, 2, 2), 'KR-101': (4, 4, 3), 'KR-001': (1, 1, 9), 'C-112': (1, 3, 1), 'C-113': (1, 2, 1), 'KR-505': (3, 1, 1), 'C-102': (2, 1, 2)}
def dense(v, t, h=12.):
    """points on the surface not further apart than about h"""
    a, b, c = v[t[:, 0]], v[t[:, 1]], v[t[:, 2]]; L = np.maximum.reduce([np.linalg.norm(a - b, axis=1), np.linalg.norm(b - c, axis=1), np.linalg.norm(c - a, axis=1)]); n = np.clip(np.ceil(L / h).astype(int), 1, 80); P = [v]
    for k in np.unique(n):
        if k == 1: continue
        i, j = np.meshgrid(np.arange(k + 1), np.arange(k + 1)); m = i + j <= k; u, w = i[m] / k, j[m] / k; s = n == k; P.append((a[s][:, None] * (1 - u - w)[:, None] + b[s][:, None] * u[:, None] + c[s][:, None] * w[:, None]).reshape(-1, 3))
    return np.vstack(P)
def hulls(skip=('C-134',)):
    from scipy.spatial import ConvexHull; H = []
    for p in meshes():
        if p['make'] == 'F' or p['no'] in skip: continue
        n = CELLS.get(p['no']); P = dense(p['v'], p['t']) if n else p['v']
        if n:
            lo, hi = P.min(0), P.max(0); d = (hi - lo) / np.array(n)
            for i in np.ndindex(*n):
                a = lo + d * np.array(i) - .5; b = a + d + 1; q = P[((P >= a) & (P <= b)).all(1)]
                if len(q) > 10 and np.linalg.matrix_rank(q - q.mean(0), tol=1.) == 3: H.append((p['body'], q[ConvexHull(q, qhull_options='QJ').vertices] * 1e-3))
        else: H.append((p['body'], P[ConvexHull(P, qhull_options='QJ').vertices] * 1e-3))
    # camera payload: 220 x 220 x 300 mm head in front of the flange
    w = .22 / 3          # nine square bars, so that the capsules of the controller stay slim at the flange
    for y0 in (-.11, -.11 + w, -.11 + 2 * w):
        for z0 in (-.08, -.08 + w, -.08 + 2 * w): H.append((6, np.array([[x, y, z] for x in (.004, .30) for y in (y0, y0 + w) for z in (z0, z0 + w)]) + P_FL))
    return H
def _run(a):
    import mujoco; from sim.model import mjcf; seed, n, H = a; m = mujoco.MjModel.from_xml_string(mjcf(collision=True, hulls=H)); d = mujoco.MjData(m); g = np.random.default_rng(seed); Q = g.uniform(Q_MIN, Q_MAX, (n, 6)); nm = [m.geom(i).name for i in range(m.ngeom)]; bo = np.array([-2 if x == 'floor' else int(x.split('_b')[1]) for x in nm]); out = np.zeros(n, int); pairs = {}
    for i, q in enumerate(Q):
        d.qpos[::2] = q; d.qpos[1::2] = 0; mujoco.mj_kinematics(m, d); mujoco.mj_comPos(m, d); mujoco.mj_collision(m, d); s = set()
        for k in range(d.ncon):
            a_, b_ = sorted((bo[d.contact.geom1[k]], bo[d.contact.geom2[k]]))
            if a_ == b_ or (b_ - a_ == 1 and a_ >= 0) or (a_ < 1 and b_ < 1) or (a_ == -1 and b_ == 1): continue
            s.add((int(a_), int(b_)))
        for p in s: pairs[p] = pairs.get(p, 0) + 1
        out[i] = 0 if not s else 1 if all(p[0] == -2 for p in s) else 2
    return Q, out, pairs
def run(n=240000, w=8):
    H = hulls(); print(len(H), 'convex pieces'); 
    with ProcessPoolExecutor(w) as ex: R = list(ex.map(_run, [(s, n // w, H) for s in range(w)]))
    Q = np.vstack([r[0] for r in R]); c = np.concatenate([r[1] for r in R]); pr = {}
    for r in R:
        for k, v in r[2].items(): pr[k] = pr.get(k, 0) + v
    names = {-2: 'floor', -1: 'pedestal', 0: 'base', 1: 'turret', 2: 'upper arm', 3: 'forearm', 4: 'wrist', 5: 'J6 unit', 6: 'flange and camera'}; J = jac(Q); s = np.linalg.svd(J * np.array([1, 1, 1, .3, .3, .3])[:, None], compute_uv=False); O = dict(n=len(Q), free=float((c == 0).mean()), floor=float((c == 1).mean()), self=float((c == 2).mean()), pairs={f'{names[a]} / {names[b]}': v / len(Q) for (a, b), v in sorted(pr.items(), key=lambda x: -x[1])}, near_sing=float((s[:, 5] < .05).mean()))
    P = fk(Q)[1]; O['zmin_free'] = float(P[c == 0][:, 2].min()); O['zmax'] = float(P[:, 2].max()); O['rmax'] = float(np.hypot(P[:, 0], P[:, 1]).max()); np.savez_compressed(ROOT / 'out/workspace.npz', Q=Q.astype('f4'), c=c.astype('i1'), P=P.astype('f4'), s=s[:, 5].astype('f4')); json.dump(O, open(ROOT / 'out/workspace.json', 'w'), indent=1); return O
if __name__ == '__main__': print(json.dumps(run(), indent=1))
