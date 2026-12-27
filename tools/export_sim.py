"""Builds sim/simulator.html, one file without dependencies: coarse CAD meshes, kinematics, capsules, body masses and the logged reference duty."""
import sys, json, base64, numpy as np; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from cad.robot import PARTS; from cad.render import colour; from arm.design import *; from arm.kin import AXES, PTS, P_FL
SKIP = ('C-121', 'C-122', 'C-123', 'C-131', 'KR-103', 'KR-203', 'KR-303', 'KR-503'); LO, SPAN = np.array([-1000., -1000., -20.]), 3300.
b64 = lambda a: base64.b64encode(a.tobytes()).decode()
def meshes():
    M = {}; n = 0
    for p in PARTS:
        if p['no'] in SKIP: continue
        s = p['shape']; f = p['make'] == 'F'; v, t = s.tessellate(1.5 if f else .5, .8 if f else .22); v = np.array([x.toTuple() for x in v]); t = np.array(t); k = (max(0, p['body']), tuple(np.round(colour(p), 3))); q = M.setdefault(k, ([], [], [0])); q[0].append(v); q[1].append(t + q[2][0]); q[2][0] += len(v); n += len(t)
    out = []
    for k, (a, b, _) in M.items():  # weld equal vertices, drop collapsed triangles
        u, i = np.unique(np.round((np.vstack(a) - LO) / SPAN * 65535).clip(0, 65535).astype('<u2'), axis=0, return_inverse=True); t = i.ravel()[np.vstack(b)]; t = t[(t[:, 0] != t[:, 1]) & (t[:, 1] != t[:, 2]) & (t[:, 0] != t[:, 2])]
        assert len(u) < 65536; out.append(dict(b=int(k[0]), c=[float(x) for x in k[1]], v=b64(u), t=b64(t.astype('<u2'))))
    print(n, 'triangles'); return out
def data():
    z = np.load(ROOT / 'out/capsules.npz'); d = np.load(ROOT / 'out/sil.npz')['duty'][::10]; r5 = lambda a: np.round(np.asarray(a, float), 5).tolist()
    return dict(lo=(LO / 1e3).tolist(), span=SPAN / 1e3, mesh=meshes(), axes=r5(AXES), pts=r5(PTS), fl=r5(P_FL), qmin=r5(Q_MIN), qmax=r5(Q_MAX), rpm=r5(RPM), cap=np.round(np.c_[z['body'], z['a'], z['b'], z['r']], 4).ravel().tolist(), floor=.05,
                bodies=[[round(float(m), 4), *r5(c)] for m, c, I in B0], pay=[12., *r5(P_FL + PAY['com'])], dt=round(float(d[1, 0] - d[0, 0]), 4), duty=b64(np.round(d[:, 1:7] * 1e4).astype('<i2')), poses=r5(np.degrees(traj.POSES)), mass=[round(M_ARM, 1), round(M_TOT, 1)])
if __name__ == '__main__':
    s = json.dumps(data(), separators=(',', ':')); h = (ROOT / 'sim/simulator_template.html').read_text().replace('/*DATA*/null', s); (ROOT / 'sim/simulator.html').write_text(h); print('sim/simulator.html', round(len(h) / 1e6, 2), 'MB')
