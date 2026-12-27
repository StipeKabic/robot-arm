"""Technical illustrations of the assembly (any pose, part filter, section plane) through tools/raster."""
import subprocess, struct, numpy as np, pickle, os; from PIL import Image; from pathlib import Path; from arm.kin import fk_all
ROOT = Path(__file__).resolve().parent.parent
def colour(p):
    n = p['name']
    if p['no'] == 'KR-001': return (.27, .31, .37)
    if n.startswith('Reducer'): return (.55, .58, .62)
    if n.startswith('Safety brake'): return (.80, .36, .16)
    if n.startswith('Servomotor'): return (.20, .21, .24)
    if 'Crush' in n or 'PUR' in n: return (.93, .66, .16)
    if p['make'] == 'F': return (.42, .43, .46)
    if 'shaft' in n or 'pin' in n: return (.62, .66, .74)
    return {'M': (.83, .85, .88), 'B': (.35, .37, .40)}[p['make']]
def meshes(tol=.25, cache=ROOT / 'out/mesh.pkl'):
    src = max(os.path.getmtime(ROOT / f'cad/{f}.py') for f in ('robot', 'lib'))
    if cache.exists() and os.path.getmtime(cache) > src: return pickle.load(open(cache, 'rb'))
    from cad.robot import PARTS; L = []
    for p in PARTS:
        v, t = p['shape'].tessellate(tol, .2); L.append({**{k: p[k] for k in ('no', 'name', 'body', 'make', 'mat')}, 'v': np.array([x.toTuple() for x in v], np.float32), 't': np.array(t, np.int32)})
    pickle.dump(L, open(cache, 'wb')); return L
def raw(ms, view, up=(0, 0, 1), focus=None, scale=None, size=(1600, 1200), clip=None, ss=3, edge=.85, bg=1.0):
    """ms: list of (v, t, colour, capcolour, vcol or None, noclip)"""
    z = np.array(view, float); z /= np.linalg.norm(z); x = np.cross(up, z); x /= np.linalg.norm(x); y = np.cross(z, x); M = np.array([x, y, z]); A = np.concatenate([m[0] for m in ms]) @ M.T; lo, hi = A.min(0), A.max(0)
    f = np.array(focus, float) if focus is not None else M.T @ ((lo + hi) / 2); sc = scale or max((hi - lo)[1] / 2, (hi - lo)[0] / 2 * size[1] / size[0]) * 1.04
    b = [struct.pack('<3i', size[0], size[1], ss), M.astype('<f4').tobytes(), f.astype('<f4').tobytes(), struct.pack('<fi', sc, clip is not None), np.array(clip if clip is not None else [[0, 0, 0], [0, 0, 1]], '<f4').tobytes(), struct.pack('<ffi', edge, bg, len(ms))]
    for v, t, c, cc, vc, nc in ms: b += [np.array(c, '<f4').tobytes(), np.array(cc, '<f4').tobytes(), struct.pack('<4i', nc, len(v), len(t), vc is not None), np.asarray(v, '<f4').tobytes()] + ([np.asarray(vc, '<f4').tobytes()] if vc is not None else []) + [np.asarray(t, '<i4').tobytes()]
    o = subprocess.run([str(ROOT / 'tools/raster')], input=b''.join(b), capture_output=True, check=True).stdout; return Image.fromarray(np.frombuffer(o, np.uint8).reshape(size[1], size[0], 3)), M, f, sc
def scene(q=np.zeros(6), only=None, hide=(), out=None, explode=None, noclip=(), **k):
    T = fk_all(np.asarray(q, float)); ms = []
    for p in meshes():
        if (only is not None and p['no'] not in only and not any(p['no'].startswith(o) for o in only if o.endswith('*') or o.endswith('-'))) or p['no'] in hide: continue
        v = p['v'].astype(float)
        if p['body'] >= 1: R, t = T[p['body'] - 1]; v = v @ R.T + t * 1e3
        if explode and p['no'] in explode: v = v + np.array(explode[p['no']])
        c = np.array(colour(p)); cc = np.array((.98, .80, .45)) if p['make'] == 'M' else np.minimum(1, c * .5 + .42); ms.append((v, p['t'], c, cc, None, int(p['no'] in noclip)))
    im, M, f, sc = raw(ms, k.pop('view', (1, -1.6, .55)), **k)
    if out: im.save(out)
    return im, M, f, sc
