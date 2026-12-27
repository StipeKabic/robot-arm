"""2D drawing kernel: hidden-line projection of the CAD solids, sections with hatching, dimensions measured on the model, title block."""
import numpy as np, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt, matplotlib.lines, matplotlib.text; from matplotlib.path import Path as MP; from matplotlib.patches import PathPatch
import cadquery as cq
from OCP.HLRBRep import HLRBRep_Algo, HLRBRep_HLRToShape; from OCP.HLRAlgo import HLRAlgo_Projector; from OCP.gp import gp_Ax2, gp_Pnt, gp_Dir; from OCP.BRepLib import BRepLib
plt.rcParams.update({'font.family': 'DejaVu Sans', 'pdf.fonttype': 42, 'hatch.linewidth': .35}); LW, TH = .5, .22
def poly(e, n=None):
    g = e.geomType(); n = n or (2 if g == 'LINE' else 40 if g == 'CIRCLE' else 24); return np.array([p.toTuple() for p in e.positions(np.linspace(0, 1, n))])
def project(shape, n, x, hidden=False):
    ax = gp_Ax2(gp_Pnt(0, 0, 0), gp_Dir(*n), gp_Dir(*x)); h = HLRBRep_Algo(); h.Add(shape.wrapped); h.Projector(HLRAlgo_Projector(ax)); h.Update(); h.Hide(); s = HLRBRep_HLRToShape(h); vis, hid = [], []
    for f, o in ((s.VCompound, vis), (s.OutLineVCompound, vis), (s.HCompound, hid)) if hidden else ((s.VCompound, vis), (s.OutLineVCompound, vis)):
        c = f()
        if c is None or c.IsNull(): continue
        BRepLib.BuildCurves3d_s(c); o += [poly(e)[:, :2] for e in cq.Shape.cast(c).Edges()]
    return vis, hid
def own(f):
    """record the artists a view adds, so the sheet can measure and place the whole group"""
    def g(s, *a, **k):
        ax = s.sh.ax if hasattr(s, 'sh') else a[0].ax; n = len(ax.get_children()); st = {id(c) for c in ax.get_children()}; r = f(s, *a, **k); s.__dict__.setdefault('art', []).extend(c for c in ax.get_children() if id(c) not in st); return r
    return g
_HLR = {}
def project_c(shape, n, x, hidden, key):
    if key not in _HLR: _HLR[key] = project(shape, n, x, hidden)
    return _HLR[key]
class View:
    @own
    def __init__(s, sh, shape, at, n, x, scale, cut=None, title='', hidden=False, hatch='////', ref=None):
        scale = scale * sh.fac; s.sh, s.k = sh, scale; sh.views.append(s); s.title = title; at = sh.place.get(len(sh.views) - 1, at); s.at0 = at; key = (id(shape), tuple(np.round(n, 6)), tuple(np.round(x, 6)), None if cut is None else tuple(np.round(cut, 4)), hidden); n = np.array(n, float); n /= np.linalg.norm(n); x = np.array(x, float); s.X = x / np.linalg.norm(x); s.Y = np.cross(n, s.X); s.n = n; b = shape.BoundingBox(); c = np.array([(b.xmin + b.xmax) / 2, (b.ymin + b.ymax) / 2, (b.zmin + b.zmax) / 2]) if ref is None else np.array(ref, float); s.c = np.array([c @ s.X, c @ s.Y]); s.at = np.array(at, float); f = shape
        if cut is not None:
            p = np.array(cut, float); L = 4000; w = cq.Workplane(cq.Plane(origin=tuple(p), xDir=tuple(s.X), normal=tuple(n))).rect(L, L).extrude(L).val(); f = shape.cut(w)
            for q in f.Faces():
                if q.geomType() == 'PLANE' and abs(abs(np.dot(q.normalAt().toTuple(), n)) - 1) < 1e-6 and abs((np.array(q.Center().toTuple()) - p) @ n) < 1e-4:
                    V, C = [], []
                    for iw, wi in enumerate([q.outerWire()] + q.innerWires()):
                        pt = []
                        for e in wi.Edges(): pt.append(poly(e))
                        if not pt: continue
                        o = [pt[0]]                      # order the edges head to tail
                        rest = pt[1:]
                        while rest:
                            t = o[-1][-1]; d = [min(np.linalg.norm(r[0] - t), np.linalg.norm(r[-1] - t)) for r in rest]; i = int(np.argmin(d)); r = rest.pop(i); o.append(r if np.linalg.norm(r[0] - t) <= np.linalg.norm(r[-1] - t) else r[::-1])
                        w2 = np.array([s.m(a) for a in np.vstack(o)]); ar = np.sum(w2[:, 0] * np.roll(w2[:, 1], -1) - np.roll(w2[:, 0], -1) * w2[:, 1]); w2 = w2[::-1] if (ar > 0) == (iw > 0) else w2; V += [*w2, w2[0]]; C += [MP.MOVETO] + [MP.LINETO] * (len(w2) - 1) + [MP.CLOSEPOLY]
                    if V: sh.ax.add_patch(PathPatch(MP(V, C), fc='#f3f3f3', ec='k', lw=LW * 1.3, hatch=hatch, zorder=2))
        vis, hid = project_c(f, n, s.X, hidden, key)
        for q in hid: q = (q - s.c) * s.k + s.at; sh.ax.plot(q[:, 0], q[:, 1], 'k', lw=TH, ls=(0, (6, 4)), zorder=1)
        for q in vis: q = (q - s.c) * s.k + s.at; sh.ax.plot(q[:, 0], q[:, 1], 'k', lw=LW, solid_capstyle='round', zorder=3)
        a = np.vstack(vis) if vis else np.zeros((1, 2)); a = (a - s.c) * s.k + s.at; s.lo, s.hi = a.min(0), a.max(0)
    def box(s):
        """bounding box of the view with all its dimensions, page mm"""
        r = s.sh.fig.canvas.get_renderer(); inv = s.sh.ax.transData.inverted(); P = []
        for a in s.art:
            if isinstance(a, matplotlib.lines.Line2D): P.append(a.get_xydata())
            elif isinstance(a, matplotlib.text.Annotation): P += [np.array([a.xy]), np.array([a.xyann])]
            elif isinstance(a, matplotlib.text.Text): b = a.get_window_extent(r); P.append(inv.transform([[b.x0, b.y0], [b.x1, b.y1]]))
            elif isinstance(a, PathPatch): P.append(a.get_path().vertices)
        P = np.vstack(P); return P.min(0), P.max(0)
    def m(s, p): p = np.asarray(p, float); return (np.array([p @ s.X, p @ s.Y]) - s.c) * s.k + s.at
    def _arrow(s, a, b): s.sh.ax.annotate('', b, a, arrowprops=dict(arrowstyle='<|-|>', lw=TH * 1.3, shrinkA=0, shrinkB=0, mutation_scale=6, fc='k'), zorder=6)
    @own
    def lin(s, a, b, d, off, pre='', suf='', dec=None, txt=None):
        """dimension measured on the model along page direction d ('h' or 'v'); off: page offset (mm) of the dimension line from the outline"""
        s.dims = getattr(s, 'dims', []) + [(np.asarray(a, float), np.asarray(b, float), s.X if d == 'h' else s.Y)]; A, B = s.m(a), s.m(b); i = 0 if d == 'h' else 1; v = abs(A[i] - B[i]) / s.k; dec = dec if dec is not None else (0 if abs(v - round(v)) < .005 else 1 if abs(v * 10 - round(v * 10)) < .05 else 2); t = txt or f'{pre}{v:.{dec}f}{suf}'; ax = s.sh.ax; k = 1 - i; lv = (s.hi[k] if off > 0 else s.lo[k]) + off
        P, Q = A.copy(), B.copy(); P[k] = Q[k] = lv; e = np.sign(off) * 1.5
        for u, w in ((A, P), (B, Q)): z = w.copy(); z[k] += e; ax.plot([u[0], z[0]], [u[1], z[1]], 'k', lw=TH, zorder=4)
        L = abs(P[i] - Q[i]); mid = (P + Q) / 2
        if L < 9:                                   # narrow: arrows from outside, text beside
            for u, sg in ((P, -1 if P[i] < Q[i] else 1), (Q, 1 if P[i] < Q[i] else -1)): w = u.copy(); w[i] += sg * 5; ax.annotate('', u, w, arrowprops=dict(arrowstyle='-|>', lw=TH * 1.3, shrinkA=0, shrinkB=0, mutation_scale=6, fc='k'), zorder=6)
            hi = P if P[i] > Q[i] else Q; tp = hi.copy(); tp[i] += 6; ax.text(tp[0] + (0 if d == 'h' else -.8), tp[1] + (.8 if d == 'h' else 0), t, fontsize=6.4, ha='left' if d == 'h' else 'right', va='bottom', rotation=0 if d == 'h' else 90, zorder=7)
        else: s._arrow(P, Q); ax.text(mid[0] + (0 if d == 'h' else -.8), mid[1] + (.8 if d == 'h' else 0), t, fontsize=6.4, ha='center' if d == 'h' else 'right', va='bottom' if d == 'h' else 'center', rotation=0 if d == 'h' else 90, zorder=7)
    @own
    def note(s, p, t, dx, dy, ha=None):
        A = s.m(p); B = A + [dx, dy]; ax = s.sh.ax; r = dx >= 0 if ha is None else ha == 'left'; n = max(len(q) for q in t.split('\n')) * 1.32; ax.annotate('', A, B, arrowprops=dict(arrowstyle='-|>', lw=TH * 1.3, shrinkA=0, shrinkB=0, mutation_scale=6, fc='k'), zorder=6); C = B + [n if r else -n, 0]; ax.plot([B[0], C[0]], [B[1], C[1]], 'k', lw=TH * 1.3, zorder=6); ax.text(B[0] + (.6 if r else -.6), B[1] + .7, t, fontsize=6.4, ha='left' if r else 'right', va='bottom', zorder=7, linespacing=1.25)
    @own
    def axis(s, a, b, ext=5): A, B = s.m(a), s.m(b); u = B - A; L = np.linalg.norm(u); u = u / L if L else np.array([1, 0]); A, B = A - u * ext, B + u * ext; s.sh.ax.plot([A[0], B[0]], [A[1], B[1]], 'k', lw=TH, ls=(0, (14, 3, 3, 3)), zorder=5)
    @own
    def cross(s, p, r): p = s.m(p); r = r * s.k + 4; ax = s.sh.ax; ax.plot([p[0] - r, p[0] + r], [p[1]] * 2, 'k', lw=TH, ls=(0, (14, 3, 3, 3)), zorder=5); ax.plot([p[0]] * 2, [p[1] - r, p[1] + r], 'k', lw=TH, ls=(0, (14, 3, 3, 3)), zorder=5)
    @own
    def pcd(s, p, r): t = np.linspace(0, 2 * np.pi, 121); p = s.m(p); s.sh.ax.plot(p[0] + r * s.k * np.cos(t), p[1] + r * s.k * np.sin(t), 'k', lw=TH, ls=(0, (14, 3, 3, 3)), zorder=5)
    @own
    def datum(s, p, l, dx, dy): A = s.m(p); B = A + [dx, dy]; ax = s.sh.ax; ax.annotate('', A, B, arrowprops=dict(arrowstyle='-|>', lw=TH * 1.3, shrinkA=0, shrinkB=0, mutation_scale=7, fc='k'), zorder=6); ax.text(*B, l, fontsize=7.5, ha='center', va='center', bbox=dict(boxstyle='square,pad=.25', fc='w', ec='k', lw=.5), zorder=8)
class Sheet:
    SIZES = {'A3': (420, 297), 'A2': (594, 420), 'A1': (841, 594)}
    def __init__(s, no, name, mat='', mass=None, scale='1:1', notes=(), sheet='1/1', tol='ISO 2768-mK', finish='', rev='A', status='Release for prototype', size='A3', place=None, fac=1.0):
        s.W, s.H = s.SIZES[size]; s.size = size; s.fac = fac; s.views, s.place, s.blocks = [], place or {}, []; W, H = s.W, s.H
        s.fig = plt.figure(figsize=(W / 25.4, H / 25.4)); s.ax = s.fig.add_axes([0, 0, 1, 1]); a = s.ax; a.set_xlim(0, W); a.set_ylim(0, H); a.axis('off'); a.add_patch(plt.Rectangle((10, 10), W - 20, H - 20, fill=False, lw=1.0, zorder=9)); nx, ny = round((W - 20) / 50), round((H - 20) / 46)
        for i in range(nx): u = 10 + (W - 20) / nx * (i + .5); a.text(u, 6, str(i + 1), fontsize=6, ha='center'); a.text(u, H - 8, str(i + 1), fontsize=6, ha='center')
        for i in range(ny): u = 10 + (H - 20) / ny * (i + .5); a.text(6, u, 'ABCDEFGHIJKLM'[ny - 1 - i], fontsize=6, va='center'); a.text(W - 7, u, 'ABCDEFGHIJKLM'[ny - 1 - i], fontsize=6, va='center')
        x, y = W - 190, 10; a.add_patch(plt.Rectangle((x, y), 180, 44, fc='w', ec='k', lw=.8, zorder=9)); T = lambda u, v, t, f=6.2, w='normal': a.text(x + u, y + v, t, fontsize=f, weight=w, va='center', zorder=10)
        for v in (11, 22, 33): a.plot([x, x + 180], [y + v] * 2, 'k', lw=.4, zorder=10)
        for u, v0, v1 in ((60, 0, 22), (120, 0, 22), (150, 0, 11), (120, 22, 33)): a.plot([x + u] * 2, [y + v0, y + v1], 'k', lw=.4, zorder=10)
        T(2, 38.5, 'KR-12/2000 six-axis camera robot', 7.5, 'bold'); T(125, 38.5, no, 10, 'bold'); T(2, 27.5, name, 8.5, 'bold'); T(122, 27.5, f'Material: {mat}' if mat else '', 6.2); T(2, 16.5, f'Mass: {mass:.2f} kg' if mass is not None else 'Mass: see parts list'); T(62, 16.5, f'General tolerances: {tol}', 5.6); T(122, 16.5, f'Status: {status}', 5.6); T(2, 5.5, 'Drawn:            Checked:            Approved:', 5.6); T(62, 5.5, f'Scale {scale}   {size}   mm', 6.2); T(122, 5.5, f'Rev. {rev}', 6.2); T(152, 5.5, f'Sheet {sheet}', 6.2)
        a.add_patch(plt.Circle((x + 114, y + 5.5), 2.6, fill=False, lw=.5, zorder=10)); a.add_patch(plt.Circle((x + 114, y + 5.5), 1.3, fill=False, lw=.5, zorder=10)); a.plot(np.array([x + 103, x + 109, x + 109, x + 103, x + 103]), y + 5.5 + np.array([-1.3, -2.6, 2.6, 1.3, -1.3]), 'k', lw=.5, zorder=10)      # first-angle symbol
        t = a.text(16, 14, '\n'.join(f'{i + 1}. {t}' for i, t in enumerate(notes)), fontsize=6.2, va='bottom', linespacing=1.45, zorder=10); s.no = no
        b = t.get_window_extent(s.fig.canvas.get_renderer()).transformed(a.transData.inverted()); s.blocks = [(x - 3, 0, W, y + 47), (10, 0, b.x1 + 5, b.y1 + 4)]
    def titles(s):
        for v in s.views:
            if v.title: lo, hi = v.box(); s.ax.text((v.lo[0] + v.hi[0]) / 2, hi[1] + 2.5, v.title, ha='center', fontsize=8, weight='bold', zorder=12)
    def pack(s, gap=9):
        """place the view groups without overlap: scan positions top to bottom, left to right, take the first free one. Returns None if one does not fit."""
        occ = list(s.blocks); pos = {}; bx = [v.box() for v in s.views]; bx = [(lo, hi + [0, 7 if v.title else 0]) for v, (lo, hi) in zip(s.views, bx)]; tot = 0
        for i, (v, (lo, hi)) in enumerate(zip(s.views, bx)):
            w, h = hi - lo; best = None
            for y1 in np.arange(s.H - 16, 14 + h, -4):
                for x0 in np.arange(16, s.W - 16 - w, 4):
                    if all(x0 >= b[2] + (0 if j < 2 else gap) or x0 + w <= b[0] - (0 if j < 2 else gap) or y1 - h >= b[3] + (0 if j < 2 else gap) or y1 <= b[1] - (0 if j < 2 else gap) for j, b in enumerate(occ)): best = (x0, y1); break
                if best: break
            if not best: return None
            x0, y1 = best; occ.append((x0, y1 - h, x0 + w, y1)); pos[i] = np.array(v.at0, float) + [x0 - lo[0], y1 - hi[1]]
        nb = len(s.blocks); U = np.array(occ[nb:]); free = lambda dx, dy: all(b[0] + dx >= 15 and b[2] + dx <= s.W - 15 and b[1] + dy >= 14 and all(b[0] + dx >= c[2] or b[2] + dx <= c[0] or b[1] + dy >= c[3] or b[3] + dy <= c[1] for c in occ[:nb]) for b in U); sh = [0., 0.]
        for i in (1, 0):                          # centre the group in the free area: half of the possible shift
            sg = -1 if i else 1; d = 0
            while free(*[(sg * (d + 2) if j == i else sh[j]) for j in (0, 1)]) and d < 400: d += 2
            sh[i] = sg * d / 2
        return {k: v + sh for k, v in pos.items()}
    def view(s, *a, **k): return View(s, *a, **k)
    def table(s, x, y, rows, w, fs=6, h=5):
        """top-left corner at x, y"""
        s.blocks.append((x, y - h * len(rows), x + sum(w), y))
        for i, r in enumerate(rows):
            u = x
            for t, wi in zip(r, w): s.ax.add_patch(plt.Rectangle((u, y - h * (i + 1)), wi, h, fc='#e9e9e9' if i == 0 else 'w', ec='k', lw=.35, zorder=9)); s.ax.text(u + 1, y - h * (i + .5), str(t), fontsize=fs, va='center', zorder=10, weight='bold' if i == 0 else 'normal'); u += wi
    def image(s, im, x, y, w): a = np.asarray(im); h = w * a.shape[0] / a.shape[1]; s.ax.imshow(a, extent=(x, x + w, y, y + h), zorder=1, aspect='auto', interpolation='lanczos'); s.ax.set_xlim(0, s.W); s.ax.set_ylim(0, s.H)
