"""Small modelling helpers (mm, zero-pose world coordinates) on top of CadQuery."""
import cadquery as cq, math
V = cq.Vector; DIR = {'x': V(1, 0, 0), 'y': V(0, 1, 0), 'z': V(0, 0, 1)}
def P3(ax, c, t):
    """point at coordinate t along ax; c = the two other coordinates in xyz order"""
    a, b = c; return {'x': V(t, a, b), 'y': V(a, t, b), 'z': V(a, b, t)}[ax]
def cyl(ax, c, r, t0, t1, ri=0):
    lo, hi = min(t0, t1), max(t0, t1); s = cq.Solid.makeCylinder(r, hi - lo, P3(ax, c, lo), DIR[ax])
    if ri: s = s.cut(cq.Solid.makeCylinder(ri, hi - lo + 2, P3(ax, c, lo - 1), DIR[ax]))
    return s
def cone(ax, c, r0, r1, t0, t1): return cq.Solid.makeCone(r0, r1, t1 - t0, P3(ax, c, t0), DIR[ax])
def box(x0, x1, y0, y1, z0, z1): return cq.Solid.makeBox(x1 - x0, y1 - y0, z1 - z0, V(x0, y0, z0))
def fbox(x0, x1, y0, y1, z0, z1, r, ax):
    """box with the four edges parallel to ax rounded"""
    w = cq.Workplane(obj=box(x0, x1, y0, y1, z0, z1)); return w.edges('|' + ax.upper()).fillet(r).val()
def pts(ax, c, pcd, angs):
    """points on a pitch circle: angle from the first remaining axis (x or y) towards the second"""
    out = []
    for a in angs:
        u, v = pcd / 2 * math.cos(math.radians(a)), pcd / 2 * math.sin(math.radians(a)); out.append((c[0] + u, c[1] + v))
    return out
def even(n, a0=0): return [a0 + 360 * k / n for k in range(n)]
def holes(ax, P, d, t0, t1): return [cyl(ax, p, d / 2, t0, t1) for p in P]
def fuse(*s):
    s = [x for x in s if x is not None]; r = s[0]
    return r.fuse(*s[1:]).clean() if len(s) > 1 else r
def cut(a, *s):
    f = []
    for x in s: f += x if isinstance(x, (list, tuple)) else [x]
    return a.cut(*f).clean()
def edges_fillet(sol, sel, r):
    try: return cq.Workplane(obj=sol).edges(sel).fillet(r).val()
    except Exception: return sol
def chamfer_all_circ(sol, r=0.5): return sol
HEAD = {4: (7, 4), 5: (8.5, 5), 6: (10, 6), 8: (13, 8), 10: (16, 10), 12: (18, 12), 16: (24, 16)}
def screws(ax, P, d, seat, L, sgn):
    """ISO 4762 screws: heads at `seat`, shank running sgn along ax by L. Returns a compound."""
    dk, k = HEAD[d]; S = []
    for p in P: S.append(cyl(ax, p, dk / 2, seat, seat - sgn * k).fuse(cyl(ax, p, d / 2 * .93, seat, seat + sgn * L)))
    return cq.Compound.makeCompound(S)
