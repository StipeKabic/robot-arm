"""Complete parametric assembly KR-12/2000. Coordinates: mm, zero pose (arm stretched along +x), world frame."""
import sys, json, math, numpy as np; from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from cad.lib import *; from arm.spec import H2, A2, D4, D6; from arm.sizing import CAT, EXT
Z = H2 * 1e3; XE = A2 * 1e3; XW = XE + D4 * 1e3; XF = XW + D6 * 1e3
SEL = {'J1': ('RV-60N', 145.61, 'AM8041E'), 'J2': ('RV-125N', 145.61, 'AM8044J'), 'J3': ('RV-42N', 164.07, 'AM8041E'), 'J4': ('CSG-25', 100, 'AM8021D'), 'J5': ('CSG-25', 100, 'AM8021D'), 'J6': ('CSG-17', 50, 'AM8021D')}
GEO = dict(ua_h=.160, ua_w=.120, ua_t=.006, fa_D=.130, fa_t=.005)
RHO = {'EN AW-7075-T651': 2.81e-6, 'EN AW-6082-T6': 2.70e-6, 'S355J2': 7.85e-6, '42CrMo4+QT': 7.85e-6, '18CrNiMo7-6': 7.85e-6, '8.8/10.9/12.9': 7.85e-6, 'EN AW-5754': 2.67e-6, 'EN AW-6060-T4': 2.70e-6, 'PUR 90A': 1.2e-6}
ROOT_ = Path(__file__).resolve().parent.parent; PARTS = []; BOLTS = []
def part(no, name, body, shape, mat=None, mass=None, make='M', qty=1, note=''):
    """mat -> density mass; mass -> catalogue mass (kg). make: M made, B bought, F fastener"""
    PARTS.append(dict(no=no, name=name, body=body, shape=shape, mat=mat, mass=mass, make=make, qty=qty, note=note)); return shape
def bolt(id_, desc, body, ax, P, d, seat, L, sgn, grade, le, pcd, mat, eng, mu=.15):
    """fastener group: also the input of the VDI 2230 check. le clamped length, eng thread engagement, mat = nut material"""
    BOLTS.append(dict(id=id_, desc=desc, body=body, d=d, n=len(P), pcd=pcd, L=L, grade=grade, lk=le, nut=mat, eng=eng, mu=mu, ax=ax, P=P))
    part('F-' + id_, f'ISO 4762 M{d}x{L} {grade}, {desc}', body, screws(ax, P, d, seat, L, sgn), '8.8/10.9/12.9', make='F', qty=len(P))
RVD = {k: v.get('dim') for k, v in CAT['rv'].items()}
def rv_env(ax, c, name, yo, sgn):
    """RV-N envelope. yo: output end face, sgn: direction from output face to input side"""
    D = RVD[name]; a = yo; f0 = yo + sgn * D['out']; f1 = f0 + sgn * D['fl']; e = f1 + sgn * D['inp']
    s = fuse(cyl(ax, c, D['Dout'] / 2, a, a + sgn * D['hout']), cyl(ax, c, D['Dcase'] / 2 - .02, a + sgn * D['hout'], e), cyl(ax, c, D['Dfl'] / 2, f0, f1), cyl(ax, c, D['Dcase'] / 2 - 14, e, yo + sgn * D['len']))
    s = cut(s, cyl(ax, c, 17 if D['Dout'] < 150 else 20, a, a + sgn * 6), holes(ax, pts(ax, c, D['pcdc'], even(D['nc'], 90)), D['dc'], f0, f1), holes(ax, rv_out(ax, c, name)[0], int(D['so'][1:]) * .85, a, a + sgn * (14 if D['so'] == 'M10' else 12)))
    s = cut(s, cyl(ax, c, 16, yo + sgn * 5, yo + sgn * (D['len'] + 1)))
    return s, f0, f1, e
def rv_out(ax, c, name):
    """output-flange tapped holes as in the dimension drawings; three identical groups between the crank bores"""
    g = {'RV-125N': [(124, a) for a in (-32, -16, 0, 16, 32)] + [(91, a) for a in (-21.5, 21.5)], 'RV-42N': [(85, a) for a in (-22.5, 0, 22.5)], 'RV-60N': [(104, a) for a in (-32, -16, 16, 32)] + [(76, a) for a in (-21.75, 0, 21.75)]}[name]
    P = [pts(ax, c, d, [90 + a + 120 * k])[0] for k in range(3) for d, a in g]
    return (P + pts(ax, c, 104, [210, 330]) if name == 'RV-60N' else P), g       # RV-60N: the top group has a tooling hole instead of the centre thread
def rv_free(ax, c, name): D = RVD[name]; return D
def motor_env(ax, c, name, face, sgn, rot=0):
    """AM8000 with holding brake; face = mounting face, sgn = direction of the body away from the face"""
    m = CAT['motor'][name]; h = m['sq'] / 2; L = m['Lb']; a, b = sorted((face, face + sgn * L)); u, v = c
    B = {'x': lambda: fbox(a, b, u - h, u + h, v - h, v + h, 6, 'x'), 'y': lambda: fbox(u - h, u + h, a, b, v - h, v + h, 6, 'y'), 'z': lambda: fbox(u - h, u + h, v - h, v + h, a, b, 6, 'z')}[ax]()
    s = fuse(B, cyl(ax, c, m['pil'] / 2 - .01, face, face - sgn * 2.5), cyl(ax, c, m['d'] / 2, face, face - sgn * m['sh']))
    hd = HEAD[6 if m['sq'] > 60 else 5]; fl = 8 if m['sq'] > 60 else 7
    return cut(s, holes(ax, pts(ax, c, m['pcd'], even(4, 45)), m['hole'], face, face + sgn * 9), holes(ax, pts(ax, c, m['pcd'], even(4, 45)), hd[0] + 1.5, face + sgn * fl, face + sgn * (fl + 26)), cyl(ax, c, 3.2, face - sgn * m['sh'], face - sgn * (m['sh'] - 16)))
def brake_env(ax, c, name, wall, sgn):
    b = CAT['brake'][name]; rb = {'BFK458-08': 16, 'BFK458-12': 25}[name]
    return cyl(ax, c, b['da'] / 2, wall, wall + sgn * b['h'], rb)
def pinion(ax, c, name, i, tip, wall, wth, hub_d, boss_d, bstart, mface, sgn, shaft_d=19):
    """one-piece input shaft: pinion - seal/hub seat - motor boss. sgn: from gear to motor"""
    m, z, x = CAT['pinion'][name][i]; da = m * (z + 2 + 2 * x); t2 = tip + sgn * 16
    s = fuse(cyl(ax, c, da / 2, tip, t2), cyl(ax, c, da / 2 - 1.2, t2, wall - sgn * 6), cyl(ax, c, hub_d / 2, wall - sgn * 6, bstart), cyl(ax, c, boss_d / 2, bstart, mface - sgn * 6))
    return cut(s, cyl(ax, c, shaft_d / 2, mface - sgn * 41, mface), cyl(ax, c, 3.4, tip, mface))

# =============================================================== base: J1 =====================================================
O = (0, 0); zo1 = Z - 150                       # J1 output face
gJ1, f0, f1, e1 = rv_env('z', O, 'RV-60N', zo1, -1); part('C-101', 'Reducer J1 Nabtesco RV-60N-145.61', 0, gJ1, mass=CAT['rv']['RV-60N']['m'], make='B')
zw = f1 - 35 - 10; zmf = zw - 56; zp = zmf - 0  # wall lower face, motor face, pedestal plane
MP = 10                                          # motor plate thickness
h = fuse(cyl('z', O, 95, f1 - 20, f1), cyl('z', O, 89, zp + 5, f1 - 19), cyl('z', O, 145, zp + 5, zp + 18), cone('z', O, 104, 88, zp + 18, zp + 34)); h = cut(h, cyl('z', O, 80, f1 - 16.5, f1), cyl('z', O, 74, zw + 10, f1 - 16.5), cyl('z', O, 76, zp - 5, zw), cyl('z', O, 17.5, zw, zw + 10), cyl('z', O, 24, zw + 7, zw + 10))
Pj1c = pts('z', O, 172, even(20, 90)); Pj1f = pts('z', O, 262, even(8, 22.5)); Pj1m = pts('z', O, 112, even(6, 30))
h = cut(h, holes('z', Pj1c, 5, f1 - 16, f1), holes('z', Pj1f, 13.5, zp, zp + 30), holes('z', pts('z', O, 164, even(6, 0)), 5, zp - 5, zp + 20), holes('z', pts('z', O, 90, even(3, 0)), 4.2, zw, zw + 9))
RS1, ZS1 = 150, zo1 - 34                          # J1 stop: tube axis radius and height
h = fuse(h, cq.Workplane('XY', origin=(0, 0, f1 - 40)).polyline([(-90, -22), (-165, -10), (-165, 10), (-90, 22)]).close().extrude(40).val().cut(cyl('z', O, 85, f1 - 41, f1 + 1)), box(-165, -135, -10, 10, f1 - 1, ZS1 + 15))
h = cut(h, cyl('y', (0, zp + 36), 14, -120, -50)) ; h = cut(h, holes('y', [(-RS1, ZS1)], 6.6, -11, 11)); part('KR-101', 'J1 housing', 0, h, 'EN AW-7075-T651')
mp = cyl('z', O, 90, zp - 5, zp - 5 + MP); mp = cut(cyl('z', O, 90, zp - 5, zp + 5), cyl('z', O, 40, zp - 6, zp + 6), holes('z', pts('z', O, 100, even(4, 45)), 5, zp - 5, zp + 5), holes('z', pts('z', O, 164, even(6, 0)), 6.6, zp - 5, zp + 5))
part('KR-102', 'J1 motor plate', 0, mp, 'EN AW-6082-T6'); zmf1 = zp - 5
part('C-111', 'Servomotor J1 AM8041-1E.. with brake', 0, motor_env('z', O, 'AM8041E', zmf1, -1), mass=CAT['motor']['AM8041E']['mb'], make='B')
part('C-121', 'Safety brake J1 INTORQ BFK458-08, 8 Nm', 0, brake_env('z', O, 'BFK458-08', zw, -1), mass=CAT['brake']['BFK458-08']['m'], make='B')
part('KR-103', 'J1 input shaft with pinion m1.25 z13', 0, pinion('z', O, 'RV-60N', 145.61, f1 - 8.7, zw, 10, 20, 30, zw - 23, zmf1, -1), '18CrNiMo7-6')
bolt('101', 'RV-60N case to J1 housing', 0, 'z', Pj1c, 6, f0, 40, -1, '12.9', 25, 172, 'EN AW-7075-T651', 15)
bolt('102', 'J1 housing to pedestal', 0, 'z', Pj1f, 12, zp + 18, 30, -1, '8.8', 13, 262, 'S355J2', 17)
bolt('103', 'J1 motor plate to housing', 0, 'z', pts('z', O, 164, even(6, 0)), 6, zp - 5, 25, 1, '8.8', 10, 164, 'EN AW-7075-T651', 15)
bolt('104', 'J1 motor', 0, 'z', pts('z', O, 100, even(4, 45)), 6, zmf1 - 8, 16, 1, '8.8', 8, 100, 'EN AW-6082-T6', 8)
part('KR-111', 'Crush tube J1, 27x2.5x47', 0, cq.Compound.makeCompound([cyl('y', (-RS1, ZS1), 13.5, 10, 57, 11), cyl('y', (-RS1, ZS1), 13.5, -57, -10, 11)]), 'EN AW-6060-T4', qty=2)
# --- pedestal weldment
zt = zp + 5; Lc = zt - 20 - 30
ped = fuse(fbox(-325, 325, -325, 325, 0, 30, 20, 'z'), cyl('z', O, 136.55, 30, zt - 25, 128.55), cyl('z', O, 150, zt - 25, zt, 93))
for a in range(4):
    r = cq.Workplane('XZ').polyline([(132, 30), (290, 30), (290, 45), (132, 230)]).close().extrude(5, both=True).val().rotate(V(0, 0, 0), V(0, 0, 1), 45 + 90 * a); ped = ped.fuse(r)
Pan = [(-285, -285), (285, -285), (285, 285), (-285, 285), (0, -285), (0, 285), (-285, 0), (285, 0)]
ped = cut(ped.clean(), holes('z', Pan, 22, -1, 31), holes('z', Pj1f, 10.2, zt - 21, zt + 1), fbox(-200, -100, -50, 50, 120, 320, 12, 'x'), cyl('x', (0, 60), 25, -150, -120))
part('KR-001', 'Pedestal weldment', -1, ped, 'S355J2')

# =============================================================== turret: body 1 ===============================================
C2 = (0, Z); yo2 = 75.0
gJ2, a0, a1, e2 = rv_env('y', C2, 'RV-125N', yo2, -1); part('C-102', 'Reducer J2 Nabtesco RV-125N-145.61', 1, gJ2, mass=CAT['rv']['RV-125N']['m'], make='B')
yw = a1 - 41 - 11; ymf = yw - 66                 # gear side -> wall -> brake -> motor plate
t = fuse(cyl('y', C2, 115, a1 - 24, a1), cyl('y', C2, 88, ymf + 10, a1 - 24), cyl('z', O, 88, zo1, zo1 + 16), fbox(-85, 85, ymf + 12, a1, zo1 + 6, Z, 14, 'z'))
t = cut(t, cyl('y', C2, 93, a1 - 17, a1 + 1), cyl('y', C2, 80, yw + 11, a1 - 17), cyl('y', C2, 78, ymf, yw), cyl('y', C2, 20, yw - 1, yw + 12), cyl('y', C2, 26, yw + 4, yw + 12))
t = cut(t, box(-73, 73, -14, 6, zo1 + 18, Z - 97), box(-73, 73, ymf + 24, -26, zo1 + 18, Z - 97))
t = cut(t, box(-90, -60, ymf - 5, a1 + 5, zo1 + 17, zo1 + 30).cut(box(-90, -60, -200, 200, 0, 1))) if False else t
Pj1o, gj1 = rv_out('z', O, 'RV-60N')
t = fuse(t, cyl('z', O, 88, zo1 - 6, zo1 + 16)); t = cut(t, cyl('z', O, 70, zo1 - 7, zo1), holes('z', Pj1o, 9, zo1 - 1, zo1 + 17), cyl('z', O, 17, zo1 - 1, zo1 + 17))
# tool access to the J1 screws through the open front/back of the neck
t = fuse(t, fbox(-85, 85, 16, 27.5, zo1 + 8, Z - 113, 5, 'z'), fbox(-85, 85, ymf + 12, ymf + 36, zo1 + 8, zo1 + 50, 8, 'z')); t = cut(t, box(-60, 120, -14, 6, zo1 + 17, zo1 + 34), box(-60, 120, ymf + 36, -26, zo1 + 17, zo1 + 34), cyl('y', C2, 78, ymf, yw))
Pj2c = pts('y', C2, 204, even(16, 90)); t = cut(t, holes('y', Pj2c, 8.5, a1 - 23, a1 + 1), holes('y', pts('y', C2, 166, even(8, 22.5)), 5, ymf + 5, ymf + 30), holes('y', pts('y', C2, 132, even(3, 90)), 5, yw, yw + 9))
t = cut(t, cyl('x', (yw - 25, Z), 12, 60, 100), holes('z', Pj1o, 14.5, zo1 + 14, zo1 + 27))
lug1 = fuse(cq.Workplane('XY', origin=(0, 0, zo1)).polyline([(70, -34), (168, -22), (168, 22), (70, 34)]).close().extrude(16).val(), box(132, 168, -10, 10, ZS1 - 15, zo1 + 16), cq.Workplane('YZ', origin=(132, 0, 0)).polyline([(-10, ZS1 + 17), (-22, ZS1 + 26), (-22, zo1 + 4), (22, zo1 + 4), (22, ZS1 + 26), (10, ZS1 + 17)]).close().extrude(36).val())      # the finger is 20 mm wide only where it meets the tube, a gusset above the fixed post carries the bending
# J2 and J3 stops: the lug faces are parallel and meet the crush tubes square, STOP_M degrees outside the software limit. Everything that stands still stays below y = 76, the arm sweeps y >= 79.
STOP_M = 2.5
def stop_frame(c, half, r, h, L, mid):
    """tube frames (front centre, axis) and support polygon, plane xz. c: joint axis, half: contact angle of the lug from the support centre line, mid: direction of the support centre line"""
    F, PL = [], []
    for sg in (1, -1):
        a = math.radians(mid + sg * half); d = np.array([math.cos(a), math.sin(a)]); n = sg * np.array([math.sin(a), -math.cos(a)]); F.append((np.array(c) + d * r + n * h, n)); PL.append((np.array(c) + n * (h + L), d))
    return F, PL
def slab(P, y0, y1): return cq.Workplane('XZ', origin=(0, y1, 0)).polyline([tuple(map(float, p)) for p in P]).close().extrude(y1 - y0).val()
def tube(f, n, y, D, t, L): o = cq.Vector(float(f[0]), y, float(f[1])); d = cq.Vector(float(n[0]), 0, float(n[1])); return cq.Solid.makeCylinder(D / 2, L, o, d).cut(cq.Solid.makeCylinder(D / 2 - t, L, o, d))
# J2: the finger sits on the arm centre line, the fixed wedge at the bottom of the turret. A lug on the other side of the hub would have to pass the J1 flange disc.
R2S, H2S, L2S = 126, 15, 36; F2, S2 = stop_frame(C2, 45 - STOP_M, R2S, H2S, L2S, -90); w2 = [S2[0][0] + S2[0][1] * r for r in (114, 141)] + [S2[1][0] + S2[1][1] * r for r in (141, 114)]
wedge = slab([(p[0], max(p[1], zo1 + 10)) for p in w2], 26, 76)
t = fuse(t, lug1.cut(cyl('z', O, 80, zo1 - 80, zo1 + 40)), wedge)
t = cut(t, holes('z', Pj1o, 14.5, zo1 + 14, Z - 114), holes('y', [(-22, Z - 127), (22, Z - 127)], 8.5, 56, 77), box(-70, 70, 77, 90, zo1 - 7, Z - 100), [cyl('y', (f[0] + n[0] * L2S / 2, f[1] + n[1] * L2S / 2), .1, 0, .1) for f, n in F2], [cq.Solid.makeCylinder(11, L2S + 12, cq.Vector(float(f[0] - 12 * n[0]), y, float(f[1] - 12 * n[1])), cq.Vector(float(n[0]), 0, float(n[1]))) for f, n in F2 for y in (45, 66)]); part('KR-201', 'Turret (shoulder housing)', 1, t, 'EN AW-7075-T651')
part('KR-211', 'Crush tube J2, 20x2.4x36', 1, cq.Compound.makeCompound([tube(f, n, y, 20, 2.4, L2S) for f, n in F2 for y in (45, 66)]), 'EN AW-6060-T4', qty=4)
part('KR-204', 'Neck cover', 1, cq.Compound.makeCompound([box(sx * 86 - 1, sx * 86 + 1, ymf + 13, a1 - 1, zo1 + 17, Z - 90) for sx in (1, -1)]), 'EN AW-5754', qty=2)
mp2 = cut(cyl('y', C2, 88, ymf, ymf + 10), cyl('y', C2, 40, ymf - 1, ymf + 11), holes('y', pts('y', C2, 100, even(4, 45)), 5, ymf, ymf + 10), holes('y', pts('y', C2, 166, even(8, 22.5)), 6.6, ymf, ymf + 10))
part('KR-202', 'J2 motor plate', 1, mp2, 'EN AW-6082-T6')
part('C-112', 'Servomotor J2 AM8044-1J.. with brake', 1, motor_env('y', C2, 'AM8044J', ymf, -1), mass=CAT['motor']['AM8044J']['mb'], make='B')
part('C-122', 'Safety brake J2 INTORQ BFK458-12, 18 Nm', 1, brake_env('y', C2, 'BFK458-12', yw, -1), mass=CAT['brake']['BFK458-12']['m'], make='B')
part('KR-203', 'J2 input shaft with pinion m1.5 z13', 1, pinion('y', C2, 'RV-125N', 145.61, a1 - 11.2, yw, 11, 25, 34, yw - 28, ymf, -1), '18CrNiMo7-6')
bolt('201', 'Turret to RV-60N output', 1, 'z', Pj1o, 8, zo1 + 14, 25, -1, '12.9', 14, 93, '42CrMo4+QT', 11)
bolt('202', 'RV-125N case to turret', 1, 'y', Pj2c, 10, a0, 45, -1, '12.9', 25, 204, 'EN AW-7075-T651', 20)
bolt('203', 'J2 motor plate to turret', 1, 'y', pts('y', C2, 166, even(8, 22.5)), 6, ymf, 25, 1, '8.8', 10, 166, 'EN AW-7075-T651', 15)
bolt('204', 'J2 motor', 1, 'y', pts('y', C2, 100, even(4, 45)), 6, ymf - 8, 16, 1, '8.8', 8, 100, 'EN AW-6082-T6', 8)

# =============================================================== upper arm: body 2 ============================================
UH, UW, UT = GEO['ua_h'] * 1e3, GEO['ua_w'] * 1e3, GEO['ua_t'] * 1e3; YT0, YT1 = 79.0, 79.0 + UW; C3 = (XE, Z); yo3 = 67.0
gJ3, b0, b1, e3 = rv_env('y', C3, 'RV-42N', yo3, 1); part('C-103', 'Reducer J3 Nabtesco RV-42N-164.07', 2, gJ3, mass=CAT['rv']['RV-42N']['m'], make='B')
yw3 = b1 + 32 + 10; ymf3 = yw3 + 56 + 0
hs = fuse(cyl('y', C2, 94, yo2, YT1), cyl('y', C2, 88, yo2 - 6.5, yo2))
rhs = fbox(20, XE - 20, YT0, YT1, Z - UH / 2, Z + UH / 2, 10, 'x').cut(fbox(10, XE - 10, YT0 + UT, YT1 - UT, Z - UH / 2 + UT, Z + UH / 2 - UT, 5, 'x'))
he = fuse(cyl('y', C3, 88, YT0, ymf3 - 10))
lug2 = fuse(box(114, 141, 34, 80, Z - H2S, Z + H2S), box(95, 158, YT0 + 1, YT0 + 19, Z - 60, Z + 60), box(-103, -88, 95, 135, Z - 18, Z + 18))      # stop finger, its thick root in the box wall, pad for the service bracket KR-901
F3, S3 = stop_frame(C3, 180 - 150 - STOP_M, 104, 10, 28, 0); w3 = [S3[0][0] + S3[0][1] * r for r in (86, 122)] + [S3[1][0] + S3[1][1] * r for r in (122, 86)]
post3 = fuse(slab([(XE + 78, Z - 32), (XE + 126, Z - 23), (XE + 126, Z + 23), (XE + 78, Z + 32)], 79, 104), slab(w3, 67, 80)).cut(cyl('y', C3, 84, 60, 120))
ua = fuse(hs, rhs, he, lug2, post3); ua = cut(ua, holes('x', [(105, Z), (125, Z)], 8.5, -104, -86))
Pj2o, gj2 = rv_out('y', C2, 'RV-125N'); Pj3c = pts('y', C3, 148, even(16, 90))
ua = cut(ua, cyl('y', C2, 80, yo2 - 7, yo2), cyl('y', C2, 87, yo2 + 16, YT1 - 8), cyl('y', C2, 73, YT1 - 9, YT1 + 1), holes('y', Pj2o, 11, yo2 - 1, yo2 + 17), cyl('y', C2, 22, yo2 - 1, yo2 + 17), holes('y', pts('y', C2, 181, even(8, 22.5)), 3.3, YT1 - 10, YT1 + 1))
ua = cut(ua, cyl('y', C3, 80.5, YT0 - 1, b1), cyl('y', C3, 68, b1, b1 + 15), cyl('y', C3, 62, b1 + 15, yw3 - 10), cyl('y', C3, 17.5, yw3 - 11, yw3 + 1), cyl('y', C3, 24, yw3 - 10, yw3 - 3), cyl('y', C3, 80, yw3, ymf3))
ua = cut(ua, holes('y', Pj3c, 5, b1, b1 + 16), holes('y', pts('y', C3, 168, even(8, 22.5)), 4.2, ymf3 - 25, ymf3), holes('y', pts('y', C3, 90, even(3, 90)), 4.2, yw3 - 9, yw3 + 1), cyl('z', (XE, yw3 + 22), 10, Z - 100, Z - 70))
part('KR-301', 'Upper arm weldment', 2, ua, 'EN AW-6082-T6')
part('KR-311', 'Crush tube J3, 10x1.5x28', 2, cq.Compound.makeCompound([tube(np.array(f) + np.array([-n[1], n[0]]) * sg * u, n, 72.5, 10, 1.5, 28) for (f, n), sg in zip(F3, (1, -1)) for u in (-11, 0, 11)]), 'EN AW-6060-T4', qty=6)
mp3 = cut(cyl('y', C3, 88, ymf3 - 10, ymf3), cyl('y', C3, 40, ymf3 - 11, ymf3 + 1), holes('y', pts('y', C3, 100, even(4, 45)), 5, ymf3 - 10, ymf3), holes('y', pts('y', C3, 168, even(8, 22.5)), 5.5, ymf3 - 10, ymf3))
part('KR-302', 'J3 motor plate', 2, mp3, 'EN AW-6082-T6')
part('KR-304', 'Shoulder hub cover', 2, cut(cyl('y', C2, 94, YT1, YT1 + 2), holes('y', pts('y', C2, 181, even(8, 22.5)), 4.5, YT1 - 1, YT1 + 3)), 'EN AW-5754')
part('C-113', 'Servomotor J3 AM8041-1E.. with brake', 2, motor_env('y', C3, 'AM8041E', ymf3, 1), mass=CAT['motor']['AM8041E']['mb'], make='B')
part('C-123', 'Safety brake J3 INTORQ BFK458-08, 5 Nm', 2, brake_env('y', C3, 'BFK458-08', yw3, 1), mass=CAT['brake']['BFK458-08']['m'], make='B')
part('KR-303', 'J3 input shaft with pinion m1 z13', 2, pinion('y', C3, 'RV-42N', 164.07, b1 + 7.5, yw3, 10, 20, 30, yw3 + 23, ymf3, 1), '18CrNiMo7-6')
bolt('301', 'Upper arm to RV-125N output', 2, 'y', Pj2o, 10, yo2 + 19, 35, -1, '12.9', 19, 114.6, '42CrMo4+QT', 16)
part('KR-305', 'Clamp ring shoulder', 2, cut(cyl('y', C2, 72, yo2 + 16, yo2 + 19), cyl('y', C2, 34, yo2 + 15, yo2 + 20), holes('y', Pj2o, 11, yo2 + 15, yo2 + 20)), '42CrMo4+QT')
bolt('302', 'RV-42N case to upper arm', 2, 'y', Pj3c, 6, b0, 35, 1, '12.9', 20, 148, 'EN AW-6082-T6', 15)
bolt('303', 'J3 motor plate to upper arm', 2, 'y', pts('y', C3, 168, even(8, 22.5)), 5, ymf3, 25, -1, '8.8', 10, 168, 'EN AW-6082-T6', 15)
bolt('304', 'J3 motor', 2, 'y', pts('y', C3, 100, even(4, 45)), 6, ymf3 + 8, 16, -1, '8.8', 8, 100, 'EN AW-6082-T6', 8)

# =============================================================== forearm: body 3 ==============================================
FD, FT = GEO['fa_D'] * 1e3, GEO['fa_t'] * 1e3; CX = (0, Z); xo4 = XW - 178; g25 = CAT['csg']['CSG-25']['dim']
xfl = xo4 - g25['out']                            # front face of the CSG flange = rear face of the carrier
lug3 = cq.Workplane('XZ', origin=(0, 77.5, 0)).polyline([(XE - 60, Z - 22), (XE - 86, Z - 10), (XE - 122, Z - 10), (XE - 122, Z + 10), (XE - 86, Z + 10), (XE - 60, Z + 22)]).close().extrude(41.5).val().cut(cyl('y', C3, 74, yo3, 80))      # root 41.5 mm deep in the hub wall
fa = fuse(lug3, cyl('y', C3, 75, -66, yo3), cyl('y', C3, 66, yo3, yo3 + 5), cyl('x', CX, FD / 2, XE + 20, xfl - 14), cyl('x', CX, 70, xfl - 22, xfl))
fa = cut(fa, cyl('y', C3, 59, yo3, yo3 + 6), cyl('y', C3, 68, -58, yo3 - 16), cyl('y', C3, 54, -67, -57), cyl('x', CX, FD / 2 - FT, XE + 40, xfl - 22), cyl('x', CX, 55, xfl - 23, xfl + 1))
Pj3o, gj3 = rv_out('y', C3, 'RV-42N'); P4r = pts('x', CX, 126, even(12, 15))
fa = cut(fa, holes('y', Pj3o, 11, yo3 - 19, yo3 + 1), cyl('y', C3, 17, yo3 - 19, yo3 + 1), holes('x', P4r, 4.2, xfl - 16, xfl + 1), holes('y', pts('y', C3, 143, even(8, 22.5)), 3.3, -67, -55), cyl('z', (XE + 230, 0), 11, Z + 50, Z + 80))
part('KR-401', 'Forearm weldment', 3, fa, 'EN AW-6082-T6')
part('KR-404', 'Elbow hub cover', 3, cut(cyl('y', C3, 75, -68, -66), holes('y', pts('y', C3, 143, even(8, 22.5)), 4.5, -70, -65)), 'EN AW-5754')
def csg_env(ax, c, name, out, sgn, a0=90):
    """CSG-2UH; out = output face, sgn = direction from output face to the input side"""
    d = {'CSG-25': dict(out=36, fl=10, len=52, Dfl=107, Dcase=86, pcdc=96, nc=10, sc=5, pcdo=42, no=8, so=8), 'CSG-17': dict(out=29, fl=8, len=45, Dfl=79, Dcase=63, pcdc=71, nc=8, sc=4, pcdo=27, no=6, so=5)}[name]
    s = fuse(cyl(ax, c, d['Dcase'] / 2 - .02, out, out + sgn * d['out']), cyl(ax, c, d['Dfl'] / 2, out + sgn * d['out'], out + sgn * (d['out'] + d['fl'])), cyl(ax, c, d['Dcase'] * .38, out + sgn * (d['out'] + d['fl']), out + sgn * (d['out'] + d['fl'] + 3)), cyl(ax, c, 13 if name == 'CSG-25' else 10, out + sgn * 30, out + sgn * d['len']))
    return cut(s, holes(ax, pts(ax, c, d['pcdc'], even(d['nc'], a0)), d['sc'] + .5, out + sgn * d['out'], out + sgn * (d['out'] + d['fl'])), holes(ax, pts(ax, c, d['pcdo'], even(d['no'], 0)), d['so'] * .85, out, out + sgn * d['so'] * 1.4), cyl(ax, c, 6.02 if name == 'CSG-25' else 4.52, out + sgn * 8, out + sgn * (d['len'] + 1))), d
g4, d25 = csg_env('x', CX, 'CSG-25', xo4, -1); part('C-104', 'Reducer J4 Harmonic Drive CSG-25-100-2UH', 3, g4, mass=CAT['csg']['CSG-25']['m'], make='B')
car = cut(cyl('x', CX, 70, xfl, xfl + 12), cyl('x', CX, 43, xfl - 1, xfl + 13), holes('x', P4r, 5.5, xfl, xfl + 12), holes('x', pts('x', CX, 96, even(10, 90)), 4.2, xfl, xfl + 11), cyl('x', (-60, Z), 6, xfl, xfl + 12)); part('KR-402', 'J4 carrier ring', 3, car, 'EN AW-7075-T651')
pin4 = cyl('x', (-60, Z), 6, xfl, xo4 - 4); part('KR-411', 'Stop pin J4', 3, pin4, '42CrMo4+QT')
xr = xfl - 10; ad4 = cut(cyl('x', CX, 53.5, xr - 18, xr), cyl('x', CX, 26, xr - 12, xr + 1), cyl('x', CX, 33.5, xr - 4, xr + 1), cyl('x', CX, 20, xr - 19, xr), holes('x', pts('x', CX, 96, even(10, 90)), 5.5, xr - 18, xr), holes('x', pts('x', CX, 63, even(4, 45)), 4.2, xr - 18, xr)); part('KR-403', 'J4 motor adapter', 3, ad4, 'EN AW-6082-T6')
part('C-114', 'Servomotor J4 AM8021-1D.. with brake', 3, motor_env('x', CX, 'AM8021D', xr - 18, -1), mass=CAT['motor']['AM8021D']['mb'], make='B')
bolt('401', 'Forearm to RV-42N output', 3, 'y', Pj3o, 10, yo3 - 19, 30, 1, '12.9', 19, 85, '42CrMo4+QT', 11)
part('KR-405', 'Clamp ring elbow', 3, cut(cyl('y', C3, 53, yo3 - 19, yo3 - 16), cyl('y', C3, 32, yo3 - 20, yo3 - 15), holes('y', Pj3o, 11, yo3 - 20, yo3 - 15)), '42CrMo4+QT')
bolt('402', 'J4 carrier to forearm', 3, 'x', P4r, 5, xfl + 12, 25, -1, '10.9', 12, 126, 'EN AW-6082-T6', 13)
bolt('403', 'CSG-25 case and motor adapter to carrier (J4)', 3, 'x', pts('x', CX, 96, even(10, 90)), 5, xr - 18, 40, 1, '12.9', 28, 96, 'EN AW-7075-T651', 11)
bolt('404', 'J4 motor', 3, 'x', pts('x', CX, 63, even(4, 45)), 5, xr - 18 - 7, 16, 1, '8.8', 7, 63, 'EN AW-6082-T6', 9)

# =============================================================== wrist body: body 4 ===========================================
C5 = (XW, Z); yo5 = 48.0; ys0, ys1 = 60.0, yo5 + d25['out']   # side wall between ys0 and the CSG flange face (84)
xb = xo4 + 14; xm5 = XW - 117.5
w4 = fuse(cyl('x', CX, 45, xo4, xb), fbox(xo4, xb, -50, ys1, Z - 50, Z + 50, 8, 'x'), cyl('y', C5, 58, ys0, ys1), box(xo4, XW, ys0, ys1, Z - 50, Z + 50), box(xo4, XW - 92, -50, ys1, Z + 38, Z + 45), box(xo4, XW - 92, -50, ys1, Z - 45, Z - 38))
w4 = fuse(w4, box(xo4 - 20, xo4 + 1, 52, 70, Z - 6, Z + 6), cyl('y', (XW - 55, Z), 11, 52, ys0)); w4 = cut(w4, cyl('y', (XW - 55, Z), 6, 50, ys1))
part('KR-511', 'Stop pin J5', 4, cyl('y', (XW - 55, Z), 6, 38, ys0 + 5), '42CrMo4+QT')
part('KR-412', 'PUR stop pad J4', 4, cq.Compound.makeCompound([box(xo4 - 20, xo4 - 6, 54, 66, Z + a, Z + a + 12) for a in (6, -18)]), 'PUR 90A', qty=2)
w4 = cut(w4, cyl('y', C5, 43, ys0 - 1, ys1 + 1), holes('x', pts('x', CX, 42, even(8, 0)), 9, xo4 - 1, xb + 1), cyl('x', CX, 12, xo4 - 1, xb + 1), fbox(xm5 - 31, xm5 + 31, ys0 - 1, ys1 + 1, Z - 31, Z + 31, 6, 'y'), holes('y', pts('y', C5, 96, even(10, 90)), 4.2, ys0, ys1 + 1), holes('y', [(xm5 + sx * 37, Z + sz * 24) for sx in (-1, 1) for sz in (-1, 1)], 4.2, ys0, ys1 + 1))
part('KR-501', 'Wrist body', 4, w4, 'EN AW-7075-T651')
g5, _ = csg_env('y', C5, 'CSG-25', yo5, 1); part('C-105', 'Reducer J5 Harmonic Drive CSG-25-100-2UH', 4, g5, mass=CAT['csg']['CSG-25']['m'], make='B')
yr5 = ys1 + 10; bh = cut(fuse(cyl('y', C5, 53.5, yr5, yr5 + 8), cyl('y', C5, 19, yr5, yr5 + 25)), cyl('y', C5, 33.5, yr5 - 1, yr5 + 4), cyl('y', C5, 15, yr5, yr5 + 6.5), cyl('y', C5, 14, yr5 + 7, yr5 + 23), cyl('y', C5, 11, yr5, yr5 + 26), holes('y', pts('y', C5, 96, even(10, 90)), 5.5, yr5, yr5 + 8)); part('KR-502', 'J5 bearing housing', 4, bh, 'EN AW-7075-T651')
sh5 = fuse(cyl('y', C5, 6, yo5 + 20, yr5 + 44), cyl('y', C5, 7.5, yr5 + 6.2, yr5 + 7)); part('KR-503', 'J5 input shaft', 4, sh5, '42CrMo4+QT')
part('C-131', 'Ball bearing 6001-2RS, J5 input', 4, cq.Compound.makeCompound([cyl('y', C5, 13.98, yr5 + 7, yr5 + 15, 6.02), cyl('y', C5, 13.98, yr5 + 15, yr5 + 23, 6.02)]), mass=.044, make='B', qty=2)
yp = yr5 + 27; pu = lambda c, r: cut(fuse(cyl('y', c, 22.28 - .57, yp, yp + 14), cyl('y', c, 25, yp - 1.5, yp), cyl('y', c, 25, yp + 14, yp + 15.5)), cyl('y', c, r, yp - 2, yp + 17))
part('C-132', 'Timing pulley HTD 5M-28T-9 bore 12', 4, pu(C5, 6), mass=.052, make='B'); part('C-133', 'Timing pulley HTD 5M-28T-9 bore 9', 4, pu((xm5, Z), 4.5), mass=.055, make='B')
R = 22.28 + .6; belt = cq.Workplane('XZ', origin=(0, yp + 12, 0)).center((XW + xm5) / 2, Z).slot2D(XW - xm5 + 2 * R, 2 * R).slot2D(XW - xm5 + 2 * (R - 2.4), 2 * (R - 2.4)).extrude(9).val(); part('C-134', 'Timing belt HTD 375-5M-9', 4, belt, mass=.016, make='B')
ymf5 = yp - 5.5; ap = cut(fuse(fbox(xm5 - 45, xm5 + 45, ys1, ys1 + 6, Z - 34, Z + 34, 6, 'y'), fbox(xm5 - 34, xm5 + 34, ys1, ymf5 + 8, Z - 34, Z + 34, 6, 'y')), fbox(xm5 - 30, xm5 + 30, ys1 - 1, ymf5, Z - 30, Z + 30, 5, 'y'), cyl('y', (xm5, Z), 20, ymf5 - 1, ymf5 + 9), cyl('y', (xm5, Z), 26.5, ymf5 + 3.2, ymf5 + 9), holes('y', pts('y', (xm5, Z), 63, even(4, 45)), 4.2, ymf5 - 1, ymf5 + 9))
for sx in (-1, 1):
    for sz in (-1, 1): ap = ap.cut(fbox(xm5 + sx * 39.5 - 4.7 + sx * 0, xm5 + sx * 39.5 + 4.7, ys1 - 1, ys1 + 7, Z + sz * 24 - 2.7, Z + sz * 24 + 2.7, 2.6, 'y'))
part('KR-504', 'J5 motor bracket (belt tension slots)', 4, ap.clean(), 'EN AW-6082-T6')
part('C-115', 'Servomotor J5 AM8021-1D.. with brake', 4, motor_env('y', (xm5, Z), 'AM8021D', ymf5, -1), mass=CAT['motor']['AM8021D']['mb'], make='B')
ycv = yp + 20; cv = fuse(*[fbox(xm5 - 48, XW + 56, ys1 + 26, ycv, Z - 56, Z + 56, 30, 'y')]); cv = cv.cut(fbox(xm5 - 46, XW + 54, ys1 + 25, ycv - 2, Z - 54, Z + 54, 28, 'y')); part('KR-505', 'Belt cover', 4, cv, 'EN AW-5754')
bolt('501', 'Wrist body to CSG-25 output (J4)', 4, 'x', pts('x', CX, 42, even(8, 0)), 8, xb, 25, -1, '12.9', 14, 42, '42CrMo4+QT', 11)
bolt('502', 'CSG-25 case and bearing housing to wrist body (J5)', 4, 'y', pts('y', C5, 96, even(10, 90)), 5, yr5 + 8, 30, -1, '12.9', 18, 96, 'EN AW-7075-T651', 12)
bolt('503', 'J5 motor bracket', 4, 'y', [(xm5 + sx * 37, Z + sz * 24) for sx in (-1, 1) for sz in (-1, 1)], 5, ys1 + 6, 16, -1, '8.8', 6, 88, 'EN AW-7075-T651', 10)
bolt('504', 'J5 motor', 4, 'y', pts('y', (xm5, Z), 63, even(4, 45)), 5, ymf5 - 7, 14, 1, '8.8', 7, 63, 'EN AW-6082-T6', 7)

# =============================================================== J6 unit: body 5, tool flange: body 6 =========================
xo6 = XF - 12; g6, d17 = csg_env('x', CX, 'CSG-17', xo6, -1, 112.5); xg = xo6 - d17['out']; part('C-106', 'Reducer J6 Harmonic Drive CSG-17-50-2UH', 5, g6, mass=CAT['csg']['CSG-17']['m'], make='B')
h6 = fuse(cyl('y', C5, 44, 32, yo5), box(XW, XW + 60, 33, yo5, Z - 30, Z + 30), box(XW + 52, xg + 12, 33, 56, Z - 36, Z + 36), cyl('x', CX, 52, xg, xg + 12), box(xg, xg + 12, 0, 56, Z - 36, Z + 36), box(XW + 54, xg + 12, -10, yo5, Z + 34, Z + 47), box(XW + 54, xg + 12, -10, yo5, Z - 47, Z - 34))
h6 = fuse(h6, box(XW - 20, xg + 12, -10, yo5 - 4, Z + 30, Z + 37), box(XW - 20, xg + 12, -10, yo5 - 4, Z - 37, Z - 30)); h6 = cut(h6, cyl('x', CX, 31.5, xg - 1, xg + 13), cyl('x', CX, 41, XW + 80, xg), holes('y', pts('y', C5, 42, even(8, 0)), 9, 31, yo5 + 1), holes('y', pts('y', C5, 42, even(8, 0)), 14, 31, 40.5), cyl('y', C5, 12, 31, yo5 + 1), holes('x', pts('x', CX, 71, even(8, 112.5)), 3.3, xg - 1, xg + 11))
h6 = cut(h6, cyl('x', (-44, Z), 4, xg, xg + 13), [box(XW + 23, XW + 39, 34.9, 46.1, Z + a0, Z + a0 + 12.5).cut(cyl('y', C5, 44, 30, 50)) for a0 in (30, -42.5)]); part('KR-611', 'Stop pin J6', 5, cyl('x', (-44, Z), 4, xg, xo6 - 2), '42CrMo4+QT')
part('KR-512', 'PUR stop pad J5', 5, cq.Compound.makeCompound([box(XW + 24, XW + 38, 35, 46, Z + a, Z + a + 10.5).cut(cyl('y', C5, 44, 30, 50)) for a in (30, -40.5)]), 'PUR 90A', qty=2)
part('KR-601', 'J6 housing', 5, h6, 'EN AW-7075-T651')
xr6 = xg - 8; ad6 = cut(cyl('x', CX, 39.5, xr6 - 18, xr6), cyl('x', CX, 21, xr6 - 12, xr6 + 1), cyl('x', CX, 24.6, xr6 - 4, xr6 + 1), cyl('x', CX, 20, xr6 - 19, xr6), holes('x', pts('x', CX, 71, even(8, 112.5)), 4.5, xr6 - 18, xr6), holes('x', pts('x', CX, 63, even(4, 45)), 4.2, xr6 - 18, xr6), holes('x', pts('x', CX, 71, even(8, 112.5)), 8, xr6 - 19, xr6 - 8)); part('KR-602', 'J6 motor adapter', 5, ad6, 'EN AW-6082-T6')
m6 = motor_env('x', CX, 'AM8021D', xr6 - 18, -1).rotate(V(0, 0, Z), V(1, 0, Z), 0); part('C-116', 'Servomotor J6 AM8021-1D.. with brake', 5, m6, mass=CAT['motor']['AM8021D']['mb'], make='B')
bolt('601', 'J6 housing to CSG-25 output (J5)', 5, 'y', pts('y', C5, 42, even(8, 0)), 8, 40.5, 20, 1, '12.9', 7.5, 42, '42CrMo4+QT', 12)
bolt('602', 'CSG-17 case and motor adapter to J6 housing', 5, 'x', pts('x', CX, 71, even(8, 112.5)), 4, xr6 - 8, 25, 1, '12.9', 16, 71, 'EN AW-7075-T651', 9)
bolt('603', 'J6 motor', 5, 'x', pts('x', CX, 63, even(4, 45)), 5, xr6 - 18 - 7, 16, 1, '8.8', 7, 63, 'EN AW-6082-T6', 9)
tf = cut(fuse(cyl('x', CX, 40, xo6, XF), box(xo6, xo6 + 8, 30, 49, Z - 4, Z + 4), box(xo6 - 13, xo6 + 8, 40, 49, Z - 4, Z + 4)), cyl('x', CX, 20, XF - 6, XF + 1), cyl('x', CX, 8, xo6 - 1, XF), holes('x', pts('x', CX, 27, even(6, 0)), 5.5, xo6 - 1, XF), holes('x', pts('x', CX, 63, even(4, 45)), 5, xo6 - 1, XF + 1), cyl('x', pts('x', CX, 63, [0])[0], 3, xo6 - 1, XF + 1)); part('KR-612', 'PUR stop pad J6', 6, cq.Compound.makeCompound([box(xo6 - 13, xo6 - 3, 40, 49, Z + a, Z + a + 13) for a in (4, -17)]), 'PUR 90A', qty=2); part('KR-603', 'Tool flange ISO 9409-1-63-4-M6', 6, tf, '42CrMo4+QT')
bolt('604', 'Tool flange to CSG-17 output (J6)', 6, 'x', pts('x', CX, 27, even(6, 0)), 5, XF - 6, 12, -1, '12.9', 6, 27, '42CrMo4+QT', 6)

# seals, O-rings, grease fill, sealant and paint: allowance per body (kg)
SMALL = {0: .35, 1: .55, 2: .35, 3: .15, 4: .10, 5: .05, 6: 0}
CABLES = {1: (1.0, [0, -50, Z - 100], [100, 100, 200]), 2: (1.6, [XE / 2, 150, Z + 95], [XE, 50, 50]), 3: (1.4, [XE + 350, 0, Z + 90], [600, 50, 50]), 4: (.5, [XW - 100, 0, Z + 60], [100, 100, 50]), 5: (.2, [XW + 50, 0, Z + 50], [100, 50, 50])}
