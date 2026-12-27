"""Parametric mass model used for the discrete selection. Replaced by CAD-derived properties for verification."""
import numpy as np
from .spec import *; from .dyn import merge
from .sizing import CAT, gear_m, ext_m
AL, ST = 2700.0, 7850.0
Y2, Y3, YT = 0.075, 0.067, 0.150      # J2 output face, J3 output face, upper-arm tube centre plane
def cyl(m, r, h, ax, ri=0.0):
    a = m * (3 * (r*r + ri*ri) + h*h) / 12; c = m * (r*r + ri*ri) / 2; d = [a, a, a]; d[ax] = c; return np.diag(d)
def box(m, x, y, z): return m / 12 * np.diag([y*y + z*z, x*x + z*z, x*x + y*y])
# structural parts: masses are updated from CAD by the closing loop (see arm/design.py)
STRUCT = dict(j1_housing=5.0, turret=9.5, ua_hub_s=3.4, ua_hub_e=3.0, fa_hub=2.4, fa_ring=1.2, wrist_body=2.8, j5_drive=1.0, j6_housing=1.2, tool_flange=0.30)

def parts(sel, geo, st=STRUCT):
    """sel: {'J1':(gear,i,motor),...}; geo: tube sizes in m. -> list of (name, body, m, com, I)"""
    M = CAT['motor']; g = {k: gear_m(v[0]) for k, v in sel.items()}; m = {k: M[v[2]]['mb'] for k, v in sel.items()}; L = {k: M[v[2]]['Lb'] * 1e-3 for k, v in sel.items()}
    z = H2; xE, xW = A2, A2 + D4; P = []
    add = lambda n, b, mm, c, I: P.append((n, b, mm, np.array(c, float), I))
    # J1 fixed side
    add('J1 housing', 0, st['j1_housing'], [0, 0, 0.94], cyl(st['j1_housing'], .11, .06, 2, .08)); add('J1 gear', 0, g['J1'], [0, 0, 0.97], cyl(g['J1'], .09, .07, 2)); add('J1 motor', 0, m['J1'], [0, 0, .89 - L['J1']/2], cyl(m['J1'], .045, L['J1'], 2)); add('J1 brake', 0, ext_m(1), [0, 0, .90], cyl(ext_m(1), .05, .043, 2))
    # body 1: turret, J2 gear, J2 motor
    add('turret', 1, st['turret'], [0, .0, z - .10], box(st['turret'], .24, .12, .28)); add('J2 gear', 1, g['J2'], [0, Y2 - .04, z], cyl(g['J2'], .10, .08, 1)); add('J2 motor', 1, m['J2'], [0, -.097 - L['J2']/2, z], cyl(m['J2'], .052, L['J2'], 1)); add('J2 brake', 1, ext_m(2), [0, -.062, z], cyl(ext_m(2), .06, .048, 1)); add('cables 1', 1, 1.0, [0, -.05, z - .1], box(1, .1, .1, .2))
    # body 2: upper arm, J3 gear, J3 motor
    h, wd, t = geo['ua_h'], geo['ua_w'], geo['ua_t']; YT = .079 + wd/2; Lt = A2 - .16; mt = AL * (h*wd - (h-2*t)*(wd-2*t)) * Lt
    add('UA hub S', 2, st['ua_hub_s'], [.01, .135, z], cyl(st['ua_hub_s'], .10, .12, 1, .08)); add('UA tube', 2, mt, [A2/2, YT, z], box(mt, Lt, wd*1.2, h*1.2)); add('UA hub E', 2, st['ua_hub_e'], [xE - .01, .135, z], cyl(st['ua_hub_e'], .09, .12, 1, .07))
    add('J3 gear', 2, g['J3'], [xE, .100, z], cyl(g['J3'], .07, .065, 1)); add('J3 motor', 2, m['J3'], [xE, .213 + L['J3']/2, z], cyl(m['J3'], .05, L['J3'], 1)); add('J3 brake', 2, ext_m(3), [xE, .178, z], cyl(ext_m(3), .05, .043, 1)); add('cables 2', 2, 1.6, [A2/2, .16, z + .1], box(1.6, A2, .05, .05))
    # body 3: forearm, J4 gear, J4 motor.  J4 output face at xW-0.178
    r, t = geo['fa_D']/2, geo['fa_t']; xo = xW - .178; Lt = xo - .057 - (xE + .085); mt = AL * np.pi * (r*r - (r-t)**2) * Lt
    add('FA hub', 3, st['fa_hub'], [xE + .01, .01, z], cyl(st['fa_hub'], .075, .12, 1, .055)); add('FA tube', 3, mt, [xE + .085 + Lt/2, 0, z], cyl(mt, r, Lt, 0, r-t)); add('FA ring', 3, st['fa_ring'], [xo - .06, 0, z], cyl(st['fa_ring'], .065, .05, 0, .05))
    add('J4 gear', 3, g['J4'], [xo - .031, 0, z], cyl(g['J4'], .058, .055, 0)); add('J4 motor', 3, m['J4'], [xo - .075 - L['J4']/2, 0, z], cyl(m['J4'], .038, L['J4'], 0)); add('cables 3', 3, 1.4, [xE + .35, 0, z + .09], box(1.4, .6, .05, .05))
    # body 4: wrist body, J5 gear, belt drive, J5 motor
    add('wrist body', 4, st['wrist_body'], [xW - .09, .055, z], box(st['wrist_body'], .20, .08, .12)); add('J5 gear', 4, g['J5'], [xW, .075, z], cyl(g['J5'], .045, .05, 1)); add('J5 drive', 4, st['j5_drive'], [xW - .06, .12, z], box(st['j5_drive'], .19, .04, .08)); add('J5 motor', 4, m['J5'], [xW - .125, .095 - L['J5']/2, z], cyl(m['J5'], .03, L['J5'], 1)); add('cables 4', 4, .5, [xW - .1, .0, z + .06], box(.5, .1, .1, .05))
    # body 5: J6 housing, gear, motor
    xf = xW + D6
    add('J6 housing', 5, st['j6_housing'], [xW + .05, .02, z], box(st['j6_housing'], .14, .09, .09)); add('J6 gear', 5, g['J6'], [xf - .035, 0, z], cyl(g['J6'], .04, .04, 0)); add('J6 motor', 5, m['J6'], [xf - .068 - L['J6']/2, 0, z], cyl(m['J6'], .03, L['J6'], 0)); add('cables 5', 5, .2, [xW + .05, 0, z + .05], box(.2, .1, .05, .05))
    add('tool flange', 6, st['tool_flange'], [xf - .006, 0, z], cyl(st['tool_flange'], .04, .012, 0))
    return P

def bodies(P, payload=True):
    B = []
    for b in range(1, 7):
        L = [(m, c, I) for n, k, m, c, I in P if k == b]
        if b == 6 and payload: L.append((PAY['m'], P_FL + PAY['com'], PAY['I']))
        B.append(merge(L))
    return B
def arm_mass(P): return sum(p[2] for p in P)
