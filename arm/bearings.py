"""Bearings of the arm: output bearings of the six reducers (maker procedures) and the J5 input shaft. -> out/bearings.json

Loads are the joint wrenches of fem.post (reference duty and peak moves), split into axial force, radial force and
tilting moment and moved along the joint axis to the reference point of each maker's formula:
  RV-N   depth b - a behind the output mounting face (Nabtesco p.29/31: M = W1 (l + b - a) + W2 l2)
  CSG    depth R behind the output face, the centre of the cross roller bearing (Harmonic Drive p.16, p.33)
"""
import json, numpy as np
from .design import *
from fem.post import wrenches, Q, D, A, W
BR = CAT['bearing']; R2 = 30 / np.pi
FW_CSG = 1.5          # load factor, top of "normal rotation and loads" (HD table 32.3); the arm has a 6.8 Hz mode
FS_MIN = 2.0          # static safety with vibration or impact (HD table 35.3)
# output face position along the axis (m, zero pose) and the direction from the output face into the unit, from cad/robot.py
Z_, XW_, XF_ = H2, A2 + D4, A2 + D4 + D6
FACE = {0: ((0, 0, Z_ - .150), (0, 0, -1)), 1: ((0, .075, Z_), (0, -1, 0)), 2: ((A2, .067, Z_), (0, 1, 0)),
        3: ((XW_ - .178, 0, Z_), (-1, 0, 0)), 4: ((XW_, .048, Z_), (0, 1, 0)), 5: ((XF_ - .012, 0, Z_), (-1, 0, 0))}

def split(w, j, ref):
    """wrench at the joint point -> (Fa, Fr, Mt, Mk) at ref: axial and radial force N, torque and tilting moment Nm"""
    a = AXES[j]; F = w[:, :3]; M = w[:, 3:] + np.cross(PTS[j] - np.asarray(ref), F)
    Fa = F @ a; Fr = np.linalg.norm(F - np.outer(Fa, a), axis=1); Mt = M @ a; Mk = np.linalg.norm(M - np.outer(Mt, a), axis=1)
    return np.abs(Fa), Fr, np.abs(Mt), Mk

def ref_point(j):
    g = SEL[f'J{j+1}'][0]; face, d = (np.array(v, float) for v in FACE[j])
    depth = (BR['rv'][g]['b'] - BR['rv'][g]['a']) * 1e-3 if g.startswith('RV') else BR['csg'][g]['R'] * 1e-3
    return face + depth * d, depth

def thrust_limit(g, M):
    """allowable thrust (N) at tilting moment M (Nm) from the corners of the Nabtesco diagram; 0 beyond MO1"""
    (m1, w1), (m2, w2) = BR['rv'][g]['P1'], BR['rv'][g]['P2']
    return np.where(M <= m1, w1, np.where(M <= m2, w1 + (w2 - w1) * (M - m1) / (m2 - m1), np.where(M <= CAT['rv'][g]['MO1'], w2, 0.)))

def bnorm(x, wt, B=10 / 3): return ((wt * x**B).sum() / wt.sum()) ** (1 / B)

def output_bearing(j):
    g = SEL[f'J{j+1}'][0]; duty, peak = wrenches(j); ref, depth = ref_point(j)
    d = split(duty, j, ref); p = split(peak, j, ref); r = dict(j=j + 1, gear=g, depth=depth * 1e3)
    Fa, Fr, Mk = (max(d[k].max(), p[k].max()) for k in (0, 1, 3)); r.update(Fa=Fa, Fr=Fr, Mk=Mk, Mk_duty=d[3].max(), Mk_peak=p[3].max())
    if g.startswith('RV'):
        c = CAT['rv'][g]; b = BR['rv'][g]
        r.update(kind='two angular contact ball bearings, integral', MO1=c['MO1'], MO2=c['MO2'], Wr=b['Wr'],
                 u_moment=max(d[3].max() / c['MO1'], p[3].max() / c['MO2']), u_radial=Fr / b['Wr'],
                 u_thrust=max((d[0] / thrust_limit(g, d[3])).max(), (p[0] / thrust_limit(g, np.minimum(p[3] / 2, c['MO1']))).max()))
        # momentary loads (peak moves) are checked against MO2 and, for thrust, against the diagram at half their moment (diagram scales with MO2/MO1 = 2)
    else:
        c = BR['csg'][g]; n = np.abs(D[:, j]) * R2; wt = n * W; nav = wt.sum() / W.sum()
        Frav, Faav, Mav = (bnorm(x, wt) for x in (d[1], d[0], d[3])); e = Frav + 2 * Mav / c['dp']
        x, y = (1., .45) if Faav / e <= 1.5 else (.67, .67); Pc = x * e + y * Faav
        L10 = 1e6 / (60 * nav) * (c['C'] / (FW_CSG * Pc)) ** (10 / 3)
        P0 = np.maximum(d[1] + 2 * d[3] / c['dp'] + .44 * d[0], 0).max(); P0 = max(P0, (p[1] + 2 * p[3] / c['dp'] + .44 * p[0]).max())
        r.update(kind='cross roller bearing, integral', dp=c['dp'] * 1e3, C=c['C'], C0=c['C0'], Mdyn=CAT['csg'][g]['M'], M0=c['M0'],
                 Frav=Frav, Faav=Faav, Mav=Mav, nav=nav, x=x, y=y, Pc=Pc, fw=FW_CSG, L10=L10, P0=P0, fs=c['C0'] / P0,
                 u_life=(LIFE_H / L10) ** .3, u_static=FS_MIN / (c['C0'] / P0), u_moment=d[3].max() / CAT['csg'][g]['M'], u_moment0=Mk / c['M0'],
                 tilt=np.degrees(d[3].max() / (CAT['csg'][g]['KB'] * 60 * 180 / np.pi)) * 60)
    r['u'] = max(v for k, v in r.items() if k.startswith('u_')); return r

def oscillation():
    """smallest and median joint move of the reference duty (deg): moves below 5 deg risk fretting (HD p.34)"""
    from .traj import POSES; dq = np.abs(np.diff(np.vstack([POSES, POSES[:1]]), axis=0)); dq = np.degrees(dq)
    return [dict(j=j + 1, min=float(dq[:, j][dq[:, j] > .01].min()), med=float(np.median(dq[:, j]))) for j in range(6)]

def j5_input():
    """J5 input shaft: two 6001-2RS1 between belt pulley and wave generator. Radial: belt preload and pull, axial: wave generator thrust
    FAX = 2T/D mu tan20 (HD p.39, ratio 80-160, D = size x 0.00254 m, mu = 0.07); CSG-2UH absorbs it internally, here it is put on the shaft bearings as a bound."""
    from .mech import belt
    b = belt(); i = SEL['J5'][1]; T = np.abs(rne(B, Q, D, A)[:, 4]); Dw = 25 * .00254
    Fax = 2 * T / Dw * .07 * np.tan(np.radians(20)); n = np.abs(D[:, 4]) * R2 * i; wt = n * W; Fa_m = bnorm(Fax, wt, 3)
    # deep groove ball bearing: Fa/Fr below e = 0.19 (lowest e of the ISO 281 table) means P = Fr, so the belt life of arm.mech stands
    return dict(Fr=b['RB'], Fax_max=float(Fax.max()), Fax_m=float(Fa_m), ratio=float(Fax.max() / b['RB']), L10=b['L10h'], P_eq_Fr=bool(Fax.max() / b['RB'] < .19))

def run():
    out = dict(output=[output_bearing(j) for j in range(6)], oscillation=oscillation(), j5=j5_input(), fw=FW_CSG, fs_min=FS_MIN)
    json.dump(out, open(ROOT / 'out/bearings.json', 'w'), indent=0, default=lambda o: float(o) if np.ndim(o) == 0 else np.asarray(o).tolist()); return out

if __name__ == '__main__':
    o = run()
    for r in o['output']: print({k: (round(float(v), 3) if not isinstance(v, str) else v) for k, v in r.items()})
    print(o['oscillation']); print(o['j5'])
