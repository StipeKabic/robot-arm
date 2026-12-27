"""Machine-element checks on the frozen design: bolts, shafts, belt, bearings, hard stops, brakes, stopping, power, anchors. -> out/mech.json"""
import json, numpy as np
from .design import *; from .dyn import mass_matrix, rne; from .kin import fk_all, fk
from fem.post import wrenches, at, Q, D, A, W, Qp, Dp, Ap
R2R = np.pi / 30; OUT = {}
AS = {4: 8.78, 5: 14.2, 6: 20.1, 8: 36.6, 10: 58.0, 12: 84.3, 16: 157.0}; D2 = {4: 3.545, 5: 4.48, 6: 5.35, 8: 7.188, 10: 9.026, 12: 10.863, 16: 14.701}; D3 = {4: 3.141, 5: 4.019, 6: 4.773, 8: 6.466, 10: 8.160, 12: 9.853, 16: 13.546}
PIT = {4: .7, 5: .8, 6: 1, 8: 1.25, 10: 1.5, 12: 1.75, 16: 2}; RP = {'8.8': 640, '10.9': 940, '12.9': 1100}; HEAD = {4: 7, 5: 8.5, 6: 10, 8: 13, 10: 16, 12: 18, 16: 24}; HOLE = {4: 4.5, 5: 5.5, 6: 6.6, 8: 9, 10: 11, 12: 13.5, 16: 17.5}
def preload(d, g, mu=.12, nu=.9):
    """assembly preload (N) and tightening torque (Nm) at nu*Rp0.2 combined stress, VDI 2230-1 eq. for ISO metric threads"""
    d2, d3, P = D2[d], D3[d], PIT[d]; d0 = (d2 + d3) / 2; F = AS[d] * nu * RP[g] / np.sqrt(1 + 3 * (1.5 * d2 / d0 * (P / np.pi / d2 + 1.155 * mu))**2); T = F * (.16 * P + .58 * d2 * mu + (HEAD[d] + HOLE[d]) / 4 * mu); return F, T * 1e-3
# body-level mapping: bolt group -> (joint that loads it, sense of the bolt plane). Motor and plate screws carry only motor torque and weight.
JG = {'101': 0, '102': 0, '201': 0, '202': 1, '301': 1, '302': 2, '401': 2, '402': 3, '403': 3, '501': 3, '502': 4, '601': 4, '602': 5, '604': 5}
MOTG = {'103': 0, '104': 0, '203': 1, '204': 1, '303': 2, '304': 2, '404': 3, '503': 4, '504': 4, '603': 5}
EMOD = {'EN AW-7075-T651': 71.7e3, 'EN AW-6082-T6': 70e3, 'S355J2': 210e3, '42CrMo4+QT': 210e3}; PG = {'EN AW-7075-T651': 525, 'EN AW-6082-T6': 310, 'S355J2': 490, '42CrMo4+QT': 900}
WASH = {4: 9, 5: 10, 6: 12, 8: 16, 10: 20, 12: 24}; FCAT = {(6, 'RV'): (13180, 15.6), (8, 'RV'): (23960, 37.2), (10, 'RV'): (38080, 73.5)}; TCSG = {'403': 9.0, '502': 9.0, '501': 45.0, '601': 45.0, '602': 4.5, '604': 9.0}
RVG = ('101', '201', '202', '301', '302', '401'); WASHERS = ('401', '301', '403', '602', '102')      # hardened washers ISO 7089 300 HV under the heads
TS2 = [CAT['rv'][SEL[f'J{j}'][0]]['TS2'] for j in (1, 2, 3)] + [CAT['csg'][SEL[f'J{j}'][0]]['r'][SEL[f'J{j}'][1]][3] for j in (4, 5, 6)]
THS = None
def bolts(meta):
    rows = []; ax = {'x': 0, 'y': 1, 'z': 2}; cache = {}
    for b in meta:
        i = b['id']; d = b['d']; n = b['n']; Dp_ = b['pcd']; a = ax[b['ax']]; FM, T = preload(d, b['grade']); aA = 1.4; mu = .15
        if i in RVG: FM, T = FCAT[(d, 'RV')]                       # maker's preload and torque
        elif i in TCSG: FM, T = FM * TCSG[i] / T, TCSG[i]
        if i in JG:
            j = JG[i]; cache.setdefault(j, np.vstack(wrenches(j))); w = at(cache[j], j, b['c']); oth = [k for k in range(3) if k != a]
            Mb = np.hypot(w[:, 3 + oth[0]], w[:, 3 + oth[1]]); Fa = np.abs(w[:, a]); Mt = np.abs(w[:, 3 + a]); Fq = np.hypot(w[:, oth[0]], w[:, oth[1]]); FA = 4 * Mb / (n * Dp_) + Fa / n; FK = (2 * Mt / Dp_ + Fq) / (n * mu)
        else:
            j = MOTG[i]; m = CAT['motor'][SEL[f'J{j+1}'][2]]; g = 9.81 * m['mb'] * (1 + 1.5); FA = np.array([4 * g * m['Lb'] / 2 / (n * Dp_)]); FK = np.array([(2 * m['Mp'] * 1e3 / Dp_ + g) / (n * mu)]); Mt = np.array([m['Mp'] * 1e3])
        lk = b['lk']; As = AS[d]; dW = HEAD[d]; dh = HOLE[d]; Ec = EMOD[b['mat2']]; dS = (.4 * d / (np.pi * d * d / 4) + lk / As + .5 * d / AS[d] + .33 * d / (np.pi * d * d / 4)) / 205e3; DA = dW + .5 * lk; dP = lk / (Ec * np.pi / 4 * ((dW + .3 * lk)**2 - dh**2)); phi = .5 * dP / (dS + dP); FZ = 8e-3 / (dS + dP)
        Fmin = FM / aA - FZ; k = np.argmax(FK + (1 - phi) * FA); SG = Fmin / (FK[k] + (1 - phi) * FA[k]); FAm = FA.max(); sig = phi * FAm / 2 / As; sA = .85 * (150 / d + 45); Ap_ = np.pi / 4 * ((WASH[d] if i in WASHERS else dW)**2 - dh**2); p = (FM + phi * FAm) / Ap_
        S2 = FM * n * mu * Dp_ / 2 / (THS[j] * 1e3) if i in ('101', '102', '201', '202', '301', '302', '401', '402', '403', '501', '502', '601', '602', '604') and i not in ('102',) else None
        if i == '102': S2 = FM * n * mu * Dp_ / 2 / (THS[0] * 1e3)
        rows.append(dict(id=i, desc=b['desc'], n=n, d=d, L=b['L'], grade=b['grade'], pcd=Dp_, FM=FM, T=T, Fmin=Fmin, FA=FAm, FK=FK.max(), phi=phi, SG=SG, sa=sig, sA=sA, p=p, pG=PG[b['mat2']], eng=b['eng'] / d, SG_stop=S2, S_shear=(n * AS[d] * .6 * {'8.8': 800, '10.9': 1000, '12.9': 1200}[b['grade']] * Dp_ / 2 / (THS[j] * 1e3)) if i in JG else None, washer=i in WASHERS))
    return rows
def stopping():
    """Category 1 stop (path-clock ramp of 0.60 s plus one jerk time, as coded in the controller) and category 0 stop (torque off, external brake) per joint, worst inertia and gravity."""
    qs = np.vstack([np.zeros((1, 6)), [[0, 0, 0, np.pi/2, np.pi/2, 0]], [[0, 0, 0, 0, np.pi/2, 0]], np.random.default_rng(1).uniform(Q_MIN, Q_MAX, (300, 6))]); MM = np.array([np.diag(mass_matrix(B, q)) for q in qs]).max(0) + JR; G_ = np.abs(rne(B, qs, 0 * qs, 0 * qs)).max(0); rows = []
    for j in range(6):
        i = RATIO[j]; J = MM[j]; b = CAT['brake'][EXT[j+1][0]] if j + 1 in EXT else None; MK = EXT[j+1][1] if b else CAT['motor'][SEL[f'J{j+1}'][2]]['Mb']; t_react = .030; t_on = (b['t11'] + b['t12']) * 1e-3 if b else .008; k = b['k3000'] if b else .8
        r = {'J1': 2.27, 'J2': 2.27, 'J3': 1.33, 'J4': .34, 'J5': .42, 'J6': .1}[f'J{j+1}']                # m, payload edge from the joint axis
        for frac in (1.0, .66, .33):
            w0 = QD_MAX[j] * frac; t1 = .60 + T_JERK; th1 = w0 * (.020 + t1 / 2)          # path-clock ramp of the controller, identical for all axes
            w, th, t = w0, w0 * (t_react), t_react; dt = 1e-4; g = -G_[j] if j in (1, 2) else 0      # gravity against the brake
            tt = 0
            while w > 0 and tt < 5: Tb = (MK * k * i / 1.0 if tt > t_on else 0) + g; w -= Tb / J * dt; th += max(w, 0) * dt; tt += dt
            rows.append(dict(j=j + 1, frac=frac, w0=w0, t1=t1 + .020, th1=np.degrees(th1), s1=th1 * r, t0=tt + t_react, th0=np.degrees(th), s0=th * r, J=J, E=.5 * J * w0**2, G=G_[j], MK=MK, Tpk=(1.5 * MK * i / ETA[j]) * (J - JR[j]) / J, TS2=TS2[j]))
    return rows, MM, G_
def hardstops(MM, Gm):
    c = []; tube = lambda D, t, s0=150.: 6 * s0 * t**1.5 * D**.5      # Alexander (1960), axisymmetric fold, mean crush force
    for j, (r, D_, t, L, n, gr) in enumerate([(.150, 27, 2.5, 47, 1, 0), (.126, 20, 2.4, 36, 2, 1), (.104, 10, 1.5, 28, 3, 1)]):
        F = n * tube(D_, t); E = .5 * MM[j] * QD_MAX[j]**2; T = F * r; g = Gm[j] if gr else 0; th = E / (T - g); s = th * r * 1e3; c.append(dict(j=j + 1, F=F, T=T, r=r, Tmax=T * 1.07, smax=E / (.93 * T - g) * r * 1e3, TS2=TS2[j], E=E, th=np.degrees(th), stroke=s, avail=.72 * L, tube=f'{n} x {D_}x{t}x{L}'))
    for j, (r, pad) in enumerate([(.060, 12), (.055, 10.5), (.045, 13)], 3):
        # wrist axes: drives stay powered against the pad only until SLP trips; buffer force rises linearly, mean = half of the peak
        E = .5 * MM[j] * QD_MAX[j]**2; s = .55 * pad * 1e-3; F = 2 * E / s; c.append(dict(j=j + 1, F=F, T=F * r, r=r, Tmax=F * r * 1.1**.5, smax=s * 1e3 * 1.1**.5, TS2=TS2[j], E=E, th=np.degrees(s / r), stroke=s * 1e3, avail=pad * .6, tube=f'PUR 90 Shore A, {pad:g} mm'))
    return c
def shafts():
    rows = []
    for j in (0, 1, 2):
        g, i, mot = SEL[f'J{j+1}']; m, z, x = CAT['pinion'][g][i]; df = m * (z - 2.5 + 2 * x); M = CAT['motor'][mot]; Tm = M['Mp']; Tb = 1.5 * EXT[j+1][1]; T = max(Tm, Tb); bore = 3.4 * 2 if df > 12 else 3.4 * 2; tau = 16 * T * 1e3 * df / np.pi / (df**4 - bore**4); Ft = 2e3 * T / (m * z); tau_rms = tau * .35
        key = 2 * Tm * 1e3 / (19 * 2.5 * 28); rows.append(dict(j=j + 1, m=m, z=z, x=x, df=df, T=T, tau=tau, S=.58 * 850 / tau, key=key, Skey=250 / key, Ft=Ft))
    return rows
def power():
    """electrical power of all axes over the reference duty; regeneration, braking resistor and supply"""
    tau = rne(B, Q, D, A) + JR * A; tm = np.where(tau * D >= 0, tau / (RATIO * ETA), tau * ETA / RATIO); wm = D * RATIO; Pm = tm * wm; R = np.array([CAT['motor'][SEL[f'J{j+1}'][2]]['R'] for j in range(6)]); I = tm / KT; Pcu = 1.5 * R * I**2; Pe = (Pm + Pcu).sum(1); T = W.sum()
    pos = np.maximum(Pe, 0); neg = np.minimum(Pe, 0); hold = (Pcu * W[:, None]).sum(0) / T; Irms = np.sqrt((I**2 * W[:, None]).sum(0) / T); i = 0; best = 0; e = 0
    for p, w in zip(neg, W): e = e + p * w if p < 0 else 0; best = min(best, e)
    C = (CAT['drive']['AX8620']['C'] + 135 * 2 + 405 + 135) * 1e-6; Ecap = .5 * C * (750**2 - 565**2)
    return dict(Tcycle=T, Ppk=pos.max(), Pavg=(pos * W).sum() / T, Pregen_pk=neg.min(), Pregen_avg=(neg * W).sum() / T, Eregen_max=best, Ecap=Ecap, Pcu=hold.tolist(), Irms=Irms.tolist(), Ipk=np.abs(I).max(0).tolist(), sumI=float(Irms.sum()), Estop=float(.5 * (QD_MAX**2 @ (JR + 0)) + .5 * QD_MAX @ mass_matrix(B, np.zeros(6)) @ QD_MAX))
def base():
    """wrench on the floor: duty, peak moves, category-0 stop and hard stop; anchor forces (8 anchors, rigid plate, compression edge at 0.9 of the half width)"""
    w = np.vstack(wrenches(0)); w = at(w, 0, (0, 0, 0)); w[:, 3:] /= 1e3; w[:, 2] -= M_PED * G + sum(p[2] for p in P if p[1] == 0) * G; Mt = np.hypot(w[:, 3], w[:, 4]); k = Mt.argmax(); s = dict(M_tilt=Mt.max(), F_h=np.hypot(w[:, 0], w[:, 1]).max(), F_v=np.abs(w[:, 2]).max(), M_z=np.abs(w[:, 5]).max())
    T2 = 1.5 * EXT[2][1] * RATIO[1] / ETA_RV; Me = T2 + 0; Mz = TS2[0]; a = .285; b = .325 * .9
    def N(M, V, el):   # elastic lever: rows at -a (3), 0 (2), +a (3); pivot at +b
        y = np.array([b + a] * 3 + [b] * 2 + [b - a] * 3); return max(0, M * y[0] / (y**2).sum() - 0), y
    s.update(M_stop=max(Mt.max(), T2 + 500), Mz_stop=Mz, N_op=N(1.35 * Mt.max(), 0, 0)[0], N_ult=N(1.35 * max(Mt.max(), T2 + 500), 0, 0)[0], V_ult=1.35 * (Mz / (8 * .345) + s['F_h'] / 8)); return s
def belt():
    m = CAT['motor']['AM8021D']; u, v = utilisation()[4]; r = 28 * 5 / 2 / np.pi / 1e3; Fpk = v['Tmot'] / r; Frms = v['Trms'] / r; F0 = 140.; C = 5100.; RB = 1.0 * F0 * (8 + 15) / 8; n = 1431.; L = (C / RB)**3 * 1e6 / 60 / n; return dict(Fpk=Fpk, Frms=Frms, F0=F0, v=3800 * 5 * 28 / 1000 / 60, RB=RB, L10h=L)
def _d(o): return float(o) if isinstance(o, (np.floating, np.integer)) else o.tolist()
def run():
    global THS; meta = json.load(open(ROOT / 'out/bolts.json')); st, MM, Gm = stopping(); THS = [h['T'] for h in hardstops(MM, Gm)]; OUT['bolts'] = bolts(meta); OUT['stopping'] = st; OUT['Jmax'] = MM.tolist(); OUT['Gmax'] = Gm.tolist(); OUT['hardstops'] = hardstops(MM, Gm); OUT['shafts'] = shafts(); OUT['power'] = power(); OUT['base'] = base(); OUT['belt'] = belt()
    json.dump(OUT, open(ROOT / 'out/mech.json', 'w'), default=_d, indent=0); return OUT
if __name__ == '__main__':
    o = run()
    for b in o['bolts']: print(b['id'], f"{b['n']}xM{b['d']}x{b['L']} {b['grade']}", f"FM {b['FM']/1e3:.1f}kN T {b['T']:.1f}Nm FA {b['FA']:.0f} FK {b['FK']:.0f} SG {b['SG']:.2f} stop {b['SG_stop'] or 0:.2f} sa {b['sa']:.1f}/{b['sA']:.0f} p {b['p']:.0f}/{b['pG']} eng {b['eng']:.1f}d")
    for s in o['stopping']:
        if s['frac'] == 1: print({k: round(float(v), 2) for k, v in s.items()})
    for k in ('hardstops', 'shafts'): [print({a: (round(float(b), 2) if not isinstance(b, str) else b) for a, b in s.items()}) for s in o[k]]
    print(o['power']); print(o['base']); print(o['belt'])
