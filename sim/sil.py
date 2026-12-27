"""Software in the loop: the compiled C++ controller drives the elastic MuJoCo plant through the CiA 402 process image."""
import ctypes as C, numpy as np, mujoco, json, sys; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from arm.design import *; from arm.kin import fk; from sim.model import mjcf, natural
import os, sys; ABL = sys.argv[1:] == ['ablation']; L = C.CDLL(str(ROOT / f'control/build/libkr12{"_j08" if ABL else ""}.dylib')); L.kr_new.restype = C.c_void_p; L.kr_payest.restype = C.c_double
for n in 'kr_free kr_step kr_enable kr_disable kr_stop kr_reset kr_ptp kr_lin kr_mode kr_alarm kr_setpoint kr_payload kr_payest kr_payskip'.split(): getattr(L, n).argtypes = {'kr_step': [C.c_void_p, C.c_void_p, C.c_void_p], 'kr_stop': [C.c_void_p, C.c_int], 'kr_ptp': [C.c_void_p, C.c_void_p, C.c_double, C.c_double], 'kr_lin': [C.c_void_p, C.c_void_p, C.c_void_p] + [C.c_double] * 3, 'kr_setpoint': [C.c_void_p, C.c_void_p], 'kr_payload': [C.c_void_p, C.c_double]}.get(n, [C.c_void_p])
class Tx(C.Structure): _pack_ = 1; _layout_ = 'ms'; _fields_ = [('sw', C.c_uint16), ('pos', C.c_int32), ('vel', C.c_int32), ('tq', C.c_int16), ('fe', C.c_int32), ('err', C.c_uint16)]
class Rx(C.Structure): _pack_ = 1; _layout_ = 'ms'; _fields_ = [('cw', C.c_uint16), ('mode', C.c_int8), ('pos', C.c_int32), ('vel', C.c_int32), ('tq', C.c_int16)]
class In(C.Structure): _fields_ = [('d', Tx * 6), ('sto', C.c_bool), ('ss1', C.c_bool), ('rel', C.c_bool)]
class Out(C.Structure): _fields_ = [('d', Rx * 6), ('brk', C.c_bool)]
assert (L.kr_sizes(0), L.kr_sizes(1), L.kr_sizes(2), L.kr_sizes(3)) == (C.sizeof(In), C.sizeof(Out), 18, 13)
CNT = 2**20 / 2 / np.pi; MPK = np.array([CAT['motor'][SEL[f'J{j+1}'][2]]['Mp'] for j in range(6)]); M0 = np.array([CAT['motor'][SEL[f'J{j+1}'][2]]['M0'] for j in range(6)]); MODES = ['Off', 'Enabling', 'ReleasingBrakes', 'Ready', 'Moving', 'Stopping', 'ClosingBrakes', 'Fault']
BRK = np.array([EXT[j+1][1] if j + 1 in EXT else 0 for j in range(6)]); BRM = np.array([CAT['motor'][SEL[f'J{j+1}'][2]]['Mb'] for j in range(6)])
class Bench:
    """plant step 0.25 ms = drive velocity loop, controller 1 ms. Drive: P position loop, PI velocity loop, torque limit, 0.3 ms torque lag."""
    def __init__(s, q0, payload=True, kscale=None, model_payload=None, wv=None, kv=None):
        s.m = mujoco.MjModel.from_xml_string(mjcf(payload=payload, kscale=kscale or KSC)); s.d = mujoco.MjData(s.m); s.c = L.kr_new(); s.i = In(); s.o = Out(); s.i.sto = True; s.log = []; s.t = 0; s.k = 0; s.integ = np.zeros(6); s.tq = np.zeros(6); s.brake = np.ones(6, bool); s.tbrk = np.ones(6); s.fric0 = s.m.dof_frictionloss.copy(); s.ext_ok = np.ones(6, bool); s.mot_ok = np.ones(6, bool)
        s.d.qpos[0::2] = q0; e = -rne(B if payload else B0, q0, np.zeros(6), np.zeros(6))[0] / s.m.jnt_stiffness[1::2]; s.d.qpos[1::2] = e; s.d.qpos[0::2] = q0; mujoco.mj_forward(s.m, s.d); s.sw = [0x40] * 6; s.rel = 0; s.sp = np.zeros(24); s.off_time = None
        Jl = np.array([60, 60, 14, 1., 1., .15]); s.kv = np.array([14, 14, 16, 22, 22, 24.]) if kv is None else kv; s.wv = np.array([85, 85, 95, 140, 140, 160.]) if wv is None else wv; s.Kp = s.wv * (JR + .35 * Jl); s.Ki = s.Kp * s.wv / 6
        if model_payload is not None: L.kr_payload(s.c, model_payload)
        s.pt = q0.copy(); s.vt = np.zeros(6); s.ps = q0.copy(); s.ft = np.zeros(6)
    def q(s): return s.d.qpos[0::2].copy()
    def link(s): return (s.d.qpos[0::2] + s.d.qpos[1::2]).copy()
    def step(s):
        for j in range(6):
            st = s.sw[j]; cw = s.o.d[j].cw & 0x8F
            if st == 0x40 and cw & 7 == 6: st = 0x21
            elif st == 0x21: st = 0x23 if cw & 0xF == 7 else st if cw & 2 else 0x40
            elif st == 0x23: st = 0x27 if cw == 0xF else st if cw & 2 else 0x40
            elif st == 0x27: st = 0x23 if cw & 0xF == 7 else st if cw & 2 else 0x40
            if s.i.sto and st == 0x27: st = 0x40
            s.sw[j] = st; s.i.d[j].sw = st; s.i.d[j].tq = int(np.clip(round(s.tq[j] / M0[j] * 1000), -32000, 32000)); s.i.d[j].pos = int(round(s.d.qpos[2*j] * RATIO[j] * CNT))
        L.kr_step(s.c, C.byref(s.i), C.byref(s.o)); L.kr_setpoint(s.c, s.sp.ctypes.data); s.rel = s.rel + 1 if s.o.brk and not s.i.sto else 0; s.i.rel = s.rel > 60; s.brake[:] = s.rel <= 40          # release lag of the brakes 40 ms, feedback at 60 ms
        p1 = np.array([s.o.d[j].pos for j in range(6)]) / RATIO / CNT; v1 = np.array([s.o.d[j].vel for j in range(6)]) / RATIO / CNT; f1 = np.array([s.o.d[j].tq for j in range(6)]) / 1000 * M0; on = np.array([x == 0x27 for x in s.sw]); p0 = s.pt; v0 = s.vt
        for k in range(4):
            a = (k + 1) / 4; pr = p0 + a * (p1 - p0); vr = v0 + a * (v1 - v0); x = s.d.qpos[0::2]; v = s.d.qvel[0::2]; e = s.kv * (pr - x) + vr - v; s.integ = np.where(on, np.clip(s.integ + s.Ki * e * .00025, -600, 600), 0); T = (s.Kp * e + s.integ); tm = f1 + T / RATIO; tm = np.where(on, np.clip(tm, -MPK, MPK), 0); s.tq += (tm - s.tq) * (.00025 / (.0003 + .00025))
            power = np.where(s.tq * v >= 0, ETA, 1 / ETA); s.d.ctrl[:] = np.where(np.abs(v) < .002, s.tq * RATIO, s.tq * RATIO * power)          # reducer efficiency by direction of power flow
            # brakes as friction on the rotor side: external brake closes 31..53 ms after the request, the motor brake 100 ms later
            s.tbrk = np.where(s.brake, s.tbrk + .00025, 0); s.m.dof_frictionloss[0::2] = s.fric0[0::2] + (np.where((s.tbrk > .035) & s.ext_ok, BRK * np.where(np.abs(v) > .3, .76, 1), 0) + np.where((s.tbrk > np.where(BRK > 0, .15, .02)) & s.mot_ok, BRM, 0)) * RATIO; mujoco.mj_step(s.m, s.d)
        s.pt, s.vt = p1, v1; s.t += 1e-3; s.k += 1
        if s.k % 2 == 0: s.log.append(np.r_[s.t, s.sp[:6], s.sp[6:12], s.q(), s.link(), s.tq, L.kr_mode(s.c)])
    def run(s, T=None, until=None, tmax=20):
        n = 0
        while (T is not None and n < T * 1000) or (T is None and L.kr_mode(s.c) != until and n < tmax * 1000): s.step(); n += 1
        return n / 1000
    def start(s): s.i.sto = False; s.run(.01); L.kr_enable(s.c); s.run(until=3); s.run(.3)
    def ptp(s, q, v=1., a=1.): q = np.asarray(q, float); return L.kr_ptp(s.c, q.ctypes.data, v, a)
    def lin(s, p, R, v, w, a): p = np.ascontiguousarray(p, float); R = np.ascontiguousarray(R, float); return L.kr_lin(s.c, p.ctypes.data, R.ctypes.data, v, w, a)
    def arr(s): return np.array(s.log)
def tcp(q): return fk(q)[1]
def calib():
    """stiffness scale that reproduces the first mode of the full elastic model in the stretched pose"""
    from arm.stiff import modes; f1 = modes(P, SEL, GEO, np.zeros(6))[0][0]; lo, hi = .1, 1.5
    for _ in range(30): m = (lo + hi) / 2; lo, hi = (m, hi) if natural(m)[0] < f1 else (lo, m)
    return m, f1
KSC, F1 = calib()
if __name__ == '__main__':
    R = dict(kscale=KSC, f1=F1); D = np.pi / 180; np.set_printoptions(precision=3, suppress=True); print('stiffness scale', round(KSC, 3), 'f1', round(F1, 2)); out = {}
    b = Bench(traj.POSES[0]); b.start(); rows = []
    for k in range(1, 13):          # 1. reference duty
        tgt = traj.POSES[k % 12]; e = b.ptp(tgt); n0 = len(b.log); T = b.run(until=3); n1 = len(b.log); b.run(.9); a = b.arr(); g = tcp(a[n0:, 1:7]); l = tcp(a[n0:, 19:25]); st = tcp(b.link()); dev = np.linalg.norm(l[n1 - n0:] - l[-1], axis=1); ts = (np.nonzero(dev > .1e-3)[0].max() + 1) * .002 if (dev > .1e-3).any() else 0; ts5 = (np.nonzero(dev > .5e-3)[0].max() + 1) * .002 if (dev > .5e-3).any() else 0
        rows.append(dict(k=k, plan=e, T=T, track=float(np.abs(a[n0:n1, 13:19] - a[n0:n1, 1:7]).max() * 1e3), tau=(np.abs(a[n0:n1, 25:31]).max(0) / MPK).tolist(), res=float(dev[:50].max() * 1e3), t01=float(ts), t05=float(ts5), end=float(np.abs(b.q() - tgt).max() * 1e6)))
        print(k, {x: (round(y, 3) if isinstance(y, float) else y) for x, y in rows[-1].items() if x != 'tau'}, np.array(rows[-1]['tau']), MODES[L.kr_mode(b.c)], L.kr_alarm(b.c))
    if ABL: json.dump(rows, open(ROOT / 'out/sil_abl.json', 'w')); sys.exit()          # the same duty with a jerk time of 0.08 s
    R['duty'] = rows; out['duty'] = b.arr()
    q0 = np.array([0, 60, -95, 0, -55, 0]) * D; b = Bench(q0); b.start(); R0, p0 = fk(b.sp[:6].copy()); lin = []          # 2. straight lines
    for v in (.25, .5, 1.0, 1.5):
        for tgt in (p0 + [0, .5, 0], p0 + [0, -.5, 0], p0):
            n0 = len(b.log); s0 = tcp(b.sp[:6].copy()); e = b.lin(tgt, R0, v, 1., 2.5); b.run(until=3); n1 = len(b.log); b.run(.6); a = b.arr()[n0:n1]; l = tcp(a[:, 19:25]); g = b.link(); d = (tgt - s0) / np.linalg.norm(tgt - s0); sag = tcp(b.arr()[max(n0 - 1, 0), 19:25]) - s0; x = l - s0 - sag; pe = np.linalg.norm(x - np.outer(x @ d, d), axis=1); lin.append(dict(v=v, plan=e, vmax=float(np.linalg.norm(np.diff(tcp(a[:, 1:7]), axis=0), axis=1).max() / .002) if len(a) > 2 else 0, path=float(pe.max() * 1e3) if len(a) else 0))
        print('LIN', lin[-3:])
    R['lin'] = lin; stops = []
    for j, qs, amp in ((0, [-70, 0, 0, 0, 0, 0], 140), (1, [0, 155, 0, 0, 0, 0], -150), (2, [0, 60, 40, 0, 0, 0], -150)):          # 3. stops at full speed: category 1 and 0
        for cat in (1, 0):
            q = np.array(qs) * D; b = Bench(q); b.start(); t = q.copy(); t[j] += amp * D; e = b.ptp(t); n = 0
            while abs(b.sp[6 + j]) < .985 * min(QD_MAX[j], 9) and n < 3000: b.step(); n += 1
            x0 = b.link()[j]; v0 = b.sp[6 + j]; p0 = tcp(b.link()); t0 = b.t
            if cat: b.i.ss1 = True
            else: b.i.sto = True
            n = 0
            while (np.abs(b.d.qvel[2*j]) > .01 or n < 100) and n < 3000: b.step(); n += 1
            ts = b.t - t0; x1 = b.link()[j]; b.run(1.0); stops.append(dict(j=j + 1, cat=cat, plan=e, v=float(v0), t=ts, deg=float(abs(x1 - x0) / D), drop=float((b.link()[j] - x1) / D), s=float(np.linalg.norm(tcp(b.link()) - p0)), mode=MODES[L.kr_mode(b.c)])); out[f'stop{j+1}{cat}'] = b.arr(); print('STOP', stops[-1])
    R['stops'] = stops; hold = []
    for nm, ext, mot in (('both brakes', 1, 1), ('external brake failed', 0, 1), ('motor brake failed', 1, 0)):          # 4. holding with one failed brake, stretched arm
        b = Bench(np.zeros(6)); b.ext_ok[:3] = bool(ext); b.mot_ok[:3] = bool(mot); b.run(3.0); hold.append(dict(case=nm, drop_mm=float((tcp(b.link()) - tcp(b.arr()[0, 19:25]))[2] * 1e3), speed=float(np.abs(b.d.qvel[0::2]).max()))); print('HOLD', hold[-1])
    R['hold'] = hold; rob = []
    for nm, kw in (('payload in model 12 kg (true)', {}), ('payload in model 6 kg', dict(model_payload=6.)), ('payload in model 0 kg', dict(model_payload=0.)), ('stiffness -20 %', dict(kscale=KSC * .8))):
        b = Bench(traj.POSES[0], **kw); b.start(); est = L.kr_payest(b.c); ref = b.ptp(traj.POSES[1]) == 7; L.kr_payskip(b.c); tr = 0; rs = 0          # refused by the payload check? then go on without it to see what would happen
        if not ref: b = Bench(traj.POSES[0], **kw); b.start()

        for k in range(1, 5): e = b.ptp(traj.POSES[k]); n0 = len(b.log); b.run(until=3); n1 = len(b.log); b.run(.9); a = b.arr(); l = tcp(a[n0:, 19:25]); tr = max(tr, np.abs(a[n0:n1, 13:19] - a[n0:n1, 1:7]).max() * 1e3); rs = max(rs, np.linalg.norm(l[n1 - n0:] - l[-1], axis=1)[:50].max() * 1e3)
        rob.append(dict(case=nm, est=float(est), refused=bool(ref), track=float(tr), res=float(rs), alarm=L.kr_alarm(b.c))); print('ROBUST', rob[-1])
    R['robust'] = rob; json.dump(R, open(ROOT / 'out/sil.json', 'w'), indent=0); np.savez_compressed(ROOT / 'out/sil.npz', **out)
