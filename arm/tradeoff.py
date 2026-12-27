"""Stage 2: spend the remaining mass budget on stiffness. Greedy: best first-mode gain per added kilogram."""
import json
from .select import *; from .stiff import modes, deflect
Q0 = np.zeros(6)
RHS_UA = [(.120, .080, .005), (.140, .080, .005), (.160, .080, .005), (.160, .100, .005), (.160, .100, .006), (.160, .100, .008), (.180, .100, .006), (.160, .120, .006), (.160, .120, .008)]   # EN 755-9 rectangular
TUBE_FA = [(.110, .004), (.120, .004), (.120, .005), (.120, .006), (.130, .005), (.130, .006)]
def f1(sel, geo, st=STRUCT): return modes(parts(sel, geo, st), sel, geo, Q0, extra={})[0][0]          # extra={} selects the beam model; the finite element compliances belong to the final tubes and ignore geo
def upgrade(budget=100.0, st=STRUCT, verbose=True):
    geo = dict(ua_h=.120, ua_w=.080, ua_t=.005, fa_D=.110, fa_t=.004); kmin = [0]*6; sel, _ = select(geo, st, fast=True); m = arm_mass(parts(sel, geo, st)); f = f1(sel, geo, st); hist = [(m, f, 'minimum mass', dict(sel), dict(geo))]
    while True:
        opt = []
        for j in range(6):                                 # next stiffer reducer on joint j
            ks = sorted({gear_k(g, i) for g in CAND[j] for i in gear_ratios(g)}); k0 = gear_k(*sel[f'J{j+1}'][:2]); nx = [k for k in ks if k > k0*1.001][:2]
            for k in nx:
                kk = list(kmin); kk[j] = k; s, _ = select(geo, st, kmin=kk, fast=True); opt.append((s, geo, kk, f'J{j+1} -> {s[f"J{j+1}"][0]}'))
        for dims, keys, lab in [(d, ('ua_h', 'ua_w', 'ua_t'), 'upper arm RHS') for d in RHS_UA] + [(d, ('fa_D', 'fa_t'), 'forearm tube') for d in TUBE_FA]:
                g2 = dict(geo); g2.update(zip(keys, dims))
                if g2 != geo: s, _ = select(g2, st, kmin=kmin, fast=True); opt.append((s, g2, kmin, lab + ' ' + 'x'.join(f'{d*1e3:.0f}' for d in dims)))
        best = None
        for s, g2, kk, lab in opt:
            m2 = arm_mass(parts(s, g2, st)); f2 = f1(s, g2, st)
            if m2 > budget or f2 <= f + .005: continue
            r = (f2 - f)/max(m2 - m, .05)
            if best is None or r > best[0]: best = (r, s, g2, kk, lab, m2, f2)
        if best is None: break
        _, sel, geo, kmin, lab, m, f = best; hist.append((m, f, lab, dict(sel), dict(geo)))
        if verbose: print(f'{m:6.1f} kg  f1={f:5.2f} Hz  {lab}')
    return sel, geo, hist
def search(jerk, **k):
    """the search with another jerk time. The drives were frozen at 0.12 s, the controller now uses T_JERK."""
    from . import select as S, traj
    old = traj.T_JERK; traj.T_JERK = jerk; S.FINE, S.COARSE = S.grids(), S.grids(False)
    try: return upgrade(101.0, **k)
    finally: traj.T_JERK = old; S.FINE, S.COARSE = S.grids(), S.grids(False)
T_FREEZE = .12
if __name__ == '__main__':
    import pickle
    print('jerk time at design freeze', T_FREEZE); a = search(T_FREEZE); print('jerk time of the final controller', T_JERK); b = search(T_JERK); pickle.dump(a, open(ROOT / 'out/stage2_param.pkl', 'wb'))
    json.dump({n: [dict(m=float(h[0]), f=float(h[1]), step=h[2]) for h in x[2]] for n, x in (('freeze', a), ('final', b))}, open(ROOT / 'out/stage2.json', 'w'), indent=0)
