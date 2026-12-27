"""All figures of the thesis from the result files. python thesis/figures.py [name ...]"""
import sys, json, pickle, numpy as np; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt; from matplotlib.colors import LinearSegmentedColormap, BoundaryNorm; from matplotlib.cm import ScalarMappable
from arm.design import *; from arm.kin import fk_all, fk, jac; from cad.render import scene, raw, meshes
FIG = ROOT / 'thesis/fig'; FIG.mkdir(exist_ok=True); C = ['#257de0', '#f47230', '#00b894', '#f2a600', '#ee7fac', '#008a17']; INK, SUB, GRID = '#191919', '#666666', '#e6e6e6'; D = np.pi / 180; J_ = lambda n: json.load(open(ROOT / f'out/{n}.json'))
plt.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['Helvetica Neue', 'Helvetica', 'Arial'], 'font.size': 8.5, 'axes.edgecolor': '#bdbdbd', 'axes.linewidth': .6, 'axes.labelcolor': SUB, 'axes.titlesize': 9, 'axes.titlecolor': INK, 'axes.titlelocation': 'left', 'xtick.color': SUB, 'ytick.color': SUB, 'xtick.labelsize': 8, 'ytick.labelsize': 8, 'axes.grid': True, 'grid.color': GRID, 'grid.linewidth': .6, 'axes.axisbelow': True, 'axes.spines.top': False, 'axes.spines.right': False, 'lines.linewidth': 1.5, 'lines.solid_capstyle': 'round', 'legend.frameon': False, 'legend.fontsize': 8, 'pdf.fonttype': 42, 'xtick.major.size': 0, 'ytick.major.size': 0})
SEQ = LinearSegmentedColormap.from_list('seq', ['#e8f1fc', '#a9cdf5', '#5fa3ec', '#257de0', '#155aa8', '#0b3566'])
def save(f, n): f.savefig(FIG / f'{n}.pdf', bbox_inches='tight', pad_inches=.03); plt.close(f); print(n)
def ref(ax, y, t, x=None, va='bottom', **k): ax.axhline(y, color=SUB, lw=1.1, ls=(0, (5, 3))); ax.annotate(t, (1 if x is None else x, y), xycoords=('axes fraction', 'data'), ha='right', va=va, fontsize=7.5, color=SUB, xytext=(0, 2 if va == 'bottom' else -2), textcoords='offset points')
def show(im, n, w=6.2, tags=(), M=None, f=None, sc=None, crop=True):
    """image with leader-line labels; tags: (point mm, text, dx, dy) with offsets in fractions of the image height"""
    W, H = im.size; fig = plt.figure(figsize=(w, w * H / W)); ax = fig.add_axes([0, 0, 1, 1]); ax.imshow(im, interpolation='lanczos'); ax.axis('off'); ppm = H / (2 * sc) if sc else 1
    for p, t, dx, dy in tags: d = M @ (np.array(p, float) - f); u = np.array([W / 2 + d[0] * ppm, H / 2 - d[1] * ppm]); ax.annotate(t, u, u + np.array([dx, -dy]) * H, fontsize=7.6, color=INK, ha='center', va='center', arrowprops=dict(arrowstyle='-', lw=.6, color=INK, shrinkB=0), bbox=dict(boxstyle='round,pad=.18', fc='white', ec='none', alpha=.88))
    fig.savefig(FIG / f'{n}.pdf', dpi=330); plt.close(fig); print(n)
Z = H2 * 1e3; XE_ = A2 * 1e3; XW_ = (A2 + D4) * 1e3; XF_ = REQ['reach'] * 1e3
def hero(): im, M, f, sc = scene(np.array([-20, 62, -88, 0, -50, 0]) * D, view=(1, -1.7, .42), size=(2400, 2300)); show(im, 'hero', 4.9)
def zero():
    im, M, f, sc = scene(view=(0, -1, 0), size=(3000, 1750)); W, H = im.size; fig = plt.figure(figsize=(6.3, 6.3 * H / W)); ax = fig.add_axes([0, 0, 1, 1]); ax.imshow(im); ax.axis('off'); k = H / (2 * sc); P_ = lambda x, z: (W / 2 + (M @ (np.array([x, 0, z]) - f))[0] * k, H / 2 - (M @ (np.array([x, 0, z]) - f))[1] * k)
    def dim(a, b, t, off=0, rot=0): A_, B_ = P_(*a), P_(*b); ax.annotate('', A_, B_, arrowprops=dict(arrowstyle='<->', lw=.7, color=INK, shrinkA=0, shrinkB=0)); ax.text((A_[0] + B_[0]) / 2 - (30 if rot else 0), (A_[1] + B_[1]) / 2 - (0 if rot else 14), t, ha='center' if not rot else 'right', va='bottom' if not rot else 'center', rotation=rot, fontsize=7.8)
    dim((0, Z + 270), (XE_, Z + 270), '940'); dim((XE_, Z + 270), (XW_, Z + 270), '908'); dim((XW_, Z + 270), (XF_, Z + 270), '150'); dim((0, Z + 390), (XF_, Z + 390), 'reach 1998'); dim((-420, 0), (-420, Z), '1202', rot=90)
    for x in (0, XE_, XW_, XF_): a, b = P_(x, Z + 120), P_(x, Z + 420); ax.plot([a[0], b[0]], [a[1], b[1]], color=SUB, lw=.5)
    a, b = P_(-440, 0), P_(700, 0); ax.plot([a[0], b[0]], [a[1], b[1]], color=INK, lw=.8); a, b = P_(-440, Z), P_(-150, Z); ax.plot([a[0], b[0]], [a[1], b[1]], color=SUB, lw=.5); ax.set_xlim(P_(-560, 0)[0], P_(XF_ + 90, 0)[0]); ax.set_ylim(P_(0, -40)[1], P_(0, Z + 480)[1]); fig.savefig(FIG / 'zero.pdf', dpi=330, bbox_inches='tight', pad_inches=.02); plt.close(fig); print('zero')
def joints():
    from cad.robot import PARTS; b1 = [p['no'] for p in PARTS if p['body'] in (0, 1)] + ['KR-001']
    im, M, f, sc = scene(view=(0, -1, 0), clip=((0, 0, 0), (0, -1, 0)), only=b1, focus=(20, 0, 960), scale=262, size=(2500, 1700)); show(im, 'sec_j1', 5.6, [((60, 0, 1030), 'reducer RV-60N', .33, .12), ((92, 0, 970), 'housing KR-101', .36, -.03), ((40, 0, 935), 'safety brake', .36, -.10), ((0, 0, 830), 'servomotor AM8041', .37, -.06), ((-132, 0, 810), 'pedestal KR-001', -.18, -.08), ((-150, 0, 1018), 'fixed stop post', -.12, .16), ((150, 0, 1030), 'stop finger on the turret', .22, .02), ((-60, 0, 1066), 'turret KR-201', -.24, .16)], M, f, sc)
    up = [p['no'] for p in PARTS if p['body'] >= 1]
    im, M, f, sc = scene(view=(0, 0, 1), up=(0, 1, 0), clip=((0, 0, Z), (0, 0, 1)), only=up, focus=(60, -30, Z), scale=265, size=(2600, 1800)); show(im, 'sec_j2', 5.6, [((0, -240, Z), 'servomotor AM8044', .33, -.02), ((40, -75, Z), 'safety brake', .40, -.02), ((55, 40, Z), 'reducer RV-125N', .42, 0), ((85, -20, Z), 'turret KR-201', .36, .01), ((8, -15, Z), 'input shaft with pinion', -.36, -.06), ((-60, 80, Z), 'shoulder hub', -.28, .16), ((0, 93, Z), 'clamp ring', .10, .20), ((300, 86, Z), 'upper arm box', .0, .09)], M, f, sc)
    im, M, f, sc = scene(view=(0, 0, 1), up=(0, 1, 0), clip=((0, 0, Z), (0, 0, 1)), only=up, focus=(XE_ + 60, 150, Z), scale=265, size=(2600, 1800)); show(im, 'sec_j3', 5.6, [((XE_, 300, Z), 'servomotor AM8041', .34, .06), ((XE_ + 40, 180, Z), 'safety brake', .36, .06), ((XE_ + 40, 95, Z), 'reducer RV-42N', .40, .02), ((XE_ + 60, 20, Z), 'forearm hub', .30, -.10), ((XE_ - 84, 110, Z), 'upper arm hub', -.26, -.12), ((XE_ + 104, 72, Z), 'stop tubes', .28, -.04)], M, f, sc)
    im, M, f, sc = scene(view=(0, 0, 1), up=(0, 1, 0), clip=((0, 0, Z), (0, 0, 1)), only=up, focus=(XW_ - 95, 30, Z), scale=190, size=(3000, 1500)); show(im, 'sec_wrist', 6.2, [((XW_ - 330, 0, Z), 'J4 servomotor', -.10, -.26), ((XW_ - 205, 30, Z), 'CSG-25, J4', -.16, .34), ((XW_ - 100, 75, Z), 'wrist body KR-501', -.10, .30), ((XW_ - 122, 15, Z), 'J5 servomotor', -.02, -.36), ((XW_, 70, Z), 'CSG-25, J5', .26, .30), ((XW_ + 25, 0, Z), 'J6 servomotor', .06, -.32), ((XF_ - 40, 10, Z), 'CSG-17, J6', .10, .34), ((XF_ - 4, 25, Z), 'tool flange', .16, .14)], M, f, sc)
def stopfig():
    q = np.array([0, -47, 0, 0, 0, 0]) * D; im, M, f, sc = scene(q, view=(0, 1, .02), only=['KR-101', 'KR-201', 'KR-301', 'KR-211', 'KR-111', 'C-101', 'KR-001'], clip=((0, 76, 0), (0, -1, 0)) if False else None, focus=(30, 60, Z - 90), scale=190, size=(1700, 1500)); show(im, 'stop_outer', 3.0)
    im, M, f, sc = scene(q, view=(0, 1, 0), only=['KR-201', 'KR-301', 'KR-211'], clip=((0, 60, 0), (0, 1, 0)), focus=(10, 60, Z - 60), scale=190, size=(1700, 1500)); show(im, 'stop_cut', 3.0, [((-70, 60, Z - 100), 'tube', .16, -.16), ((90, 60, Z - 92), 'finger', -.10, -.22), ((0, 60, Z - 128), 'wedge', .06, -.18)], M, f, sc)
def capsules():
    z = np.load(ROOT / 'out/capsules.npz'); q = np.array([25, 60, -95, 30, -55, 0]) * D; T = [(np.eye(3), np.zeros(3))] + fk_all(q); ms = []; u, v = np.meshgrid(np.linspace(0, 2 * np.pi, 17)[:-1], np.linspace(0, np.pi, 9)); pal = {-1: (.6, .63, .68), 0: (.75, .78, .82), 1: (.15, .49, .88), 2: (.96, .45, .19), 3: (0, .72, .58), 4: (.95, .65, 0), 5: (.93, .5, .67), 6: (0, .54, .09)}
    for b, a, e, r in zip(z['body'], z['a'], z['b'], z['r']):
        R, t = T[max(b, 0)] if b >= 1 else T[0]; a, e = R @ a + t, R @ e + t; d = e - a; L = np.linalg.norm(d); w = d / L if L > 1e-9 else np.array([0, 0, 1.]); x = np.cross(w, [1, 0, 0] if abs(w[0]) < .9 else [0, 1, 0]); x /= np.linalg.norm(x); y = np.cross(w, x); P_ = []
        for th in np.linspace(0, np.pi, 10): P_.append((a if th > np.pi / 2 else e) + r * np.cos(th) * w + r * np.sin(th) * (np.cos(u[0])[:, None] * x + np.sin(u[0])[:, None] * y))
        V_ = np.vstack(P_) * 1e3; n = 16; F = [[i * n + k, (i + 1) * n + k, (i + 1) * n + (k + 1) % n] for i in range(9) for k in range(n)] + [[i * n + k, (i + 1) * n + (k + 1) % n, i * n + (k + 1) % n] for i in range(9) for k in range(n)]; c = np.array(pal[int(b)]); ms.append((V_, np.array(F, np.int32), c, c, None, 0))
    im, M, f, sc = raw(ms, (1, -1.7, .42), size=(1500, 1500), edge=.25); show(im, 'capsules', 3.0)
    im, M, f, sc = scene(q, view=(1, -1.7, .42), size=(1500, 1500), focus=f, scale=sc); show(im, 'capsules_ref', 3.0)
def fem():
    from fem.post import wrenches, at, envelope; views = {'KR-001': (1, -1.4, .7), 'KR-101': (1, -1.4, .9), 'KR-201': (1, 1.3, .5), 'KR-301': (.25, -1, .55), 'KR-401': (.3, 1, .55), 'KR-501': (-.6, -1, .6), 'KR-601': (-.9, -1, .6)}; nm = {'KR-001': 'Pedestal', 'KR-101': 'J1 housing', 'KR-201': 'Turret', 'KR-301': 'Upper arm', 'KR-401': 'Forearm', 'KR-501': 'Wrist body', 'KR-601': 'J6 housing'}
    lev = np.array([0, 2.5, 5, 10, 15, 20, 30, 45]); cm = LinearSegmentedColormap.from_list('f', ['#eef2f6', '#bcd6f4', '#7fb3ee', '#3f8be2', '#1d63b5', '#0b3566', '#f47230'], N=7); no = BoundaryNorm(lev, 7); fig, ax = plt.subplots(3, 3, figsize=(6.3, 6.1)); ax = ax.ravel()
    for a in ax: a.axis('off'); a.grid(False)
    for a, (k, v) in zip(ax, views.items()):
        r = pickle.load(open(ROOT / f'out/fem_{k}.pkl', 'rb')); j = r['joint']; w = np.vstack([at(x, j, r['ref']) for x in wrenches(j)]); mx = envelope(r, w)[0]; bf = r['bf'].T if r['bf'].shape[0] == 3 else r['bf']; P_ = r['p'].T; c_ = P_.mean(0); vc = cm(no(mx))[:, :3]; tri = bf.astype(np.int32); f3 = {tuple(sorted(x)): i for i, x in enumerate(tri[:, :3].tolist())}
        for e in r['t'].T[:, :4].tolist():          # turn every surface triangle outwards, away from the fourth corner of its element
            for o in range(4):
                i = f3.get(tuple(sorted(e[:o] + e[o + 1:])))
                if i is not None: a_, b_, c3 = P_[tri[i, 0]], P_[tri[i, 1]], P_[tri[i, 2]]; tri[i] = tri[i][[0, 2, 1]] if np.cross(b_ - a_, c3 - a_) @ (P_[e[o]] - a_) > 0 else tri[i]
        im, *_ = raw([(P_, tri, np.ones(3), np.ones(3), vc.astype('f4'), 0)], v, size=(1000, 860), edge=.12); a.imshow(im); a.set_title(f'{k} {nm[k]}\nlargest value {mx.max():.0f} MPa', fontsize=8, loc='center')
    cb = fig.colorbar(ScalarMappable(no, cm), cax=fig.add_axes([.42, .16, .48, .018]), orientation='horizontal', spacing='uniform'); cb.outline.set_visible(False); cb.ax.tick_params(labelsize=7.5); cb.set_label('largest von Mises stress over the duty and the peak moves (MPa)', fontsize=8); fig.subplots_adjust(0, 0, 1, .95, .02, .16); fig.savefig(FIG / 'fem.pdf', dpi=330, bbox_inches='tight', pad_inches=.03); plt.close(fig); print('fem')
def duty():
    from arm.traj import POSES, ptp; t0 = 0; T_, Q_, V_ = [], [], []
    for a, b in zip(POSES, np.roll(POSES, -1, 0)): t, q, qd, _ = ptp(a, b); T_ += [t + t0, [t0 + t[-1] + .9]]; Q_ += [q, b[None]]; V_ += [qd, 0 * b[None]]; t0 += t[-1] + .9
    T_, Q_, V_ = np.concatenate(T_), np.vstack(Q_), np.vstack(V_); fig, ax = plt.subplots(6, 2, figsize=(6.3, 6.6), sharex=True)
    for j in range(6):
        a = ax[j, 0]; a.plot(T_, Q_[:, j] / D, color=C[0]); a.set_ylim(-240, 240); a.set_yticks([-180, 0, 180]); a.set_title(f'J{j+1} position (°)', fontsize=8); a = ax[j, 1]; a.plot(T_, 100 * V_[:, j] / QD_MAX[j], color=C[1]); a.set_ylim(-115, 115); a.set_yticks([-100, 0, 100]); a.set_title(f'J{j+1} speed (% of rated)', fontsize=8)
    [a.set_xlabel('time (s)') for a in ax[-1]]; fig.tight_layout(h_pad=.5); save(fig, 'duty')
def torque():
    from arm.select import FINE; from arm.dyn import rne; (Q, D_, A, W), (Qp, Dp, Ap), _ = FINE; tau = rne(B, Q, D_, A) + JR * A; t = np.cumsum(W); fig, ax = plt.subplots(3, 2, figsize=(6.3, 5.0), sharex=True); st = rne(B, Q, 0 * Q, 0 * Q)
    lim = [CAT['rv'][SEL[f'J{j}'][0]]['TS1'] for j in (1, 2, 3)] + [CAT['csg'][SEL[f'J{j}'][0]]['r'][SEL[f'J{j}'][1]][2] for j in (4, 5, 6)]; pk = np.maximum(np.abs(rne(B, Qp, Dp, Ap) + JR * Ap).max(0), np.abs(tau).max(0))
    for j, a in enumerate(ax.ravel()):
        a.plot(t, tau[:, j], color=C[0], lw=1.1, label='total'); a.plot(t, st[:, j], color=C[1], lw=1.1, label='gravity only'); a.set_ylim(-1.15 * pk[j], 1.35 * pk[j]); ref(a, pk[j], f'peak of all load cases {pk[j]:.0f} Nm'); a.set_title(f'J{j+1} (Nm), reducer limit {lim[j]:.0f} Nm', fontsize=8.5)
    ax[0, 0].legend(ncol=2, loc='lower right', fontsize=7.5, borderpad=0); [a.set_xlabel('time (s)') for a in ax[-1]]; fig.tight_layout(h_pad=.8); save(fig, 'torque')
def candidates():
    from arm.select import CAND, FRAME, loads, assembles, worst; from arm.sizing import check, gear_ratios, gear_m, rotor; (Q, D_, A, W), (Qp, Dp, Ap), _ = FINE; fig, ax = plt.subplots(1, 3, figsize=(6.3, 2.7), sharey=True)
    for a, j in zip(ax, (0, 1, 2)):
        L = loads(B, j); X = []
        for g in CAND[j]:
            for i in gear_ratios(g):
                for m in CAT['motor']:
                    if CAT['motor'][m]['sq'] != FRAME[j] or not assembles(g, i, j): continue
                    J = rotor(g, i, m, j + 1); u, _ = check(g, i, m, L['td'] + J * A[:, j], D_[:, j], W, L['tp'] + J * Ap[:, j], Dp[:, j], L['tst'], L['Mb'], L['Mbpk'], QD_MAX[j], joint=j + 1); X.append((gear_m(g) + CAT['motor'][m]['mb'], min(worst(u)[0], 3), (g, i, m) == SEL[f'J{j+1}']))
        X = np.array(X, float); ok = X[:, 1] <= .93; a.scatter(X[~ok, 0], X[~ok, 1], s=16, color='#b5b5b5', lw=0, label='rejected'); a.scatter(X[ok, 0], X[ok, 1], s=22, color=C[0], lw=0, label='feasible'); s = X[:, 2] > 0; a.scatter(X[s, 0], X[s, 1], s=46, color=C[1], ec='white', lw=1.2, zorder=5, label='chosen'); a.set_ylim(.3, 3.05); a.axhline(.93, color=SUB, lw=1.1, ls=(0, (5, 3))); a.set_title(f'J{j+1}: {ok.sum()} of {len(X)} feasible', fontsize=8.5); a.set_xlabel('reducer and motor (kg)')
    ax[0].set_ylabel('largest utilisation, cut at 3'); ax[0].annotate('limit 0.93', (.02, .80), xycoords=('axes fraction', 'data'), xytext=(0, -9), textcoords='offset points', fontsize=7.5, color=SUB); h, l = ax[0].get_legend_handles_labels(); fig.legend(h, l, loc='upper center', ncol=3, bbox_to_anchor=(.5, 1.07)); fig.tight_layout(w_pad=.6); save(fig, 'candidates')
def stage2():
    h = pickle.load(open(ROOT / 'out/stage2_param.pkl', 'rb'))[2]; m = [x[0] for x in h]; f = [float(x[1]) for x in h]; fig, a = plt.subplots(figsize=(5.6, 3.1)); a.step(m, f, where='post', color=C[0]); a.scatter(m, f, s=30, color=C[0], ec='white', lw=1.2, zorder=4)
    ax_ = a; tx = {0: (4, -13, 'left'), 1: (12, -14, 'left'), 2: (-8, 12, 'right'), 3: (-8, 5, 'right'), 4: (-8, 12, 'right'), 5: (10, -14, 'left'), 6: (-8, 6, 'right'), 7: (-2, 9, 'center')}
    for k, (x, y, l) in enumerate(zip(m, f, [q[2] for q in h])): dx, dy, ha = tx.get(k, (8, -10, 'left')); a.annotate(l.replace('RHS', 'box').replace('minimum mass', 'smallest feasible mass').replace('->', 'to'), (x, y), xytext=(dx, dy), textcoords='offset points', fontsize=7.3, color=INK, ha=ha)
    a.set_xlabel('arm mass in the parametric model (kg)'); a.set_ylabel('first natural frequency (Hz)'); a.set_xlim(min(m) - 1.2, max(m) + 1.6); a.set_ylim(min(f) - .4, max(f) + .5); save(fig, 'stage2')
def modeshapes():
    from arm import stiff; fig, ax = plt.subplots(1, 3, figsize=(6.3, 2.5), gridspec_kw=dict(width_ratios=[1, 1, 1.15])); f, V, X = stiff.modes(P, SEL, GEO, np.zeros(6)); X = np.array(X)
    for k, (a, (i, j, t)) in enumerate(zip(ax[:2], ((0, 1, 'seen from above'), (0, 2, 'seen from the side')))):
        u = V[:, k].reshape(9, 6)[:, :3]; u = u / np.abs(u).max() * .28; a.plot(np.r_[0, X[:, i]], np.r_[0 if j == 1 else 0, X[:, j]], color='#b5b5b5', lw=1.2, marker='o', ms=3); a.plot(np.r_[0, X[:, i] + u[:, i]], np.r_[0, X[:, j] + u[:, j]], color=C[0], marker='o', ms=4, mec='white', mew=.6); a.set_title(f'Mode {k+1}: {f[k]:.2f} Hz\n{t}', fontsize=8.5); a.set_xlabel('x (m)'); a.set_ylabel(('y' if j == 1 else 'z') + ' (m)'); a.set_aspect('equal', 'datalim')
    from arm.energy import shares; _, E = shares(np.zeros(6)); g = {'Upper arm': ['KR-301'], 'Forearm': ['KR-401'], 'Turret, J1 housing': ['KR-201', 'KR-101'], 'Pedestal': ['KR-001'], 'Wrist parts': ['KR-501', 'KR-601'], 'Reducers J1 to J3': [f'J{j}{x}' for j in (1, 2, 3) for x in 'tb'], 'Reducers J4 to J6': [f'J{j}{x}' for j in (4, 5, 6) for x in 'tb']}; y = np.arange(len(g)); a = ax[2]
    for m, dy in ((0, -.19), (1, .19)): v = [100 * sum(E[k][m] for k in ks if k in E) for ks in g.values()]; a.barh(y + dy, v, .34, color=C[m], label=f'mode {m+1}'); [a.text(q + 1, yy, f'{q:.0f}', va='center', fontsize=7, color=INK) for q, yy in zip(v, y + dy)]
    a.set_yticks(y, list(g)); a.invert_yaxis(); a.grid(axis='y', visible=False); a.set_title('Share of the strain energy (%)', fontsize=8.5); a.legend(loc='center right', fontsize=7.5, bbox_to_anchor=(1.0, .42)); a.set_xlim(0, 60); fig.tight_layout(w_pad=.7); save(fig, 'modes')
def jerk():
    f = np.linspace(.2, 26, 700); Tj = T_JERK; r = lambda f, T: np.abs(np.sinc(f * T)); from arm import stiff; fs = stiff.modes(P, SEL, GEO, np.zeros(6))[0]; fig, a = plt.subplots(figsize=(5.4, 2.6)); a.plot(f, 100 * r(f, Tj), color=C[0]); a.plot(f, 100 * r(f, .08), color=C[1]); a.annotate('jerk phase 0.08 s', (8.6, 100 * r(8.6, .08)), xytext=(6, 2), textcoords='offset points', fontsize=7.8); a.annotate('jerk phase\n0.15 s, used', (4.7, 100 * r(4.7, Tj)), xytext=(.5, 14), textcoords='data', fontsize=7.8, arrowprops=dict(arrowstyle='-', lw=.6, color=INK))
    for k in range(2): a.axvline(fs[k], color=SUB, lw=1.1, ls=(0, (5, 3))); a.annotate(f'{fs[k]:.2f} Hz', (fs[k], 101), xytext=(-3 if k == 0 else 3, 0), textcoords='offset points', ha='right' if k == 0 else 'left', fontsize=7.5, color=SUB, va='top')
    a.set_ylim(0, 102); a.set_xlim(0, 26); a.set_xlabel('natural frequency (Hz)'); a.set_ylabel('excitation left (% of a step)'); save(fig, 'jerk')
def fatigue():
    from fem.post import at, wrenches; from fem.fatigue import rainflow, damage; n = LIFE_H * 3600 / FINE[0][3].sum(); fig, ax = plt.subplots(1, 2, figsize=(6.3, 2.7), sharey=True)
    for a, part, xs, wx, x0, wo in ((ax[0], 'KR-301', range(120, 860, 20), (300, 830), 0, 170), (ax[1], 'KR-401', range(1030, 1590, 20), (1160, 1612), XE_, 1045)):
        r = pickle.load(open(ROOT / f'out/fem_{part}.pkl', 'rb')); j = r['joint']; w = at(wrenches(j)[0], j, r['ref']); srf = np.unique(r['bf']); y = []
        for x in xs:
            k = srf[np.abs(r['p'][0, srf] - x) < 15]; H = r['S'][0][k] @ w.T; P_ = r['p'][:, k]; M = (np.linalg.norm(P_[:, :, None] - P_[:, None], axis=0) < 12).astype(float); M /= M.sum(1, keepdims=True); y.append(max(damage(rainflow(h), n) for h in M @ H))
        a.semilogy(np.array(xs) - x0, y, color=C[0]); a.axhline(.5, color=SUB, lw=1.1, ls=(0, (5, 3))); a.set_title(part + (' upper arm' if part == 'KR-301' else ' forearm'), fontsize=8.5); a.set_xlabel('distance from the joint axis (mm)'); yy = np.interp([wo, wx[0], wx[1] if wx[1] < max(xs) else max(xs)], xs, y); a.scatter([wo - x0], [yy[0]], s=40, color='#b5b5b5', ec='white', zorder=5); a.scatter(np.array([wx[0], min(wx[1], max(xs))]) - x0, yy[1:], s=40, color=C[1], ec='white', zorder=5); a.annotate('first position', (wo - x0, yy[0]), xytext=(8, 4), textcoords='offset points', fontsize=7.5); a.annotate('weld', (wx[0] - x0, yy[1]), xytext=(6, 6), textcoords='offset points', fontsize=7.5); a.annotate('weld', (min(wx[1], max(xs)) - x0, yy[2]), xytext=(-4, 7), textcoords='offset points', fontsize=7.5, ha='right')
    ax[0].set_ylabel('damage after 20,000 h'); ax[0].annotate('limit 0.5', (.98, .5), xycoords=('axes fraction', 'data'), xytext=(0, 3), textcoords='offset points', ha='right', fontsize=7.5, color=SUB); ax[0].set_ylim(1e-3, 5); fig.tight_layout(); save(fig, 'fatigue')
def workspace():
    z = np.load(ROOT / 'out/workspace.npz'); Q, c, P_ = z['Q'], z['c'], z['P']; r = np.hypot(P_[:, 0], P_[:, 1]); from matplotlib.colors import ListedColormap; fig, ax = plt.subplots(1, 2, figsize=(6.3, 3.3)); free = c == 0
    fx = lambda P: None; a = ax[0]; x = P_[:, 0] * np.cos(Q[:, 0]) + P_[:, 1] * np.sin(Q[:, 0]); h = a.hexbin(x[free], P_[free, 2], gridsize=60, cmap=SEQ, mincnt=1, lw=0, bins='log'); a.axhline(0, color=INK, lw=.9); a.set_aspect('equal'); a.set_xlabel('distance along the arm plane (m)'); a.set_ylabel('height (m)'); a.set_title('Free flange positions', fontsize=8.5); a.set_xticks([-2, -1, 0, 1, 2]); cb = fig.colorbar(h, ax=a, shrink=.7, pad=.02); cb.outline.set_visible(False); cb.set_label('samples per cell', fontsize=7.5)
    pr = J_('workspace')['pairs']; it = sorted(pr.items(), key=lambda x: -x[1])[:11]; a = ax[1]; y = np.arange(len(it)); a.barh(y, [100 * v for _, v in it], .62, color=C[0]); [a.text(100 * v + .2, i, f'{100*v:.1f}', va='center', fontsize=7.3) for i, (_, v) in enumerate(it)]; a.set_yticks(y, [k for k, _ in it], fontsize=7.5); a.invert_yaxis(); a.grid(axis='y', visible=False); a.set_title('Contact pairs (% of all samples)', fontsize=8.5); a.set_xlim(0, 13); fig.tight_layout(); save(fig, 'workspace')
def stops():
    z = np.load(ROOT / 'out/sil.npz'); fig, ax = plt.subplots(1, 3, figsize=(6.3, 2.5), sharey=True)
    for j, a in enumerate(ax):
        for cat, col in ((1, C[0]), (0, C[1])):
            d = z[f'stop{j+1}{cat}']; t = d[:, 0]; v = np.abs(np.gradient(d[:, 13 + j], t)) / D; sp = np.abs(d[:, 7 + j]); k = np.argmax(sp >= .985 * min(QD_MAX[j], 9) - 1e-3) if (sp >= .985 * min(QD_MAX[j], 9) - 1e-3).any() else int(np.argmax(sp)); m = (t > t[k] - .15) & (t < t[k] + .95); a.plot(t[m] - t[k], v[m], color=col, label=f'category {cat}')
        a.set_title(f'J{j+1}', fontsize=8.5); a.set_xlabel('time after the request (s)')
    ax[0].set_ylabel('joint speed (°/s)'); ax[2].legend(loc='upper right', fontsize=7.5); fig.tight_layout(); save(fig, 'stops')
def sil():
    z = np.load(ROOT / 'out/sil.npz')['duty']; t = z[:, 0]; fig, ax = plt.subplots(2, 1, figsize=(6.3, 3.7), sharex=True); e = (z[:, 13:19] - z[:, 1:7]) * 1e3
    for j, a_ in ((0, 0), (1, 1), (2, 2)): ax[0].plot(t, e[:, j], color=C[a_], lw=1., label=f'J{j+1}')
    ax[0].legend(ncol=3, loc='upper right', bbox_to_anchor=(1, 1.22), fontsize=7.8); ax[0].set_title('Motor-side tracking error (mrad at the joint)', fontsize=8.5); g = fk(z[::4, 1:7])[1]; l = fk(z[::4, 19:25])[1]; ax[1].plot(t[::4], 1e3 * np.linalg.norm(l - g, axis=1), color=C[0], lw=1.); ax[1].set_title('Distance between the elastic arm and the rigid set point at the flange (mm)', fontsize=8.5); ax[1].set_xlabel('time (s)'); fig.tight_layout(); save(fig, 'sil')
def power():
    from arm.dyn import rne; from fem.post import Q as Q_, D as D_, A, W; tau = rne(B, Q_, D_, A) + JR * A; tm = np.where(tau * D_ >= 0, tau / (RATIO * ETA), tau * ETA / RATIO); R = np.array([CAT['motor'][SEL[f'J{j+1}'][2]]['R'] for j in range(6)]); Pe = (tm * D_ * RATIO + 1.5 * R * (tm / KT)**2).sum(1); t = np.cumsum(W); fig, a = plt.subplots(figsize=(6.3, 2.4)); a.fill_between(t, 0, Pe / 1e3, color=C[0], alpha=.10, lw=0); a.plot(t, Pe / 1e3, color=C[0], lw=1.1); p = J_('mech')['power']['Pavg'] / 1e3; a.axhline(p, color=SUB, lw=1.1, ls=(0, (5, 3))); a.annotate(f'mean {p*1e3:.0f} W', (.995, p), xycoords=('axes fraction', 'data'), ha='right', va='bottom', fontsize=7.5, color=SUB, xytext=(0, 2), textcoords='offset points'); a.set_xlabel('time (s)'); a.set_ylabel('power of all axes (kW)'); save(fig, 'power')
def accuracy():
    A = J_('accuracy'); L = [('as built', 'raw'), ('with sag compensation', 'comp'), ('with calibration', 'cal')]; fig, a = plt.subplots(figsize=(5.6, 1.9))
    for i, (n, k) in enumerate(L):
        v = A[k]; a.plot([v['mean'], v['max']], [i, i], color='#cfcfcf', lw=2.5, zorder=1, solid_capstyle='round')
        for q, c_, l in ((v['mean'], C[0], 'mean'), (v['p95'], C[1], '95 %'), (v['max'], C[2], 'largest')): a.scatter(q, i, s=42, color=c_, ec='white', lw=1.2, zorder=3, label=l if i == 0 else None); a.annotate(f'{q:.2f}', (q, i), xytext=(0, 7), textcoords='offset points', ha='center', fontsize=7.3)
    a.set_xscale('log'); a.set_xticks([.1, .2, .5, 1, 2, 5, 10], ['0.1', '0.2', '0.5', '1', '2', '5', '10']); a.minorticks_off(); a.set_yticks(range(3), [n for n, _ in L]); a.set_ylim(2.5, -.6); a.set_xlabel('position error at the flange (mm)'); a.legend(ncol=3, loc='upper center', bbox_to_anchor=(.5, 1.25)); save(fig, 'accuracy')
def cost():
    from arm.design import P as PP; k = {'Structural and machined parts': 0, 'Reducers': 0, 'Servomotors': 0, 'Safety brakes': 0, 'Fasteners': 0, 'Cables, bearings, belt, grease': 0}
    for x in PL:
        if x['body'] < 0: continue
        n = x['name']; k['Reducers' if n.startswith('Reducer') else 'Servomotors' if n.startswith('Servomotor') else 'Safety brakes' if n.startswith('Safety') else 'Fasteners' if x['no'].startswith('F-') else 'Structural and machined parts' if x['no'].startswith('KR') else 'Cables, bearings, belt, grease'] += x['m']
    it = sorted(k.items(), key=lambda x: -x[1]); fig, a = plt.subplots(figsize=(5.4, 2.0)); y = np.arange(len(it)); a.barh(y, [v for _, v in it], .6, color=C[0]); [a.text(v + .5, i, f'{v:.1f}', va='center', fontsize=7.6) for i, (_, v) in enumerate(it)]; a.set_yticks(y, [n for n, _ in it]); a.invert_yaxis(); a.grid(axis='y', visible=False); a.set_xlabel('mass in the arm (kg)'); save(fig, 'massbars')
ALL = dict(hero=hero, zero=zero, joints=joints, stopfig=stopfig, capsules=capsules, fem=fem, duty=duty, torque=torque, candidates=candidates, stage2=stage2, modes=modeshapes, jerk=jerk, fatigue=fatigue, workspace=workspace, stops=stops, sil=sil, power=power, accuracy=accuracy, massbars=cost)
if __name__ == '__main__': [ALL[n]() for n in (sys.argv[1:] or ALL)]
