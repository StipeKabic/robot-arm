"""Elastostatic / modal model: rigid lumps joined by joint springs and Timoshenko-beam link compliances, any pose."""
import numpy as np, scipy.linalg as sl
from .spec import *; from .kin import fk_all; from .dyn import merge; from .sizing import gear_k, gear_kb
E_AL, NU_AL, E_ST, NU_ST = 70e9, .33, 210e9, .30
PED = dict(D=.2731, t=.008, L=.855)      # steel column 273.1x8, EN 10210

def tube(D, t, L, E, nu):
    ro, ri = D/2, D/2 - t; A = np.pi*(ro**2-ri**2); I = np.pi/4*(ro**4-ri**4); return dict(E=E, G=E/2/(1+nu), A=A, Iu=I, Iv=I, J=2*I, Au=.53*A, Av=.53*A, L=L)
def rhs(h, w, t, L, E, nu):
    """rectangular hollow section, axis x, height h along z, width w along y"""
    A = h*w-(h-2*t)*(w-2*t); Iyy = (w*h**3-(w-2*t)*(h-2*t)**3)/12; Izz = (h*w**3-(h-2*t)*(w-2*t)**3)/12; Am = (h-t)*(w-t)
    return dict(E=E, G=E/2/(1+nu), A=A, Iu=Iyy, Iv=Izz, J=4*Am**2*t/(2*(h-t)+2*(w-t)), Au=2*w*t*.85, Av=2*h*t*.85, L=L)
def beam_compliance(b, ax):
    """6x6 tip compliance (force then moment, at the tip) of a clamped tube along local axis ax."""
    L = b['L']; C = np.zeros((6, 6)); u, v = [(1, 2), (2, 0), (0, 1)][ax]   # Iu: about u (bending in v), Iv: about v (bending in u)
    E, G = b['E'], b['G']; C[ax, ax] = L/E/b['A']; C[3+ax, 3+ax] = L/(G*b['J'])
    C[u, u] = L**3/3/E/b['Iv'] + L/(G*b['Au']); C[v, v] = L**3/3/E/b['Iu'] + L/(G*b['Av']); C[3+u, 3+u] = L/E/b['Iu']; C[3+v, 3+v] = L/E/b['Iv']
    # deflection along u from moment about v: +L^2/2EIv ; along v from moment about u: -L^2/2EIu  (right-handed ax,u,v)
    C[u, 3+v] = C[3+v, u] = L*L/2/E/b['Iv']; C[v, 3+u] = C[3+u, v] = -L*L/2/E/b['Iu']
    return C
def load_fem(path=ROOT / 'out/fem_compliance.json'):
    import json
    if not path.exists(): return None
    return {k: dict(C=np.array(v['C']), ref=np.array(v['ref'])) for k, v in json.load(open(path)).items()}
FEMC = load_fem()
def skew(r): return np.array([[0, -r[2], r[1]], [r[2], 0, -r[0]], [-r[1], r[0], 0]])
def shift(r):
    """rigid map: displacement at point P (offset r from ref) = shift(r) @ [u, th] at ref"""
    X = np.eye(6); X[:3, 3:] = -skew(r); return X

def lumps(P, payload=True):
    """nine rigid lumps: 0 pedestal head, 1 turret, 2a, 2b, 3a, 3b, 4, 5, 6 from the part list"""
    g = {k: [] for k in ['0', '1', '2a', '2b', '3a', '3b', '4', '5', '6']}
    for n, b, m, c, I in P:
        if b == 2: xm = A2/2; (g['2a'] if c[0] < xm - .02 else g['2b'] if c[0] > xm + .02 else None) and (g['2a'] if c[0] < xm - .02 else g['2b']).append((m, c, I)) if abs(c[0]-xm) > .02 else [g[k].append((m/2, c + np.array([s*A2/4, 0, 0]), I/4)) for k, s in (('2a', -1), ('2b', 1))]
        elif b == 3:
            xs = A2 + .30
            if n.startswith(('FA tube', 'cables 3')): [g[k].append((m/2, c + np.array([s*.12, 0, 0]), I/4)) for k, s in (('3a', -1), ('3b', 1))]
            else: g['3a' if c[0] < xs else '3b'].append((m, c, I))
        else: g[str(b)].append((m, c, I))
    if payload: g['6'].append((PAY['m'], P_FL + PAY['com'], PAY['I']))
    g['0'].append((25.0, np.array([0, 0, .75]), np.diag([1.5, 1.5, .4])))     # upper half of the pedestal
    return [merge(v) for v in g.values()]

def assemble(P, sel, geo, q, extra=None, payload=True, kservo=None):
    """returns M (54x54), K (54x54), lump COM positions (world, at pose q)."""
    T = [(np.eye(3), np.zeros(3))] + [(R[0] if R.ndim == 3 else R, p[0] if p.ndim == 2 else p) for R, p in fk_all(np.asarray(q, float))]
    LB = [0, 1, 2, 2, 3, 3, 4, 5, 6]; B = lumps(P, payload); n = 9; M = np.zeros((54, 54)); K = np.zeros((54, 54)); X = []
    for k, (m, c, I) in enumerate(B):
        R, p = T[LB[k]]; X.append(p + R @ c); M[6*k:6*k+3, 6*k:6*k+3] = m*np.eye(3); M[6*k+3:6*k+6, 6*k+3:6*k+6] = R @ I @ R.T
    def conn(a, b, pt, R, C):
        """a (-1 ground) to b through 6x6 compliance C in local axes R, reduced at world point pt"""
        Kl = np.linalg.inv(C); Q = np.zeros((6, 6)); Q[:3, :3] = Q[3:, 3:] = R; Kw = Q @ Kl @ Q.T
        Gb = shift(pt - X[b]); ib = slice(6*b, 6*b+6); K[ib, ib] += Gb.T @ Kw @ Gb
        if a >= 0: Ga = shift(pt - X[a]); ia = slice(6*a, 6*a+6); K[ia, ia] += Ga.T @ Kw @ Ga; K[ia, ib] -= Ga.T @ Kw @ Gb; K[ib, ia] -= Gb.T @ Kw @ Ga
    kr = 1.0e9
    def joint(j):
        g, i, mot = sel[f'J{j+1}']; kt = gear_k(g, i); kb = gear_kb(g)
        if kservo is not None: kt = 1/(1/kt + 1/kservo[j])
        d = np.abs(AXES[j]); C = np.diag(np.r_[np.full(3, 1/kr), d/kt + (1-d)/kb]); return C
    ex = extra or {}
    w = lambda b, x0: T[b][1] + T[b][0] @ np.asarray(x0, float)
    if FEMC and extra is None:          # finite-element compliances of the seven structural parts, each in series with the neighbouring reducer
        def link(a, b, bf, part, ref_pt, j=None):
            """part compliance (body frame bf, at its load face) plus joint j springs, both reduced at the joint point"""
            c = FEMC[part]; C = shift(ref_pt - c['ref']) @ c['C'] @ shift(ref_pt - c['ref']).T
            if j is not None: C = C + joint(j)
            conn(a, b, w(bf, ref_pt), T[bf][0], C)
        h = lambda *x: np.array(x, float); CP = FEMC['KR-001']; CH = FEMC['KR-101']; z1 = h(0, 0, H2 - .2)
        conn(-1, 0, CP['ref'], np.eye(3), CP['C']); link(0, 1, 0, 'KR-101', z1, 0); link(1, 2, 1, 'KR-201', h(0, .06, H2), 1); link(2, 3, 2, 'KR-301', h(A2, .08, H2))
        conn(3, 4, w(2, [A2, .08, H2]), T[2][0], joint(2)); link(4, 5, 3, 'KR-401', h(A2+D4-.19, 0, H2)); conn(5, 6, w(3, [A2+D4-.19, 0, H2]), T[3][0], joint(3)); link(6, 7, 4, 'KR-501', h(A2+D4, .06, H2), 4); link(7, 8, 5, 'KR-601', h(A2+D4+.12, 0, H2), 5)
        return M, K, X
    ped = tube(PED['D'], PED['t'], PED['L'], E_ST, NU_ST); conn(-1, 0, np.array([0, 0, PED['L']+.03]), np.eye(3), beam_compliance(ped, 2) + ex.get('ped', 0))
    # joint reference points: gear flange planes; compliance of the machined hubs (from FEM) is added per interface
    conn(0, 1, np.array([0, 0, 1.0]), T[0][0], joint(0) + ex.get('turret', 0))
    conn(1, 2, w(1, [0, .06, H2]), T[1][0], joint(1) + ex.get('hubs', 0))
    ua = rhs(geo['ua_h'], geo['ua_w'], geo['ua_t'], A2 - .18, E_AL, NU_AL); conn(2, 3, w(2, [A2-.09, .079+geo['ua_w']/2, H2]), T[2][0], beam_compliance(ua, 0))
    conn(3, 4, w(2, [A2, .08, H2]), T[2][0], joint(2) + ex.get('hube', 0))
    fa = tube(geo['fa_D'], geo['fa_t'], D4 - .178 - .085 - .05, E_AL, NU_AL); conn(4, 5, w(3, [A2+D4-.178-.05, 0, H2]), T[3][0], beam_compliance(fa, 0))
    conn(5, 6, w(3, [A2+D4-.19, 0, H2]), T[3][0], joint(3)); conn(6, 7, w(4, [A2+D4, .06, H2]), T[4][0], joint(4) + ex.get('wrist', 0)); conn(7, 8, w(5, [A2+D4+.12, 0, H2]), T[5][0], joint(5))
    return M, K, X

def modes(*a, **k):
    M, K, X = assemble(*a, **k); w2, V = sl.eigh(K, M); return np.sqrt(np.maximum(w2, 0))/2/np.pi, V, X
def deflect(P, sel, geo, q, F=None, extra=None):
    """static displacement of the flange under gravity of all lumps (F None) or under a 6-wrench F at the flange"""
    M, K, X = assemble(P, sel, geo, q, extra); f = np.zeros(54)
    T = fk_all(np.asarray(q, float))[-1]; R, p = (T[0], T[1]); pf = p + R @ P_FL
    if F is None:
        for k in range(9): f[6*k+2] = -G*M[6*k, 6*k]
    else: f[48:54] = shift(pf - X[8]).T @ np.asarray(F, float)
    u = np.linalg.solve(K, f); return shift(pf - X[8]) @ u[48:54]
