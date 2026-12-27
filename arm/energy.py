"""Share of the modal strain energy per element: which part or bearing limits the first modes."""
from .design import *; from . import stiff; from .stiff import *
def shares(q, nm=2, scale=None):
    names = []; Ks = []; orig = stiff.FEMC
    f, V, X = modes(P, SEL, GEO, np.asarray(q, float)); M, K0, _ = assemble(P, SEL, GEO, np.asarray(q, float)); out = {}
    # finite-difference sensitivity: soften one contribution by 1 %, relative change of w^2 equals its energy share
    for k in list(orig) + [f'J{j}{a}' for j in range(1, 7) for a in ('t', 'b')]:
        if k in orig: stiff.FEMC = {n: dict(C=v['C'] * (1.01 if n == k else 1), ref=v['ref']) for n, v in orig.items()}; f2 = modes(P, SEL, GEO, np.asarray(q, float))[0]
        else:
            j = int(k[1]) - 1; g = SEL[f'J{j+1}'][0]; tab = CAT['rv'][g] if g[:2] == 'RV' else CAT['csg'][g]; key = ('kt' if k[2] == 't' else 'km') if g[:2] == 'RV' else (('K50' if SEL[f'J{j+1}'][1] == 50 else 'K') if k[2] == 't' else 'KB'); old = tab[key]; tab[key] = [x / 1.01 for x in old] if isinstance(old, list) else old / 1.01; f2 = modes(P, SEL, GEO, np.asarray(q, float))[0]; tab[key] = old
        out[k] = [float((1 - (f2[i] / f[i])**2) / .01) for i in range(nm)]; stiff.FEMC = orig
    return f, out
if __name__ == '__main__':
    for n, q in (('stretched', [0]*6), ('vertical', [0, np.pi/2, 0, 0, 0, 0])):
        f, o = shares(q); print(n, f[:3].round(2)); [print(f'   {k:8s} {v[0]*100:5.1f} % {v[1]*100:5.1f} %') for k, v in sorted(o.items(), key=lambda x: -sum(x[1])) if max(v) > .01]
