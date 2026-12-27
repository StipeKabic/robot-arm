"""Frozen design: selection, tube geometry and CAD-derived mass properties. Everything downstream imports from here."""
import json, numpy as np
from .spec import *; from .select import *; from .massmodel import bodies
SEL = {'J1': ('RV-60N', 145.61, 'AM8041E'), 'J2': ('RV-125N', 145.61, 'AM8044J'), 'J3': ('RV-42N', 164.07, 'AM8041E'), 'J4': ('CSG-25', 100, 'AM8021D'), 'J5': ('CSG-25', 100, 'AM8021D'), 'J6': ('CSG-17', 50, 'AM8021D')}
GEO = dict(ua_h=.160, ua_w=.120, ua_t=.006, fa_D=.130, fa_t=.005)
MP = json.load(open(ROOT / 'out/massprops.json')); PL = MP['parts']
M_ARM, M_PED, M_TOT = MP['arm'], MP['pedestal'], MP['total']
P = [(x['name'], x['body'], x['m'], np.array(x['c']), np.array(x['I'])) for x in PL if x['body'] >= 0]
B = bodies(P); B0 = bodies(P, payload=False)
JR = np.array([rotor(*SEL[f'J{j+1}'], j + 1) for j in range(6)])          # reflected rotor inertia kgm2
EXACT = {145.61: 1893 / 13, 164.07: 2133 / 13}          # the catalogue prints the ratio cut to two decimals; the pinion has 13 teeth, so the exact ratio is a fraction of 13. Confirm on the name plate.
RATIO = np.array([EXACT.get(SEL[f'J{j+1}'][1], SEL[f'J{j+1}'][1]) for j in range(6)], float); ETA = np.array([ETA_RV]*3 + [ETA_CSG]*3); KT = np.array([CAT['motor'][SEL[f'J{j+1}'][2]]['Kt'] for j in range(6)])
def utilisation(): return evaluate(SEL, GEO, P=P)[2]
if __name__ == '__main__':
    print(f'arm {M_ARM:.2f}  pedestal {M_PED:.2f}  total {M_TOT:.2f}')
    for j, (u, v) in enumerate(utilisation()):
        print(f'J{j+1}', SEL[f'J{j+1}'], {k: round(float(x), 2) for k, x in u.items()}); print('    ', {k: round(float(x), 2) for k, x in v.items()})
