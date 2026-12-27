"""Mass properties of every part and body from the CAD model -> out/massprops.json (SI units, zero pose, world frame)."""
import json, numpy as np; from cad.robot import *
def props(p):
    s = p['shape']; v = s.Volume(); m = p['mass'] if p['mass'] is not None else v * RHO[p['mat']]; c = cq.Shape.centerOfMass(s) if len(s.Solids()) == 1 else None
    from OCP.GProp import GProp_GProps; from OCP.BRepGProp import BRepGProp
    g = GProp_GProps(); BRepGProp.VolumeProperties_s(s.wrapped, g); cc = g.CentreOfMass(); c = [cc.X(), cc.Y(), cc.Z()]; M = g.MatrixOfInertia(); I = np.array([[M.Value(i, j) for j in (1, 2, 3)] for i in (1, 2, 3)]) * m / v
    return m, np.array(c) * 1e-3, I * 1e-6
def table():
    L = []
    for p in PARTS: m, c, I = props(p); L.append(dict(no=p['no'], name=p['name'], body=p['body'], m=m, c=c.tolist(), I=I.tolist(), make=p['make'], qty=p['qty'], mat=p['mat']))
    for b, (m, c, d) in CABLES.items(): d = np.array(d) * 1e-3; I = np.diag([d[1]**2 + d[2]**2, d[0]**2 + d[2]**2, d[0]**2 + d[1]**2]) * m / 12; L.append(dict(no=f'A-{b}01', name=f'Cable set, body {b} (allowance)', body=b, m=m, c=(np.array(c) * 1e-3).tolist(), I=I.tolist(), make='A', qty=1, mat=None))
    for b, m in SMALL.items():
        if m:
            q = [x for x in L if x['body'] == b]; c = sum(np.array(x['c']) * x['m'] for x in q) / sum(x['m'] for x in q); L.append(dict(no=f'A-{b}02', name=f'Seals, grease, paint, body {b} (allowance)', body=b, m=m, c=c.tolist(), I=(np.eye(3) * m * .08**2).tolist(), make='A', qty=1, mat=None))
    return L
if __name__ == '__main__':
    L = table(); arm = sum(x['m'] for x in L if x['body'] >= 0); ped = sum(x['m'] for x in L if x['body'] < 0); json.dump(dict(parts=L, arm=arm, pedestal=ped, total=arm + ped), open(ROOT_ / 'out/massprops.json', 'w'), indent=0)
    for b in range(-1, 7): print(b, round(sum(x['m'] for x in L if x['body'] == b), 2), end='  ')
    print('\nARM', round(arm, 2), 'PED', round(ped, 2), 'TOTAL', round(arm + ped, 2)); print('fasteners', round(sum(x['m'] for x in L if x['make'] == 'F'), 2))
    for p in PARTS:
        if not p['shape'].isValid() or (len(p['shape'].Solids()) != 1 and p['make'] == 'M' and p['qty'] == 1): print('CHECK', p['no'], p['shape'].isValid(), len(p['shape'].Solids()))
    AX = {'x': (1, 2), 'y': (0, 2), 'z': (0, 1)}; M2 = {'101': 'EN AW-7075-T651'}
    out = []
    for b in BOLTS:
        P = np.array(b['P']); c = np.zeros(3); c[list(AX[b['ax']])] = P.mean(0) if b['id'] not in ('201', '301', '401') else {'201': (0, 0), '301': (0, Z), '401': (XE, Z)}[b['id']]; t = {'101': f1, '102': zp + 5, '201': zo1, '202': a1, '301': yo2, '302': b1, '401': yo3, '402': xfl, '403': xfl, '501': xo4, '502': ys1, '601': yo5, '602': xg, '604': xo6}.get(b['id'], 0); c['xyz'.index(b['ax'])] = t
        out.append(dict(id=b['id'], desc=b['desc'], n=b['n'], d=b['d'], L=b['L'], grade=b['grade'], pcd=b['pcd'], lk=b['lk'], eng=b['eng'], nut=b['nut'], ax=b['ax'], c=c.tolist(), mat2={'101': '42CrMo4+QT', '102': 'EN AW-7075-T651', '201': 'EN AW-7075-T651', '202': '42CrMo4+QT', '301': 'EN AW-6082-T6', '302': '42CrMo4+QT', '401': 'EN AW-6082-T6', '402': 'EN AW-7075-T651', '403': 'EN AW-6082-T6', '501': 'EN AW-7075-T651', '502': 'EN AW-7075-T651', '601': 'EN AW-7075-T651', '602': 'EN AW-6082-T6', '604': '42CrMo4+QT'}.get(b['id'], 'EN AW-6082-T6')))
    json.dump(out, open(ROOT_ / 'out/bolts.json', 'w'))
