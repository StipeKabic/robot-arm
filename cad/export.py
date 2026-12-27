"""STEP and STL export: one STEP per made or bought part, the full assembly tree (one node per moving body), one STL per made part."""
import json; from cad.robot import *
from cad.render import meshes
OUT_ = ROOT_ / 'cad/step'; STL = ROOT_ / 'cad/stl'; BODY = {-1: 'pedestal', 0: 'base_J1_stator', 1: 'turret', 2: 'upper_arm', 3: 'forearm', 4: 'wrist', 5: 'J6_unit', 6: 'flange'}
COL = {'M': (.80, .82, .86), 'B': (.22, .24, .28), 'F': (.55, .57, .60)}
def run():
    from sim.model import stl
    OUT_.mkdir(exist_ok=True); STL.mkdir(exist_ok=True); top = cq.Assembly(name='KR12-2000'); sub = {b: cq.Assembly(name=n) for b, n in BODY.items()}; seen = {}; man = []
    for p in PARTS:
        k = seen[p['no']] = seen.get(p['no'], 0) + 1; nm = p['no'] + (f'_{k}' if k > 1 else ''); sub[p['body']].add(p['shape'], name=nm, color=cq.Color(*COL[p['make']]))
        if p['make'] != 'F': cq.exporters.export(cq.Workplane(obj=p['shape']), str(OUT_ / f'{nm}.step')); man.append(dict(file=f'step/{nm}.step', no=p['no'], name=p['name'], body=BODY[p['body']]))
    for b in sub.values(): top.add(b)
    top.save(str(ROOT_ / 'cad/KR12-2000_assembly.step'))
    for p in meshes():
        if p['make'] == 'M': stl(STL / f"{p['no']}.stl", p['v'], p['t'])
    json.dump(man, open(ROOT_ / 'cad/manifest.json', 'w'), indent=1); print(len(man), 'STEP parts,', len(PARTS), 'instances in the assembly')
def verify():
    """read the assembly back and compare the volume with the model"""
    a = cq.importers.importStep(str(ROOT_ / 'cad/KR12-2000_assembly.step')); v = sum(s.Volume() for s in a.vals()); w = sum(p['shape'].Volume() for p in PARTS); print(f'volume read back {v/1e6:.4f} dm3, model {w/1e6:.4f} dm3, ratio {v/w:.6f}')
if __name__ == '__main__': run(); verify()
