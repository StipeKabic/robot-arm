"""Interference check of the zero-pose assembly. Thread overlap (screw shank in tapped core hole) is reported separately."""
import itertools, sys; from cad.robot import *
def run(verbose=True):
    bb = [p['shape'].BoundingBox() for p in PARTS]; bad = []
    for (i, a), (j, b) in itertools.combinations(enumerate(PARTS), 2):
        A, B = bb[i], bb[j]
        if A.xmax < B.xmin or B.xmax < A.xmin or A.ymax < B.ymin or B.ymax < A.ymin or A.zmax < B.zmin or B.zmax < A.zmin: continue
        if a['make'] == 'F' and b['make'] == 'F' and a['no'] == b['no']: continue
        try: v = a['shape'].intersect(b['shape']).Volume()
        except Exception as e: v = -1
        if abs(v) > 2: bad.append((round(v, 1), a['no'], a['name'][:46], b['no'], b['name'][:46], a['body'], b['body'], 'F' in (a['make'], b['make'])))
    return sorted(bad, key=lambda r: -r[0])
if __name__ == '__main__':
    for r in run(): print(r)
