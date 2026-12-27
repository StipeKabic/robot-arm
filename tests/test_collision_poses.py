"""The poses of test T13: the controller refuses the first 20 and allows the 20 near misses."""
import csv, ctypes as C, numpy as np; from pathlib import Path
ROOT = Path(__file__).resolve().parent.parent
def test_poses():
    L = C.CDLL(str(ROOT / 'control/build/libkr12.dylib')); L.kr_clearance.restype = C.c_double; L.kr_clearance.argtypes = [C.c_void_p]; rows = list(csv.reader(open(ROOT / 'control/test/collision_poses.csv')))[1:]; assert len(rows) == 40
    for r in rows: q = np.radians(np.array(r[1:7], float)); d = L.kr_clearance(q.ctypes.data); assert (d < .02) == (r[0] == 'refuse'), r
