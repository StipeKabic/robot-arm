"""The browser simulator must agree with the Python model and with the controller. Runs the arithmetic part of the page in node."""
import ctypes as C, json, shutil, subprocess, numpy as np, pytest; from pathlib import Path
from arm.design import *; from arm.kin import fk; from arm.dyn import rne
ROOT = Path(__file__).resolve().parent.parent
@pytest.mark.skipif(not shutil.which('node') or not (ROOT / 'sim/simulator.html').exists(), reason='needs node and a built simulator')
def test_page_matches_model(tmp_path):
    s = (ROOT / 'sim/simulator.html').read_text(); s = s[s.index('<script>') + 8:s.index('// ---- drawing')]
    Q = np.vstack([np.random.default_rng(5).uniform(Q_MIN, Q_MAX, (400, 6)), np.zeros(6)]); f = tmp_path / 'p.js'
    f.write_text(s + f'\nconst Q={json.dumps(Q.tolist())};console.log(JSON.stringify(Q.map(q=>{{const T=fk(q);return[...at(T[6],D.fl),...torque(T,12),gap(T)]}})));')
    r = np.array(json.loads(subprocess.run(['node', str(f)], capture_output=True, text=True, check=True).stdout))
    assert np.abs(r[:, :3] - fk(Q)[1]).max() < 1e-4
    assert np.abs(r[:, 3:9] - rne(B, Q, 0 * Q, 0 * Q)).max() < .1
    L = C.CDLL(str(ROOT / 'control/build/libkr12.dylib')); L.kr_clearance.restype = C.c_double; L.kr_clearance.argtypes = [C.c_void_p]
    assert np.abs(r[:, 9] - [L.kr_clearance(np.ascontiguousarray(q).ctypes.data) for q in Q]).max() < 3e-4
