import json, numpy as np
from arm.design import ROOT, CAT
from arm.bearings import thrust_limit, split, BR
def test_thrust_diagram_corners():
    for g, b in BR['rv'].items():
        (m1, w1), (m2, w2) = b['P1'], b['P2']
        assert np.isclose(thrust_limit(g, np.array(0.)), w1) and np.isclose(thrust_limit(g, np.array(float(m2))), w2)
        assert thrust_limit(g, np.array(CAT['rv'][g]['MO1'] + 1.)) == 0
def test_split_moves_moment():
    w = np.array([[0, 0, -100., 0, 0, 0]])        # 100 N down at the J4 joint point, reference 0.2 m behind it along -x
    from arm.spec import PTS
    Fa, Fr, Mt, Mk = split(w, 3, PTS[3] - np.array([.2, 0, 0]))
    assert np.isclose(Fr[0], 100) and np.isclose(Mk[0], 20) and np.isclose(Fa[0], 0)
def test_all_output_bearings_pass():
    o = json.load(open(ROOT / 'out/bearings.json'))
    assert all(r['u'] <= 0.93 for r in o['output'])
    assert all(r['fs'] >= o['fs_min'] and r['L10'] >= 20000 for r in o['output'][3:])
