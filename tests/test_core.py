import numpy as np, pytest
from arm.spec import *; from arm.kin import *; from arm.dyn import *
rng = np.random.default_rng(1)
B = [(10., np.array([.1*i, .05, 1.2]), np.diag([.1, .2, .3])*(1+i)) for i in range(6)]
def test_envelope():
    assert np.allclose(fk(np.zeros(6))[1], [1.998, 0, 1.202]); assert np.isclose(fk(np.array([0, np.pi/2, 0, 0, 0, 0]))[1][2], 3.200)
def test_ik_roundtrip():
    for _ in range(500):
        q = rng.uniform(Q_MIN, Q_MAX); R, p = fk(q); S = ik(R, p); assert len(S) >= 4
        for s in S:
            Rs, ps = fk(s); assert np.allclose(R, Rs, atol=1e-6) and np.allclose(p, ps, atol=1e-7)
        assert min(np.abs((s - q + np.pi) % (2*np.pi) - np.pi).max() for s in S) < 1e-5
def test_jacobian():
    for _ in range(50):
        q = rng.uniform(Q_MIN, Q_MAX); J = jac(q); e = 1e-6
        for j in range(6):
            d = np.eye(6)[j]*e; Rp, pp = fk(q+d); Rm, pm = fk(q-d)
            assert np.allclose((pp-pm)/2/e, J[:3, j], atol=1e-6); W = (Rp-Rm)/2/e @ fk(q)[0].T
            assert np.allclose([W[2, 1], W[0, 2], W[1, 0]], J[3:, j], atol=1e-6)
def test_rne_energy():
    """power balance: tau*qd == d/dt(kinetic+potential)"""
    def E(q, qd):
        T = fk_all(q); V = 0
        for (R, p), (m, c, I) in zip(T, B): V += m*G*(p + R@c)[2]
        return .5*qd@mass_matrix(B, q)@qd + V
    for _ in range(20):
        q, qd, qdd = rng.uniform(-2, 2, (3, 6)); h = 1e-5
        dE = (E(q+qd*h+.5*qdd*h*h, qd+qdd*h) - E(q-qd*h+.5*qdd*h*h, qd-qdd*h))/2/h
        assert np.isclose(rne(B, q, qd, qdd)[0]@qd, dE, rtol=1e-6, atol=1e-4)

def test_second_stage_reproduces_frozen_design():
    """With the inputs of the design freeze the stiffness search must end at the drives and tubes of the CAD model."""
    from arm.tradeoff import search, T_FREEZE; from arm.design import SEL, GEO
    sel, geo, _ = search(T_FREEZE, verbose=False); assert sel == SEL and geo == GEO
