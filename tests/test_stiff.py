import numpy as np
from arm.stiff import *
def test_beam_tip():
    b = tube(.16, .006, .74, E_AL, NU_AL); C = beam_compliance(b, 0); F = np.array([0, 0, -100., 0, 0, 0]); u = C @ F
    assert np.isclose(u[2], -100*(b['L']**3/3/b['E']/b['Iu'] + b['L']/(b['G']*b['Av']))); assert u[4] > 0   # nose-down = +rotation about y
def test_cantilever_mode():
    b = tube(.16, .006, 1.0, E_AL, NU_AL); K = np.linalg.inv(beam_compliance(b, 0)); f = np.sqrt(1/(10*beam_compliance(b,0)[2,2]))/2/np.pi
    M = np.diag([10, 10, 10, 1e-6, 1e-6, 1e-6]); w = sl.eigh(K, M)[0]; assert np.isclose(np.sqrt(w[0])/2/np.pi, f, rtol=1e-3)
