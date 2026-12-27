"""Synchronised jerk-limited point-to-point motion on a path parameter s in [0,1] (same law as the C++ kernel)."""
import numpy as np
from .spec import *

def scurve_times(v, a, j):
    """Phases (tj, ta, tv) of a rest-to-rest unit move: jerk time, constant-acceleration time, cruise time."""
    if v * j < a * a: tj, ta = np.sqrt(v / j), 0.0
    else: tj, ta = a / j, v / a - a / j
    d = v * (2 * tj + ta)                      # distance of accel + decel
    if d <= 1: return tj, ta, (1 - d) / v
    # no cruise: is amax reached?
    if 2 * a**3 / j**2 <= 1:                   # distance with ta=0 is 2*a*tj^2 = 2a^3/j^2
        tj = a / j; ta = (-3 * tj + np.sqrt(tj * tj + 4 / a)) / 2; return tj, max(ta, 0.0), 0.0
    return (1 / (2 * j)) ** (1 / 3), 0.0, 0.0

def scurve(v, a, j, dt=0.004):
    tj, ta, tv = scurve_times(v, a, j); seg = [tj, ta, tj, tv, tj, ta, tj]; sg = [1, 0, -1, 0, -1, 0, 1]
    T = sum(seg); t = np.linspace(0, T, max(int(np.ceil(T / dt)) + 1, 3)); s = np.zeros_like(t); sd = s.copy(); sdd = s.copy()
    t0 = s0 = v0 = a0 = 0.0
    for h, k in zip(seg, sg):
        m = (t >= t0 - 1e-12); x = np.minimum(t[m] - t0, h); J = k * j
        s[m] = s0 + v0 * x + a0 * x**2 / 2 + J * x**3 / 6; sd[m] = v0 + a0 * x + J * x**2 / 2; sdd[m] = a0 + J * x
        s0, v0, a0 = s0 + v0 * h + a0 * h**2 / 2 + J * h**3 / 6, v0 + a0 * h + J * h**2 / 2, a0 + J * h; t0 += h
    return t, s, sd, sdd

def ptp(q0, q1, vs=1.0, as_=1.0, dt=0.004):
    d = np.asarray(q1, float) - q0; ad = np.maximum(np.abs(d), 1e-9)
    v = vs * np.min(QD_MAX / ad); a = as_ * np.min(QDD_MAX / ad); t, s, sd, sdd = scurve(v, a, a / T_JERK, dt)
    return t, q0 + np.outer(s, d), np.outer(sd, d), np.outer(sdd, d)

# poses (deg) of the reference duty: low/high, near/far, folded/stretched, wrist straight/bent
POSES = np.array([
    [-60, 10, -10, 0, 0, 0], [60, 10, -10, 90, 80, 120], [60, 80, -60, 0, -60, -120], [-30, 120, -110, -90, 60, 90],
    [90, 45, -90, 60, -80, 145], [0, 0, 0, -120, 90, -60], [-90, 30, 40, 0, -90, 60], [-90, 95, -130, 150, 30, -145],
    [45, 15, 20, -60, -100, 100], [120, 60, -80, 100, 100, 0], [120, 5, -5, 0, 90, 145], [-60, 60, -100, 0, 60, 0]], float) * D2R

def cycle(dwell=0.9, dt=0.004, vs=1.0, as_=1.0, poses=POSES):
    """Reference duty: closed tour through POSES, each move at the programmed limits, dwell at each pose."""
    Q, D, A, W = [], [], [], []
    for a, b in zip(poses, np.roll(poses, -1, 0)):
        t, q, qd, qdd = ptp(a, b, vs, as_, dt); Q.append(q); D.append(qd); A.append(qdd); W.append(np.full(len(t), t[1] - t[0]))
        Q.append(b[None]); D.append(np.zeros((1, 6))); A.append(np.zeros((1, 6))); W.append([dwell])
    return tuple(np.concatenate(x) for x in (Q, D, A, W))

def single_axis_moves(dt=0.004):
    """Each joint alone at full programmed speed with the arm stretched, elbow/wrist variants; peak-torque cases."""
    out = []
    base = [[0, 0, 0, 0, 0, 0], [0, 0, 0, 90, 90, 0], [0, 0, 0, 0, 90, 90], [0, 0, 0, 0, -90, 0], [0, 30, -60, 90, 90, 0]]
    for b in base:
        b = np.array(b) * D2R
        for j, sp in enumerate([160, 60, 100, 160, 110, 170]):
            for sgn in (1, -1):
                a = b.copy(); c = b.copy(); a[j] -= sgn * sp / 2 * D2R; c[j] += sgn * sp / 2 * D2R; out.append(ptp(a, c, dt=dt))
    # J2 and J3 whipping together, stretched
    for s in (1, -1): out.append(ptp(np.array([0, -30*s, -40*s, 90, 90, 0.]) * D2R, np.array([90, 40*s, 40*s, 90, 90, 0.]) * D2R, dt=dt))
    return [np.concatenate([o[k] for o in out]) for k in (1, 2, 3)]
