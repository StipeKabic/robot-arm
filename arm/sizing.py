"""Catalogue checks (manufacturer procedures) and the tip-to-base discrete drivetrain selection."""
import numpy as np, yaml, itertools
from .spec import *; from .dyn import *; from . import traj
CAT = yaml.safe_load(open(ROOT / 'arm/catalogue.yaml'))
R2 = 30 / np.pi
EXT = {1: ('BFK458-08', 8.0), 2: ('BFK458-12', 18.0), 3: ('BFK458-08', 5.0)}    # external safety brake and torque grade per joint
def ext_m(j): return CAT['brake'][EXT[j][0]]['m'] if j in EXT else 0.0

def gear_ratios(name): return CAT['rv'][name]['i'] if name.startswith('RV') else CAT['csg'][name]['r']
def gear_J(name, i): return CAT['rv'][name]['i'][i] if name.startswith('RV') else CAT['csg'][name]['J']
def gear_m(name): return (CAT['rv'] if name.startswith('RV') else CAT['csg'])[name]['m']
def gear_k(name, i):
    """Torsional stiffness Nm/rad used for modal/deflection work (RV: catalogue central value; CSG: K2)."""
    if name.startswith('RV'): return CAT['rv'][name]['kt'] * 60 * 180 / np.pi
    return CAT['csg'][name]['K50' if i == 50 else 'K'][1]
def gear_kb(name): return (CAT['rv'][name]['km'] if name.startswith('RV') else CAT['csg'][name]['KB']) * 60 * 180 / np.pi

def rotor(gear, i, mot, j=None):
    return (CAT['motor'][mot]['Jb'] * 1e-4 + gear_J(gear, i) + (CAT['brake'][EXT[j][0]]['J'] * 1e-4 if j in EXT else 0) + (0.6e-4 if j in EXT else 0.05e-4)) * i * i   # + pinion/pulley

def check(gear, i, mot, tau, qd, dt, tpk, qdpk, tstat, Mb, Mbpk, qdmax, sf_brake=1.5, joint=None):
    """tau,qd,dt: reference duty incl. rotor inertia; tpk,qdpk: peak-case samples; tstat worst static; Mb bearing moment.
    Returns dict of utilisations (<=1 passes) and raw values."""
    m = CAT['motor'][mot]; u, v = {}, {}; n = np.abs(qd) * R2; w = n * dt; T = np.abs(tau); nmax = qdmax * R2
    Tmax = max(T.max(), np.abs(tpk).max()); mov = n > 1e-6; nm = w[mov].sum() / dt[mov].sum(); ncyc = w.sum() / dt.sum(); duty = dt[mov].sum() / dt.sum()
    v.update(Tmax=Tmax, n_max=nmax, n_mean_cycle=ncyc, duty=duty, T_static=tstat, M_bearing=Mb)
    if gear.startswith('RV'):
        g = CAT['rv'][gear]; eta = ETA_RV; p = 10 / 3; Tm = ((w * T**p).sum() / w.sum()) ** (1 / p)
        L = 6000 * 15 / ncyc * (g['T0'] / Tm) ** p                      # hours of cycle time (mean speed over the whole cycle)
        u.update(gear_accel=Tmax / g['TS1'], gear_life=(LIFE_H / L) ** (1 / p), gear_speed_mean=ncyc / g['NS0'], gear_speed_max=nmax / g['NS1'], gear_moment=max(Mb / g['MO1'], Mbpk / g['MO2']))
        v.update(Tm=Tm, L_h=L)
    else:
        g = CAT['csg'][gear]; eta = ETA_CSG; TN, TA, TR, TM = g['r'][i]; Tm = ((w * T**3).sum() / w.sum()) ** (1 / 3)
        L50 = 50000 * 2000 / (ncyc * i) * (TN / Tm) ** 3; L = L50 / 5
        u.update(gear_accel=Tmax / TR, gear_mean=Tm / TA, gear_life=(LIFE_H / L) ** (1 / 3), gear_speed_mean=ncyc * i / g['nav'], gear_speed_max=nmax * i / g['nmax'], gear_moment=Mb / g['M'])
        v.update(Tm=Tm, L_h=L)
    def mt(t, om): # motor torque: friction opposes motion; regenerating when t*om<0
        return np.where(t * om >= 0, t / (i * eta), t * eta / i)
    tm = mt(tau, qd); tp = mt(tpk, qdpk); npk = np.abs(qdpk) * R2 * i
    rms = np.sqrt((tm**2 * dt).sum() / dt.sum()); nrms = np.sqrt(((n * i) ** 2 * dt).sum() / dt.sum())
    Mcont = m['M0'] + (m['MN'] - m['M0']) * min(nrms / m['nN'], 1.0)
    Tmot = max(np.abs(tm).max(), np.abs(tp).max()); Ipk = Tmot / m['Kt']; Irms = rms / m['Kt']
    # voltage limit: 400 V AC mains, DC link 540 V, line-line rms available 382 V; pointwise over all samples
    na = np.concatenate([n * i, npk]); Ia = np.abs(np.concatenate([tm, tp])) / m['Kt']; we = na / R2 * m['pp']
    Ull = np.sqrt((m['Ke'] * 1e-3 * na + np.sqrt(3) / 2 * m['R'] * Ia) ** 2 + (np.sqrt(3) / 2 * we * m['L'] * 1e-3 * Ia) ** 2).max()
    u.update(mot_peak=Tmot / (0.9 * m['Mp']), mot_rms=rms / (0.9 * Mcont), mot_speed=nmax * i / m['nN'], mot_volt=Ull / (0.95 * 540 / np.sqrt(2)), brake=sf_brake * tstat / i / m['Mb'])
    if joint in EXT:
        nm_, MK = EXT[joint]; u.update(ext_brake=sf_brake * tstat / i / MK, ext_speed=nmax * i / CAT['brake'][nm_]['nmax']); v.update(ext_sf=MK * i / max(tstat, 1e-9))
    v.update(Tmot=Tmot, Trms=rms, nmot=nmax * i, nrms=nrms, Ipk=Ipk, Irms=Irms, Ull=Ull, eta=eta, brake_sf=m['Mb'] * i / max(tstat, 1e-9), Mcont=Mcont)
    return u, v
