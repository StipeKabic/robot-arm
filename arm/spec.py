"""Requirements and frozen geometry. World frame at zero pose: x forward, y left, z up, arm stretched along +x."""
import numpy as np
from pathlib import Path
ROOT = Path(__file__).resolve().parent.parent
G = 9.80665
D2R = np.pi / 180
# --- customer requirement (source: project brief) ---
REQ = dict(dof=6, payload=12.0, reach=1.998, height=3.200, m_arm=104.0, m_total=292.0)
RPM = np.array([28.17, 24.33, 28.17, 34.33, 38.00, 70.00])
QD_MAX = RPM * 2 * np.pi / 60            # rad/s
# --- kinematics ---
H2 = REQ['height'] - REQ['reach']        # 1.202 m, J2 axis above floor
A2, D4, D6 = 0.940, 0.908, 0.150         # upper arm, forearm to wrist centre, wrist centre to flange
# J1, J4 and J6 leave room for mechanical stops that absorb the full kinetic energy below the reducer's momentary torque
Q_MIN = np.array([-150, -45, -150, -155, -120, -150]) * D2R
Q_MAX = np.array([150, 225, 150, 155, 120, 150]) * D2R
AXES = np.array([[0, 0, 1], [0, -1, 0], [0, -1, 0], [1, 0, 0], [0, -1, 0], [1, 0, 0]], float)
PTS = np.array([[0, 0, 0], [0, 0, H2], [A2, 0, H2], [A2 + D4, 0, H2], [A2 + D4, 0, H2], [A2 + D4, 0, H2]], float)
P_FL = np.array([A2 + D4 + D6, 0, H2])   # flange centre at zero pose
# --- payload model: 12 kg camera head, CoG in front of the flange and offset from the roll axis ---
PAY = dict(m=12.0, com=np.array([0.150, 0.0, 0.030]), I=np.diag([0.16, 0.20, 0.20]))
# --- dynamic design values (programmed limits, enforced in the motion kernel) ---
QDD_MAX = np.array([5.0, 4.5, 6.5, 14.0, 16.0, 30.0])   # rad/s2
T_JERK = 0.15                                            # s, jerk phase
LIFE_H = 20000.0                                         # required L10 of reducers at the reference duty
ETA_RV, ETA_CSG = 0.80, 0.70
