"""Safety file calculations: risk assessment table, required and reached performance level, protective distances. -> out/safety.json, safety/*.csv
PFHd of redundant subsystems by the IEC 62061 formula for a two-channel architecture with diagnostics. Values marked (S) are supplier values that the purchasing department has to confirm with a certificate."""
import json, csv, math, numpy as np; from arm.spec import *
H = 5000.; YEAR = 8760.; BETA, T1 = .02, 20 * YEAR                       # operating hours per year, common cause factor, mission time
def lam(B10d, nop): return .1 * nop / B10d / YEAR                      # dangerous failures per hour from B10d and operations per year
def oo2(l, DC, T2, l2=None): l2 = l2 or l; return (1 - BETA)**2 * (l * l2 * DC * T2 + l * l2 * (1 - DC) * T1) + BETA * (l + l2) / 2
def pl(p): return 'e' if p < 1e-7 else 'd' if p < 1e-6 else 'c' if p < 3e-6 else 'b' if p < 1e-5 else 'a'
CERT = 5e-9                                                              # budget for each certified SIL 3 element, 5 % of the SIL 3 limit (S)
ENC = 1e-7                                                               # budget for the safe encoder, 10 % of the SIL 2 limit (S)
B = dict(estop=1e5, enable=1e5, mode=1e5, brake=1e6)                     # B10d: contacts ISO 13849-1 table C.1, brakes assumed (S)
N = dict(estop=2 * 250, enable=60 * 250, mode=10 * 250, brake=20 * H)    # operations per year: 2 per day, 60 per day, 10 per day, 20 per hour
def subs():
    es = ('Two-channel contact, cross-checked at each use', oo2(lam(B['estop'], N['estop']), .99, 24 * 30)); en = ('Three-position switch, two channels', oo2(lam(B['enable'], N['enable']), .99, 24))
    md = ('Key switch, two channels', oo2(lam(B['mode'], N['mode']), .99, 24 * 30)); lk = ('Coded guard lock, type 4 (S)', CERT); lo = ('TwinSAFE input, logic, FSoE (S)', 2 * CERT); dr = ('AX8000 safe drive function (S)', CERT); en2 = ('Motor encoder OCT, SIL 2 option (S)', ENC); sb = ('Safe brake outputs (S)', CERT)
    lb = lam(B['brake'], N['brake']); b2 = ('Motor brake and external brake, daily brake test', oo2(lb, .9, 24)); b1 = ('Motor brake alone, daily brake test', lb * (1 - .9) + lb * .9 * 24 / T1)
    return dict(es=es, en=en, md=md, lk=lk, lo=lo, dr=dr, enc=en2, sb=sb, b2=b2, b1=b1)
def functions():
    s = subs(); F = [
     ('SF1', 'Emergency stop', 'Any of three emergency stop buttons starts a controlled stop of all axes (SS1-t, 0.90 s), then STO and closed brakes', 'd', ['es', 'lo', 'dr', 'sb', 'b2']),
     ('SF2', 'Guard door', 'The door stays locked until all axes stand still. Opening it by force starts SS1-t as SF1. Restart only with the reset button outside the fence', 'd', ['lk', 'lo', 'dr', 'sb', 'b2']),
     ('SF3', 'Enabling device', 'In manual mode axes move only while the three-position switch is in the middle position. Release or full press starts SS1-t', 'd', ['en', 'lo', 'dr', 'sb', 'b2']),
     ('SF4', 'Reduced speed', 'In manual mode SLS limits every joint so that no point of arm and camera moves faster than 250 mm/s. Violation leads to STO and closed brakes', 'd', ['enc', 'lo', 'dr', 'sb', 'b2']),
     ('SF5', 'Joint range', 'SLP on J1 to J6, 0.5 degrees outside the software limits. Violation leads to STO and closed brakes', 'd', ['enc', 'lo', 'dr', 'sb', 'b2']),
     ('SF6', 'Holding of J1 to J3', 'Two independent brakes on the input side hold the arm without power, each one alone is strong enough. Brake test once per day', 'd', ['sb', 'b2']),
     ('SF7', 'Holding of J4 to J6', 'Motor brake holds the wrist without power. Falling mass is limited to wrist and camera, 26 kg', 'c', ['sb', 'b1']),
     ('SF8', 'No unexpected start', 'STO and closed brakes whenever the release is missing', 'd', ['lo', 'dr', 'sb', 'b2']),
     ('SF9', 'Mode selection', 'Key switch for automatic and manual mode, only one mode active, change stops the arm', 'd', ['md', 'lo', 'dr'])]
    return [dict(id=i, name=n, text=t, plr=r, subs=[(s[k][0], s[k][1]) for k in ks], pfh=sum(s[k][1] for k in ks), pl=pl(sum(s[k][1] for k in ks))) for i, n, t, r, ks in F]
R_J = [2.45, 2.45, 1.51, .57, .57, .33]                                  # m, largest distance of a point of arm or camera from the joint axis (camera envelope 300 mm in front of the flange, 330 mm across)
V_J = [.070, .070, .055, .020, .020, .015]                               # m/s, share of the 250 mm/s given to each joint
HAZ = [  # id, life phase, hazard, S, F, P, measures, function, residual
 ('H01', 'Automatic', 'Impact or crushing by the moving arm, flange speed up to 5.9 m/s from J1 alone', 2, 1, 2, 'Fence 2.2 m high all round, locked door, emergency stops', 'SF1, SF2', 'Low'),
 ('H02', 'Automatic', 'Person locked in when automatic mode starts', 2, 1, 2, 'Reset button outside with view of the whole cell, escape release on the inside of the door, warning 3 s before the first move', 'SF2, SF8', 'Low'),
 ('H03', 'Manual', 'Impact during teaching, operator within reach', 2, 1, 2, 'Reduced speed, enabling device, 0.5 m free space to walls, training', 'SF3, SF4', 'Medium, warning in manual'),
 ('H04', 'Manual', 'Crushing between upper arm and turret or between forearm and upper arm', 2, 1, 2, 'Self-collision check in the planner, reduced speed, pinch points marked, gaps of 25 mm kept at the hubs', 'SF3, SF4', 'Medium, warning in manual'),
 ('H05', 'All', 'Arm falls after loss of power or brake wear', 2, 1, 2, 'Two brakes on each of J1 to J3, daily brake test, 24 V buffered', 'SF6', 'Low'),
 ('H06', 'All', 'Wrist or camera drops after brake failure on J4 to J6', 1, 2, 2, 'Motor brake with daily test, no work under the camera without support', 'SF7', 'Low'),
 ('H07', 'All', 'Camera head comes loose and is thrown', 2, 1, 2, 'Four M6 12.9 screws with 15 Nm in the ISO 9409-1-63-4-M6 flange, safety cable to flange for the head, torque check in the pre-use list', '', 'Low'),
 ('H08', 'All', 'Arm runs through its end position after a control fault', 2, 1, 2, 'SLP, crush tubes and pads that absorb the full kinetic energy', 'SF5', 'Low'),
 ('H09', 'All', 'Tipping of the base', 2, 1, 1, 'Eight M16 floor anchors, foundation plan, no operation without anchors', '', 'Low'),
 ('H10', 'All', 'Electric shock from 400 V or the 678 V DC link', 2, 1, 2, 'IP54 cabinet with key, protective conductor test, discharge time label, RCD type B upstream if required by the site', '', 'Low'),
 ('H11', 'All', 'Touch voltage because of leakage current above 10 mA', 2, 1, 2, 'Protective conductor 10 mm2 or a second conductor, IEC 60204-1 clause 8.2.6', '', 'Low'),
 ('H12', 'All', 'Burn on motor housings, up to 100 C surface', 1, 1, 1, 'Belt cover and neck covers, hot-surface labels, 30 min cooling before service', '', 'Low'),
 ('H13', 'Maintenance', 'Stored gravity energy when a gearbox, motor or brake is removed', 2, 1, 2, 'Service bracket KR-901, stand under the wrist, work instruction with sequence, brake lock-out', '', 'Medium, warning in manual'),
 ('H14', 'Maintenance', 'Unexpected start during service', 2, 1, 2, 'Lockable main switch, STO, lock-out procedure', 'SF8', 'Low'),
 ('H15', 'Maintenance', 'Pinch at the J5 belt drive', 1, 1, 1, 'Fixed cover with captive screws', '', 'Low'),
 ('H16', 'Maintenance', 'Grease under pressure, skin contact', 1, 1, 1, 'Gloves, grease quantities in the manual, vent screw open', '', 'Low'),
 ('H17', 'Transport', 'Load falls or arm folds during lifting', 2, 1, 2, 'Three slings to an approved lift plan, transport pose, brakes closed, bracket KR-901 fitted', '', 'Low'),
 ('H18', 'Setup', 'Wrong payload data lead to overload or tracking error', 2, 1, 1, 'Controller weighs the payload before the first move and refuses an entry that is more than 3 kg off, torque limit in the planner', 'SF4', 'Low'),
 ('H19', 'Automatic', 'Cable is torn off and hits a person or causes a short circuit', 1, 1, 2, 'Dress pack with strain relief, joint ranges limited to 300 degrees, fuses, fence', '', 'Low'),
 ('H20', 'All', 'Fire from a cable fault or overheated motor', 2, 1, 1, 'Fuses and circuit breakers per loop impedance calculation, motor temperature model in the drive, cable IEC 60332-1', '', 'Low'),
 ('H21', 'All', 'EMC disturbance of drives or camera equipment', 1, 1, 2, 'Shielded motor cable with 360 degree clamp, mains filter, test IEC 61800-3 C3', '', 'Low'),
 ('H22', 'All', 'Manipulated or wrong software', 2, 1, 2, 'Signed boot project, safety project with checksum and password, network without direct internet access, user roles', '', 'Low'),
 ('H23', 'Manual', 'Person cannot be freed after being trapped without power', 2, 1, 2, 'Brake release box with battery for one joint at a time, support instruction, free zone on both sides of the arm', '', 'Medium, warning in manual'),
 ('H24', 'Automatic', 'Filming with people inside the fence', 2, 2, 2, 'Not permitted. The safety concept does not cover people in the working space during automatic mode', '', 'Excluded by intended use')]
def plr(S, F, P): return {(1, 1, 1): 'a', (1, 1, 2): 'b', (1, 2, 1): 'b', (1, 2, 2): 'c', (2, 1, 1): 'c', (2, 1, 2): 'd', (2, 2, 1): 'd', (2, 2, 2): 'e'}[(S, F, P)]
def distances(M):
    ts = max(b['t1'] for b in M); tr = .012 + .010 + .012                # s, door switch, safety logic, drive reaction
    T = ts + tr; reach = REQ['reach'] + .30; fence = reach + .50; door = 1600 * T / 1e3 + .85; arm = max(b['s1'] for b in M)
    return dict(ts=ts, tr=tr, T=T, reach=reach, fence=fence, S_door=door, ss1=.90, s_arm=arm)
def run():
    M = json.load(open(ROOT / 'out/mech.json')); st = M['stops'] if 'stops' in M else M['stopping']; F = functions(); D = distances(st); sls = [v / r * 180 / math.pi for v, r in zip(V_J, R_J)]
    assert abs(sum(V_J) - .25) < 1e-9 and all(f['pl'] >= f['plr'] for f in F), 'performance level not reached'
    json.dump(dict(functions=F, distances=D, sls=sls, V_J=V_J, R_J=R_J, hazards=[dict(id=h[0], phase=h[1], hazard=h[2], S=h[3], F=h[4], P=h[5], plr=plr(*h[3:6]), measures=h[6], sf=h[7], residual=h[8]) for h in HAZ], sub={k: v for k, v in subs().items()}, B=B, N=N, beta=BETA), open(ROOT / 'out/safety.json', 'w'), indent=1)
    w = csv.writer(open(ROOT / 'safety/risk_assessment.csv', 'w')); w.writerow('No.,Life phase,Hazard,S,F,P,PLr,Measures,Safety function,Residual risk'.split(',')); [w.writerow([*h[:6], plr(*h[3:6]), *h[6:]]) for h in HAZ]
    w = csv.writer(open(ROOT / 'safety/safety_functions.csv', 'w')); w.writerow('No.,Name,Description,PLr,PFHd 1/h,PL,Subsystems'.split(',')); [w.writerow([f['id'], f['name'], f['text'], f['plr'], f"{f['pfh']:.2e}", f['pl'], '; '.join(f'{a} {b:.1e}' for a, b in f['subs'])]) for f in F]
    for f in F: print(f['id'], f['name'], 'PLr', f['plr'], 'PFHd %.2e' % f['pfh'], 'PL', f['pl'])
    print({k: round(v, 3) for k, v in D.items()}, 'SLS deg/s', np.round(sls, 2))
if __name__ == '__main__': run()
