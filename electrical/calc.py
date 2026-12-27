"""Electrical calculations: supply, protective devices, 24 V budget, cabinet heat, cable list. -> out/electrical.json, electrical/*.csv"""
import sys, json, csv; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from arm.design import *
M = json.load(open(ROOT / 'out/mech.json')); PW = M['power']; HERE = ROOT / 'electrical'
AXM = [('A2', 'AX8206-0200', (0, 1)), ('A3', 'AX8206-0200', (2, 3)), ('A4', 'AX8206-0200', (4, 5))]
def heat():
    """AX8620: 8 W + 6 W/kW, AX8206: 12 W + 11 W/A of output current (AX8000 manual, technical data)"""
    r = {'A1 AX8620': 8 + 6 * PW['Pavg'] / 1e3}
    for t, n, ax in AXM: r[f'{t} {n}'] = 12 + 11 * sum(PW['Irms'][j] for j in ax)
    p24 = sum(x[2] for x in loads()) * 24; r['T1 24 V supply (92 %)'] = p24 * (1 / .92 - 1); r['K1 IPC'] = 35.; r['Terminals, relays, contactors'] = 25.; r['Regenerated energy in the internal resistor'] = -PW['Pregen_avg']; return r
def loads():
    """24 V circuits: (fuse, load, rated current A, breaker A). Brake currents from the BFK458 and AM8000 catalogues."""
    return [('F11', 'AX8620 and AX8206 control supply', .12 + 3 * .30, 6), ('F12', 'Holding brakes in the motors, through the AX bridge', 3 * .54 + 3 * .30, 6), ('F13', 'External brakes Y1 to Y3 through EL2912', 1.0 + 1.7 + 1.0, 6), ('F14', 'IPC and operator panel', 2.5, 6), ('F15', 'TwinSAFE and standard I/O', 1.0, 4), ('F16', 'Sensors, gate switch, lamps', .8, 2), ('F17', 'Camera and lens control outlet at the flange', 2.0, 4)]
def cables():
    c = []; arm = [.3, .9, 2.2, 2.9, 3.5, 3.8]; con = ['M12-size M23 OCT'] * 6
    for j in range(6): c.append([f'W{11+j}', f'A{2+j//2} axis {j%2+1}', f'M{j+1}', 'OCT motor cable 4G1.5 + (2x0.75) + (2x AWG22), drag chain and torsion rated', f'{9 + arm[j]:.1f}', 'shield on both ends, full contact'])
    for k, (y, i, l) in enumerate((('Y1', 1.0, .3), ('Y2', 1.7, .9), ('Y3', 1.0, 2.2))): c.append([f'W{21+k}', f'K{21+k} EL2912', f'{y} BFK458 J{k+1}', '3G1.0 PUR, robot rated', f'{9 + l:.1f}', f'{i} A at 24 V, drop {2*(9+l)*.0195*i:.2f} V'])
    c += [['W01', 'mains outlet 3/N/PE 400 V 16 A', 'Q1', 'H07RN-F 5G2.5', '5.0', 'CEE plug 16 A'], ['W31', 'S1, S2', 'K11 EL1904', '4 x (4x0.5) shielded', '15.0', 'two-channel, test pulses'], ['W32', 'B1 gate switch', 'K12 EL1904', '8x0.34 M12', '15.0', 'coded RFID switch, two OSSD'], ['W33', 'P1 pendant', 'X3', '12x0.25 + Cat 5e', '10.0', 'to K12 and K13: S3 e-stop, S4 enabling switch, S5 mode key'], ['W41', 'X17 cabinet', 'X7 flange', '12x0.25 + 75 ohm coax + Cat 6A, torsion rated', '13.5', 'camera, lens and video, customer interface'], ['W51', 'PE bar', 'pedestal M10', 'H07V-K 16 mm2 green-yellow', '9.0', 'equipotential bonding'], ['W52', 'pedestal', 'turret, upper arm, forearm', '6 mm2 braid across each joint', '0.4', 'bonding across the reducer grease film']]
    return c
def terminals():
    t = []; n = 1
    for x, s, a, b in [('X1', 'L1', 'mains', 'Q1:1'), ('X1', 'L2', 'mains', 'Q1:3'), ('X1', 'L3', 'mains', 'Q1:5'), ('X1', 'N', 'mains', 'T1 filter'), ('X1', 'PE', 'mains', 'PE bar'), *[('X2', f'{f[0]}+', f[1], f'{f[0]}:2') for f in loads()], *[('X2', f'{f[0]}-', f[1], '0 V bar') for f in loads()], *[('X4', f'Y{k}+', f'brake J{k}', f'K{20+k}:1') for k in (1, 2, 3)], *[('X4', f'Y{k}-', f'brake J{k}', f'K{20+k}:2') for k in (1, 2, 3)], *[('X5', f'{s}.{c}{e}', d, f'{k}') for s, d, k in (('S1', 'emergency stop, cabinet', 'K11'), ('S2', 'emergency stop, gate', 'K11'), ('S3', 'emergency stop, pendant', 'K12'), ('B1', 'gate switch', 'K12'), ('S4', 'enabling switch', 'K13'), ('S5', 'mode selector', 'K13'), ('S6', 'reset outside the fence', 'K14')) for c in (1, 2) for e in 'ab']]: t.append([x, n, s, a, b]); n += 1
    return t
def run():
    L = loads(); I24 = sum(x[2] for x in L); H = heat(); Q = sum(H.values()); A = 1.8 * .8 * (.8 + .3) + 1.4 * .8 * .3      # free-standing on the wall, IEC 60890 effective surface, 800 x 800 x 300
    dT = Q / (5.5 * A); V = 3.1 * Q / 10; cosphi = .95; Ipk = PW['Ppk'] / (np.sqrt(3) * 400 * .7); Iav = PW['Pavg'] / (np.sqrt(3) * 400 * .7); ups = I24 * 24; Est = 1.0 * (ups)
    out = dict(I24=I24, P24=I24 * 24, psu=20, heat=H, Q=Q, area=A, dT=dT, airflow=V, Ipk=Ipk, Iav=Iav, leak=3 * 3.5 + 4.5, sumA=[sum(PW['Irms'][j] for j in ax) for *_, ax in AXM], pkA=[sum(PW['Ipk'][j] for j in ax) for *_, ax in AXM], cable=sum(float(c[4]) for c in cables() if c[0][:2] == 'W1'), Idc_brk=3 * .54 + 3 * .3, ups_s=1.0, ups_C=2 * ups * 1.0 / (24**2 - 20**2), Zs_max=230 / (10 * 16))
    json.dump(out, open(ROOT / 'out/electrical.json', 'w'), indent=1, default=float)
    for n, h, r in (('cable_list', ['Cable', 'From', 'To', 'Type', 'Length m', 'Remark'], cables()), ('terminal_plan', ['Strip', 'No.', 'Signal', 'Field side', 'Cabinet side'], terminals()), ('fuses_24V', ['Fuse', 'Circuit', 'Load A', 'Breaker A'], L)):
        with open(HERE / f'{n}.csv', 'w', newline='') as f: w = csv.writer(f); w.writerow(h); w.writerows(r)
    return out
if __name__ == '__main__': print(json.dumps(run(), indent=1, default=float))
