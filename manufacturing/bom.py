"""Bill of materials with budget cost. -> manufacturing/KR12-2000_BOM.xlsx, .csv, out/bom.json. Prices are the author's budget estimates (EUR, net, one prototype set), not quotations."""
import sys, json, csv; from pathlib import Path; sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from arm.design import *; from openpyxl import Workbook; from openpyxl.styles import Font, PatternFill, Alignment, Border, Side; from openpyxl.utils import get_column_letter as L
from cad.robot import PARTS, BOLTS
MASS = {}
for x in PL: MASS.setdefault(x['no'], []).append(x)
ORD = {'C-101': ('Nabtesco', 'RV-60N-145.61, solid series, with output bolts per catalogue', 1950), 'C-102': ('Nabtesco', 'RV-125N-145.61', 2700), 'C-103': ('Nabtesco', 'RV-42N-164.07', 1600), 'C-104': ('Harmonic Drive SE', 'CSG-25-100-2UH', 1550), 'C-105': ('Harmonic Drive SE', 'CSG-25-100-2UH', 1550), 'C-106': ('Harmonic Drive SE', 'CSG-17-50-2UH', 1200),
       'C-111': ('Beckhoff', 'AM8041-1EH1, OCT multi-turn SIL 2, holding brake, key', 1250), 'C-112': ('Beckhoff', 'AM8044-1JH1, OCT multi-turn SIL 2, holding brake, key', 1500), 'C-113': ('Beckhoff', 'AM8041-1EH1', 1250), 'C-114': ('Beckhoff', 'AM8021-1DH1, OCT multi-turn SIL 2, holding brake, smooth shaft', 880), 'C-115': ('Beckhoff', 'AM8021-1DH1', 880), 'C-116': ('Beckhoff', 'AM8021-1DH1', 880),
       'C-121': ('Kendrion INTORQ', 'BFK458-08E, 8 Nm, 24 V, hub bore 20, microswitch', 260), 'C-122': ('Kendrion INTORQ', 'BFK458-12E, 18 Nm, 24 V, hub bore 25, microswitch', 380), 'C-123': ('Kendrion INTORQ', 'BFK458-08E, 5 Nm, 24 V, hub bore 20, microswitch', 260), 'C-131': ('SKF', '6001-2RS1', 6), 'C-132': ('Maedler or equal', 'HTD 28-5M-09, bore 12 H7, keyway', 18), 'C-133': ('Maedler or equal', 'HTD 28-5M-09, bore 9 H7, clamping hub', 26), 'C-134': ('Gates', 'PowerGrip HTD 375-5M-09', 9)}
MADE = {'KR-001': 1700, 'KR-101': 1450, 'KR-102': 210, 'KR-103': 520, 'KR-201': 2900, 'KR-202': 210, 'KR-203': 560, 'KR-204': 45, 'KR-301': 3900, 'KR-302': 210, 'KR-303': 510, 'KR-304': 70, 'KR-305': 160, 'KR-401': 2600, 'KR-402': 480, 'KR-403': 260, 'KR-404': 60, 'KR-405': 140, 'KR-501': 1650, 'KR-502': 390, 'KR-503': 190, 'KR-504': 280, 'KR-505': 190, 'KR-601': 1380, 'KR-602': 250, 'KR-603': 340, 'KR-111': 18, 'KR-211': 16, 'KR-311': 9, 'KR-411': 12, 'KR-412': 8, 'KR-511': 12, 'KR-512': 8, 'KR-611': 12, 'KR-612': 8}
CAB = [('E-101', 'Supply module', 'Beckhoff', 'AX8620-0000-0104', 1, 950), ('E-102', 'Two-axis module, TwinSAFE Safe Motion', 'Beckhoff', 'AX8206-0200-0104', 3, 1750), ('E-103', 'Industrial PC with TwinCAT 3 licences (PLC, NC, C++, Safety)', 'Beckhoff', 'C6030 or C6032', 1, 3900), ('E-104', 'EtherCAT coupler, standard I/O, end cap', 'Beckhoff', 'EK1100, EL1008, EL2008, EL9011', 1, 260), ('E-105', 'TwinSAFE logic', 'Beckhoff', 'EL6910', 1, 260), ('E-106', 'Safe inputs', 'Beckhoff', 'EL1904', 4, 190), ('E-107', 'Safe outputs for the brakes', 'Beckhoff', 'EL2912', 3, 230), ('E-108', '24 V DC 20 A supply and buffer module', 'Phoenix Contact or equal', '20 A, buffer 1 s', 1, 620), ('E-109', 'Main switch, RCD type B 40 A / 300 mA, breakers', 'Doepke, Eaton or equal', 'see KR-E02, KR-E03', 1, 690), ('E-110', 'Cabinet 800 x 800 x 300 IP54, plate, fan, ducts, terminals', 'Rittal or equal', 'AX 1180 class', 1, 880), ('E-111', 'OCT motor cables, robot rated', 'Beckhoff', 'ZK4500 series, 6 pieces, see KR-E07', 1, 1450), ('E-112', 'Brake, safety, camera and bonding cables, hose package', 'igus, Lapp or equal', 'see KR-E07', 1, 780), ('E-113', 'Pendant with enabling switch and e-stop, mode key', 'Keba, Schmersal or equal', '', 1, 1500), ('E-114', 'E-stops, reset, RFID gate switch, lamps, horn', 'Pilz, Schmersal or equal', '', 1, 690)]
SITE = [('S-101', 'Fence 2.2 m high, 23 m, one gate', 'Axelent or equal', 'mesh 50 x 50, to ISO 13857', 1, 2900), ('S-102', 'Floor anchors M16, class 8.8, bonded', 'Hilti, Fischer or equal', '8 pieces, hef 125 mm', 1, 120), ('S-103', 'Service kit: bracket KR-901, adjustable stand, brake release box, crush-tube set, gauges', 'made', '', 1, 450)]
WORK = [('W-101', 'Assembly and wiring', 90, 45), ('W-102', 'Commissioning, calibration, FAT', 80, 55), ('W-103', 'Brake, safety and EMC tests, documentation', 60, 60)]
def rows():
    R = []; seen = set()
    for p in PARTS:
        n = p['no']
        if p['make'] == 'F' or n in seen: continue
        seen.add(n); it = MASS[n]; m = sum(x['m'] for x in it); b = p['make'] == 'B'; mf, od, c = ORD[n] if b else ('to drawing', n if n not in ('KR-111', 'KR-211', 'KR-311', 'KR-411', 'KR-412', 'KR-511', 'KR-512', 'KR-611', 'KR-612', 'KR-204', 'KR-304', 'KR-404', 'KR-505') else 'KR-SM1', MADE[n]); q = p['qty']; R.append([n, p['name'], q, p['mat'] or '', mf, od, round(m, 3), c, c * q, 'Bought, mechanical' if b else 'Made'])
    for b in BOLTS: f = MASS['F-' + b['id']][0]; c = {4: .35, 5: .4, 6: .5, 8: .8, 10: 1.3, 12: 1.6}[b['d']]; R.append(['F-' + b['id'], b['desc'], b['n'], b['grade'], 'ISO 4762', f"M{b['d']} x {b['L']}", round(f['m'], 3), c, round(c * b['n'], 2), 'Fasteners'])
    R.append(['A-001', 'Seals, O-rings, grease RV and SK-1A, adhesive, paint', 1, '', 'Nabtesco, Harmonic Drive, Loctite', 'see the assembly manual', round(sum(x['m'] for x in PL if x['no'].endswith('02') and x['no'][0] == 'A'), 2), 420, 420, 'Bought, mechanical'])
    for c, g in ((CAB, 'Electrical'), (SITE, 'Site')): R += [[a, b, q, '', m, o, '', e, e * q, g] for a, b, m, o, q, e in c]
    R += [[a, b, h, 'hours', '', '', '', r, h * r, 'Labour'] for a, b, h, r in WORK]; return R
def status(r):
    """Where the order data come from. 'confirm' marks entries from experience that were not checked against a data sheet."""
    n = r[0]
    if r[9] == 'Labour': return ''
    if r[9] == 'Made': return 'drawing'
    if r[9] == 'Fasteners': return 'standard'
    if n in ('C-101', 'C-102', 'C-103'): return 'manual, confirm exact ratio'
    return 'manual' if n < 'C-131' and n[0] == 'C' or n in ('E-101', 'E-102') else 'confirm'
def build():
    R = rows(); H = ['No.', 'Name', 'Qty', 'Material / grade', 'Manufacturer', 'Order data', 'Mass kg (total)', 'Unit EUR', 'Sum EUR', 'Group', 'Order data status']; wb = Workbook(); w = wb.active; w.title = 'BOM'; w.append(H); thin = Side(style='thin', color='BBBBBB')
    for r in R: w.append(r + [status(r)]); k = w.max_row; w[f'I{k}'] = f'=C{k}*H{k}'
    n = w.max_row; w.append([]); w.append(['', 'Total', '', '', '', '', f'=SUM(G2:G{n})', '', f'=SUM(I2:I{n})']); 
    for c in w[1]: c.font = Font(bold=True, color='FFFFFF'); c.fill = PatternFill('solid', fgColor='2F3E4E'); c.alignment = Alignment(wrap_text=True, vertical='center')
    for i, x in enumerate((9, 46, 6, 18, 24, 48, 10, 10, 11, 18, 26), 1): w.column_dimensions[L(i)].width = x
    for row in w.iter_rows(min_row=2, max_row=n): row[7].number_format = row[8].number_format = '#,##0.00'; row[6].number_format = '0.000'
    w.freeze_panes = 'C2'; w.auto_filter.ref = f'A1:K{n}'; w[f'B{n+2}'].font = w[f'G{n+2}'].font = w[f'I{n+2}'].font = Font(bold=True); w[f'I{n+2}'].number_format = '#,##0'; w[f'G{n+2}'].number_format = '0.00'
    G = ['Made', 'Bought, mechanical', 'Fasteners', 'Electrical', 'Site', 'Labour']; s = wb.create_sheet('Summary'); s.append(['Group', 'Sum EUR']); [s.append([g, f"=SUMIF(BOM!J2:J{n},A{i},BOM!I2:I{n})"]) for i, g in enumerate(G, 2)]; s.append(['Total', f'=SUM(B2:B{len(G)+1})']); s.append([]); s.append(['Prices are budget estimates for one prototype set, net, not quotations. Expect +-30 %.']); s.column_dimensions['A'].width = 26; s.column_dimensions['B'].width = 14
    for c in s[1]: c.font = Font(bold=True)
    for i in range(2, len(G) + 3): s[f'B{i}'].number_format = '#,##0'
    wb.save(ROOT / 'manufacturing/KR12-2000_BOM.xlsx')
    with open(ROOT / 'manufacturing/KR12-2000_BOM.csv', 'w', newline='') as f: c = csv.writer(f); c.writerow(H); c.writerows([r + [status(r)] for r in R])
    O = {g: sum(r[8] for r in R if r[9] == g) for g in G}; O['Total'] = sum(O.values()); O['rows'] = R; O['m_check'] = sum(r[6] for r in R if r[6] != ''); json.dump(O, open(ROOT / 'out/bom.json', 'w'), indent=0); return O
if __name__ == '__main__': o = build(); print({k: round(v, 1) for k, v in o.items() if k != 'rows'}, len(o['rows']), 'lines; arm+pedestal', round(M_TOT, 2), 'cables', round(sum(x['m'] for x in PL if x['no'].endswith('01') and x['no'][0] == 'A'), 2))
