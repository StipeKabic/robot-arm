"""Service bracket KR-901: locks J2 at 90 degrees through the threads in the stop wedge and in the shoulder hub. -> cad/step/KR-901.step, interference check in the service pose"""
from cad.robot import *; from cadquery import exporters
def bracket():
    y0, zp_ = 76., Z - 103.
    b = fuse(box(-45, 45, y0, y0 + 12, Z - 145, zp_), box(-45, 45, y0, 140, zp_ - 12, zp_), *[cq.Workplane('YZ', origin=(x, 0, 0)).polyline([(y0 + 11, Z - 145), (y0 + 11, zp_ - 11), (138, zp_ - 11)]).close().extrude(8).val() for x in (-45, 37)])
    b = b.cut(box(-46, 46, y0 - 1, y0 + 2, Z - 150, zo1 + 17))          # relief over the rim of the J1 flange
    return cut(b, holes('y', [(-22, Z - 127), (22, Z - 127)], 11, y0 - 1, y0 + 13), holes('z', [(0, 105), (0, 125)], 11, zp_ - 13, zp_ + 1))
if __name__ == '__main__':
    b = bracket(); cq.exporters.export(cq.Workplane(obj=b), str(ROOT_ / 'cad/step/KR-901.step')); print('KR-901, S355J2, mass %.2f kg' % (b.Volume() * 7.85e-6))
    for p in PARTS:
        if p['body'] < 0 or p['body'] > 2 or p['make'] == 'F': continue
        s = p['shape'] if p['body'] < 2 else p['shape'].rotate(cq.Vector(0, 0, Z), cq.Vector(0, 1, Z), -90)
        v = s.intersect(b).Volume() if s.BoundingBox().ymax > 70 else 0
        if v > 1: print('overlap', p['no'], round(v), 'mm3')
    print('checked')
