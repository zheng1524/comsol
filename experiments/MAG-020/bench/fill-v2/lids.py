"""Alternative K1 upper tools only. Run in the bench checkout. Units are mm."""
import json
import sys
from pathlib import Path

import numpy as np
import trimesh
from manifold3d import Manifold, Mesh, Error

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'src'))
import build as k

B_NAME = 'B2P_open_pack_lid'
C_NAME = 'C2I_first_fill_lid'
GATE = (64., 0., 4.)
VENTS = [(12.35, y, 1.5) for y in (-5.5, 0., 5.5)] + [
    (29.65, 0., 1.5), (51., -5.6, 1.5), (51., 5.6, 1.5)
] + [(86., y, 1.5) for y in (-5.5, 0., 5.5)]
STATIONS = [(17., 18.), (42., 41.)]  # cavity centre, relief centre
WIDTH, DEPTH = 4., 1.


def loaded(path):
    t = trimesh.load_mesh(path)
    assert t.is_volume and t.body_count == 1, path
    m = Manifold(Mesh(np.array(t.vertices, dtype='f4'), np.array(t.faces, dtype='u4')))
    assert m.status() == Error.NoError
    return m


def core_paths(x, slot):
    vents = [(x-4.2, -4., 1.8), (x+4.2, 4., 1.8)]
    cuts = [k.block(slot-WIDTH/2, y0, -.1, slot+WIDTH/2, y1, DEPTH)
            for y0, y1 in [(-17., -5.5), (5.5, 17.)]]
    return vents, cuts


def check_channel(tool, path, base):
    # A continuous solid gauge fits in the open path and intersects the target.
    assert (path ^ tool).volume() < .0001
    assert (path ^ base).volume() > .01


def main():
    old, refs, dims = k.make()
    plate = k.reg('core', 0., 8.)
    cavities = []
    for i, (x, slot) in enumerate(STATIONS):
        centre, _, z, _ = k.cores[i]
        cavity = k.core(i).translate((x-centre, 0., -z))
        cavities.append(cavity)
        vents, slots = core_paths(x, slot)
        plate = k.holes(plate - cavity, vents)
        for cut in slots:
            plate = plate - cut
    # Enlarge the original x64 overflow and add two more vents at either end.
    first = k.holes(old['C2_pocket_former'], [GATE, *VENTS])
    outputs = {B_NAME: plate, C_NAME: first}
    result = {'units': 'mm', 'STL': {n: k.export(HERE, n, m) for n, m in outputs.items()}}
    upper, cap = (loaded(HERE / (name+'.stl')) for name in outputs)
    base, sole, before = [loaded(k.out / (f+'.stl')) for f in
                          ['B1_core_base', 'C1_sole', 'C2_pocket_former']]
    for lower, lid in [(base, upper), (sole, cap)]:
        assert abs((lower ^ lid).volume()) < 1.e-5

    # Extract each connected cast from the assembled, reloaded STL pair.
    # Crop exactly at the outside faces, including pin and bolt holes.
    bc = (k.block(0, -16, -8, 60, 16, 8) - base - upper).decompose()
    cc = (k.block(0, -20, -5, 100, 20, 13) - sole - cap).decompose()
    assert len(bc) == 8 and len(cc) == 9  # 2 + 6, 1 + 8
    casts = sorted([m for m in bc if m.volume() > 1000], key=lambda m: m.bounding_box()[0])
    primary, = [m for m in cc if m.volume() > 1000]
    assert len(casts) == 2
    rows = []
    for (x, slot), cavity, cast in zip(STATIONS, cavities, casts):
        vents, slots = core_paths(x, slot)
        assert (cavity - cast).volume() < .001
        for vx, vy, d in vents:
            check_channel(upper, k.bore(vx, vy, d-.02, 2.6, 8.2), cavity)
        for path in slots:
            check_channel(upper, path, cavity)
        # All excess volume must be accounted for by the intended reliefs.
        extra = cast - cavity
        for vx, vy, d in vents:
            extra = extra - k.bore(vx, vy, d+.001, 1., 9.)
        for path in slots:
            extra = extra - path
        assert extra.volume() < .001
        rows.append(dict(x=x, relief_x=slot, top_vents=vents,
                         net_mm3=cavity.volume(), including_paths_mm3=cast.volume()))
    result['B2P'] = dict(overlap_B1_mm3=(base ^ upper).volume(), independent_casts=len(casts),
                         side_slot_width_depth=[WIDTH, DEPTH], cavities=rows)

    # Verify C2I below the split plane is identical to legacy C2 in both directions.
    bottom = k.block(0, -20, -5, 100, 20, k.S)
    delta = ((cap-before) ^ bottom).volume() + ((before-cap) ^ bottom).volume()
    assert abs(delta) < 1.e-5
    trimmed = primary ^ bottom
    assert abs(trimmed.volume()-dims['first_pour_mm3_excl_overflow']) < .005
    assert len(trimmed.decompose()) == 1
    bosses = [k.core(0, k.FIT), k.board(k.FIT), k.cell(k.FIT), k.core(1, k.FIT)]
    exterior = k.block(0, -20, -5, 100, 20, 17) - refs['body']
    clearance = []
    for x, y, d in [GATE, *VENTS]:
        test = k.bore(x, y, d-.02, k.S-.3, 13.1)
        check_channel(cap, test, trimmed)
        nominal = k.bore(x, y, d, k.S-.25, k.S+.25)
        gap = min(nominal.min_gap(m, 3.) for m in [*bosses, exterior])
        assert gap > .45
        clearance.append(round(gap, 4))
    holes = sum(k.bore(x, y, d, k.S, 13).volume() for x, y, d in [GATE, *VENTS])
    assert abs(primary.volume() - trimmed.volume() - holes) < .005
    result['C2I'] = dict(overlap_C1_mm3=(sole ^ cap).volume(), changed_below_split_mm3=delta,
        inlet=GATE, vents=VENTS, split_clearances_gate_then_vents=clearance,
        net_mm3=trimmed.volume(), through_holes_mm3=holes, including_paths_mm3=primary.volume(),
        nominal_min_under_PCB_mm=dims['insert_gaps_mm_capped_at_10']['outside_board'])
    (HERE / 'checks.json').write_text(json.dumps(result, indent=2)+'\n', encoding='utf-8')
    print(json.dumps(result['C2I']))
    print('PASS | B1/B2P: two independent casts. C1/C2I: one cast, unchanged pockets.')


if __name__ == '__main__':
    main()
