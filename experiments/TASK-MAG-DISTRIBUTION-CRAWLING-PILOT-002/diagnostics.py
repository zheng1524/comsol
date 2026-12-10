"""Check the scored-field diagnostics against the snapshots, independently of evaluate()."""
import argparse
import json
from pathlib import Path
import numpy as np
from design import CFG


def main(folder):
    def loadcase(name):
        return json.loads((folder/(name+".json")).read_text())
    def reactions(name):
        s=np.load(folder/(name+".npz"))
        t0=int(s["t0"])
        weight=s["mass_kg"].sum()*CFG["g_m_s2"]
        ratio=s["support_Ns"][t0+1:].sum()/(weight*(s["time_s"][-1]-s["time_s"][t0]))
        return ratio
    baseline=loadcase("drive25_pos")
    weak=[loadcase(n) for n in ("weak_inherit18","weak_inherit34")]
    inherit=all(r["design_sha"]==baseline["design_sha"] and r["step_mm"]==baseline["step_mm"]
                and r["module_origins"]==baseline["module_origins"] for r in weak)
    free=np.load(folder/"weak_free.npz")
    drift=float(np.ptp(free["com_mm"][:,0]))
    stats=dict(inheritance_same_labels_positions_and_cycle_outputs=inherit,
               free_max_minus_min_xcom_mm=drift,no_field_mean_mm=loadcase("no_field")["mean_mm"],
               no_field_mean_support_over_weight=reactions("no_field"),
               softer_module_strain=baseline["peak_module_strain"],
               doubled_modulus_strain=loadcase("weak_stiff")["peak_module_strain"],
               nominal_mass_mg=baseline["mass_mg"],heavier_mass_mg=loadcase("weak_heavy")["mass_mg"])
    primary_free=np.load(folder/"primary_free.npz")
    stats.update(primary_no_field_mm=loadcase("primary_no_field")["mean_mm"],
                 primary_free_x_range_mm=float(np.ptp(primary_free["com_mm"][:,0])),
                 primary_static_support_over_weight=reactions("primary_no_field"),
                 primary_module_strain=loadcase("visc_finer")["peak_module_strain"],
                 primary_double_stiffness_strain=loadcase("primary_stiff")["peak_module_strain"],
                 primary_heavier_step_mm=loadcase("primary_heavy")["mean_mm"])
    if not inherit or drift>1e-8 or abs(stats["no_field_mean_support_over_weight"]-1)>1e-3:
        raise RuntimeError(stats)
    (folder/"diagnostics.json").write_text(json.dumps(stats,indent=2),encoding="utf8")
    print(stats)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("folder",type=Path)
    main(p.parse_args().folder)

