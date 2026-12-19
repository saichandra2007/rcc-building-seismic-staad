import csv
import os

from scripts.building_data import BuildingParams
from scripts.generate_staad_std import build_staad_std
from scripts.seismic_is1893 import compute_seismic_analysis
from scripts.frame_stiffness import analyze_2d_frame
from scripts.rc_schedules import build_schedules
from scripts.plots import write_seismic_drift_svg


def main():
    base_dir = os.path.dirname(__file__)
    model_dir = os.path.join(base_dir, "model")
    out_dir = os.path.join(base_dir, "outputs")
    os.makedirs(model_dir, exist_ok=True)
    os.makedirs(out_dir, exist_ok=True)

    p = BuildingParams()

    # 1. Write STAAD.Pro CONNECT Edition command input file
    std_path = os.path.join(model_dir, "G4_RCC_Building_ZoneIII.std")
    with open(std_path, "w", encoding="utf-8") as f:
        f.write(build_staad_std(p))

    # 2. IS 1893:2016 Equivalent Static Analysis
    seis = compute_seismic_analysis(p)
    seis_csv = os.path.join(out_dir, "seismic_base_shear.csv")
    with open(seis_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["level", "elev_m", "dead_kn", "seis_ll_kn", "wi_kn", "qi_x_kn", "qi_z_kn", "vx_kn", "vz_kn"])
        for r in seis.rows:
            w.writerow([
                r.label, f"{r.elevation_m:.2f}", f"{r.dead_weight_kn:.2f}", f"{r.seismic_ll_kn:.2f}",
                f"{r.seismic_weight_kn:.2f}", f"{r.qi_x_kn:.2f}", f"{r.qi_z_kn:.2f}",
                f"{r.storey_shear_x_kn:.2f}", f"{r.storey_shear_z_kn:.2f}"
            ])

    # 3. Direct Stiffness Frame Analysis along X & Z
    _, drift_x, env_x = analyze_2d_frame(p, seis, direction="X")
    _, drift_z, env_z = analyze_2d_frame(p, seis, direction="Z")

    drift_csv = os.path.join(out_dir, "inter_storey_drift.csv")
    with open(drift_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["level", "elev_m", "storey_h_m", "eqx_disp_mm", "eqx_drift_ratio", "eqz_disp_mm", "eqz_drift_ratio", "limit", "passes"])
        for dx, dz in zip(drift_x, drift_z):
            w.writerow([
                dx.label, f"{dx.elevation_m:.2f}", f"{dx.storey_h_m:.2f}",
                f"{dx.disp_mm:.2f}", f"{dx.drift_ratio:.5f}",
                f"{dz.disp_mm:.2f}", f"{dz.drift_ratio:.5f}",
                "0.00400", dx.passes_is1893 and dz.passes_is1893
            ])

    # 4. IS 456:2000 Beam & Column Reinforcement Schedules (combining X & Z governing envelopes)
    beam_rows, col_rows = build_schedules(p, env_x + env_z)

    beam_csv = os.path.join(out_dir, "beam_reinforcement_schedule.csv")
    with open(beam_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["group", "section_mm", "Mu_neg_kNm", "Mu_pos_kNm", "Vu_max_kN", "Ast_top_mm2", "Ast_bot_mm2", "top_bars", "bot_bars", "stirrups"])
        for b in beam_rows:
            w.writerow([
                b.group, b.section_mm, f"{b.max_neg_m_knm:.2f}", f"{b.max_pos_m_knm:.2f}",
                f"{b.max_vu_kn:.2f}", f"{b.ast_top_req_mm2:.1f}", f"{b.ast_bot_req_mm2:.1f}",
                b.top_bars, b.bot_bars, b.stirrups
            ])

    col_csv = os.path.join(out_dir, "column_reinforcement_schedule.csv")
    with open(col_csv, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["storey", "section_mm", "Pu_max_kN", "Mu_design_kNm", "Vu_max_kN", "pt_pct", "Asc_mm2", "longitudinal_bars", "lateral_ties", "pm_util_ratio"])
        for c in col_rows:
            w.writerow([
                c.group, c.section_mm, f"{c.pu_max_kn:.2f}", f"{c.mu_design_knm:.2f}",
                f"{c.vu_max_kn:.2f}", f"{c.pt_prov_pct:.2f}", f"{c.asc_prov_mm2:.1f}",
                c.longitudinal_bars, c.lateral_ties, f"{c.pm_capacity_ratio:.3f}"
            ])

    write_seismic_drift_svg(seis.rows, drift_x, drift_z, os.path.join(out_dir, "seismic_shear_drift.svg"))

    print(f"Building: {p.name} | {p.total_x_m()}m x {p.total_z_m()}m x {p.total_height_m()}m")
    print(f"Total Seismic Weight W = {seis.total_seismic_weight_kn:.1f} kN | Ta = {seis.ta_bare_x_s:.3f} s | "
          f"Sa/g = {seis.sa_g_x:.2f} | Ah = {seis.ah_x:.4f}")
    print(f"Design Base Shear VB = {seis.base_shear_x_kn:.1f} kN ({100*seis.ah_x:.2f}% of W)")

    print("\n-- Inter-Storey Drift Compliance (IS 1893 Cl. 7.11.1, Limit <= 0.00400) --")
    for dx, dz in zip(drift_x, drift_z):
        ok = "PASS" if (dx.passes_is1893 and dz.passes_is1893) else "FAIL"
        print(f"  {dx.label:12s} | EQX drift={dx.drift_ratio:.5f} | EQZ drift={dz.drift_ratio:.5f} | {ok}")

    print("\n-- Beam Schedule (M25 / Fe500) --")
    for b in beam_rows:
        print(f"  {b.group:14s} | M-={b.max_neg_m_knm:6.1f} kNm, M+={b.max_pos_m_knm:5.1f} kNm, V={b.max_vu_kn:5.1f} kN"
              f" | Top: {b.top_bars} | Bot: {b.bot_bars} | {b.stirrups}")

    print("\n-- Column Schedule (M25 / Fe500) --")
    for c in col_rows:
        print(f"  {c.group:18s} | Pu={c.pu_max_kn:7.1f} kN, Mu={c.mu_design_knm:5.1f} kNm"
              f" | {c.longitudinal_bars} ({c.pt_prov_pct:.2f}%) | {c.lateral_ties} | P-M ratio={c.pm_capacity_ratio:.2f}")

    print(f"\nGenerated STAAD model: {std_path}")
    print(f"Generated CSVs & SVG : {out_dir}")


if __name__ == "__main__":
    main()
