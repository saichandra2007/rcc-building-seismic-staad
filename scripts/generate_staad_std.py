from typing import Dict, Tuple
from .building_data import BuildingParams
from .seismic_is1893 import compute_seismic_analysis, wall_udl_kn_m


def build_staad_std(p: BuildingParams) -> str:
    xs = [0.0]
    for b in p.bay_lengths_x_m:
        xs.append(xs[-1] + b)
    zs = [0.0]
    for b in p.bay_lengths_z_m:
        zs.append(zs[-1] + b)
    ys = p.floor_elevations_m()

    nx, ny, nz = len(xs), len(ys), len(zs)
    node_id: Dict[Tuple[int, int, int], int] = {}
    coords = []
    nid = 1
    for j, y in enumerate(ys):
        for k, z in enumerate(zs):
            for i, x in enumerate(xs):
                node_id[(i, j, k)] = nid
                coords.append((nid, x, y, z))
                nid += 1

    # Members: columns (vertical), X-beams, Z-beams
    cols = []
    x_beams_ext = []
    x_beams_int = []
    z_beams_ext = []
    z_beams_int = []
    roof_perim_beams = []
    mid = 1

    for j in range(ny - 1):
        for k in range(nz):
            for i in range(nx):
                cols.append((mid, node_id[(i, j, k)], node_id[(i, j + 1, k)]))
                mid += 1

    for j in range(1, ny):
        is_roof = (j == ny - 1)
        for k in range(nz):
            for i in range(nx - 1):
                m = (mid, node_id[(i, j, k)], node_id[(i + 1, j, k)])
                if k == 0 or k == nz - 1:
                    x_beams_ext.append(m)
                    if is_roof:
                        roof_perim_beams.append(mid)
                else:
                    x_beams_int.append(m)
                mid += 1

        for k in range(nz - 1):
            for i in range(nx):
                m = (mid, node_id[(i, j, k)], node_id[(i, j, k + 1)])
                if i == 0 or i == nx - 1:
                    z_beams_ext.append(m)
                    if is_roof:
                        roof_perim_beams.append(mid)
                else:
                    z_beams_int.append(m)
                mid += 1

    all_beams = x_beams_ext + x_beams_int + z_beams_ext + z_beams_int
    col_ids = [c[0] for c in cols]
    beam_ids = [b[0] for b in all_beams]

    # Non-roof ext/int beam lists for full wall loads vs roof parapet
    roof_ext_set = set(roof_perim_beams)
    floor_ext_beams = [m[0] for m in (x_beams_ext + z_beams_ext) if m[0] not in roof_ext_set]
    floor_int_beams = [m[0] for m in (x_beams_int + z_beams_int) if m[0] <= max(m2[0] for m2 in (x_beams_int + z_beams_int)) - (nx * (nz - 1) + (nx - 1) * nz - len(roof_perim_beams))]
    # Simpler exact filter for floor vs roof internal beams:
    # Roof nodes start at j = ny - 1
    roof_start_nid = node_id[(0, ny - 1, 0)]
    floor_int_beams = [m[0] for m in (x_beams_int + z_beams_int) if m[1] < roof_start_nid]

    clear_h = p.typical_storey_h_m - p.beam_d_m
    w_ext = wall_udl_kn_m(p, p.ext_wall_thick_m, clear_h)
    w_int = wall_udl_kn_m(p, p.int_wall_thick_m, clear_h)
    w_para = wall_udl_kn_m(p, p.int_wall_thick_m, p.parapet_height_m)

    dl_slab_floor = p.slab_thickness_m * p.gamma_conc_kn_m3 + p.floor_finish_kn_m2
    dl_slab_roof = p.slab_thickness_m * p.gamma_conc_kn_m3 + p.roof_treatment_kn_m2
    ll_floor = p.live_load_floor_kn_m2
    ll_roof = p.live_load_roof_kn_m2

    def fmt_id_list(ids):
        lines = []
        cur = []
        for idx in ids:
            cur.append(str(idx))
            if len(cur) == 12:
                lines.append(" ".join(cur) + " -")
                cur = []
        if cur:
            lines.append(" ".join(cur))
        elif lines:
            lines[-1] = lines[-1].rstrip(" -")
        return "\n".join(lines)

    seis = compute_seismic_analysis(p)
    lines = [
        "STAAD SPACE",
        "START JOB INFORMATION",
        "ENGINEER DATE 19-Dec-2026",
        "JOB NAME G+4 RCC BUILDING SEISMIC ZONE III",
        "END JOB INFORMATION",
        "INPUT WIDTH 79",
        "UNIT METER KN",
        "JOINT COORDINATES",
    ]
    for nid_, x, y, z in coords:
        lines.append(f"{nid_} {x:.3f} {y:.3f} {z:.3f};")

    lines.append("MEMBER INCIDENCES")
    for m in cols + all_beams:
        lines.append(f"{m[0]} {m[1]} {m[2]};")

    lines.append("DEFINE MATERIAL START")
    lines.append("ISOTROPIC M25_CONCRETE")
    lines.append(f"E {p.e_conc_kpa:.1f}")
    lines.append("POISSON 0.17")
    lines.append(f"DENSITY {p.gamma_conc_kn_m3:.2f}")
    lines.append("ALPHA 1e-05")
    lines.append(f"DAMP {p.damping_ratio:.2f}")
    lines.append("TYPE CONCRETE")
    lines.append(f"STRENGTH FCU {p.fck_mpa * 1000.0:.0f}")
    lines.append("END DEFINE MATERIAL")

    lines.append("MEMBER PROPERTY AMERICAN")
    lines.append(f"{fmt_id_list(col_ids)} PRIS YD {p.col_d_m:.2f} ZD {p.col_b_m:.2f}")
    lines.append(f"{fmt_id_list(beam_ids)} PRIS YD {p.beam_d_m:.2f} ZD {p.beam_b_m:.2f}")

    lines.append("CONSTANTS")
    lines.append("MATERIAL M25_CONCRETE ALL")

    lines.append("SUPPORTS")
    base_ids = [node_id[(i, 0, k)] for k in range(nz) for i in range(nx)]
    lines.append(f"{fmt_id_list(base_ids)} FIXED")

    # Seismic Definition IS 1893:2016 Zone III
    lines.append("DEFINE 1893 LOAD")
    lines.append(f"ZONE {p.zone_factor_z:.2f} RF {p.response_reduction_r:.1f} I {p.importance_factor_i:.1f} SS {p.soil_type} ST 1 DM {p.damping_ratio:.2f} PX {seis.ta_bare_x_s:.3f} PZ {seis.ta_bare_z_s:.3f}")
    lines.append("SELFWEIGHT 1")
    lines.append("MEMBER WEIGHT")
    lines.append(f"{fmt_id_list(floor_ext_beams)} UNI {w_ext:.3f}")
    lines.append(f"{fmt_id_list(floor_int_beams)} UNI {w_int:.3f}")
    lines.append(f"{fmt_id_list(roof_perim_beams)} UNI {w_para:.3f}")
    lines.append("FLOOR WEIGHT")
    for j in range(2, ny - 1):
        y = ys[j]
        lines.append(f"YRANGE {y - 0.05:.2f} {y + 0.05:.2f} FLOAD {dl_slab_floor + 0.25 * ll_floor:.3f} XRANGE 0 {p.total_x_m():.2f} ZRANGE 0 {p.total_z_m():.2f}")
    y_roof = ys[-1]
    lines.append(f"YRANGE {y_roof - 0.05:.2f} {y_roof + 0.05:.2f} FLOAD {dl_slab_roof:.3f} XRANGE 0 {p.total_x_m():.2f} ZRANGE 0 {p.total_z_m():.2f}")

    # Primary Load Cases
    lines.append("LOAD 1 LOADTYPE Seismic  TITLE EQ+X (IS 1893 ZONE III)")
    lines.append("1893 LOAD X 1")
    lines.append("LOAD 2 LOADTYPE Seismic  TITLE EQ+Z (IS 1893 ZONE III)")
    lines.append("1893 LOAD Z 1")

    lines.append("LOAD 3 LOADTYPE Dead  TITLE DEAD LOAD (IS 875 PART 1)")
    lines.append("SELFWEIGHT Y -1")
    lines.append("MEMBER LOAD")
    lines.append(f"{fmt_id_list(floor_ext_beams)} UNI GY -{w_ext:.3f}")
    lines.append(f"{fmt_id_list(floor_int_beams)} UNI GY -{w_int:.3f}")
    lines.append(f"{fmt_id_list(roof_perim_beams)} UNI GY -{w_para:.3f}")
    lines.append("FLOOR LOAD")
    for j in range(2, ny - 1):
        y = ys[j]
        lines.append(f"YRANGE {y - 0.05:.2f} {y + 0.05:.2f} FLOAD -{dl_slab_floor:.3f} XRANGE 0 {p.total_x_m():.2f} ZRANGE 0 {p.total_z_m():.2f}")
    lines.append(f"YRANGE {y_roof - 0.05:.2f} {y_roof + 0.05:.2f} FLOAD -{dl_slab_roof:.3f} XRANGE 0 {p.total_x_m():.2f} ZRANGE 0 {p.total_z_m():.2f}")

    lines.append("LOAD 4 LOADTYPE Live  TITLE LIVE LOAD (IS 875 PART 2)")
    lines.append("FLOOR LOAD")
    for j in range(2, ny - 1):
        y = ys[j]
        lines.append(f"YRANGE {y - 0.05:.2f} {y + 0.05:.2f} FLOAD -{ll_floor:.3f} XRANGE 0 {p.total_x_m():.2f} ZRANGE 0 {p.total_z_m():.2f}")
    lines.append(f"YRANGE {y_roof - 0.05:.2f} {y_roof + 0.05:.2f} FLOAD -{ll_roof:.3f} XRANGE 0 {p.total_x_m():.2f} ZRANGE 0 {p.total_z_m():.2f}")

    # 13 IS 456:2000 & IS 1893:2016 Factored Load Combinations
    combos = [
        (101, "1.5(DL+LL)", [(3, 1.5), (4, 1.5)]),
        (102, "1.2(DL+LL+EQX)", [(3, 1.2), (4, 1.2), (1, 1.2)]),
        (103, "1.2(DL+LL-EQX)", [(3, 1.2), (4, 1.2), (1, -1.2)]),
        (104, "1.2(DL+LL+EQZ)", [(3, 1.2), (4, 1.2), (2, 1.2)]),
        (105, "1.2(DL+LL-EQZ)", [(3, 1.2), (4, 1.2), (2, -1.2)]),
        (106, "1.5(DL+EQX)", [(3, 1.5), (1, 1.5)]),
        (107, "1.5(DL-EQX)", [(3, 1.5), (1, -1.5)]),
        (108, "1.5(DL+EQZ)", [(3, 1.5), (2, 1.5)]),
        (109, "1.5(DL-EQZ)", [(3, 1.5), (2, -1.5)]),
        (110, "0.9DL+1.5EQX", [(3, 0.9), (1, 1.5)]),
        (111, "0.9DL-1.5EQX", [(3, 0.9), (1, -1.5)]),
        (112, "0.9DL+1.5EQZ", [(3, 0.9), (2, 1.5)]),
        (113, "0.9DL-1.5EQZ", [(3, 0.9), (2, -1.5)]),
    ]
    for cid, title, terms in combos:
        lines.append(f"LOAD COMB {cid} {title}")
        lines.append(" ".join(f"{lc} {fac:.2f}" for lc, fac in terms))

    lines.extend([
        "PERFORM ANALYSIS PRINT STATICS CHECK",
        "LOAD LIST 101 TO 113",
        "START CONCRETE DESIGN",
        "CODE INDIAN",
        f"FC {p.fck_mpa * 1000.0:.0f} ALL",
        f"FYMAIN {p.fy_mpa * 1000.0:.0f} ALL",
        "FYSEC 415000 ALL",
        "MAXMAIN 25 ALL",
        "MINMAIN 12 ALL",
        "RATIO 4 ALL",
        f"DESIGN BEAM {fmt_id_list(beam_ids)}",
        f"DESIGN COLUMN {fmt_id_list(col_ids)}",
        "END CONCRETE DESIGN",
        "FINISH",
    ])
    return "\n".join(lines) + "\n"
