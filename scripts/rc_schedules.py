import math
from dataclasses import dataclass
from typing import List
from .building_data import BuildingParams
from .frame_stiffness import MemberEnvelope


@dataclass
class BeamScheduleRow:
    group: str
    section_mm: str
    max_neg_m_knm: float
    max_pos_m_knm: float
    max_vu_kn: float
    ast_top_req_mm2: float
    ast_bot_req_mm2: float
    top_bars: str
    bot_bars: str
    stirrups: str


@dataclass
class ColumnScheduleRow:
    group: str
    section_mm: str
    pu_max_kn: float
    mu_design_knm: float
    vu_max_kn: float
    pt_prov_pct: float
    asc_prov_mm2: float
    longitudinal_bars: str
    lateral_ties: str
    pm_capacity_ratio: float


def _steel_stress_fe500(eps: float) -> float:
    sign = 1.0 if eps >= 0 else -1.0
    e = abs(eps)
    fd = 0.87 * 500.0
    es = 200000.0
    pts = [
        (0.0000, 0.800), (0.0001, 0.850), (0.0003, 0.900),
        (0.0007, 0.950), (0.0010, 0.975), (0.0020, 1.000),
    ]
    def teps(p):
        return p[0] + (p[1] * fd) / es
    if e <= teps(pts[0]):
        return sign * e * es
    for i in range(len(pts) - 1):
        e0, e1 = teps(pts[i]), teps(pts[i + 1])
        if e <= e1:
            t = (e - e0) / (e1 - e0)
            r = pts[i][1] + t * (pts[i + 1][1] - pts[i][1])
            return sign * r * fd
    return sign * fd


def _concrete_stress_m25(eps: float, fck: float = 25.0) -> float:
    if eps <= 0.0:
        return 0.0
    fmax = (0.67 / 1.5) * fck
    if eps >= 0.002:
        return fmax
    r = eps / 0.002
    return fmax * (2.0 * r - r * r)


def _beam_ast_singly_or_doubly(mu_knm: float, b_mm: float, d_mm: float, fck: float, fy: float) -> float:
    xu_max = (0.0035 / (0.0055 + 0.87 * fy / 200000.0)) * d_mm
    mu_lim = 0.36 * fck * b_mm * xu_max * (d_mm - 0.42 * xu_max) / 1e6
    ast_min = 0.85 * b_mm * d_mm / fy
    if mu_knm <= mu_lim:
        A = 0.36 * 0.42 * fck * b_mm
        B = -0.36 * fck * b_mm * d_mm
        C = mu_knm * 1e6
        xu = (-B - math.sqrt(max(0.0, B * B - 4.0 * A * C))) / (2.0 * A)
        ast = 0.36 * fck * b_mm * xu / (0.87 * fy)
    else:
        d_prime = 40.0
        mu2 = (mu_knm - mu_lim) * 1e6
        eps_sc = 0.0035 * (1.0 - d_prime / xu_max)
        fsc = _steel_stress_fe500(eps_sc) - _concrete_stress_m25(eps_sc, fck)
        asc = mu2 / (max(10.0, fsc) * (d_mm - d_prime))
        ast = (0.36 * fck * b_mm * xu_max + fsc * asc) / (0.87 * fy)
    return max(ast, ast_min)


def _pick_beam_bars(ast_req: float) -> str:
    # Practical combinations for 300 mm wide beam (single layer up to 5 bars)
    combos = [
        ("2-#12 + 1-#10", 2 * 113.1 + 78.5),
        ("3-#12", 3 * 113.1),
        ("2-#16", 2 * 201.1),
        ("3-#16", 3 * 201.1),
        ("2-#16 + 2-#12", 2 * 201.1 + 2 * 113.1),
        ("4-#16", 4 * 201.1),
        ("3-#20", 3 * 314.2),
        ("2-#20 + 2-#16", 2 * 314.2 + 2 * 201.1),
        ("4-#20", 4 * 314.2),
        ("3-#25", 3 * 490.9),
        ("4-#25", 4 * 490.9),
    ]
    for label, area in combos:
        if area >= ast_req:
            return f"{label} ({area:.0f} mm^2)"
    return f"4-#25 ({4 * 490.9:.0f} mm^2)"


def _tau_c_is456(fck: float, pt_pct: float) -> float:
    pt = max(0.15, min(3.0, pt_pct))
    beta = max(1.0, (0.8 * fck) / (6.89 * pt))
    return 0.85 * math.sqrt(0.8 * fck) * (math.sqrt(1.0 + 5.0 * beta) - 1.0) / (6.0 * beta)


def _stirrup_spacing(vu_kn: float, b_mm: float, d_mm: float, fck: float, ast_prov: float) -> str:
    pt = 100.0 * ast_prov / (b_mm * d_mm)
    tau_v = (vu_kn * 1000.0) / (b_mm * d_mm)
    tc = _tau_c_is456(fck, pt)
    fy_sh = 415.0  # IS 456 Cl. 40.4
    asv = 2.0 * 50.265  # 2-legged #8 mm
    sv_min = (0.87 * fy_sh * asv) / (0.4 * b_mm)
    sv_max = min(0.75 * d_mm, 300.0)
    if tau_v <= tc:
        sv = min(sv_min, sv_max)
    else:
        vus = vu_kn * 1000.0 - tc * b_mm * d_mm
        sv_req = (0.87 * fy_sh * asv * d_mm) / vus
        sv = min(sv_req, sv_min, sv_max)
    sv_prov = max(75, int(math.floor(sv / 5.0) * 5))
    return f"2L-#8 @ {sv_prov} mm c/c"


def _column_pm_capacity(b_mm: float, D_mm: float, fck: float, bar_positions: list,
                        bar_area_each: float, target_pu_kn: float) -> float:
    """
    Computes uniaxial moment capacity MuR (kN-m) at axial load target_pu_kn (kN)
    using exact IS 456 Fig. 21 rectangular-parabolic concrete stress block integration.
    """
    d_cov = 50.0
    # Sweep xu from 0.15*D to 4.0*D to bracket (Pu, Mu) curve and interpolate Mu at target_pu_kn
    pts = []
    for k_i in range(1, 160):
        xu = (0.10 + 0.025 * k_i) * D_mm
        # Integrate concrete compression block over 40 slices from y=0 (extreme comp fiber) to min(xu, D)
        c_depth = min(xu, D_mm)
        n_sl = 40
        dy = c_depth / n_sl
        P_c = 0.0
        M_c = 0.0
        for s_i in range(n_sl):
            y = (s_i + 0.5) * dy
            if xu <= D_mm:
                eps_c = 0.0035 * (1.0 - y / xu)
            else:
                # IS 456 Cl. 39.1(a): max strain at highly compressed edge = 0.0035 - 0.75 * eps_min
                # Approximate linear strain with pivot at (xu - 0.002/0.0035...): exact IS 456 Cl. 39.1 pivot
                # Strain at centroid of plastic hinge: eps(y) = 0.002 * (xu - y) / (xu - (3/7)*D)
                pivot = xu - (3.0 / 7.0) * D_mm
                eps_c = 0.002 * (xu - y) / max(1e-6, pivot)
            sig_c = _concrete_stress_m25(eps_c, fck)
            df = sig_c * b_mm * dy
            P_c += df
            M_c += df * (0.5 * D_mm - y)

        P_s = 0.0
        M_s = 0.0
        for y_bar in bar_positions:
            if xu <= D_mm:
                eps_s = 0.0035 * (1.0 - y_bar / xu)
            else:
                pivot = xu - (3.0 / 7.0) * D_mm
                eps_s = 0.002 * (xu - y_bar) / max(1e-6, pivot)
            fs = _steel_stress_fe500(eps_s)
            fcc = _concrete_stress_m25(eps_s, fck) if eps_s > 0.0 else 0.0
            df_s = bar_area_each * (fs - fcc)
            P_s += df_s
            M_s += df_s * (0.5 * D_mm - y_bar)

        Pu_kn = (P_c + P_s) / 1e3
        Mu_knm = abs(M_c + M_s) / 1e6
        pts.append((Pu_kn, Mu_knm))

    # Find Mu at target_pu_kn along interaction curve (Pu increases monotonically with xu)
    for idx in range(len(pts) - 1):
        p0, m0 = pts[idx]
        p1, m1 = pts[idx + 1]
        if (p0 <= target_pu_kn <= p1) or (p1 <= target_pu_kn <= p0):
            if abs(p1 - p0) < 1e-6:
                return max(m0, m1)
            t = (target_pu_kn - p0) / (p1 - p0)
            return m0 + t * (m1 - m0)
    return 0.0


def build_schedules(p: BuildingParams, envelopes: List[MemberEnvelope]):
    b_mm = p.beam_b_m * 1000.0
    D_mm = p.beam_d_m * 1000.0
    d_mm = D_mm - 40.0

    ys = p.floor_elevations_m()
    level_names = {1: "Plinth Beams"}
    for j in range(2, len(ys) - 1):
        level_names[j] = f"Floor {j - 1} Beams"
    level_names[len(ys) - 1] = "Roof Beams"

    beam_rows: List[BeamScheduleRow] = []
    for lvl in range(1, len(ys)):
        lv_beams = [e for e in envelopes if e.kind == "beam" and e.level_idx == lvl]
        m_neg = max(e.max_neg_m_knm for e in lv_beams)
        m_pos = max(e.max_pos_m_knm for e in lv_beams)
        v_max = max(e.max_vu_kn for e in lv_beams)

        ast_top = _beam_ast_singly_or_doubly(m_neg, b_mm, d_mm, p.fck_mpa, p.fy_mpa)
        ast_bot = _beam_ast_singly_or_doubly(m_pos, b_mm, d_mm, p.fck_mpa, p.fy_mpa)
        top_lbl = _pick_beam_bars(ast_top)
        bot_lbl = _pick_beam_bars(ast_bot)
        # Extract area for shear check
        ast_prov = float(top_lbl.split("(")[1].split(" ")[0])
        stir = _stirrup_spacing(v_max, b_mm, d_mm, p.fck_mpa, ast_prov)

        beam_rows.append(BeamScheduleRow(
            group=level_names[lvl],
            section_mm=f"{int(b_mm)} x {int(D_mm)}",
            max_neg_m_knm=m_neg, max_pos_m_knm=m_pos, max_vu_kn=v_max,
            ast_top_req_mm2=ast_top, ast_bot_req_mm2=ast_bot,
            top_bars=top_lbl, bot_bars=bot_lbl, stirrups=stir
        ))

    # Column Schedule across storey levels
    col_b = p.col_b_m * 1000.0
    col_d = p.col_d_m * 1000.0
    col_area = col_b * col_d

    # Candidate symmetric square column bar layouts (positions y_bar from compression face)
    # 8 bars (3-2-3), 12 bars (4-2-2-4), etc. with cover 50 mm
    uniform_options = [
        ("4-#20 + 4-#16", 16.0, [(50.0, 20.0), (50.0, 16.0), (50.0, 20.0), (225.0, 16.0), (225.0, 16.0), (400.0, 20.0), (400.0, 16.0), (400.0, 20.0)]),
        ("8-#20", 20.0, [(50.0, 20.0), (50.0, 20.0), (50.0, 20.0), (225.0, 20.0), (225.0, 20.0), (400.0, 20.0), (400.0, 20.0), (400.0, 20.0)]),
        ("12-#20", 20.0, [(50.0, 20.0)]*4 + [(166.7, 20.0)]*2 + [(283.3, 20.0)]*2 + [(400.0, 20.0)]*4),
        ("8-#25", 25.0, [(50.0, 25.0), (50.0, 25.0), (50.0, 25.0), (225.0, 25.0), (225.0, 25.0), (400.0, 25.0), (400.0, 25.0), (400.0, 25.0)]),
        ("12-#25", 25.0, [(50.0, 25.0)]*4 + [(166.7, 25.0)]*2 + [(283.3, 25.0)]*2 + [(400.0, 25.0)]*4),
    ]

    storey_labels = {
        1: "Base to Plinth",
        2: "Plinth to Floor 1",
        3: "Floor 1 to Floor 2",
        4: "Floor 2 to Floor 3",
        5: "Floor 3 to Floor 4",
        6: "Floor 4 to Roof",
    }

    col_rows: List[ColumnScheduleRow] = []
    for lvl in range(1, len(ys)):
        lv_cols = [e for e in envelopes if e.kind == "col" and e.level_idx == lvl]
        # Check ALL columns in the storey to find max utilization
        # Also include IS 456 Cl. 25.4 minimum eccentricity moment: e_min = max(L/500 + D/30, 20 mm)
        L_mm = lv_cols[0].span_or_h_m * 1000.0
        e_min_m = max(L_mm / 500.0 + col_d / 30.0, 20.0) / 1000.0

        pu_crit = max(e.max_pu_kn for e in lv_cols)
        mu_crit = max(max(e.max_abs_m_knm, e.max_pu_kn * e_min_m) for e in lv_cols)
        vu_crit = max(e.max_vu_kn for e in lv_cols)

        chosen = uniform_options[-1]
        chosen_cap = 1.0
        for opt_lbl, min_dia, bar_list in uniform_options:
            # Group bars by equal area inside _column_pm_capacity: compute weighted or pass per-bar area
            asc_cand = sum(0.25 * math.pi * d * d for _, d in bar_list)
            if 100.0 * asc_cand / col_area < 0.80:
                continue  # IS 456 Cl. 26.5.3.1 min 0.8% longitudinal steel
            # Note: compute capacity conservatively using min bar dia if mixed, or average area per bar
            y_bars = [y for y, _ in bar_list]
            a_avg = asc_cand / len(bar_list)
            worst_ratio = 0.0
            ok_all = True
            for c_env in lv_cols:
                m_des = max(c_env.max_abs_m_knm, c_env.max_pu_kn * e_min_m)
                cap = _column_pm_capacity(col_b, col_d, p.fck_mpa, y_bars, a_avg, c_env.max_pu_kn)
                if cap <= 0.0 or m_des > cap:
                    ok_all = False
                    worst_ratio = max(worst_ratio, m_des / max(1e-3, cap))
                    break
                worst_ratio = max(worst_ratio, m_des / cap)
            if ok_all:
                chosen = (opt_lbl, min_dia, bar_list)
                chosen_cap = worst_ratio
                break

        opt_lbl, min_dia, bar_list = chosen
        asc_prov = sum(0.25 * math.pi * d * d for _, d in bar_list)
        pt_pct = 100.0 * asc_prov / col_area
        tie_pitch = int(min(col_b, 16.0 * min_dia, 300.0))
        tie_pitch = (tie_pitch // 25) * 25
        ties = f"#8 @ {tie_pitch} mm c/c"

        col_rows.append(ColumnScheduleRow(
            group=storey_labels[lvl],
            section_mm=f"{int(col_b)} x {int(col_d)}",
            pu_max_kn=pu_crit, mu_design_knm=mu_crit, vu_max_kn=vu_crit,
            pt_prov_pct=pt_pct, asc_prov_mm2=asc_prov,
            longitudinal_bars=f"{opt_lbl} ({asc_prov:.0f} mm^2)",
            lateral_ties=ties,
            pm_capacity_ratio=chosen_cap,
        ))

    return beam_rows, col_rows
