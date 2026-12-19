import math
from dataclasses import dataclass
from typing import Dict, List, Tuple
from .building_data import BuildingParams
from .seismic_is1893 import SeismicSummary, wall_udl_kn_m


@dataclass
class FrameMember:
    mid: int
    kind: str         # "col" or "beam"
    level_idx: int
    bay_or_col_idx: int
    n1: int
    n2: int
    x1: float
    y1: float
    x2: float
    y2: float
    area: float
    iz: float
    e_mod: float
    length: float


@dataclass
class MemberEnvelope:
    mid: int
    kind: str
    level_idx: int
    pos_label: str
    span_or_h_m: float
    max_pu_kn: float
    min_pu_kn: float
    max_vu_kn: float
    max_neg_m_knm: float   # Hogging / end moment magnitude
    max_pos_m_knm: float   # Sagging moment magnitude
    max_abs_m_knm: float


@dataclass
class DriftRow:
    level_idx: int
    label: str
    elevation_m: float
    storey_h_m: float
    disp_mm: float
    drift_mm: float
    drift_ratio: float
    passes_is1893: bool


def _solve_linear(A: List[List[float]], b: List[float]) -> List[float]:
    """Gaussian elimination with partial pivoting."""
    n = len(b)
    M = [row[:] + [b[i]] for i, row in enumerate(A)]
    for col in range(n):
        piv = max(range(col, n), key=lambda r: abs(M[r][col]))
        M[col], M[piv] = M[piv], M[col]
        if abs(M[col][col]) < 1e-14:
            raise RuntimeError("Singular stiffness matrix.")
        inv = 1.0 / M[col][col]
        for j in range(col, n + 1):
            M[col][j] *= inv
        for r in range(n):
            if r != col and abs(M[r][col]) > 1e-15:
                fac = M[r][col]
                for j in range(col, n + 1):
                    M[r][j] -= fac * M[col][j]
    return [M[i][n] for i in range(n)]


def _local_k_and_T(m: FrameMember):
    L = m.length
    c = (m.x2 - m.x1) / L
    s = (m.y2 - m.y1) / L
    EA_L = m.e_mod * m.area / L
    EI = m.e_mod * m.iz
    k1 = 12.0 * EI / (L ** 3)
    k2 = 6.0 * EI / (L ** 2)
    k3 = 4.0 * EI / L
    k4 = 2.0 * EI / L

    kl = [
        [ EA_L,  0.0,  0.0, -EA_L,  0.0,  0.0],
        [  0.0,   k1,   k2,   0.0,  -k1,   k2],
        [  0.0,   k2,   k3,   0.0,  -k2,   k4],
        [-EA_L,  0.0,  0.0,  EA_L,  0.0,  0.0],
        [  0.0,  -k1,  -k2,   0.0,   k1,  -k2],
        [  0.0,   k2,   k4,   0.0,  -k2,   k3],
    ]
    T = [
        [ c,  s, 0,  0,  0, 0],
        [-s,  c, 0,  0,  0, 0],
        [ 0,  0, 1,  0,  0, 0],
        [ 0,  0, 0,  c,  s, 0],
        [ 0,  0, 0, -s,  c, 0],
        [ 0,  0, 0,  0,  0, 1],
    ]
    # K_global = T^T * kl * T
    tmp = [[sum(kl[i][k] * T[k][j] for k in range(6)) for j in range(6)] for i in range(6)]
    kg = [[sum(T[k][i] * tmp[k][j] for k in range(6)) for j in range(6)] for i in range(6)]
    return kl, T, kg


def _tributary_slab_udl(span_x: float, span_z: float, q_area: float, along_x: bool) -> float:
    """IS 456 Cl. 24.4 two-way slab trapezoidal/triangular equivalent UDL per meter on beam."""
    lx = min(span_x, span_z)
    ly = max(span_x, span_z)
    # Long-span beam carries trapezoid: eq UDL ~ q*lx/2 * (1 - 1/(3*beta^2)) where beta = ly/lx
    # Short-span beam carries triangle: eq UDL ~ q*lx/3
    is_long_beam = (span_x >= span_z) if along_x else (span_z > span_x)
    if is_long_beam:
        beta = ly / lx
        return q_area * (lx / 2.0) * (1.0 - 1.0 / (3.0 * beta * beta))
    return q_area * (lx / 3.0)


def analyze_2d_frame(p: BuildingParams, seis: SeismicSummary, direction: str = "X"):
    """Direct Stiffness analysis of representative interior frame along X or Z."""
    bays = p.bay_lengths_x_m if direction == "X" else p.bay_lengths_z_m
    perp_bays = p.bay_lengths_z_m if direction == "X" else p.bay_lengths_x_m
    n_frames = len(perp_bays) + 1
    trib_perp = sum(perp_bays) / (len(perp_bays))  # typical interior bay width

    xs = [0.0]
    for b in bays:
        xs.append(xs[-1] + b)
    ys = p.floor_elevations_m()
    nx, ny = len(xs), len(ys)

    nodes: Dict[Tuple[int, int], int] = {}
    nid = 0
    for j in range(ny):
        for i in range(nx):
            nodes[(i, j)] = nid
            nid += 1

    a_col = p.col_b_m * p.col_d_m
    i_col = p.col_b_m * (p.col_d_m ** 3) / 12.0
    a_beam = p.beam_b_m * p.beam_d_m
    i_beam = p.beam_b_m * (p.beam_d_m ** 3) / 12.0

    members: List[FrameMember] = []
    mid = 1
    for j in range(ny - 1):
        for i in range(nx):
            n1, n2 = nodes[(i, j)], nodes[(i, j + 1)]
            L = ys[j + 1] - ys[j]
            members.append(FrameMember(mid, "col", j + 1, i, n1, n2, xs[i], ys[j], xs[i], ys[j + 1],
                                       a_col, i_col, p.e_conc_kpa, L))
            mid += 1

    for j in range(1, ny):
        for i in range(nx - 1):
            n1, n2 = nodes[(i, j)], nodes[(i + 1, j)]
            L = xs[i + 1] - xs[i]
            members.append(FrameMember(mid, "beam", j, i, n1, n2, xs[i], ys[j], xs[i + 1], ys[j],
                                       a_beam, i_beam, p.e_conc_kpa, L))
            mid += 1

    ndof = nid * 3
    fixed_dofs = {nodes[(i, 0)] * 3 + k for i in range(nx) for k in range(3)}
    free_dofs = [d for d in range(ndof) if d not in fixed_dofs]
    free_map = {d: idx for idx, d in enumerate(free_dofs)}

    K_ff = [[0.0] * len(free_dofs) for _ in range(len(free_dofs))]
    cache = {}
    for m in members:
        kl, T, kg = _local_k_and_T(m)
        cache[m.mid] = (kl, T)
        dofs = [m.n1 * 3, m.n1 * 3 + 1, m.n1 * 3 + 2, m.n2 * 3, m.n2 * 3 + 1, m.n2 * 3 + 2]
        for r in range(6):
            fr = free_map.get(dofs[r])
            if fr is None:
                continue
            for c in range(6):
                fc = free_map.get(dofs[c])
                if fc is not None:
                    K_ff[fr][fc] += kg[r][c]

    # Compute UDL w (downward positive, kN/m) on each beam for DL and LL
    clear_h = p.typical_storey_h_m - p.beam_d_m
    w_int_wall = wall_udl_kn_m(p, p.int_wall_thick_m, clear_h)
    w_beam_sw = a_beam * p.gamma_conc_kn_m3
    w_col_sw = a_col * p.gamma_conc_kn_m3
    q_dl_floor = p.slab_thickness_m * p.gamma_conc_kn_m3 + p.floor_finish_kn_m2
    q_dl_roof = p.slab_thickness_m * p.gamma_conc_kn_m3 + p.roof_treatment_kn_m2

    def solve_load_case(case_name: str):
        F_glob = [0.0] * ndof
        member_udl: Dict[int, float] = {}  # downward load intensity (kN/m) for beams

        if case_name in ("DL", "LL"):
            for m in members:
                if m.kind == "col":
                    if case_name == "DL":
                        # Column self-weight nodal lump
                        F_glob[m.n1 * 3 + 1] -= 0.5 * w_col_sw * m.length
                        F_glob[m.n2 * 3 + 1] -= 0.5 * w_col_sw * m.length
                    continue

                is_plinth = (m.level_idx == 1)
                is_roof = (m.level_idx == ny - 1)
                if case_name == "DL":
                    if is_plinth:
                        w = w_beam_sw + 0.5 * w_int_wall
                    elif is_roof:
                        # 2 adjacent bays contribute to interior frame
                        w = w_beam_sw + 0.5 * w_int_wall + 2.0 * _tributary_slab_udl(m.length, trib_perp, q_dl_roof, along_x=True)
                    else:
                        w = w_beam_sw + w_int_wall + 2.0 * _tributary_slab_udl(m.length, trib_perp, q_dl_floor, along_x=True)
                else:  # LL
                    if is_plinth:
                        w = 0.0
                    elif is_roof:
                        w = 2.0 * _tributary_slab_udl(m.length, trib_perp, p.live_load_roof_kn_m2, along_x=True)
                    else:
                        w = 2.0 * _tributary_slab_udl(m.length, trib_perp, p.live_load_floor_kn_m2, along_x=True)

                member_udl[m.mid] = w
                if w != 0.0:
                    L = m.length
                    # Fixed-end reactions for downward UDL w: V = wL/2, M_left = +wL^2/12, M_right = -wL^2/12
                    # Equivalent nodal load = -FEM
                    F_glob[m.n1 * 3 + 1] -= 0.5 * w * L
                    F_glob[m.n1 * 3 + 2] -= (w * L * L) / 12.0
                    F_glob[m.n2 * 3 + 1] -= 0.5 * w * L
                    F_glob[m.n2 * 3 + 2] += (w * L * L) / 12.0
        else:  # EQ
            # Interior frame takes tributary share of total building lateral load
            # (conservative 1.15 factor for interior stiffness proportioning)
            share = 1.15 / n_frames
            for r in seis.rows:
                q_floor = (r.qi_x_kn if direction == "X" else r.qi_z_kn) * share
                # Distribute horizontally across nodes of floor r.level_idx
                q_node = q_floor / nx
                for i in range(nx):
                    F_glob[nodes[(i, r.level_idx)] * 3] += q_node

        F_red = [F_glob[d] for d in free_dofs]
        u_red = _solve_linear(K_ff, F_red)
        u_full = [0.0] * ndof
        for idx, d in enumerate(free_dofs):
            u_full[d] = u_red[idx]

        # Extract member end forces in local coords: [N1, V1, M1, N2, V2, M2]
        end_forces: Dict[int, List[float]] = {}
        for m in members:
            kl, T = cache[m.mid]
            dofs = [m.n1 * 3, m.n1 * 3 + 1, m.n1 * 3 + 2, m.n2 * 3, m.n2 * 3 + 1, m.n2 * 3 + 2]
            ug = [u_full[d] for d in dofs]
            ul = [sum(T[i][k] * ug[k] for k in range(6)) for i in range(6)]
            fl = [sum(kl[i][k] * ul[k] for k in range(6)) for i in range(6)]
            w = member_udl.get(m.mid, 0.0)
            if w != 0.0:
                L = m.length
                fl[1] += 0.5 * w * L
                fl[2] += (w * L * L) / 12.0
                fl[4] += 0.5 * w * L
                fl[5] -= (w * L * L) / 12.0
            end_forces[m.mid] = fl

        return u_full, end_forces, member_udl

    u_dl, f_dl, w_dl_map = solve_load_case("DL")
    u_ll, f_ll, w_ll_map = solve_load_case("LL")
    u_eq, f_eq, _ = solve_load_case("EQ")

    # Drift check under unfactored seismic load (IS 1893:2016 Cl. 7.11.1 limit: 0.004 * h)
    drifts: List[DriftRow] = []
    prev_disp = 0.0
    for r in seis.rows:
        # Mean horizontal displacement of floor level j
        avg_disp_m = sum(u_eq[nodes[(i, r.level_idx)] * 3] for i in range(nx)) / nx
        drift_m = avg_disp_m - prev_disp
        ratio = abs(drift_m) / r.storey_h_m
        drifts.append(DriftRow(
            level_idx=r.level_idx, label=r.label, elevation_m=r.elevation_m,
            storey_h_m=r.storey_h_m, disp_mm=avg_disp_m * 1000.0,
            drift_mm=drift_m * 1000.0, drift_ratio=ratio,
            passes_is1893=(ratio <= 0.004)
        ))
        prev_disp = avg_disp_m

    # Evaluate factored load combination envelopes (1.5(DL+LL), 1.2(DL+LL+-EQ), 1.5(DL+-EQ), 0.9DL+-1.5EQ)
    combos = [
        (1.5, 1.5, 0.0),
        (1.2, 1.2, 1.2),
        (1.2, 1.2, -1.2),
        (1.5, 0.0, 1.5),
        (1.5, 0.0, -1.5),
        (0.9, 0.0, 1.5),
        (0.9, 0.0, -1.5),
    ]

    envelopes: List[MemberEnvelope] = []
    for m in members:
        max_pu = -1e18
        min_pu = 1e18
        max_vu = 0.0
        max_neg_m = 0.0
        max_pos_m = 0.0

        for a_dl, a_ll, a_eq in combos:
            fl = [
                a_dl * f_dl[m.mid][k] + a_ll * f_ll[m.mid][k] + a_eq * f_eq[m.mid][k]
                for k in range(6)
            ]
            # Axial compression in local element coords: fl[0] is force on n1 along +local x (compression > 0)
            pu = fl[0]
            max_pu = max(max_pu, pu)
            min_pu = min(min_pu, pu)
            max_vu = max(max_vu, abs(fl[1]), abs(fl[4]))

            if m.kind == "col":
                m_end = max(abs(fl[2]), abs(fl[5]))
                max_neg_m = max(max_neg_m, m_end)
                max_pos_m = max(max_pos_m, m_end)
            else:
                # Beam bending moment convention:
                # At left end (x=0): sagging M(0) = -fl[2] (since fl[2] > 0 is CCW internal reaction on beam end)
                # Wait: check signs! For fixed-end beam under downward UDL: fl[2] = +wL^2/12 (CCW), which creates HOGGING (negative) bending!
                # At right end (x=L): fl[5] = -wL^2/12 (CW), which also creates HOGGING (negative) bending -> M(L) = +fl[5].
                # Let's verify: M(x) = -fl[2] + fl[1]*x - 0.5*w*x^2! Check x=0: -wL^2/12 (hogging!), x=L/2: -wL^2/12 + wL^2/4 - wL^2/8 = +wL^2/24 (sagging!)!
                w = a_dl * w_dl_map.get(m.mid, 0.0) + a_ll * w_ll_map.get(m.mid, 0.0)
                L = m.length
                for s_i in range(21):
                    x = L * s_i / 20.0
                    mx = -fl[2] + fl[1] * x - 0.5 * w * x * x
                    if mx < 0.0:
                        max_neg_m = max(max_neg_m, -mx)
                    else:
                        max_pos_m = max(max_pos_m, mx)

        label = f"{'Col' if m.kind == 'col' else 'Beam'} L{m.level_idx}-B{m.bay_or_col_idx + 1}"
        envelopes.append(MemberEnvelope(
            mid=m.mid, kind=m.kind, level_idx=m.level_idx, pos_label=label,
            span_or_h_m=m.length, max_pu_kn=max_pu, min_pu_kn=min_pu,
            max_vu_kn=max_vu, max_neg_m_knm=max_neg_m, max_pos_m_knm=max_pos_m,
            max_abs_m_knm=max(max_neg_m, max_pos_m)
        ))

    return members, drifts, envelopes
