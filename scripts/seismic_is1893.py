from dataclasses import dataclass
from typing import List
from .building_data import BuildingParams


@dataclass
class StoreySeismicRow:
    level_idx: int
    label: str
    elevation_m: float
    storey_h_m: float
    dead_weight_kn: float
    seismic_ll_kn: float
    seismic_weight_kn: float
    qi_x_kn: float
    qi_z_kn: float
    storey_shear_x_kn: float
    storey_shear_z_kn: float


@dataclass
class SeismicSummary:
    total_seismic_weight_kn: float
    ta_bare_x_s: float
    ta_bare_z_s: float
    sa_g_x: float
    sa_g_z: float
    ah_x: float
    ah_z: float
    base_shear_x_kn: float
    base_shear_z_kn: float
    rows: List[StoreySeismicRow]


def sa_over_g_is1893(period_s: float, soil_type: int) -> float:
    """IS 1893:2016 Cl. 6.4.2 Equivalent Static design acceleration spectrum (5% damping)."""
    t = max(0.0, period_s)
    if t < 0.10:
        return 1.0 + 15.0 * t
    if soil_type == 1:  # Rock / Hard
        if t <= 0.40:
            return 2.5
        if t <= 4.00:
            return 1.00 / t
        return 0.25
    if soil_type == 2:  # Medium / Stiff
        if t <= 0.55:
            return 2.5
        if t <= 4.00:
            return 1.36 / t
        return 0.34
    # Soft soil
    if t <= 0.67:
        return 2.5
    if t <= 4.00:
        return 1.67 / t
    return 0.42


def wall_udl_kn_m(p: BuildingParams, thickness_m: float, height_m: float) -> float:
    return thickness_m * height_m * p.gamma_masonry_kn_m3


def compute_seismic_analysis(p: BuildingParams) -> SeismicSummary:
    ys = p.floor_elevations_m()
    nx_cols = len(p.bay_lengths_x_m) + 1
    nz_cols = len(p.bay_lengths_z_m) + 1
    n_cols = nx_cols * nz_cols
    lx = p.total_x_m()
    lz = p.total_z_m()
    plan_area = lx * lz

    # Total linear beam length per floor (excluding column intersections roughly)
    total_beam_len = nz_cols * lx + nx_cols * lz
    perimeter_len = 2.0 * (lx + lz)
    internal_beam_len = total_beam_len - perimeter_len

    beam_wt_per_m = p.beam_b_m * p.beam_d_m * p.gamma_conc_kn_m3
    col_wt_per_m = p.col_b_m * p.col_d_m * p.gamma_conc_kn_m3
    clear_wall_h = p.typical_storey_h_m - p.beam_d_m

    # Wall weights per typical storey height (distributed half to top & bottom nodes in lumped model;
    # at each floor level >= 1, full wall below or half-above/half-below = 1 storey of walls on typical floors)
    w_ext_wall_per_storey = perimeter_len * wall_udl_kn_m(p, p.ext_wall_thick_m, clear_wall_h)
    w_int_wall_per_storey = internal_beam_len * wall_udl_kn_m(p, p.int_wall_thick_m, clear_wall_h)
    w_parapet_roof = perimeter_len * wall_udl_kn_m(p, p.int_wall_thick_m, p.parapet_height_m)

    # Note: in IS 1893:2016 Cl. 7.3.2, LL <= 3.0 kN/m^2 takes 25%; roof takes 0%.
    ll_factor_floor = 0.25 if p.live_load_floor_kn_m2 <= 3.0 else 0.50

    floor_weights = []
    n_levels = len(ys)
    for idx in range(1, n_levels):  # skip base y=0
        h_below = ys[idx] - ys[idx - 1]
        h_above = (ys[idx + 1] - ys[idx]) if idx + 1 < n_levels else 0.0
        col_trib_h = 0.5 * h_below + 0.5 * h_above
        w_cols = n_cols * col_trib_h * col_wt_per_m
        w_beams = total_beam_len * beam_wt_per_m

        if idx == 1:
            # Plinth tie-beam level (no floor slab assumed on plinth beam; half of 1st storey walls + plinth cols)
            label = "Plinth Level"
            w_slab = 0.0
            w_walls = 0.5 * (w_ext_wall_per_storey + w_int_wall_per_storey)
            w_ll = 0.0
        elif idx == n_levels - 1:
            label = "Roof"
            w_slab = plan_area * (p.slab_thickness_m * p.gamma_conc_kn_m3 + p.roof_treatment_kn_m2)
            w_walls = 0.5 * (w_ext_wall_per_storey + w_int_wall_per_storey) + w_parapet_roof
            w_ll = 0.0
        else:
            label = f"Floor {idx - 1}"
            w_slab = plan_area * (p.slab_thickness_m * p.gamma_conc_kn_m3 + p.floor_finish_kn_m2)
            w_walls = w_ext_wall_per_storey + w_int_wall_per_storey
            w_ll = ll_factor_floor * plan_area * p.live_load_floor_kn_m2

        w_dl = w_cols + w_beams + w_slab + w_walls
        w_seis = w_dl + w_ll
        floor_weights.append((idx, label, ys[idx], h_below, w_dl, w_ll, w_seis))

    W_total = sum(row[6] for row in floor_weights)

    # IS 1893:2016 Cl. 7.6.2(a): bare RC moment-resisting frame Ta = 0.075 * h^0.75
    H_tot = p.total_height_m()
    ta_x = 0.075 * (H_tot ** 0.75)
    ta_z = 0.075 * (H_tot ** 0.75)

    sa_g_x = sa_over_g_is1893(ta_x, p.soil_type)
    sa_g_z = sa_over_g_is1893(ta_z, p.soil_type)

    ah_x = (p.zone_factor_z / 2.0) * (p.importance_factor_i / p.response_reduction_r) * sa_g_x
    ah_z = (p.zone_factor_z / 2.0) * (p.importance_factor_i / p.response_reduction_r) * sa_g_z

    vb_x = ah_x * W_total
    vb_z = ah_z * W_total

    sum_wh2 = sum(row[6] * (row[2] ** 2) for row in floor_weights)
    rows: List[StoreySeismicRow] = []
    for idx, label, elev, sh, w_dl, w_ll, w_seis in floor_weights:
        frac = (w_seis * (elev ** 2)) / sum_wh2
        rows.append(StoreySeismicRow(
            level_idx=idx, label=label, elevation_m=elev, storey_h_m=sh,
            dead_weight_kn=w_dl, seismic_ll_kn=w_ll, seismic_weight_kn=w_seis,
            qi_x_kn=vb_x * frac, qi_z_kn=vb_z * frac,
            storey_shear_x_kn=0.0, storey_shear_z_kn=0.0
        ))

    # Cumulative storey shear from top down
    cum_x = 0.0
    cum_z = 0.0
    for r in reversed(rows):
        cum_x += r.qi_x_kn
        cum_z += r.qi_z_kn
        r.storey_shear_x_kn = cum_x
        r.storey_shear_z_kn = cum_z

    return SeismicSummary(
        total_seismic_weight_kn=W_total,
        ta_bare_x_s=ta_x,
        ta_bare_z_s=ta_z,
        sa_g_x=sa_g_x,
        sa_g_z=sa_g_z,
        ah_x=ah_x,
        ah_z=ah_z,
        base_shear_x_kn=vb_x,
        base_shear_z_kn=vb_z,
        rows=rows,
    )
