from dataclasses import dataclass
from typing import List


@dataclass
class BuildingParams:
    name: str = "G+4 RCC Commercial-Residential Frame (Seismic Zone III)"
    bay_lengths_x_m: tuple = (5.0, 5.0, 5.0, 5.0)   # 4 bays -> 20.0 m
    bay_lengths_z_m: tuple = (4.5, 4.5, 4.5)        # 3 bays -> 13.5 m
    plinth_height_m: float = 1.5
    typical_storey_h_m: float = 3.2
    n_typical_storeys: int = 5                      # Floors 1..4 + Roof -> total H = 17.5 m

    # Sections (m)
    col_b_m: float = 0.45
    col_d_m: float = 0.45
    beam_b_m: float = 0.30
    beam_d_m: float = 0.45
    slab_thickness_m: float = 0.15

    # Materials (M25 concrete, Fe500 rebar)
    fck_mpa: float = 25.0
    fy_mpa: float = 500.0
    e_conc_kpa: float = 25000000.0   # 5000*sqrt(25) MPa = 2.5e7 kN/m^2
    gamma_conc_kn_m3: float = 25.0
    gamma_masonry_kn_m3: float = 20.0

    # IS 875 Part 1 & Part 2 loads (kN/m^2)
    floor_finish_kn_m2: float = 1.0
    roof_treatment_kn_m2: float = 1.5
    live_load_floor_kn_m2: float = 3.0
    live_load_roof_kn_m2: float = 1.5

    # Masonry wall thickness (m)
    ext_wall_thick_m: float = 0.23
    int_wall_thick_m: float = 0.115
    parapet_height_m: float = 1.0

    # IS 1893:2016 Seismic Zone III (SMRF, Medium soil)
    zone_factor_z: float = 0.16
    importance_factor_i: float = 1.0
    response_reduction_r: float = 5.0
    soil_type: int = 2               # 1=Hard/Rock, 2=Medium, 3=Soft
    damping_ratio: float = 0.05

    def floor_elevations_m(self) -> List[float]:
        # y=0 base, y=1.5 plinth, then +3.2m per floor
        ys = [0.0, self.plinth_height_m]
        for _ in range(self.n_typical_storeys):
            ys.append(ys[-1] + self.typical_storey_h_m)
        return ys

    def total_height_m(self) -> float:
        return self.floor_elevations_m()[-1]

    def total_x_m(self) -> float:
        return sum(self.bay_lengths_x_m)

    def total_z_m(self) -> float:
        return sum(self.bay_lengths_z_m)
