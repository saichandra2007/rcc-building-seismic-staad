# 3D Structural Modeling & Seismic Analysis of a G+4 RCC Building

Structural model and IS 1893:2016 / IS 456:2000 verification package for a **G+4 (5-storey above plinth) RCC Special Moment Resisting Frame** in Seismic Zone III using **STAAD.Pro CONNECT Edition** (`M25` concrete, `Fe500` reinforcement).

## Building Parameters

- **Plan Grid:** $4 \times 3$ bays ($20.0\text{ m} \times 13.5\text{ m}$, typical bay $5.0\text{ m} \times 4.5\text{ m}$)
- **Height:** $17.5\text{ m}$ ($1.5\text{ m}$ plinth + $5 \times 3.2\text{ m}$ storeys)
- **Sections & Materials:** Columns `450 x 450 mm`, Beams `300 x 450 mm`, Slab `150 mm`, `M25` concrete, `Fe500` steel, `FIXED` base supports
- **Gravity Loads (`IS 875` Parts 1 & 2):** Self-weight, `150 mm` slab (`3.75 kN/m²`) + `1.0 kN/m²` floor finish (`1.5 kN/m²` roof screed), `230 mm` exterior / `115 mm` interior masonry wall UDLs, `3.0 kN/m²` floor live load (`1.5 kN/m²` roof)
- **Seismic (`IS 1893:2016` Zone III):** Equivalent Static Lateral Force Analysis ($Z = 0.16$, $I = 1.0$, $R = 5.0$ SMRF, Medium Soil Type II, 5% damping) with 13 factored load combinations per `IS 456:2000` Table 18

## Contents

- `model/G4_RCC_Building_ZoneIII.std` — Complete STAAD.Pro input file (140 joints, 306 members, `DEFINE 1893 LOAD`, 13 load combinations, and `CODE INDIAN` concrete design block)
- `scripts/seismic_is1893.py` — Independent calculation of floor seismic weights, fundamental period $T_a$, $A_h$, base shear $V_B$, and parabolic vertical distribution $Q_i$
- `scripts/frame_stiffness.py` — Direct Stiffness Method 2D interior frame solver along X and Z for inter-storey drift checks (`<= 0.004h`) and member envelopes across load combinations
- `scripts/rc_schedules.py` — IS 456 beam flexural/shear detailing and uniaxial column $P\text{–}M$ interaction check for beam & column schedules
- `docs/staad_workflow.md` — Checklist for running and verifying the `.std` file in STAAD.Pro CONNECT Edition

## Run Verification & Generate Schedules

```bash
python3 -m unittest discover -s tests -v
python3 run_analysis.py
```

Generated CSV tables and SVG charts in `outputs/`:
- `outputs/seismic_base_shear.csv`
- `outputs/inter_storey_drift.csv`
- `outputs/beam_reinforcement_schedule.csv`
- `outputs/column_reinforcement_schedule.csv`
- `outputs/seismic_shear_drift.svg`
