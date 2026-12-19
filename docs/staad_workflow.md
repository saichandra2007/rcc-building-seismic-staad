# Running & Verifying the Model in STAAD.Pro CONNECT Edition

Once you open `model/G4_RCC_Building_ZoneIII.std` on Windows (laptop or campus lab PC), follow these steps to run the 3D analysis and cross-check the results against `outputs/`:

1. **Open the Model:**
   - Launch **STAAD.Pro CONNECT Edition** -> **Open** -> select `model/G4_RCC_Building_ZoneIII.std`.
   - Switch to **3D Rendered View** (`Shift + V` or *View -> 3D Rendering*) to inspect the `4 x 3` bay (`20.0 m x 13.5 m`), `17.5 m` tall (`1.5 m` plinth + `5 x 3.2 m` storeys) frame with `450x450 mm` columns and `300x450 mm` beams.

2. **Verify Model Inputs in GUI:**
   - **Geometry & Supports:** Confirm all 20 base nodes (`Y = 0.00 m`) carry **FIXED** supports.
   - **Properties & Material:** Confirm `M25_CONCRETE` (`E = 2.5e7 kN/m²`, `FCU = 25000 kN/m²`) is assigned to all members.
   - **Loads & Seismic Definition:**
     - Under *Definitions -> Seismic (IS 1893)*: verify `Z = 0.16`, `RF = 5.0`, `I = 1.0`, `SS = 2` (Medium soil), `DM = 0.05`.
     - Verify `LOAD 1` (`EQ+X`), `LOAD 2` (`EQ+Z`), `LOAD 3` (`DEAD LOAD`), `LOAD 4` (`LIVE LOAD`), and combinations `101` to `113`.

3. **Run Analysis & Check Output File (`.ANL`):**
   - Click **Analysis and Design -> Run Analysis**.
   - Confirm **0 Errors, 0 Warnings** (check Statics Check equilibrium: sum of applied vertical loads equals sum of Y-reactions).
   - Compare STAAD.Pro's printed **IS 1893 Base Shear ($V_B$)** and floor forces ($Q_i$) against `outputs/seismic_base_shear.csv`.

4. **Check Postprocessing Envelopes & Concrete Design:**
   - Go to **Postprocessing -> Beam Results / Storey Drift** (`Utilities -> Check Storey Drift` or `PRINT STOREY DRIFT`): confirm all storeys satisfy `Drift / h <= 0.004`.
   - Inspect **Bending (`Mz`)** and **Shear (`Fy`)** diagrams across Load Combinations `101–113`.
   - View **Concrete Design** output tabs on critical beams and columns (`FC 25000`, `FYMAIN 500000`, `FYSEC 415000`) and compare against `outputs/beam_reinforcement_schedule.csv` and `outputs/column_reinforcement_schedule.csv`.
