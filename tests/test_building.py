import unittest

from scripts.building_data import BuildingParams
from scripts.generate_staad_std import build_staad_std
from scripts.seismic_is1893 import compute_seismic_analysis, sa_over_g_is1893
from scripts.frame_stiffness import analyze_2d_frame
from scripts.rc_schedules import build_schedules


class TestSeismicBuildingModel(unittest.TestCase):
    def test_is1893_base_shear_and_vertical_distribution(self):
        p = BuildingParams()
        seis = compute_seismic_analysis(p)
        # Verify sum(Qi) == VB
        self.assertAlmostEqual(sum(r.qi_x_kn for r in seis.rows), seis.base_shear_x_kn, places=6)
        self.assertAlmostEqual(sum(r.qi_z_kn for r in seis.rows), seis.base_shear_z_kn, places=6)
        # Base storey shear equals VB
        self.assertAlmostEqual(seis.rows[0].storey_shear_x_kn, seis.base_shear_x_kn, places=6)
        # Spectrum checks
        self.assertAlmostEqual(sa_over_g_is1893(0.40, 2), 2.5, places=6)
        self.assertAlmostEqual(sa_over_g_is1893(1.00, 2), 1.36, places=6)

    def test_frame_stiffness_symmetry_and_drift_compliance(self):
        p = BuildingParams()
        seis = compute_seismic_analysis(p)
        _, dx, env_x = analyze_2d_frame(p, seis, direction="X")
        _, dz, env_z = analyze_2d_frame(p, seis, direction="Z")

        self.assertTrue(all(r.passes_is1893 for r in dx))
        self.assertTrue(all(r.passes_is1893 for r in dz))
        # Base column axial force exceeds top column axial force
        base_cols = [e.max_pu_kn for e in env_x if e.kind == "col" and e.level_idx == 1]
        roof_cols = [e.max_pu_kn for e in env_x if e.kind == "col" and e.level_idx == 6]
        self.assertGreater(max(base_cols), max(roof_cols))

    def test_staad_file_generation_and_schedules(self):
        p = BuildingParams()
        std_text = build_staad_std(p)
        self.assertIn("STAAD SPACE", std_text)
        self.assertIn("DEFINE 1893 LOAD", std_text)
        self.assertIn("SUPPORTS\n", std_text)
        self.assertIn("CODE INDIAN", std_text)
        # 6*5*4 = 120 joints, 5*20 + 5*35 = 275? Wait: per floor X-beams=4*4=16, Z-beams=3*5=15 -> 31*5 = 155 beams + 5*20=100 cols = 255
        # With 6 levels above base (plinth + 4 floors + roof): 7 elevations => 140 joints, 120 cols + 186 beams = 306 members!
        self.assertIn("140 20.000 17.500 13.500;", std_text)

        seis = compute_seismic_analysis(p)
        _, _, ex = analyze_2d_frame(p, seis, "X")
        _, _, ez = analyze_2d_frame(p, seis, "Z")
        b_rows, c_rows = build_schedules(p, ex + ez)
        self.assertEqual(len(b_rows), 6)
        self.assertEqual(len(c_rows), 6)
        self.assertTrue(all(0.8 <= c.pt_prov_pct <= 4.0 for c in c_rows))
        self.assertTrue(all(c.pm_capacity_ratio <= 1.0 for c in c_rows))


if __name__ == "__main__":
    unittest.main()
