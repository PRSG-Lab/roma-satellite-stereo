"""Numerical checks against the published analysis."""
import unittest

import reproduce


class HeightTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.results = reproduce.compute()

    def test_footprints(self):
        rows = self.results["table05_paired_changes"]
        self.assertEqual(len(rows), 8)
        self.assertEqual([r["shared_n"] for r in rows], [
            1523471, 1206017, 877259, 1224768, 2145745, 2141755, 1607899, 1509313])
        self.assertAlmostEqual(rows[2]["median_dz_m"], 2.3339, places=4)

    def test_six_way_and_own(self):
        rows = self.results["table06_errors"]
        self.assertEqual(len(rows), 24)
        for r in rows:
            if r["support"] == "common":
                self.assertEqual(r["n"], {"BUE": 1326239, "MRS": 1258575}[r["site"]])
        bue = {r["arm"]: r for r in rows if r["site"] == "BUE" and r["support"] == "own"}
        self.assertAlmostEqual(bue["C2"]["rmse_m"], 2.0984, places=4)
        self.assertEqual(bue["C2"]["above_100m_n"], 10)
        self.assertEqual(bue["C1"]["above_100m_n"], 7)

    def test_pair_contrasts(self):
        rows = self.results["table07_intersections"]
        self.assertEqual(len(rows), 10)
        self.assertEqual(rows[0]["shared_n"], 2145678)
        for r in rows:
            self.assertAlmostEqual(r["shared_a2_pp"] + r["exclusive_a2_pp"], r["delta_a2_pp"])

    def test_intervals_and_folds(self):
        rows = self.results["table08_uncertainty"]
        self.assertEqual([r["common_n"] for r in rows], [2140716, 2136749, 1603251, 1505016])
        cases = [
            (8.965, 10.700, .132, .200),
            (7.325, 8.940, .022, .113),
            (-.043, .012, -.047, .004),
            (.062, .097, .017, .056),
        ]
        for row, values in zip(rows, cases):
            for key, expected in zip(("base_lo", "base_hi", "sift_lo", "sift_hi"), values):
                self.assertAlmostEqual(row[key], expected, places=3)
        self.assertAlmostEqual(rows[3]["after_mm"], -.8612, places=4)

    def test_area_and_tolerance(self):
        areas = {(r["aoi"], r["matcher"]): r for r in self.results["figure12_area"]}
        self.assertEqual(areas["BUE01", "C"]["gain_blocks_vs_base"], 100)
        self.assertEqual(areas["BUE03", "C"]["loss_blocks_vs_base"], 100)
        mrs = [r["C2_minus_F2_pp"] for r in self.results["figure11_tolerance"]
               if r["site"] == "MRS"]
        self.assertLess(mrs[121], 0)
        self.assertGreater(mrs[122], 0)


if __name__ == "__main__":
    unittest.main()
