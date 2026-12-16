"""Checks of the undeformed geometry only. Run python -B -m unittest test_geometry."""
import json
import unittest
import numpy as np

from geometry import ORDER, TARGET, audit, feasible, modules, profiles


class ContinuousGeometry(unittest.TestCase):
    def test_seed(self):
        z = np.zeros(9)
        b, ml, mu, top, theta = profiles(z, [0., 6., 12., 18., 24.])
        np.testing.assert_allclose(b, [0, 0, .5, 0, 0], atol=1e-15)
        np.testing.assert_allclose(mu-ml, 4/3)
        np.testing.assert_allclose(top-b, 49/12)
        np.testing.assert_allclose(top-mu, .2)
        np.testing.assert_allclose(theta[::2], [0, np.pi/2, np.pi], atol=1e-15)
        self.assertEqual(modules(z), [(4.5, 1.2, 3., 2.), (19.5, .7, 2., 1.)])
        a = audit(z)
        json.dumps(a, allow_nan=False)
        self.assertTrue(a["feasible"])
        for k, mass in zip(("soft", "magnetic", "battery", "pcb"),
                           (182.7, 148.8, 42.3, 10.8)):
            self.assertAlmostEqual(a["mass_mg"][k], mass)
        self.assertAlmostEqual(a["total_mass_mg"], 384.6)
        self.assertAlmostEqual(a["centroid_mm"]["soft"][0], (12*(98-32)-4.5*6-19.5*2)/58)
        self.assertAlmostEqual(a["centroid_mm"]["magnetic"][1], 49/12-.2-2/3+.5*3/16)
        self.assertAlmostEqual(a["com_mm"][0], (12*294*1.05+12*96*.50+
                                               4.5*18*1.30+19.5*6*.75)/384.6)

    def test_zero_extension_preserves_all_fields(self):
        z = [.069, -.02, .047, .031, .043, -.267]
        x = np.linspace(0., 24., 347)
        self.assertTrue(feasible(z))
        self.assertEqual(audit(z), audit(z+[0]*3))
        np.testing.assert_array_equal(profiles(z, x), profiles(z+[0]*3, x))

    def test_each_coordinate_changes_its_design_field(self):
        x = np.linspace(0., 24., 73)

        def fields(z):
            b, ml, mu, top, theta = profiles(z, x)
            battery, pcb = modules(z)
            return np.array([mu-ml, top-b, theta, x*0+battery[0], x*0+pcb[0]])

        f0 = fields(np.zeros(9))
        k = np.pi*x/24
        a, b = np.cos(k), np.cos(2*k)
        expected = ((0, .3*a), (1, .35*a), (2, np.pi/12), (2, np.deg2rad(25)*a),
                    (3, 1.), (4, 1.5), (0, .2*b), (1, .25*b), (2, np.pi/12*b))
        eps = .00123
        for name, z, (i, delta) in zip(ORDER, eps*np.eye(9), expected):
            with self.subTest(name=name):
                self.assertTrue(feasible(z))
                df = np.zeros_like(f0)
                df[i] = eps*delta
                np.testing.assert_allclose(fields(z)-f0, df, atol=1e-14)

    def test_height_placement_over_nonflat_floor(self):
        z = [0, 0, 0, 0, .749, -.81]
        for x, y, w, h in modules(z, .7):
            floor = profiles(z, np.linspace(x-w/2, x+w/2, 501), .7)[0]
            self.assertAlmostEqual(y-h/2-floor.max(), .20)
            self.assertGreater(floor.max(), 0.)

    def test_rejection_does_not_clamp_or_relabel_domains(self):
        for z in ([1, -1, 0, 0, 0, 0], [0]*8, [0]*5+[1.001],
                  [0]*5+[np.nan], [0]*5+[np.inf]):
            self.assertFalse(feasible(z))
            self.assertFalse(audit(z)["feasible"])
            self.assertNotIn("volume_mm3", audit(z))
        self.assertFalse(feasible([0]*9, -.5))
        self.assertIn("battery_magnetic_clearance", audit([1,-1,0,0,0,0])["reasons"])

    def test_perturbed_budgets_and_clearance_against_dense_distance(self):
        rng = np.random.default_rng(23)
        x = np.linspace(0., 24., 48_001)
        count = 0
        for z in rng.uniform(-1, 1, (24, 9)):
            a = audit(z)
            floor, layer, *_ = profiles(z, x)
            for name, (xc, yc, w, h) in zip(("battery", "pcb"), modules(z)):
                dx = np.maximum(0., np.abs(x-xc)-w/2)
                for key, dy in (("bottom", yc-h/2-floor), ("magnetic", layer-yc-h/2)):
                    dense = np.hypot(dx, np.maximum(0.,dy)).min()
                    lb = a["gap_lower_bound_mm"][name][key]
                    self.assertLessEqual(lb, dense+1e-12)
                    self.assertGreaterEqual(lb, dense-2e-5)
            if a["feasible"]:
                count += 1
                for k, target in TARGET.items():
                    self.assertAlmostEqual(a["volume_mm3"][k], target, places=10)
                self.assertAlmostEqual(a["total_mass_mg"], 384.6, places=10)
        self.assertGreater(count, 0)
        self.assertLess(count, 24)


if __name__ == "__main__":
    unittest.main()
