"""Deterministic route, source, and smooth-segment controls for this research probe."""
import math
import unittest

import numpy as np

from collision_probe import INITIAL, operator, reference
from polyalgorithm import evolve, route


class RouteTests(unittest.TestCase):
    def test_guards_and_hysteresis(self):
        self.assertEqual(route("Radau", 4), "Radau")
        self.assertEqual(route("DOP853", 4), "DOP853")
        self.assertEqual(route("Radau", 0), "DOP853")
        self.assertEqual(route("DOP853", 9), "Radau")
        for bad in (math.inf, -1, math.nan):
            with self.assertRaises(ValueError):
                route("Radau", bad)
        with self.assertRaises(ValueError):
            route("unknown", 4)
        with self.assertRaises(ValueError):
            evolve([(0, 1, 0)], INITIAL, operator, "auto", 1e-6)

    def test_native_derivative_against_closed_form(self):
        # Complex-step differentiation uses the independent analytic solution.
        for nu, omega in ((0, 1), (3, 0), (.3, -2)):
            oracle = reference(INITIAL, 1j * 1e-24, nu, omega).imag / 1e-24
            np.testing.assert_allclose(operator(nu, omega)(0, INITIAL), oracle, atol=1e-14)

    def test_collisionless_rotation_and_input_ownership(self):
        initial = INITIAL.copy()
        sol = evolve([(1., 0., 2.)], initial, operator, "auto", 1e-9)[0][1]
        np.testing.assert_allclose(sol.y[:, -1], reference(INITIAL, 1., 0., 2.), atol=1e-8)
        np.testing.assert_array_equal(initial, INITIAL)

    def test_neutral_equilibrium(self):
        initial = np.array([1.,0.,0.,0.])
        for method in ("auto","DOP853","Radau"):
            rows = evolve([(1., 80., 3.), (1., 0., -4.)], initial, operator, method, 1e-8)
            for _, sol in rows:
                np.testing.assert_array_equal(sol.y, np.repeat(initial[:,None], len(sol.t), axis=1))


if __name__ == "__main__":
    unittest.main(verbosity=2)
