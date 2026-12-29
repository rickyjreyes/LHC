"""Synthetic-only checks of LHC harmonic transformation and nuisance information.

No ROOT, event or reserved dataset is accessed.
Run: python transfer/discrimination/coordinate_information_check.py
"""
import math
import unittest


def coordinate_params(omega, phi, mass_reference=1., squared_reference=1.):
    if mass_reference <= 0 or squared_reference <= 0:
        raise ValueError("Reference scales must be positive")
    c = math.log(squared_reference / mass_reference ** 2)
    return omega / 2., omega * c / 2. - phi


def coordinate_covariance(sigma, mass_reference=1., squared_reference=1.):
    """J Sigma J^T, where J = [[1/2, 0], [C/2, -1]]."""
    if len(sigma) != 2 or any(len(row) != 2 for row in sigma):
        raise ValueError("Need 2x2 covariance")
    c = math.log(squared_reference / mass_reference ** 2)
    j = [[.5, 0.], [c / 2., -1.]]
    return [[sum(j[i][u] * sigma[u][v] * j[t][v]
                 for u in range(2) for v in range(2))
             for t in range(2)] for i in range(2)]


def profile_intercept_information(harmonic_rows, weights):
    """Schur complement for one unknown intercept and two harmonic columns."""
    if len(harmonic_rows) != len(weights) or not harmonic_rows:
        raise ValueError("Lengths must match")
    if any(len(row) != 2 for row in harmonic_rows) or any(w <= 0 for w in weights):
        raise ValueError("Need two harmonic columns and positive weights")
    total_w = sum(weights)
    means = [sum(w * h[j] for w, h in zip(weights, harmonic_rows)) / total_w
             for j in range(2)]
    return [[sum(w * (h[i] - means[i]) * (h[j] - means[j])
                 for w, h in zip(weights, harmonic_rows))
             for j in range(2)] for i in range(2)]


class CoordinateInformationTests(unittest.TestCase):
    def test_exact_change_of_coordinate(self):
        omega, phi = 7.025825825825827, -.2313916852932179
        mass_ref, square_ref = 1.3, 2.7
        k, psi = coordinate_params(omega, phi, mass_ref, square_ref)
        self.assertAlmostEqual(k, 3.5129129129129133)
        for u in [-1.1, 0., .3, 1.5]:
            mass = math.sqrt(square_ref * math.exp(u))
            x = math.log(mass / mass_ref)
            self.assertAlmostEqual(math.cos(omega * x - phi),
                                   math.cos(k * u + psi), places=12)

    def test_covariance_jacobian_at_matched_references(self):
        original = [[.16, .03], [.03, .09]]
        transformed = coordinate_covariance(original)
        self.assertAlmostEqual(transformed[0][0], .04)
        self.assertAlmostEqual(transformed[0][1], -.015)
        self.assertAlmostEqual(transformed[1][1], .09)
        self.assertEqual(transformed[0][1], transformed[1][0])

    def test_nuisance_span_absorbs_constant_harmonic(self):
        rows = [(1., 0.), (1., 0.), (1., 0.)]
        info = profile_intercept_information(rows, [1., 2., 3.])
        self.assertEqual(info, [[0., 0.], [0., 0.]])

    def test_schur_complement_and_psd(self):
        rows = [(1., 0.), (0., 1.), (-1., 0.), (0., -1.)]
        info = profile_intercept_information(rows, [1., 1., 1., 1.])
        self.assertEqual(info, [[2., 0.], [0., 2.]])
        for a, b in [(1., 0.), (0., 1.), (2., -3.)]:
            quad = a * a * info[0][0] + 2 * a * b * info[0][1] + b * b * info[1][1]
            self.assertGreaterEqual(quad, 0.)


if __name__ == "__main__":
    unittest.main()
