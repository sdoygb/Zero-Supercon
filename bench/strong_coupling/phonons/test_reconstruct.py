"""Synthetic sign and interpolation controls and full offline replay."""

import json
import unittest
import zipfile

import numpy as np

if __package__:
    from . import support
    from .reconstruct import ROOT, EPS8, audit, energy, inputs, spectrum, wigner
else:
    import support
    from reconstruct import ROOT, EPS8, audit, energy, inputs, spectrum, wigner


class TestPhonons(unittest.TestCase):
    def test_synthetic_gaussians(self):
        x = np.arange(1, 501) * 0.032
        for floor, b in support.TESTS.values():
            for center in (floor - 0.04, floor, floor + 0.1, floor + 0.5):
                y = np.exp(-(((x - center) / 0.2) ** 2))
                value, lower = support.margin(x, y, 0.2, floor, b)
                self.assertLessEqual(lower, value)
                self.assertEqual(bool(lower > 0), center < floor)
                if center == floor:
                    self.assertAlmostEqual(value, 0, places=13)

    def test_stored_spectra(self):
        results = support.run()
        self.assertEqual([r["reflected_below_test"] for r in results], [8, 56])
        for result in results:
            self.assertGreater(float(result["clearance_factor"]), 1.3)
            self.assertGreater(float(result["lower"]), 1e-5)

    def test_threshold(self):
        w2 = np.array([-2 * EPS8, -EPS8, -0.5 * EPS8, 0, 0.5 * EPS8])
        np.testing.assert_array_equal(np.sign(energy(w2, "5.4")), [-1, -1, 1, 0, 1])
        np.testing.assert_array_equal(np.sign(energy(w2, "5.7")), [-1, -1, -1, 0, 1])

    def test_monoatomic_chain(self):
        # A two-point grid puts both R=+1 and -1 on the WS boundary.
        # Half weights reproduce the analytical nearest-neighbour chain.
        q = np.array([[0.0, 0, 0], [0.5, 0, 0]])
        mat = np.array([[[0.0]], [[4.0]]])
        r, fc = wigner(np.eye(3), np.array([2, 1, 1]), q, mat)
        x = np.linspace(0, 1, 37)
        coords = np.zeros((len(x), 3))
        coords[:, 0] = x
        expected = 4 * np.sin(np.pi * x) ** 2
        np.testing.assert_allclose(spectrum(coords, r, fc)[:, 0], expected, atol=1e-13)

    def test_replay(self):
        expected = {
            "CuTe2": (0, 930, 146, 202),
            "In": (54, 1780, 1428, 2138),
            "In-control": (0, 0, 0, 116),
        }
        cases = json.loads((ROOT / "manifest.json").read_text())
        self.assertEqual(cases.keys(), expected.keys())
        with zipfile.ZipFile(ROOT / "phonons.zip") as z:
            for name, case in cases.items():
                with self.subTest(case=name):
                    result = audit(name, case, inputs(z, case))
                    self.assertEqual(
                        (
                            result["path_negative_modes"],
                            result["negative_q"],
                            result["negative_modes_in_window"],
                            result["positive_modes_in_window"],
                        ),
                        expected[name],
                    )


if __name__ == "__main__":
    unittest.main()
