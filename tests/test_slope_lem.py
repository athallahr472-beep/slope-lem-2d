"""Unit tests verifying Fellenius & Bishop Simplified Limit Equilibrium mechanics."""

from __future__ import annotations

from pathlib import Path
import sys
import unittest

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from slope_lem import SoilParams, SlopeGeometry, evaluate_circle, search_critical_circle  # noqa: E402


class TestSlopeLEM2D(unittest.TestCase):
    def test_bishop_equals_fellenius_for_phi_zero(self) -> None:
        geom = SlopeGeometry.simple_slope(height=10.0, slope_ratio=1.5, with_water_table=False)
        soil = SoilParams(c=40.0, phi_deg=0.0, gamma=18.0)
        res = evaluate_circle(geom, soil, xc=16.0, yc=20.0, R=21.5, n_slices=30)
        self.assertIsNotNone(res)
        assert res is not None
        self.assertAlmostEqual(res.fos_bishop, res.fos_fellenius, places=3)

    def test_bishop_ge_fellenius_for_frictional_soil(self) -> None:
        geom = SlopeGeometry.simple_slope(height=10.0, slope_ratio=1.5, with_water_table=True)
        soil = SoilParams(c=15.0, phi_deg=24.0, gamma=18.5)
        search = search_critical_circle(geom, soil, nx=12, ny=10, n_radii=8)
        self.assertTrue(search.critical.converged)
        self.assertGreaterEqual(search.critical.fos_bishop, search.critical.fos_fellenius)

    def test_water_table_reduces_fos(self) -> None:
        soil = SoilParams(c=15.0, phi_deg=24.0, gamma=18.5)
        dry = search_critical_circle(SlopeGeometry.simple_slope(with_water_table=False), soil, nx=10, ny=8, n_radii=8)
        wet = search_critical_circle(SlopeGeometry.simple_slope(with_water_table=True), soil, nx=10, ny=8, n_radii=8)
        self.assertLess(wet.critical.fos_bishop, dry.critical.fos_bishop)

    def test_higher_strength_increases_fos(self) -> None:
        geom = SlopeGeometry.simple_slope(with_water_table=False)
        weak = search_critical_circle(geom, SoilParams(c=10.0, phi_deg=20.0, gamma=18.5), nx=10, ny=8, n_radii=8)
        strong = search_critical_circle(geom, SoilParams(c=25.0, phi_deg=30.0, gamma=18.5), nx=10, ny=8, n_radii=8)
        self.assertGreater(strong.critical.fos_bishop, weak.critical.fos_bishop)


if __name__ == "__main__":
    unittest.main()
