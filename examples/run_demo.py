"""Generate all README showcase figures and 2D slip-circle search GIF."""

from pathlib import Path
import sys

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from slope_lem import SoilParams, SlopeGeometry, search_critical_circle  # noqa: E402
from slope_lem.plotting import (  # noqa: E402
    plot_critical_slope,
    plot_fos_contour,
    plot_slice_forces,
    animate_slope_search_2d,
)


def main() -> None:
    assets = ROOT / "assets"
    assets.mkdir(exist_ok=True)

    geom = SlopeGeometry.simple_slope(height=10.0, slope_ratio=1.5, with_water_table=True)
    soil = SoilParams(c=15.0, phi_deg=24.0, gamma=18.5)
    search = search_critical_circle(geom, soil, nx=18, ny=16, n_radii=12, n_slices=25)

    plot_critical_slope(geom, soil, search.critical, assets / "slope_critical_circle.png")
    plot_fos_contour(geom, search, assets / "slope_fos_contour.png")
    plot_slice_forces(search.critical, assets / "slope_slice_forces.png")
    animate_slope_search_2d(geom, search, assets / "slope_search_preview.gif", max_frames=44, fps=8, dpi=90)

    c = search.critical
    print(f"Generated assets in {assets}")
    print(f"Critical Bishop FoS    = {c.fos_bishop:.3f}")
    print(f"Critical Fellenius FoS = {c.fos_fellenius:.3f}")
    print(f"Center = ({c.xc:.2f}, {c.yc:.2f}) m, R = {c.radius:.2f} m")


if __name__ == "__main__":
    main()
