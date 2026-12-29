"""CLI for 2D Limit Equilibrium slope stability analysis."""

from __future__ import annotations

import argparse
from pathlib import Path

from .solver import SoilParams, SlopeGeometry, search_critical_circle
from .export import export_slices_csv, export_summary_json
from .plotting import (
    plot_critical_slope,
    plot_fos_contour,
    plot_slice_forces,
    animate_slope_search_2d,
)


def main() -> None:
    parser = argparse.ArgumentParser(
        prog="slope-lem-2d",
        description="2D slope stability Limit Equilibrium Method (Fellenius & Bishop Simplified).",
    )
    parser.add_argument("--height", type=float, default=10.0, help="Slope height H (m)")
    parser.add_argument("--ratio", type=float, default=1.5, help="Slope ratio H:V (run/height)")
    parser.add_argument("--c", type=float, default=15.0, help="Cohesion c' (kPa)")
    parser.add_argument("--phi", type=float, default=24.0, help="Friction angle phi' (deg)")
    parser.add_argument("--gamma", type=float, default=18.5, help="Unit weight gamma (kN/m^3)")
    parser.add_argument("--dry", action="store_true", help="Analyze dry slope without water table")
    parser.add_argument("--out", default="output", help="Output directory")
    args = parser.parse_args()

    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)

    geom = SlopeGeometry.simple_slope(height=args.height, slope_ratio=args.ratio, with_water_table=not args.dry)
    soil = SoilParams(c=args.c, phi_deg=args.phi, gamma=args.gamma)
    search = search_critical_circle(geom, soil)

    export_slices_csv(search.critical, out_dir / "critical_slices.csv")
    export_summary_json(search.critical, out_dir / "summary.json")

    plot_critical_slope(geom, soil, search.critical, out_dir / "slope_critical_circle.png")
    plot_fos_contour(geom, search, out_dir / "slope_fos_contour.png")
    plot_slice_forces(search.critical, out_dir / "slope_slice_forces.png")
    animate_slope_search_2d(geom, search, out_dir / "slope_search_preview.gif")

    c = search.critical
    print(f"Critical FoS -> Bishop: {c.fos_bishop:.3f} | Fellenius: {c.fos_fellenius:.3f}")
    print(f"Center = ({c.xc:.2f}, {c.yc:.2f}) m, R = {c.radius:.2f} m")
    print(f"Outputs written to {out_dir}")


if __name__ == "__main__":
    main()
