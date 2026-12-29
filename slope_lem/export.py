"""CSV and JSON exporters for slope-lem-2d."""

from __future__ import annotations

import csv
import json
from pathlib import Path

from .solver import SlipCircleResult


def export_slices_csv(res: SlipCircleResult, path: str | Path) -> Path:
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=[
                "slice",
                "x_mid_m",
                "width_m",
                "height_m",
                "alpha_deg",
                "weight_kN_m",
                "pore_u_kPa",
                "driving_kN_m",
                "resisting_bishop_kN_m",
            ],
        )
        writer.writeheader()
        for i, s in enumerate(res.slices, start=1):
            writer.writerow({
                "slice": i,
                "x_mid_m": round(s.x_mid, 3),
                "width_m": round(s.width, 3),
                "height_m": round(s.height, 3),
                "alpha_deg": round(s.alpha_rad * 180.0 / 3.141592653589793, 2),
                "weight_kN_m": round(s.weight, 2),
                "pore_u_kPa": round(s.pore_u, 2),
                "driving_kN_m": round(s.driving, 2),
                "resisting_bishop_kN_m": round(s.resisting_bishop, 2),
            })
    return out


def export_summary_json(res: SlipCircleResult, path: str | Path) -> Path:
    out = Path(path)
    out.parent.mkdir(parents=True, exist_ok=True)
    payload = {
        "fos_bishop_simplified": round(res.fos_bishop, 4),
        "fos_fellenius": round(res.fos_fellenius, 4),
        "center_xc_m": round(res.xc, 3),
        "center_yc_m": round(res.yc, 3),
        "radius_m": round(res.radius, 3),
        "x_exit_m": round(res.x_exit, 3),
        "x_entry_m": round(res.x_entry, 3),
        "n_slices": len(res.slices),
        "converged": res.converged,
    }
    out.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    return out
