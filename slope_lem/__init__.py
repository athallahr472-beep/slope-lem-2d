"""slope-lem-2d: 2D slope stability Limit Equilibrium Method (Fellenius & Bishop Simplified)."""

from .solver import (
    SoilParams,
    SlopeGeometry,
    SliceData,
    SlipCircleResult,
    SearchResult,
    evaluate_circle,
    search_critical_circle,
)
from .export import export_slices_csv, export_summary_json

__version__ = "1.0.0"

__all__ = [
    "SoilParams",
    "SlopeGeometry",
    "SliceData",
    "SlipCircleResult",
    "SearchResult",
    "evaluate_circle",
    "search_critical_circle",
    "export_slices_csv",
    "export_summary_json",
]
