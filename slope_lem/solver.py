"""2D Slope Stability Limit Equilibrium Method (Fellenius & Bishop Simplified).

Units: kN, m, kPa, kN/m^3, degrees.
"""

from __future__ import annotations

from dataclasses import dataclass
import numpy as np


GAMMA_W = 9.81


@dataclass
class SoilParams:
    """Mohr-Coulomb homogeneous soil parameters."""

    c: float = 15.0         # Effective cohesion c' (kPa)
    phi_deg: float = 24.0   # Effective friction angle phi' (deg)
    gamma: float = 18.5     # Total unit weight (kN/m^3)
    name: str = "Cohesive-Frictional Fill"


@dataclass
class SlopeGeometry:
    """Piecewise-linear 2D slope ground surface and optional phreatic water table."""

    profile: np.ndarray              # shape (N, 2) sorted by x ascending
    water_table: np.ndarray | None = None  # optional shape (M, 2)

    def y_ground(self, x: float | np.ndarray) -> float | np.ndarray:
        return np.interp(x, self.profile[:, 0], self.profile[:, 1])

    def y_water(self, x: float | np.ndarray) -> float | np.ndarray | None:
        if self.water_table is None:
            return None
        return np.interp(x, self.water_table[:, 0], self.water_table[:, 1])

    @classmethod
    def simple_slope(
        cls,
        height: float = 10.0,
        slope_ratio: float = 1.5,
        toe_berm: float = 12.0,
        crest_berm: float = 16.0,
        with_water_table: bool = True,
    ) -> "SlopeGeometry":
        """Create a classic slope rising to the right (toe at x=toe_berm, y=0)."""
        run = height * slope_ratio
        x_toe = toe_berm
        x_crest = x_toe + run
        profile = np.array([
            [0.0, 0.0],
            [x_toe, 0.0],
            [x_crest, height],
            [x_crest + crest_berm, height],
        ])
        wt = None
        if with_water_table:
            wt = np.array([
                [0.0, -0.5],
                [x_toe, 0.0],
                [x_crest, height * 0.55],
                [x_crest + crest_berm, height * 0.62],
            ])
        return cls(profile=profile, water_table=wt)


@dataclass
class SliceData:
    x_mid: float
    y_top: float
    y_base: float
    width: float
    height: float
    alpha_rad: float
    base_length: float
    weight: float
    pore_u: float
    driving: float
    resisting_fellenius: float
    resisting_bishop: float


@dataclass
class SlipCircleResult:
    xc: float
    yc: float
    radius: float
    x_entry: float
    x_exit: float
    fos_fellenius: float
    fos_bishop: float
    slices: list[SliceData]
    converged: bool


@dataclass
class SearchResult:
    critical: SlipCircleResult
    grid_xc: np.ndarray
    grid_yc: np.ndarray
    grid_fos: np.ndarray       # shape (ny, nx) minimum Bishop FoS at each center
    history: list[SlipCircleResult]  # sampled valid circles for animation


def _circle_intersections(geom: SlopeGeometry, xc: float, yc: float, R: float) -> tuple[float, float] | None:
    """Find leftmost (exit) and rightmost (entry) intersections between circle and slope surface."""
    x_min = float(geom.profile[0, 0])
    x_max = float(geom.profile[-1, 0])
    xs = np.linspace(x_min, x_max, 240)
    dx = xs - xc
    inside = R * R - dx * dx
    valid = inside > 0.0
    if not np.any(valid):
        return None
    y_circ = np.full_like(xs, np.inf)
    y_circ[valid] = yc - np.sqrt(inside[valid])
    diff = y_circ - geom.y_ground(xs)  # negative when circle is below ground

    below_idx = np.where(diff < -1e-4)[0]
    if below_idx.size < 6:
        return None
    i0 = int(below_idx[0])
    i1 = int(below_idx[-1])
    if i0 <= 0 or i1 >= xs.size - 1:
        return None

    # Refine both endpoints linearly
    x_left = float(xs[i0 - 1] + (0.0 - diff[i0 - 1]) / (diff[i0] - diff[i0 - 1]) * (xs[i0] - xs[i0 - 1]))
    x_right = float(xs[i1] + (0.0 - diff[i1]) / (diff[i1 + 1] - diff[i1]) * (xs[i1 + 1] - xs[i1]))
    if (x_right - x_left) < 1.5:
        return None
    return x_left, x_right


def evaluate_circle(
    geom: SlopeGeometry,
    soil: SoilParams,
    xc: float,
    yc: float,
    R: float,
    n_slices: int = 25,
    max_iter: int = 40,
    tol: float = 1e-5,
) -> SlipCircleResult | None:
    """Evaluate Fellenius & Bishop Simplified FoS for a single circular slip surface."""
    inter = _circle_intersections(geom, xc, yc, R)
    if inter is None:
        return None
    x_left, x_right = inter
    edges = np.linspace(x_left, x_right, n_slices + 1)
    width = float(edges[1] - edges[0])
    phi = np.deg2rad(soil.phi_deg)
    tan_phi = float(np.tan(phi))

    raw: list[tuple[float, float, float, float, float, float, float, float]] = []
    driving_sum = 0.0
    res_fell_sum = 0.0

    for i in range(n_slices):
        xm = 0.5 * float(edges[i] + edges[i + 1])
        inside = R * R - (xm - xc) ** 2
        if inside <= 0.0:
            return None
        y_base = yc - float(np.sqrt(inside))
        y_top = float(geom.y_ground(xm))
        h = y_top - y_base
        if h <= 0.0:
            continue

        # Positive alpha when base slopes downward toward the toe (right-rising slope)
        sin_a = (xm - xc) / R
        if abs(sin_a) >= 0.96:
            return None
        alpha = float(np.arcsin(sin_a))
        cos_a = float(np.cos(alpha))
        length = width / cos_a
        W = soil.gamma * width * h

        yw = geom.y_water(xm)
        if yw is not None and float(yw) > y_base:
            u = GAMMA_W * min(float(yw) - y_base, h)
        else:
            u = 0.0

        eff_normal = max(W * cos_a - u * length, 0.0)
        driv = W * sin_a
        r_fell = soil.c * length + eff_normal * tan_phi

        driving_sum += driv
        res_fell_sum += r_fell
        raw.append((xm, y_top, y_base, h, alpha, length, W, u))

    if len(raw) < 6 or driving_sum <= 1e-3:
        return None

    fos_f = res_fell_sum / driving_sum
    if fos_f <= 0.05 or fos_f > 20.0:
        return None

    # Bishop Simplified fixed-point iteration
    fos_b = max(fos_f, 0.5)
    converged = False
    for _ in range(max_iter):
        num = 0.0
        valid = True
        for xm, y_top, y_base, h, alpha, length, W, u in raw:
            m_alpha = np.cos(alpha) + (np.sin(alpha) * tan_phi) / fos_b
            if m_alpha <= 0.2:
                valid = False
                break
            num += (soil.c * width + max(W - u * width, 0.0) * tan_phi) / m_alpha
        if not valid:
            return None
        fos_new = num / driving_sum
        if abs(fos_new - fos_b) < tol:
            fos_b = fos_new
            converged = True
            break
        fos_b = 0.7 * fos_new + 0.3 * fos_b

    slices: list[SliceData] = []
    for xm, y_top, y_base, h, alpha, length, W, u in raw:
        m_alpha = float(np.cos(alpha) + (np.sin(alpha) * tan_phi) / fos_b)
        r_fell = soil.c * length + max(W * np.cos(alpha) - u * length, 0.0) * tan_phi
        r_bish = (soil.c * width + max(W - u * width, 0.0) * tan_phi) / m_alpha
        slices.append(
            SliceData(
                x_mid=xm,
                y_top=y_top,
                y_base=y_base,
                width=width,
                height=h,
                alpha_rad=alpha,
                base_length=length,
                weight=W,
                pore_u=u,
                driving=W * np.sin(alpha),
                resisting_fellenius=r_fell,
                resisting_bishop=r_bish,
            )
        )

    return SlipCircleResult(
        xc=xc,
        yc=yc,
        radius=R,
        x_entry=x_right,
        x_exit=x_left,
        fos_fellenius=float(fos_f),
        fos_bishop=float(fos_b),
        slices=slices,
        converged=converged,
    )


def search_critical_circle(
    geom: SlopeGeometry,
    soil: SoilParams,
    nx: int = 18,
    ny: int = 16,
    n_radii: int = 12,
    n_slices: int = 25,
) -> SearchResult:
    """Grid search over circle centers (xc, yc) and radii to locate minimum Bishop FoS."""
    x_min = float(geom.profile[0, 0])
    x_max = float(geom.profile[-1, 0])
    y_min = float(geom.profile[:, 1].min())
    y_max = float(geom.profile[:, 1].max())
    H = max(y_max - y_min, 1.0)

    grid_xc = np.linspace(x_min + 0.12 * (x_max - x_min), x_max - 0.30 * (x_max - x_min), nx)
    grid_yc = np.linspace(y_max + 0.05 * H, y_max + 1.85 * H, ny)
    grid_fos = np.full((ny, nx), np.nan)

    best: SlipCircleResult | None = None
    history: list[SlipCircleResult] = []

    for j, yc in enumerate(grid_yc):
        for i, xc in enumerate(grid_xc):
            r_min = max(yc - y_max + 0.45 * H, 0.6 * H)
            r_max = yc - y_min + 0.90 * H
            local_best: SlipCircleResult | None = None
            for R in np.linspace(r_min, r_max, n_radii):
                res = evaluate_circle(geom, soil, float(xc), float(yc), float(R), n_slices=n_slices)
                if res is None:
                    continue
                if local_best is None or res.fos_bishop < local_best.fos_bishop:
                    local_best = res
            if local_best is not None:
                grid_fos[j, i] = local_best.fos_bishop
                history.append(local_best)
                if best is None or local_best.fos_bishop < best.fos_bishop:
                    best = local_best

    if best is None:
        raise RuntimeError("No valid slip circle found in the specified search grid.")

    return SearchResult(
        critical=best,
        grid_xc=grid_xc,
        grid_yc=grid_yc,
        grid_fos=grid_fos,
        history=history,
    )
