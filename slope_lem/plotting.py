"""Publication-quality slope stability plots & live 2D search GIF in Latin Modern Math."""

from __future__ import annotations

import os
from pathlib import Path
import matplotlib

matplotlib.use("Agg")
from matplotlib import font_manager as fm
from matplotlib.animation import FuncAnimation, PillowWriter, FFMpegWriter
import matplotlib.pyplot as plt
import numpy as np

from .solver import SoilParams, SlopeGeometry, SlipCircleResult, SearchResult


def _configure_fonts() -> str:
    """Register and activate Latin Modern Math (with LaTeX-style fallbacks)."""
    candidates: list[Path] = []
    local_appdata = os.environ.get("LOCALAPPDATA")
    if local_appdata:
        candidates.append(Path(local_appdata) / "Microsoft" / "Windows" / "Fonts" / "latinmodern-math.otf")
    candidates.extend([
        Path(r"C:\Windows\Fonts\latinmodern-math.otf"),
        Path("/usr/share/fonts/opentype/lm/latinmodern-math.otf"),
        Path("/usr/local/share/fonts/latinmodern-math.otf"),
        Path.home() / "Library" / "Fonts" / "latinmodern-math.otf",
    ])

    selected_name: str | None = None
    for path in candidates:
        if path.is_file():
            try:
                fm.fontManager.addfont(str(path))
                selected_name = fm.FontProperties(fname=str(path)).get_name()
                break
            except Exception:
                pass

    installed = {f.name for f in fm.fontManager.ttflist}
    order = ["Latin Modern Math", "Latin Modern Roman", "cmr10", "DejaVu Serif"]
    if selected_name and selected_name not in order:
        order.insert(0, selected_name)
    family = [name for name in order if name in installed] or ["DejaVu Serif"]

    plt.rcParams.update({
        "font.family": family,
        "mathtext.fontset": "cm",
        "axes.unicode_minus": False,
        "font.size": 10,
    })
    return family[0]


ACTIVE_FONT = _configure_fonts()


def _style_axis(ax: plt.Axes) -> None:
    ax.set_facecolor("#FFFFFF")
    ax.grid(True, which="major", color="#CBD5E1", linewidth=0.75, linestyle="--", alpha=0.8)
    for spine in ("top", "right"):
        ax.spines[spine].set_visible(False)
    for spine in ("left", "bottom"):
        ax.spines[spine].set_color("#64748B")
    ax.tick_params(colors="#334155", labelsize=9.2)


def _draw_slope_base(ax: plt.Axes, geom: SlopeGeometry, y_bot: float) -> None:
    px = geom.profile[:, 0]
    py = geom.profile[:, 1]
    ax.fill_between(px, y_bot, py, color="#DECBAE", edgecolor="none", zorder=0)
    ax.plot(px, py, color="#334155", linewidth=2.2, zorder=3, label="Ground Surface")
    if geom.water_table is not None:
        wx = geom.water_table[:, 0]
        wy = geom.water_table[:, 1]
        ax.plot(wx, wy, color="#0284C7", linewidth=1.8, linestyle="--", zorder=4, label="Water Table")


def _circle_arc(res: SlipCircleResult, n_pts: int = 120) -> tuple[np.ndarray, np.ndarray]:
    xs = np.linspace(res.x_exit, res.x_entry, n_pts)
    inside = np.maximum(res.radius ** 2 - (xs - res.xc) ** 2, 0.0)
    ys = res.yc - np.sqrt(inside)
    return xs, ys


def plot_critical_slope(
    geom: SlopeGeometry,
    soil: SoilParams,
    res: SlipCircleResult,
    output: str | Path,
    dpi: int = 180,
) -> Path:
    """Plot slope cross-section with slices, phreatic line, and critical slip circle."""
    out = Path(output)
    out.parent.mkdir(parents=True, exist_ok=True)

    y_bot = min(float(geom.profile[:, 1].min()), min(s.y_base for s in res.slices)) - 2.5
    fig, ax = plt.subplots(figsize=(10.2, 5.8), facecolor="#F8FAFC")
    _style_axis(ax)
    _draw_slope_base(ax, geom, y_bot)

    # Slices inside critical failure mass
    for s in res.slices:
        x0 = s.x_mid - 0.5 * s.width
        x1 = s.x_mid + 0.5 * s.width
        ax.fill([x0, x1, x1, x0], [s.y_base, s.y_base, s.y_top, s.y_top], color="#EF4444", alpha=0.14, edgecolor="#94A3B8", linewidth=0.6, zorder=2)

    xs, ys = _circle_arc(res)
    ax.plot(xs, ys, color="#DC2626", linewidth=2.8, zorder=5, label="Critical Slip Circle")
    ax.scatter([res.xc], [res.yc], color="#DC2626", s=55, marker="+", linewidths=2.2, zorder=6)
    ax.plot([res.xc, res.x_exit], [res.yc, float(geom.y_ground(res.x_exit))], color="#DC2626", linewidth=0.8, linestyle=":", alpha=0.65)
    ax.plot([res.xc, res.x_entry], [res.yc, float(geom.y_ground(res.x_entry))], color="#DC2626", linewidth=0.8, linestyle=":", alpha=0.65)

    info = (
        f"Bishop Simplified: $FoS_B = {res.fos_bishop:.3f}$\n"
        f"Fellenius (OMS):   $FoS_F = {res.fos_fellenius:.3f}$\n"
        f"Center: $({res.xc:.1f},\\,{res.yc:.1f})$ m, $R = {res.radius:.1f}$ m\n"
        f"Soil: $c'={soil.c:.0f}$ kPa, $\\phi'={soil.phi_deg:.0f}^\\circ$, $\\gamma={soil.gamma:.1f}$ kN/m$^3$"
    )
    ax.text(
        0.02,
        0.96,
        info,
        transform=ax.transAxes,
        va="top",
        ha="left",
        fontsize=9.4,
        color="#0F172A",
        bbox=dict(boxstyle="round,pad=0.4", facecolor="#FFFFFF", edgecolor="#CBD5E1", alpha=0.95),
        zorder=7,
    )

    ax.set_title("2D Slope Stability — Critical Slip Circle (Method of Slices)", fontsize=13.0, pad=10)
    ax.set_xlabel("Distance, $x$ (m)", fontsize=10.5)
    ax.set_ylabel("Elevation, $y$ (m)", fontsize=10.5)
    ax.set_xlim(float(geom.profile[0, 0]), float(geom.profile[-1, 0]))
    ax.set_ylim(y_bot, max(float(geom.profile[:, 1].max()) + 4.5, res.yc + 1.5))
    ax.set_aspect("equal")
    ax.legend(frameon=True, facecolor="#FFFFFF", edgecolor="#CBD5E1", fontsize=9.2, loc="lower right")

    fig.tight_layout()
    fig.savefig(out, dpi=dpi, facecolor=fig.get_facecolor())
    plt.close(fig)
    return out


def plot_fos_contour(
    geom: SlopeGeometry,
    search: SearchResult,
    output: str | Path,
    dpi: int = 180,
) -> Path:
    """Plot Bishop FoS contour map over the slip-circle center grid (xc, yc)."""
    out = Path(output)
    out.parent.mkdir(parents=True, exist_ok=True)

    fig, ax = plt.subplots(figsize=(9.8, 5.4), facecolor="#F8FAFC")
    _style_axis(ax)

    XX, YY = np.meshgrid(search.grid_xc, search.grid_yc)
    fos_masked = np.ma.masked_invalid(search.grid_fos)
    cf = ax.contourf(XX, YY, fos_masked, levels=18, cmap="RdYlGn")
    cs = ax.contour(XX, YY, fos_masked, levels=10, colors="#0F172A", linewidths=0.6, alpha=0.55)
    ax.clabel(cs, inline=True, fontsize=8.0, fmt="%.2f")

    _draw_slope_base(ax, geom, float(geom.profile[:, 1].min()) - 1.5)
    c = search.critical
    ax.scatter([c.xc], [c.yc], color="#DC2626", s=85, marker="*", zorder=7, label=f"Min $FoS_B = {c.fos_bishop:.3f}$")

    cb = fig.colorbar(cf, ax=ax, shrink=0.9, pad=0.03)
    cb.set_label("Factor of Safety, $FoS_B$", fontsize=10.0)
    ax.set_title("Grid Search — Factor of Safety Contour Over Circle Centers $(x_c, y_c)$", fontsize=12.6, pad=10)
    ax.set_xlabel("Circle Center $x_c$ (m)", fontsize=10.5)
    ax.set_ylabel("Circle Center $y_c$ (m)", fontsize=10.5)
    ax.legend(frameon=True, facecolor="#FFFFFF", edgecolor="#CBD5E1", fontsize=9.2, loc="lower right")

    fig.tight_layout()
    fig.savefig(out, dpi=dpi, facecolor=fig.get_facecolor())
    plt.close(fig)
    return out


def plot_slice_forces(
    res: SlipCircleResult,
    output: str | Path,
    dpi: int = 180,
) -> Path:
    """Plot driving vs resisting forces along each slice of the critical slip circle."""
    out = Path(output)
    out.parent.mkdir(parents=True, exist_ok=True)

    ids = np.arange(1, len(res.slices) + 1)
    driv = [s.driving for s in res.slices]
    r_b = [s.resisting_bishop for s in res.slices]
    r_f = [s.resisting_fellenius for s in res.slices]

    fig, ax = plt.subplots(figsize=(9.6, 4.8), facecolor="#F8FAFC")
    _style_axis(ax)

    ax.bar(ids, driv, width=0.58, color="#DC2626", alpha=0.68, label="Driving $W\\sin\\alpha$")
    ax.plot(ids, r_b, color="#059669", linewidth=2.3, marker="o", markersize=4.2, label="Resisting (Bishop)")
    ax.plot(ids, r_f, color="#2563EB", linewidth=1.9, linestyle="--", marker="s", markersize=3.6, label="Resisting (Fellenius)")
    ax.axhline(0.0, color="#475569", linewidth=0.9)

    ax.set_title("Slice Force Distribution Along Critical Slip Surface", fontsize=12.6, pad=10)
    ax.set_xlabel("Slice Number", fontsize=10.4)
    ax.set_ylabel("Force per Unit Width (kN/m)", fontsize=10.4)
    ax.legend(frameon=True, facecolor="#FFFFFF", edgecolor="#CBD5E1", fontsize=9.2, loc="upper left")

    fig.tight_layout()
    fig.savefig(out, dpi=dpi, facecolor=fig.get_facecolor())
    plt.close(fig)
    return out


def animate_slope_search_2d(
    geom: SlopeGeometry,
    search: SearchResult,
    output: str | Path,
    max_frames: int = 48,
    fps: int = 8,
    dpi: int = 90,
) -> Path:
    """Render a live 2D animation (.gif or .mp4) sweeping candidate slip circles to minimum FoS."""
    out = Path(output)
    out.parent.mkdir(parents=True, exist_ok=True)

    hist = search.history
    idx = np.linspace(0, len(hist) - 1, min(len(hist), max_frames)).astype(int)
    samples = [hist[i] for i in idx]
    # Append final critical circle for a short pause at the end
    samples.extend([search.critical] * 6)

    y_bot = min(float(geom.profile[:, 1].min()), min(s.y_base for s in search.critical.slices)) - 2.5
    fig, ax = plt.subplots(figsize=(9.2, 5.2), facecolor="#F8FAFC")
    _style_axis(ax)
    _draw_slope_base(ax, geom, y_bot)

    trial_line, = ax.plot([], [], color="#64748B", linewidth=1.9, linestyle="--", alpha=0.85, label="Trial Circle")
    best_line, = ax.plot([], [], color="#DC2626", linewidth=2.8, label="Best So Far")
    best_center = ax.scatter([], [], color="#DC2626", s=50, marker="+", linewidths=2.0, zorder=6)

    status = ax.text(
        0.02,
        0.96,
        "",
        transform=ax.transAxes,
        va="top",
        ha="left",
        fontsize=9.8,
        color="#0F172A",
        bbox=dict(boxstyle="round,pad=0.35", facecolor="#FFFFFF", edgecolor="#CBD5E1"),
        zorder=7,
    )

    ax.set_title("2D Slip Circle Search — Bishop Simplified Method", fontsize=12.6, pad=10)
    ax.set_xlabel("Distance, $x$ (m)", fontsize=10.2)
    ax.set_ylabel("Elevation, $y$ (m)", fontsize=10.2)
    ax.set_xlim(float(geom.profile[0, 0]), float(geom.profile[-1, 0]))
    ax.set_ylim(y_bot, float(geom.profile[:, 1].max()) + 10.0)
    ax.set_aspect("equal")
    ax.legend(frameon=True, facecolor="#FFFFFF", edgecolor="#CBD5E1", fontsize=9.0, loc="lower right")

    best_so_far = {"res": samples[0]}

    def _update(frame_idx: int):
        cur = samples[frame_idx]
        if cur.fos_bishop < best_so_far["res"].fos_bishop:
            best_so_far["res"] = cur
        tx, ty = _circle_arc(cur)
        bx, by = _circle_arc(best_so_far["res"])
        trial_line.set_data(tx, ty)
        best_line.set_data(bx, by)
        best_center.set_offsets([[best_so_far["res"].xc, best_so_far["res"].yc]])
        status.set_text(
            f"Trial $FoS_B = {cur.fos_bishop:.3f}$  |  "
            f"Min $FoS_B = {best_so_far['res'].fos_bishop:.3f}$"
        )
        return trial_line, best_line, best_center, status

    anim = FuncAnimation(fig, _update, frames=len(samples), interval=1000 / fps, blit=False)
    if out.suffix.lower() == ".mp4":
        writer = FFMpegWriter(fps=fps, bitrate=1400)
    else:
        writer = PillowWriter(fps=fps)
    anim.save(str(out), writer=writer, dpi=dpi)
    plt.close(fig)
    return out
