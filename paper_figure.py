"""
Paper-style figure: complete theory (left) vs old theory (right), one row per
field, k_x >= 0 only, in the style of Fig. 5 of old_vs_new2.pdf.

    python paper_figure.py --alt 100 --fields 45 60 --solve
    python paper_figure.py --alt 104 --fields 37.5 50 --solve

    complete theory: kinetic ions + kinetic electrons, Eq. 72 (eq_72_kinetic)
    old theory:      ions without i k.a_i0, fluid electrons with an energy
                     equation and collision rate 5 nu_0 (dispersion_rel_reduced_thermal)

Each row has its own k window, taken from the coarse four-panel grids in
data/ (fourpanel.py --solve) with a margin, and solved again on a finer grid
(--dk, default: window size / 150). The fine grids are saved in data/paper/.

Figure features:
  - viridis colour map (as in fourpanel.py) on a logarithmic scale from 3 s^-1
    up to a round number above the largest peak, common to all panels; growing
    waves below 3 s^-1 get the darkest colour, damped waves are grey
  - black line: gamma = 0 of the panel; red dashed: gamma = 0 of the other
    theory at the same field
  - white cross at the maximum, with gamma_max, |k| and the angle theta of k
    from the k_x axis (towards +k_y, i.e. towards E_0)
"""
import argparse
import os
import subprocess
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import BoundaryNorm, ListedColormap, LogNorm

HERE = os.path.dirname(os.path.abspath(__file__))
PAPER_DATA = os.path.join(HERE, "data", "paper")
BASE_FIELD = 105.0     # mV/m at E_SCALE = 1
MODELS = {             # column -> (model name, equation in main.EQUATIONS, label)
    0: ("kinetic", "eq_72_kinetic", "complete theory"),
    1: ("reduced_thermal", "dispersion_rel_reduced_thermal", "old theory"),
}
GMIN = 3.0             # bottom of the colour scale (s^-1)


def coarse_csv(alt, model, field):
    """The coarse +-k grid written by fourpanel.py --solve for this field."""
    return os.path.join(HERE, "data", f"{alt}_{model}_{field:g}mVm.csv")


def fine_csv(alt, model, field):
    return os.path.join(PAPER_DATA, f"{alt}_{model}_{field:g}mVm.csv")


def nice_up(x, step):
    return step * np.ceil(x / step)


def window_from_coarse(alt, field):
    """k_x max and k_y range around the growth of both theories, plus a margin."""
    xs, ys = [], []
    for model, _, _ in MODELS.values():
        path = coarse_csv(alt, model, field)
        if not os.path.exists(path):
            raise SystemExit(f"{path} not found: run fourpanel.py --alt {alt} --fields ... "
                             f"--old-electrons thermal --solve first, or pass --window")
        d = pd.read_csv(path)
        d = d[(d["kx_m^-1"] >= 0) & (d["growth_rate_s^-1"] > 0)]
        xs.append(d["kx_m^-1"].max())
        ys += [d["ky_m^-1"].min(), d["ky_m^-1"].max()]
    kx_max, ky_min, ky_max = max(xs), min(ys), max(ys)
    margin = 0.1 * kx_max
    step = 2.0 if kx_max < 50 else 4.0
    return (nice_up(kx_max + margin, step),
            -nice_up(-ky_min + margin, step),
            nice_up(ky_max + margin, step))


def solve_worker(model, alt, kx_max, ky_min, ky_max, dk, out):
    """Solve one window (E_SCALE is already set) and save it."""
    import main
    from constants import alt_eff
    from root import solve_grid
    run = int(np.where(alt_eff == alt)[0][0])
    equation = {m: eq for m, eq, _ in MODELS.values()}[model]
    kx = np.arange(0.0, kx_max + dk / 2, dk)
    ky = np.arange(ky_min, ky_max + dk / 2, dk)
    omega = solve_grid(main.EQUATIONS[equation], kx, ky, run)
    KX, KY = np.meshgrid(kx, ky)
    os.makedirs(os.path.dirname(out), exist_ok=True)
    pd.DataFrame({"kx_m^-1": KX.ravel(), "ky_m^-1": KY.ravel(),
                  "growth_rate_s^-1": omega.imag.ravel(),
                  "frequency_rad_s^-1": omega.real.ravel()}).to_csv(out, index=False)
    print("saved", out)


def load(path):
    """kx, ky (1-D) and growth (2-D, NaN where no root was found)."""
    d = pd.read_csv(path).sort_values(["ky_m^-1", "kx_m^-1"])
    kx = np.sort(d["kx_m^-1"].unique()); ky = np.sort(d["ky_m^-1"].unique())
    g = d["growth_rate_s^-1"].to_numpy().reshape(len(ky), len(kx))
    return kx, ky, g


def nice_top(x):
    """Smallest of 1, 2, 3, 5 x 10^n that is >= x."""
    n = np.floor(np.log10(x))
    for m in (1, 2, 3, 5, 10):
        if m * 10**n >= x:
            return m * 10**n


def thin_space_int(x):
    return f"{x:,.0f}".replace(",", "\u2009")


def plot(alt, fields, save):
    rows = []
    for field in fields:
        data = {col: load(fine_csv(alt, MODELS[col][0], field)) for col in MODELS}
        rows.append((field, data))
    gmax = max(np.nanmax(g) for _, data in rows for (_, _, g) in data.values())
    top = nice_top(gmax)
    # 30 log-spaced colour bands from GMIN to top, plus one band 0 < gamma < GMIN
    # in the darkest colour. Filling from gamma = 0 makes the colour reach the
    # black gamma = 0 line exactly; damped areas stay unfilled (grey background).
    n_bands = 30
    cmap = plt.get_cmap("viridis")      # same colour map as fourpanel.py
    band_colors = [cmap(0.04 + 0.96 * (i + 0.5) / n_bands) for i in range(n_bands)]
    under = cmap(0.0)
    levels = np.concatenate([[0.0], np.geomspace(GMIN, top, n_bands + 1)])
    fill_cmap = ListedColormap([under] + band_colors)
    norm = BoundaryNorm(levels, fill_cmap.N)
    bar_cmap = ListedColormap(band_colors)
    bar_cmap.set_under(under)

    # Each row keeps equal aspect: its height follows its k_y / k_x ratio
    ratios = [(ky[-1] - ky[0]) / (kx[-1] - kx[0]) for _, data in rows for kx, ky, _ in [data[0]]]
    # Panel width in inches; the figure height is set so the panels fill their
    # cells (equal aspect) with room for titles, axis labels and the colour bar.
    panel_w, title_h, label_h, bar_h = 3.9, 0.45, 0.65, 0.9
    heights = [panel_w * r for r in ratios]
    fig_h = sum(heights) + len(rows) * (title_h + label_h) + bar_h + 0.4
    fig = plt.figure(figsize=(2 * panel_w + 1.6, fig_h))
    gs = fig.add_gridspec(len(rows) + 1, 2, height_ratios=[*heights, 0.18],
                          hspace=(title_h + label_h) / np.mean(heights), wspace=0.22,
                          top=1 - 0.45 / fig_h, bottom=0.55 / fig_h, left=0.09, right=0.97)
    letters = iter("abcdefgh")
    for r, (field, data) in enumerate(rows):
        # gamma = 0 lines need a field without gaps: no root found counts as damped
        zero = {col: np.where(np.isfinite(g), g, -1.0) for col, (_, _, g) in data.items()}
        for col, (kx, ky, g) in data.items():
            ax = fig.add_subplot(gs[r, col])
            ax.set_facecolor("#e6e4df")                       # grey: damped
            ax.contourf(kx, ky, zero[col], levels=levels, cmap=fill_cmap, norm=norm)
            ax.contour(kx, ky, zero[col], levels=[0.0], colors="black", linewidths=1.2)
            ax.contour(kx, ky, zero[1 - col], levels=[0.0], colors="#d62728",
                       linewidths=1.4, linestyles="--")
            # Maximum
            iy, ix = np.unravel_index(np.nanargmax(np.where(np.isfinite(g), g, -np.inf)), g.shape)
            kmag, theta = np.hypot(kx[ix], ky[iy]), np.degrees(np.arctan2(ky[iy], kx[ix]))
            ax.plot(kx[ix], ky[iy], marker="x", ms=9, mew=2.2, color="white",
                    path_effects=[pe.Stroke(linewidth=4, foreground="black"), pe.Normal()])
            ax.text(0.02, 0.97,
                    rf"$\gamma_{{\max}} = {thin_space_int(g[iy, ix])}$ s$^{{-1}}$, "
                    rf"$k = {kmag:.0f}$ m$^{{-1}}$, $\theta = {theta:.0f}^\circ$",
                    transform=ax.transAxes, va="top", ha="left", fontsize=8,
                    bbox=dict(boxstyle="square,pad=0.25", fc="white", ec="none", alpha=0.8))
            ax.set_xlim(kx[0], kx[-1]); ax.set_ylim(ky[0], ky[-1])
            ax.set_aspect("equal")
            ax.set_title(f"({next(letters)}) {MODELS[col][2]}, $E_0 = {field:g}$ mV/m",
                         loc="left", fontsize=11)
            ax.set_xlabel(r"$k_x$ (m$^{-1}$), along $\mathbf{E}_0 \times \mathbf{B}$")
            if col == 0:
                ax.set_ylabel(r"$k_y$ (m$^{-1}$), along $\mathbf{E}_0$")
    cax = fig.add_subplot(gs[-1, :])
    sm = plt.cm.ScalarMappable(norm=LogNorm(GMIN, top), cmap=bar_cmap)
    cb = fig.colorbar(sm, cax=cax, orientation="horizontal", extend="min")
    ticks = [t for t in (3, 10, 30, 100, 300, 1000, 3000, 10000, 30000) if GMIN <= t <= top]
    cb.set_ticks(ticks)
    cb.set_ticklabels([thin_space_int(t) for t in ticks])
    cb.set_label(r"growth rate $\gamma$ (s$^{-1}$); grey: damped")
    fig.suptitle(f"Effective altitude {alt} km", y=0.99)
    os.makedirs(os.path.dirname(save), exist_ok=True)
    fig.savefig(save, dpi=200, bbox_inches="tight")
    print("saved", save)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--alt", type=int, required=True)
    ap.add_argument("--fields", type=float, nargs=2, required=True, metavar=("E1", "E2"))
    ap.add_argument("--solve", action="store_true", help="solve any missing fine grids first")
    ap.add_argument("--force", action="store_true", help="with --solve: solve them again")
    ap.add_argument("--dk", type=float, default=None,
                    help="grid spacing in m^-1 (default: window k_x size / 150)")
    ap.add_argument("--window", type=float, nargs=6, default=None,
                    metavar=("KX1", "KYMIN1", "KYMAX1", "KX2", "KYMIN2", "KYMAX2"),
                    help="k_x max and k_y range for each row, instead of the automatic windows")
    ap.add_argument("--save", default=None,
                    help="default: plots/paper/paper_<alt>_<E1>_<E2>mVm.png")
    ap.add_argument("--solve-worker", nargs=7, default=None, help=argparse.SUPPRESS)
    a = ap.parse_args()

    if a.solve_worker:
        model, alt, kx_max, ky_min, ky_max, dk, out = a.solve_worker
        solve_worker(model, int(alt), float(kx_max), float(ky_min), float(ky_max), float(dk), out)
        return

    if a.solve:
        jobs = []
        for i, field in enumerate(a.fields):
            win = tuple(a.window[3 * i:3 * i + 3]) if a.window else window_from_coarse(a.alt, field)
            dk = a.dk or win[0] / 150
            print(f"{field:g} mV/m: k_x 0-{win[0]:g}, k_y {win[1]:g} to {win[2]:g}, dk = {dk:.3g}", flush=True)
            for model, _, _ in MODELS.values():
                out = fine_csv(a.alt, model, field)
                if os.path.exists(out) and not a.force:
                    continue
                jobs.append(subprocess.Popen(
                    [sys.executable, os.path.abspath(__file__), "--alt", str(a.alt),
                     "--fields", *map(str, a.fields), "--solve-worker", model, str(a.alt),
                     *map(str, win), str(dk), out],
                    env={**os.environ, "E_SCALE": repr(field / BASE_FIELD)}, cwd=HERE))
        for j in jobs:                      # the grids run in parallel
            if j.wait() != 0:
                raise SystemExit("a solve failed")

    save = a.save or os.path.join(HERE, "plots", "paper",
                                  f"paper_{a.alt}_{a.fields[0]:g}_{a.fields[1]:g}mVm.png")
    plot(a.alt, a.fields, save)


if __name__ == "__main__":
    main()
