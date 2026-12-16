"""
Four-panel figure: old theory (top row) vs complete theory (bottom row),
at two fields (left, right; E_0 and 2 E_0 by default), for one altitude.

    old theory:      fluid electrons, ions without i k.a_i0
                     --old-electrons isothermal (default): isothermal fluid
                       electrons, nu = <nu_en> (dispersion_rel_reduced)
                     --old-electrons thermal: fluid electrons with an energy
                       equation, nubar = 5 nu_0, nu ~ T_e, as in old_vs_new2.pdf
                       (dispersion_rel_reduced_thermal)
    complete theory: kinetic ions + kinetic electrons, Eq. 72 (eq_72_kinetic)

Plots the growth rate Im(omega), or the frequency Re(omega) with
--field frequency. Only unstable points (growth > 0) are shown.

    python fourpanel.py --alt 110
    python fourpanel.py --alt 104 --field frequency   # Re(omega) instead
    python fourpanel.py --alt 110 --separate-scales   # one colour bar per panel
    python fourpanel.py --alt 100 --fields 50 100 --solve   # other fields; solve missing grids
    python fourpanel.py --alt 100 --fields 45 60 --kx-positive   # only k_x >= 0
    python fourpanel.py --alt 100 --fields 45 60 --old-electrons thermal --solve

Reads the previously saved grids in data/. For the default fields
(105 and 210 mV/m):
    old, E   : data/<alt>_reduced.csv
    old, 2E  : data/<alt>_reduced_doubleE.csv
    new, E   : data/<alt>kinetic.csv
    new, 2E  : data/<alt>_doubleEkinetic.csv
For other fields (--fields E1 E2, in mV/m):
    data/<alt>_reduced_<E>mVm.csv and data/<alt>_kinetic_<E>mVm.csv
With --old-electrons thermal the old-theory grids are always
    data/<alt>_reduced_thermal_<E>mVm.csv
--solve computes any of these grids that are missing (about 6 minutes each
at --points 100) and saves them, so the figure can then be redrawn quickly.
By default all four panels share one colour scale, so they can be compared directly.
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_FIELDS = (105.0, 210.0)   # mV/m: E_0 and 2 E_0 from constants.py
BASE_FIELD = 105.0                # mV/m at E_SCALE = 1 (V_d = 2100 m/s, B = 5e-5 T)
PANELS = [  # (row, col, model, label, column: 0 = first field, 1 = second)
    (0, 0, "reduced", "Old theory", 0),
    (0, 1, "reduced", "Old theory", 1),
    (1, 0, "kinetic", "Complete theory", 0),
    (1, 1, "kinetic", "Complete theory", 1),
]
EQUATION = {"reduced": "dispersion_rel_reduced", "kinetic": "eq_72_kinetic",
            "reduced_thermal": "dispersion_rel_reduced_thermal"}
OLD_LABEL = {"reduced": "Old theory",
             "reduced_thermal": r"Old theory (thermal e$^-$, $5\nu_0$)"}
# CSV names for the default fields. These must match the files already in
# data/; the older "<alt>_kinetic*.csv" files are stale copies.
DEFAULT_SUFFIX = {("reduced", 0): "_reduced", ("reduced", 1): "_reduced_doubleE",
                  ("kinetic", 0): "kinetic", ("kinetic", 1): "_doubleEkinetic"}


def csv_path(alt, model, col, fields):
    """Grid CSV for one panel: the old names for 105/210 mV/m, else <alt>_<model>_<E>mVm.csv."""
    if tuple(fields) == DEFAULT_FIELDS and (model, col) in DEFAULT_SUFFIX:
        name = f"{alt}{DEFAULT_SUFFIX[(model, col)]}.csv"
    else:
        name = f"{alt}_{model}_{fields[col]:g}mVm.csv"
    return os.path.join(HERE, "data", name)


def panel_title(terms, field):
    """Panel title with the field in mV/m, e.g. 'Complete theory, E = 105 mV/m'."""
    return f"{terms}, $E$ = {field:g} mV/m"


def panels(old_model):
    """PANELS with the old-theory rows using old_model ('reduced' or 'reduced_thermal')."""
    return [(r, c, old_model if m == "reduced" else m,
             OLD_LABEL[old_model] if m == "reduced" else label, col)
            for r, c, m, label, col in PANELS]


def solve_missing(alt, fields, points, kmax, force=False, old_model="reduced"):
    """Solve and save every panel's grid that is not in data/ yet.

    Each grid runs in a new Python process with E_SCALE = field / 105, so
    constants.py computes T_e, drifts, heating, ... for that field.
    """
    import subprocess
    import sys
    for _, _, model, _, col in panels(old_model):
        path = csv_path(alt, model, col, fields)
        if os.path.exists(path) and not force:
            continue
        print(f"solving {os.path.basename(path)} ...", flush=True)
        subprocess.run(
            [sys.executable, os.path.abspath(__file__), "--solve-worker", model,
             "--alt", str(alt), "--points", str(points), "--kmax", str(kmax), "--out", path],
            env={**os.environ, "E_SCALE": repr(fields[col] / BASE_FIELD)},
            check=True, cwd=HERE,
        )


def solve_worker(model, alt, points, kmax, out):
    """Solve one grid (E_SCALE is already set) and save it as a CSV."""
    import main
    from constants import alt_eff
    from root import solve_grid
    run = int(np.where(alt_eff == alt)[0][0])
    k = np.linspace(-kmax, kmax, points)
    omega = solve_grid(main.EQUATIONS[EQUATION[model]], k, k, run)
    kx_grid, ky_grid = np.meshgrid(k, k)
    pd.DataFrame({
        "kx_m^-1": kx_grid.ravel(),
        "ky_m^-1": ky_grid.ravel(),
        "growth_rate_s^-1": omega.imag.ravel(),
        "frequency_rad_s^-1": omega.real.ravel(),
    }).to_csv(out, index=False)
    print("saved", out)


def load(path):
    """Read a grid CSV; return kx, ky, growth and frequency, NaN where stable."""
    df = pd.read_csv(path).sort_values(["ky_m^-1", "kx_m^-1"])
    kx = np.sort(df["kx_m^-1"].unique()); ky = np.sort(df["ky_m^-1"].unique())
    g = df["growth_rate_s^-1"].to_numpy().reshape(len(ky), len(kx))
    f = df["frequency_rad_s^-1"].to_numpy().reshape(len(ky), len(kx))
    unstable = g > 0
    return kx, ky, np.where(unstable, g, np.nan), np.where(unstable, f, np.nan)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    from constants import alt_eff
    ap.add_argument("--alt", type=int, default=110, choices=sorted(int(a) for a in alt_eff))
    ap.add_argument("--fields", type=float, nargs=2, default=list(DEFAULT_FIELDS),
                    metavar=("E1", "E2"), help="the two fields in mV/m (default: 105 210)")
    ap.add_argument("--solve", action="store_true", help="solve any missing grids first")
    ap.add_argument("--force", action="store_true", help="with --solve: solve all four again")
    ap.add_argument("--points", type=int, default=100, help="grid points per axis when solving")
    ap.add_argument("--kmax", type=float, default=100.0, help="k range +-kmax when solving")
    ap.add_argument("--solve-worker", default=None, help=argparse.SUPPRESS)
    ap.add_argument("--out", default=None, help=argparse.SUPPRESS)
    ap.add_argument("--field", choices=["growth", "frequency"], default="growth",
                    help="growth: Im(omega); frequency: Re(omega) of the dominant unstable mode")
    ap.add_argument("--separate-scales", action="store_true")
    ap.add_argument("--old-electrons", choices=["isothermal", "thermal"], default="isothermal",
                    help="old-theory electrons: isothermal fluid with nu = <nu_en> (default), "
                         "or thermal fluid with nubar = 5 nu_0 and an energy equation (old_vs_new2.pdf)")
    ap.add_argument("--kx-positive", action="store_true",
                    help="show only k_x >= 0 (gamma(-k) = gamma(k)), with the axes "
                         "cropped to the region where any panel grows")
    ap.add_argument("--save", default=None,
                    help="default: plots/fourpanel/four_panel_<alt>_growth.png (growth) "
                         "or plots/fourpanel/four_panel_<alt>_freq.png (frequency); "
                         "other fields add _<E1>_<E2>mVm to the name")
    a = ap.parse_args()

    if a.solve_worker:
        solve_worker(a.solve_worker, a.alt, a.points, a.kmax, a.out)
        return
    old_model = "reduced_thermal" if a.old_electrons == "thermal" else "reduced"
    layout = panels(old_model)
    if a.solve:
        solve_missing(a.alt, a.fields, a.points, a.kmax, force=a.force, old_model=old_model)

    data = {(m, c): load(csv_path(a.alt, m, c, a.fields)) for _, _, m, _, c in layout}

    if a.kx_positive:
        # The maps are symmetric, gamma(-k) = gamma(k), so the k_x >= 0 half
        # holds all the information. Hide k_x < 0, then crop both axes (to
        # the next multiple of 10 m^-1) around the region where any panel grows.
        xmax = ymax = 0.0
        for key, (kx, ky, g, f) in data.items():
            neg = kx < 0
            g, f = g.copy(), f.copy()
            g[:, neg] = np.nan
            f[:, neg] = np.nan
            data[key] = (kx, ky, g, f)
            iy, ix = np.nonzero(np.isfinite(g))
            if len(ix):
                xmax = max(xmax, kx[ix].max())
                ymax = max(ymax, np.abs(ky[iy]).max())
        xmax = min(10 * np.ceil(xmax / 10 + 0.05), max(kx.max() for kx, *_ in data.values()))
        ymax = min(10 * np.ceil(ymax / 10 + 0.05), max(ky.max() for _, ky, *_ in data.values()))

    freq = a.field == "frequency"
    idx = 3 if freq else 2
    cmap = "RdBu_r" if freq else "viridis"
    label = (r"Real frequency $\mathrm{Re}(\omega)$ [rad s$^{-1}$]" if freq
             else r"Growth rate $\mathrm{Im}(\omega)$ [s$^{-1}$]")
    # Re(omega) can be negative, so use a range symmetric about 0 (keeps 0
    # in the middle of the red-blue colour map).
    panel_max = {s: np.nanmax(np.abs(d[idx])) if freq else np.nanmax(d[idx])
                 for s, d in data.items()}
    vmax = max(panel_max.values())

    figsize = (10.5, 9.5)
    if a.kx_positive:
        # Panels are xmax wide and 2*ymax tall at equal aspect: size the figure to fit
        figsize = (10.5, 1.6 + 2 * 4.0 * (2 * ymax) / xmax)
    fig, axes = plt.subplots(2, 2, figsize=figsize, sharex=True, sharey=True, constrained_layout=True)
    mesh = None
    for r, c, m, terms, col in layout:
        s = (m, col)
        kx, ky = data[s][0], data[s][1]
        z = data[s][idx]
        ax = axes[r, c]
        hi = panel_max[s] if a.separate_scales else vmax
        lo = -hi if freq else 0
        mesh = ax.pcolormesh(kx, ky, np.ma.masked_invalid(z), cmap=cmap, vmin=lo, vmax=hi, shading="auto")
        if a.separate_scales:
            fig.colorbar(mesh, ax=ax, label=label)
        ax.set_title(panel_title(terms, a.fields[col]), fontsize=10, pad=4)
        ax.set_aspect("equal")
        if r == 1:
            ax.set_xlabel(r"$k_x$ [m$^{-1}$]")
        if c == 0:
            ax.set_ylabel(r"$k_y$ [m$^{-1}$]")
    if a.kx_positive:
        axes[0, 0].set_xlim(0, xmax)
        axes[0, 0].set_ylim(-ymax, ymax)
    if not a.separate_scales:
        fig.colorbar(mesh, ax=axes, shrink=0.8, pad=0.02, label=label)
    fig.suptitle(f"{'Real frequency' if freq else 'Growth rate'}, effective altitude {a.alt} km")

    tag = "" if tuple(a.fields) == DEFAULT_FIELDS else f"_{a.fields[0]:g}_{a.fields[1]:g}mVm"
    tag += "_thermal" if a.old_electrons == "thermal" else ""
    tag += "_kxpos" if a.kx_positive else ""
    save = a.save or os.path.join(HERE, "plots", "fourpanel",
                                  f"four_panel_{a.alt}{tag}{'_freq' if freq else '_growth'}.png")
    os.makedirs(os.path.dirname(save), exist_ok=True)
    fig.savefig(save, dpi=200)
    print("saved", save)


if __name__ == "__main__":
    main()
