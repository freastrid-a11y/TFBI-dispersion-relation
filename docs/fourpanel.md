# `fourpanel.py` — Four-Panel Old vs. Complete Theory Growth-Rate Comparison

## Overview

Standalone plotting script producing a 2×2 growth-rate figure for one altitude, comparing the **old theory** — [`dispersion_rel_reduced.py`](dispersion_rel_reduced.md), new $a_{i0}$/$a_{e0}$ terms dropped — against the **complete theory** (Eq. 72, [`electron_kinetic.py`](electron_kinetic.md)), each at two field strengths: $E_0$ and $2E_0$ (105 and 210 mV/m) by default, or any two fields given with `--fields`. Panel titles show the field (e.g. "Old theory, $E$ = 105 mV/m"). For the default fields the grids are read from:

| Panel | CSV read from `data/` |
|---|---|
| Old theory, $E$ = 105 mV/m | `<alt>_reduced.csv` |
| Old theory, $E$ = 210 mV/m | `<alt>_reduced_doubleE.csv` |
| Complete theory, $E$ = 105 mV/m | `<alt>kinetic.csv` |
| Complete theory, $E$ = 210 mV/m | `<alt>_doubleEkinetic.csv` |

For other fields (`--fields E1 E2`, in mV/m) they are `<alt>_reduced_<E>mVm.csv` and `<alt>_kinetic_<E>mVm.csv`, and the figure is saved as `four_panel_<alt>_<E1>_<E2>mVm_growth.png`.

By default it is a pure **post-processing** script: it reads previously saved CSV grids from `data/` and plots the unstable region ($\gamma > 0$; everything else is masked). It plots the **growth rate** $\mathrm{Im}(\omega)$ by default, or the **real frequency** $\mathrm{Re}(\omega)$ of the dominant unstable mode with `--field frequency` (signed, so it uses a diverging colour map symmetric about 0). By default all four panels share one colour scale so they can be compared directly.

The script makes **one figure per invocation** for a single altitude (`--alt`, default `110`); run it once per altitude to get both.

---

## CLI

| Flag | Default | Description |
|---|---|---|
| `--alt` | `110` | Altitude (km) whose saved grids to plot. `104` and `110` ship with the repo; `105` requires the grids to be generated first with [`generate_grid_csv.py`](generate_grid_csv.md) (run index 8). Any altitude in `alt_eff` is accepted (e.g. `100`, run index 9). |
| `--fields E1 E2` | `105 210` | The two field strengths (mV/m) for the left and right columns. |
| `--solve` | off | Solve and save any of the four grids missing from `data/` first. Each runs in its own process with `E_SCALE = E / 105`, so every field-dependent quantity is recomputed. |
| `--force` | off | With `--solve`: solve all four grids again, even if they exist. |
| `--points`, `--kmax` | `100`, `100` | Grid points per axis and $k$ range ($\pm$`kmax` m$^{-1}$) when solving. |
| `--field {growth, frequency}` | `growth` | Plot $\mathrm{Im}(\omega)$ (growth) or $\mathrm{Re}(\omega)$ (frequency) of the dominant unstable mode. |
| `--separate-scales` | off | Give each panel its own colour bar instead of one shared scale. |
| `--old-electrons {isothermal, thermal}` | `isothermal` | Old-theory electrons: isothermal fluid with $\nu = \langle\nu_{en}\rangle$ (`dispersion_rel_reduced`), or thermal fluid with $\bar\nu_{en} = 5\nu_0$ and an energy equation as in `old_vs_new2.pdf` (`dispersion_rel_reduced_thermal`). With `thermal` the old-theory grids are `<alt>_reduced_thermal_<E>mVm.csv`, the panel titles say "Old theory (thermal e⁻, 5ν₀)" and the file name gets `_thermal`. |
| `--kx-positive` | off | Show only $k_x \ge 0$ (the maps are symmetric, $\gamma(-\mathbf{k}) = \gamma(\mathbf{k})$) and crop both axes to the region where any panel grows. Adds `_kxpos` to the file name. |
| `--save PATH` | `plots/fourpanel/four_panel_<alt>_growth.png`, or `plots/fourpanel/four_panel_<alt>_freq.png` for `--field frequency` | Output figure filename. |

---

## Usage Examples

```bash
python fourpanel.py --alt 110
python fourpanel.py --alt 104 --field frequency   # Re(omega) instead of growth
python fourpanel.py --alt 110 --separate-scales   # one colour bar per panel

# Altitude not already in data/: generate its four grids first (run 8 = 105 km)
python generate_grid_csv.py --run 8 --equation dispersion_rel_reduced --out data/105_reduced.csv
python generate_grid_csv.py --run 8 --equation dispersion_rel_reduced --e-scale 2 --out data/105_reduced_doubleE.csv
python generate_grid_csv.py --run 8 --equation eq_72_kinetic --out data/105kinetic.csv
python generate_grid_csv.py --run 8 --equation eq_72_kinetic --e-scale 2 --out data/105_doubleEkinetic.csv
python fourpanel.py --alt 105

# Other field strengths: solve the missing grids and plot (100 km, 45 and 60 mV/m)
python fourpanel.py --alt 100 --fields 45 60 --solve --points 150
python fourpanel.py --alt 100 --fields 45 60 --kx-positive   # only k_x >= 0

# Old theory with the supervisor's thermal fluid electrons (5 nu_0, energy equation)
python fourpanel.py --alt 100 --fields 45 60 --old-electrons thermal --solve --points 150
```
