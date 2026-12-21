# GeoRTM 1D v1.2.1

GeoRTM 1D is a one-dimensional reactive-transport model for CO2 mineralisation in mafic and
ultramafic rocks. It couples IPhreeqc (through PhreeqPy) to a mass-conservative,
total-variation-diminishing finite-volume advection–dispersion scheme with
porosity–permeability feedback, and is initialised from an oxide (XRF) analysis of any
igneous rock. Element budgets are closed and reported at every step.

This repository previously held an earlier screening tool ("GeoRTM v3.0"); it is kept in
the history under the tag `v3.0-screening` (commit a61edbf). GeoRTM 1D is a separate code with its own
version numbers (v1.0 to v1.2); release v1.2.1 is the version described in the manuscript.
Archived on Zenodo: https://doi.org/10.5281/zenodo.24397360 (all versions; each release has its own version DOI on that page).

## Install
```
pip install -e .            # from this folder; or: pip install numpy pandas scipy matplotlib phreeqpy openpyxl
pip install customtkinter   # for the graphical interface
```
Python 3.9 or later. The LLNL thermodynamic database (`georttm/llnl.dat`) is included.

## Run
```
python GeoRTM_1D.py             # graphical interface
python run_example.py           # scripted run, DTS-2b dunite preset
python run_example.py rock.xlsx # scripted run with your own analysis (two columns: oxide, wt%)
```
From Python:
```python
import georttm as G
p = G.SimulationParams1D(xrf=G.PRESETS["USGS BHVO-1 basalt"], n_cells=25, dt_days=30,
                         total_days=1826.25, injection_days=730.5, reservoir_temp_C=45,
                         injection_pCO2_bar=10, grain_diameter_m=0.1)
r = G.run_1d(p)
print(r["summary"]["mineralised_fraction_of_supplied_C"])
```

Using the interface:
1. **Input Config** – pick a preset (DTS-2b dunite, Oman BA1B harzburgite, BHVO-1 basalt,
   G-2 granite, SV31 olivine) or enter / import an oxide analysis; set column, flow and
   injection parameters.
2. **Simulation Runner** – the solver runs in a separate process; the log shows every
   time step and a live clock shows elapsed time and an estimate of the time left. Abort
   stops it at once. Typical times for the default 25-cell, 5-year column: dunite ~10 s,
   BA1B and G-2 ~1–2 min, BHVO-1 basalt 5–15 min.
3. **Diagnostic Plots** – fourteen standard figures; save all plots or export CSV.
4. **Results Explorer** – any stored variable on X and any number on Y (time series at a
   cell, profile at a time, or whole-column totals); save figures or export tables.

## Main options (`SimulationParams1D`)
| Option | Values |
|---|---|
| `transport_scheme` | `"tvd"` (van Leer-limited, default) or `"upwind"` |
| `limiter` | `"component"` (default) or `"common"` (one limiter per face, charge-consistent) |
| `splitting` | `"sequential"` (default) or `"strang"` |
| `flow_control` | `"pressure"` (fixed head, Kozeny–Carman, default) or `"rate"` (fixed flux) |
| `plagioclase` | `"solid_solution"` (default) or `"endmembers"` |
| `mg_silicate_sinks` | e.g. `["Chrysotile_s", "Brucite_s"]` (optional `"Talc_s"`, `"Sepiolite_s"`) |
| `magnesite_kinetics` | `None` (equilibrium) or `{"si_crit":0.5, "seed_area_m2_per_kgw":0.01, "crystal_d_m":1e-5, "rate_factor":1}` |
| `n_workers` | processes for the reaction step |
| `formation_water`, `injectate_water` | measured waters (mol/kgw; made electroneutral with Cl) |

## Tests
```
pytest -q        # 12 tests, about 30 s; run on Linux and Windows by GitHub Actions
```

## Reproduce the paper
```
bash paper/run_all.sh 2       # every simulation (2-3 h on two cores); results as CSV/JSON in paper/results/
python paper/make_figures.py  # figures Fig1-Fig9 (EPS + PNG) and paper/figures/metrics.json
```
Scripts: `paper/run_experiments.py` (column runs; `--list` shows them), `paper/oman_pilot.py`
(Oman shut-in), `paper/gsa_morris.py` (sensitivity analysis), `paper/damkohler.py` (Damköhler numbers), `paper/verification/v1–v5`
(tracer, splitting, PHREEQC TRANSPORT, Engesgaard–Kipp, performance). Every number in the
manuscript is in `paper/figures/metrics.json` or `paper/results/`.

## Layout
| Path | Content |
|---|---|
| `georttm/rtm_1d_engine.py` | norm, plagioclase solid solution, PHREEQC coupling, time loop, budgets |
| `georttm/rtm_1d_transport.py` | grid, flux, TVD/upwind transport operator, analytical solutions |
| `georttm/mineralogy.py` | oxide parsing, Fe(II)/Fe(III) and volatile budgets, ultramafic allocation |
| `georttm/gui.py`, `gui_worker.py` | graphical interface |
| `georttm/presets.py` | rock compositions and Oman waters used in the paper |
| `tests/` | automated tests |
| `paper/` | scripts, results and figures of the manuscript |

## Licence
MIT. Cite the archived release (Zenodo DOI in `CITATION.cff`) and the accompanying paper.
