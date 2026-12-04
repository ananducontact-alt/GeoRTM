"""GeoRTM 1D - scripted example run.

Runs the paper's base-case column (USGS DTS-2b dunite, 50 m, 25 cells, 45 degC,
10 bar CO2, two years of injection and three of chase) and writes CSV, JSON and the
diagnostic plots to ./example_results.  Any oxide analysis can be used instead:
pass a two-column spreadsheet (oxide, wt%) as the first argument.

    python run_example.py                 # DTS-2b preset
    python run_example.py my_rock.xlsx    # your own analysis
"""
import os, sys, json
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "georttm"))
from rtm_1d_engine import SimulationParams1D, run_1d, classify_rock_type, compute_rco2_summary  # noqa: E402
from rtm_1d_plots import plot_all_1d_diagnostics  # noqa: E402
from presets import DTS2B  # noqa: E402


def read_excel(path):
    df = pd.read_excel(path)
    out = {}
    for _, row in df.iterrows():
        key = str(row.iloc[0]).strip().translate(str.maketrans("₂₃₄", "234"))
        try:
            out[key] = float(row.iloc[1])
        except (TypeError, ValueError):
            pass
    out.pop("Sum", None); out.pop("Total", None)
    return out


if __name__ == "__main__":
    xrf = read_excel(sys.argv[1]) if len(sys.argv) > 1 else dict(DTS2B)
    name = os.path.splitext(os.path.basename(sys.argv[1]))[0] if len(sys.argv) > 1 else "DTS-2b"
    out = os.path.join(HERE, "example_results")
    os.makedirs(out, exist_ok=True)
    cls = classify_rock_type(xrf); rco2 = compute_rco2_summary(xrf)
    print(f"{name}: {cls['name']}  Mg# = {cls['Mg_number']:.1f}  R_CO2 = {rco2['RCO2_kg_per_t']:.1f} kg/t")
    params = SimulationParams1D(xrf=xrf, sample_name=name, column_length_m=50.0, n_cells=25,
                                injection_days=730.5, total_days=1826.25, dt_days=30.0,
                                reservoir_temp_C=45.0, injection_pCO2_bar=10.0, grain_diameter_m=0.1,
                                initial_porosity=0.04, darcy_velocity_m_s=3.0e-7, dispersivity_m=0.5)
    res = run_1d(params, progress_callback=lambda f, m: print(f"  [{100 * f:5.1f}%] {m}"))
    res["dataframe"].to_csv(os.path.join(out, f"{name}_timeseries.csv"), index=False)
    res["profiles"].to_csv(os.path.join(out, f"{name}_profiles.csv"), index=False)
    with open(os.path.join(out, f"{name}_summary.json"), "w") as f:
        json.dump({k: (float(v) if isinstance(v, (int, float, np.floating, np.integer)) else str(v))
                   for k, v in res["summary"].items()}, f, indent=2)
    plot_all_1d_diagnostics(res, output_dir=out, sample_name=name)
    s = res["summary"]
    print(f"Mineralised CO2: {s['mineral_CO2_trapped_tonnes'] * 1e3:.3f} kg "
          f"({100 * s['mineralised_fraction_of_supplied_C']:.1f}% of supplied carbon); "
          f"carbon budget residual {s['C_balance_rel_residual_max']:.1e}")
