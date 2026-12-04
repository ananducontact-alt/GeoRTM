"""Write a GeoRTM run to plain-text files (CSV + JSON) and read it back."""
import json, os
import numpy as np
import pandas as pd


def _jsonable(v):
    if isinstance(v, (np.floating, np.integer)):
        return v.item()
    if isinstance(v, np.ndarray):
        return v.tolist()
    if isinstance(v, dict):
        return {k: _jsonable(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [_jsonable(x) for x in v]
    return v


def save_run(r, name, out_dir, profiles="all"):
    """summary.json, timeseries.csv (column totals and budgets per time) and
    profiles.csv (every cell at every time, or only the final time)."""
    os.makedirs(out_dir, exist_ok=True)
    s = dict(r["summary"])
    s["allocation_mol_per_100g"] = r["allocation"]["moles_per_100g"]
    s["allocation_inert_mol_per_100g"] = r["allocation"]["inert"]
    s["formation_water"] = {k: v for k, v in r["formation_water"].items()}
    s["injectate"] = {k: v for k, v in r["injectate"].items()}
    s["mineral_M0_mol_per_cell"] = r["mineral_M0_mol_per_cell"]
    s["cell_volume_m3"] = r["grid"].cell_volume_m3
    json.dump(_jsonable(s), open(os.path.join(out_dir, f"{name}_summary.json"), "w"), indent=1)
    t = r["time_days"]
    ts = pd.DataFrame({"time_days": t})
    for e, mb in r["mass_balance"].items():
        for k in ("aqueous_mol", "solid_mol", "cum_in_mol", "cum_out_mol", "residual_mol", "rel_residual"):
            ts[f"{e}_{k}"] = mb[k]
        ts[f"{e}_reference_mol"] = mb["reference_mol"]
    ts["mineral_CO2_t"] = r["mineral_CO2_tonnes"]
    ts["aqueous_CO2_t"] = r["aqueous_CO2_tonnes"]
    ts["CO2_injected_t"] = r["CO2_injected_tonnes"]
    ts["darcy_flux_m_s"] = r["velocity_ms"]
    ts["substeps"] = r["transport_substeps"]
    for m, a in r["minerals_2d"].items():
        ts[f"{m}_mol_column"] = a.sum(axis=1)
    ts.to_csv(os.path.join(out_dir, f"{name}_timeseries.csv"), index=False)
    x = r["grid"].x_centers
    ks = range(len(t)) if profiles == "all" else [len(t) - 1]
    rows = []
    hist = r["species_history"]
    for k in ks:
        d = {"time_days": np.full(len(x), t[k]), "x_m": x, "pH": r["pH_2d"][k],
             "porosity": r["porosity_2d"][k], "k_ratio": r["permeability_2d"][k],
             "alkalinity_eq_kgw": r["alkalinity_2d"][k]}
        for e in hist[k]:
            d[f"{e}_mol_kgw"] = hist[k][e]
        for m, a in r["minerals_2d"].items():
            d[f"{m}_mol"] = a[k]
        for m, a in r["si_2d"].items():
            d[f"SI_{m}"] = a[k]
        rows.append(pd.DataFrame(d))
    pd.concat(rows).to_csv(os.path.join(out_dir, f"{name}_profiles.csv"), index=False,
                           float_format="%.8g")


def load(name, out_dir):
    s = json.load(open(os.path.join(out_dir, f"{name}_summary.json")))
    ts = pd.read_csv(os.path.join(out_dir, f"{name}_timeseries.csv"))
    pr = pd.read_csv(os.path.join(out_dir, f"{name}_profiles.csv"))
    return s, ts, pr
