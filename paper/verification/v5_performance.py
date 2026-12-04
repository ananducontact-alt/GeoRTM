"""V5: wall-time breakdown and scaling.  (a) number of cells, DTS-2b column, 10 steps;
(b) number of kinetic minerals (DTS-2b, BA1B, G-2, BHVO-1), 25 cells, 10 steps;
(c) parallel reaction step (1 vs 2 worker processes; this machine has 2 cores).
Writes results/V5_performance.json."""
import os, sys, json, time
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(ROOT, "georttm")); sys.path.insert(0, os.path.join(ROOT, "paper"))
import rtm_1d_engine as E
from samples import DTS2B, BA1B, BHVO1, G2

BASE = dict(column_length_m=50.0, dt_days=30.0, injection_days=730.5, total_days=300.0,
            reservoir_temp_C=45.0, injection_pCO2_bar=10.0, grain_diameter_m=0.1, initial_porosity=0.04,
            darcy_velocity_m_s=3e-7, dispersivity_m=0.5)


def timed(**kw):
    p = dict(BASE); p.update(kw)
    t = time.perf_counter(); r = E.run_1d(E.SimulationParams1D(**p)); wall = time.perf_counter() - t
    s = r["summary"]
    return {"wall_s": wall, "n_cells": s["n_cells"], "n_steps": s["n_steps"], "n_kinetic": len(r["kinetic_minerals"]),
            "transport_s": s["time_transport_s"], "prepare_s": s["time_prepare_cells_s"],
            "build_s": s["time_build_input_s"], "phreeqc_s": s["time_phreeqc_s"], "parse_s": s["time_parse_s"],
            "retry_steps": s["phreeqc_retry_steps"]}


if __name__ == "__main__":
    out = {"cells": [], "minerals": [], "parallel": []}
    for N in (25, 50, 100, 200, 400):
        z = timed(xrf=DTS2B, n_cells=N); out["cells"].append(z); print("cells", z, flush=True)
    for nm, x in (("DTS-2b", DTS2B), ("BA1B", BA1B), ("G-2", G2), ("BHVO-1", BHVO1)):
        z = timed(xrf=x, n_cells=25); z["rock"] = nm; out["minerals"].append(z); print("minerals", z, flush=True)
    for nw in (1, 2):
        z = timed(xrf=DTS2B, n_cells=200, n_workers=nw); z["n_workers"] = nw
        out["parallel"].append(z); print("parallel", z, flush=True)
    json.dump(out, open(os.path.join(HERE, "..", "results", "V5_performance.json"), "w"), indent=1)
