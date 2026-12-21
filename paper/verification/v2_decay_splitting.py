"""V2: operator-splitting error of the coupled code.  A NaBr tracer injected into
an (almost) inert quartz column decays by first-order kinetics, written as a PHREEQC
RATES block and solved by IPhreeqc in the reaction step exactly as mineral reactions
are.  The result is compared with the analytical solution for a flux-type inlet with
first-order decay (van Genuchten and Alves, 1982) and with a reference run at a very
small time step, for sequential and Strang splitting.  Every run, the reference
included, uses the same transport sub-step h = H_FIXED_DAYS, so that the difference
from the reference is the splitting error alone and contains no difference between
transport sub-step sequences.  Writes results/V2_decay.json."""
import os, sys, json, time
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(ROOT, "georttm"))
import numpy as np
import rtm_1d_engine as E
import rtm_1d_transport as T
from rtm_1d_transport import third_type_decay

L, N, v, aL, Dm, phi0, T_days = 50.0, 100, 3.0e-7, 0.5, 1e-9, 0.04, 720.0
MU = 1.0 / (100.0 * 86400.0)            # first-order decay constant (1/s): half-life 69 d
C0 = 1e-3
RATES = ("RATES\nBrDecay\n-start\n10 moles = -PARM(1) * TOT(\"Br\") * TOT(\"water\") * TIME\n"
         "20 SAVE moles\n-end\nEND")
KIN = f"BrDecay\n -formula NaBr 1\n -m 1\n -parms {MU:.10e}"
# One transport sub-step for all runs: a quarter of the reference step, so that every
# (half) step of every run is a whole number of sub-steps (Cr = Dn = 0.012, Eq. 13 holds)
H_FIXED_DAYS = 0.9375 / 4.0
_auto_substeps = T.transport_substeps


def _fixed_substeps(q, phi, D, dx, dt_s, safety=0.95, scheme="tvd"):
    n = int(round(dt_s / (H_FIXED_DAYS * 86400.0)))
    assert n >= 1 and abs(n * H_FIXED_DAYS * 86400.0 - dt_s) < 1e-6 * dt_s
    assert n >= _auto_substeps(q, phi, D, dx, dt_s, safety, scheme)   # never coarser than Eq. (13)
    return n


def run(dt_days, splitting):
    p = E.SimulationParams1D(
        xrf={"SiO2": 100.0}, modal_mineralogy_wt={"Quartz": 100.0}, sample_name="decay",
        column_length_m=L, n_cells=N, dt_days=dt_days, injection_days=T_days, total_days=T_days,
        reservoir_temp_C=25.0, darcy_velocity_m_s=v, dispersivity_m=aL, molecular_diffusion_m2_s=Dm,
        initial_porosity=phi0, grain_diameter_m=1e3, porosity_feedback=False, fixed_porosity=True,
        formation_water={"pH": 7.0, "Na": 2e-3, "Cl": 2e-3},
        injectate_water={"pH": 7.0, "Na": 2e-3, "Cl": 1e-3, "Br": C0},
        user_rates=RATES, user_kinetics=KIN, splitting=splitting, kinetics_tol=1e-10)
    t = time.time()
    T.transport_substeps = _fixed_substeps       # only for this run; restored afterwards
    try:
        r = E.run_1d(p)
    finally:
        T.transport_substeps = _auto_substeps
    return r["grid"].x_centers, r["species_history"][-1]["Br"] / C0, r["time_days"][-1] * 86400, time.time() - t


if __name__ == "__main__":
    D = aL * v + Dm
    out = {"mu_per_s": MU, "N": N, "h_days": H_FIXED_DAYS, "runs": {}}
    for split in ("sequential", "strang"):
        x, ref, tref, _ = run(0.9375, split)
        out["runs"][split] = []
        for dt in (60.0, 30.0, 15.0, 7.5, 3.75):
            x, c, t, wall = run(dt, split)
            ana = third_type_decay(x, t, v, D, MU)
            e_ref = c - ref; e_ana = c - ana
            out["runs"][split].append({"dt_days": dt, "mu_dt": MU * dt * 86400,
                                       "L1_vs_ref": float(np.mean(np.abs(e_ref))),
                                       "Linf_vs_ref": float(np.max(np.abs(e_ref))),
                                       "L1_vs_analytical": float(np.mean(np.abs(e_ana))),
                                       "Linf_vs_analytical": float(np.max(np.abs(e_ana))), "wall_s": wall})
        g = out["runs"][split]
        for k in range(1, len(g)):
            g[k]["order_L1_vs_ref"] = float(np.log2(g[k - 1]["L1_vs_ref"] / g[k]["L1_vs_ref"]))
        out[f"profile_{split}_dt30"] = {"x": x.tolist()}
    # profiles for the figure
    for split in ("sequential", "strang"):
        x, c, t, _ = run(30.0, split)
        out[f"profile_{split}_dt30"] = {"x": x.tolist(), "c": c.tolist(),
                                        "analytical": third_type_decay(x, t, v, D, MU).tolist()}
    json.dump(out, open(os.path.join(HERE, "..", "results", "V2_decay.json"), "w"), indent=1)
    for split, g in out["runs"].items():
        print(split, [(z["dt_days"], f"{z['L1_vs_ref']:.2e}", round(z.get("order_L1_vs_ref", 0), 2),
                       f"{z['L1_vs_analytical']:.2e}") for z in g])
