"""Damkohler numbers of the column runs and of the Morris sample.

Da = r* t_c / DIC_inj, where r* is the far-from-equilibrium Mg + Ca + Fe release
rate of fresh rock flushed with injectate (rtm_1d_engine.intrinsic_cation_release_rate),
t_c the contact time (the residence time L / v0, or the simulated period of 5 years
if shorter) and DIC_inj the injectate DIC.  r* depends on the inputs only, so it is
evaluated from a one-step run of each case.
Usage: python paper/damkohler.py [n_proc] -> results/damkohler.json"""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "georttm")); sys.path.insert(0, HERE)
from multiprocessing import get_context


def one(job):
    import rtm_1d_engine as E
    import run_experiments as R
    import gsa_morris as G
    from samples import DTS2B
    kind, key = job
    if kind == "exp":
        kw = dict(R.BASE); sp = dict(R.EXP[key]); sp.pop("_profiles", None); kw.update(sp)
    else:
        kw = dict(xrf=DTS2B, sample_name="gsa", column_length_m=50.0, n_cells=25, dt_days=30.0,
                  injection_days=730.5); kw.update(G.to_params(key))
    t_end = kw.get("total_days", 1826.25) * 86400.0
    kw["total_days"] = kw["dt_days"]
    s = E.run_1d(E.SimulationParams1D(**kw))["summary"]
    r, tau, dic = s["intrinsic_cation_release_rate_mol_kgw_s"], s["residence_time_s"], s["injectate_DIC_mol_kgw"]
    return {"Da": r * min(tau, t_end) / dic, "r_star": r, "tau_s": tau, "t_contact_s": min(tau, t_end), "DIC_inj": dic}


if __name__ == "__main__":
    import run_experiments as R
    np_ = int(sys.argv[1]) if len(sys.argv) > 1 else 2
    names = [n for n in R.EXP if not n.startswith("conv_")]
    gsa = json.load(open(os.path.join(HERE, "results", "gsa_morris.json")))
    jobs = [("exp", n) for n in names] + [("gsa", p) for p in gsa["points"]]
    with get_context("spawn").Pool(np_) as pool:
        out = pool.map(one, jobs)
    res = {"experiments": {}, "gsa": []}
    for (kind, key), o in zip(jobs, out):
        if kind == "exp":
            s = json.load(open(os.path.join(HERE, "results", f"{key}_summary.json")))
            o["f_min"] = s["mineralised_fraction_of_supplied_C"]
            o["secondary"] = s["secondary_phases_used"]; o["kinetic_magnesite"] = bool(s.get("magnesite_kinetics"))
            res["experiments"][key] = o
        else:
            res["gsa"].append(o)
    for o, y in zip(res["gsa"], gsa["outputs"]):
        o["f_min"] = y[0]
    json.dump(res, open(os.path.join(HERE, "results", "damkohler.json"), "w"), indent=1)
    for k, o in res["experiments"].items():
        print(f"{k:22s} Da={o['Da']:9.3g} f={o['f_min']:.4f}")
