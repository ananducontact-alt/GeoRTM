"""Production runs for the manuscript.

Usage:  python paper/run_experiments.py NAME [NAME ...]
        python paper/run_experiments.py --list
Results are written as CSV/JSON to paper/results/ (see io_utils.save_run).
"""
import os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "georttm")); sys.path.insert(0, HERE)
import rtm_1d_engine as E
from samples import DTS2B, BA1B, BHVO1, G2
from io_utils import save_run

OUT = os.path.join(HERE, "results")
BASE = dict(xrf=DTS2B, sample_name="DTS-2b", column_length_m=50.0, n_cells=25, dt_days=30.0,
            injection_days=730.5, total_days=1826.25, reservoir_temp_C=45.0, injection_pCO2_bar=10.0,
            grain_diameter_m=0.1, initial_porosity=0.04, darcy_velocity_m_s=3.0e-7, dispersivity_m=0.5)
NO_MG_CARB = ["Calcite", "Siderite", "SiO2(am)", "Kaolinite", "Stilbite"]      # no magnesite, no dolomite
MGSIL = ["Chrysotile_s", "Brucite_s"]
KMGS = {"si_crit": 0.5, "seed_area_m2_per_kgw": 0.01, "crystal_d_m": 1e-5, "rate_factor": 1.0}
EXP = {
    "base": {},
    "d0.001": {"grain_diameter_m": 0.001}, "d0.005": {"grain_diameter_m": 0.005},
    "d0.01": {"grain_diameter_m": 0.01}, "d0.3": {"grain_diameter_m": 0.3}, "d1.0": {"grain_diameter_m": 1.0},
    "T25": {"reservoir_temp_C": 25.0}, "T75": {"reservoir_temp_C": 75.0},
    "p3bar": {"injection_pCO2_bar": 3.0}, "p30bar": {"injection_pCO2_bar": 30.0},
    "noMgCarb": {"secondary_phases": NO_MG_CARB},
    "noMgCarb_d0.01": {"secondary_phases": NO_MG_CARB, "grain_diameter_m": 0.01},
    "noFeedback": {"porosity_feedback": False},
    "rateflow": {"flow_control": "rate"},
    "upwind": {"transport_scheme": "upwind"}, "commonlimiter": {"limiter": "common"},
    "strang": {"splitting": "strang"},
    "MgSil": {"mg_silicate_sinks": MGSIL},
    "MgSil_talc": {"mg_silicate_sinks": MGSIL + ["Talc_s"]},
    "kinMgs": {"magnesite_kinetics": KMGS},
    "kinMgs_seed1e-3": {"magnesite_kinetics": dict(KMGS, seed_area_m2_per_kgw=1e-3)},
    "kinMgs_seed0.1": {"magnesite_kinetics": dict(KMGS, seed_area_m2_per_kgw=0.1)},
    "kinMgs_si0.25": {"magnesite_kinetics": dict(KMGS, si_crit=0.25)},
    "kinMgs_si1.0": {"magnesite_kinetics": dict(KMGS, si_crit=1.0)},
    "kinMgs_k0.01": {"magnesite_kinetics": dict(KMGS, rate_factor=0.01)},
    "kinMgs_T75": {"magnesite_kinetics": KMGS, "reservoir_temp_C": 75.0},
    "kinMgs_d0.01": {"magnesite_kinetics": KMGS, "grain_diameter_m": 0.01},
    # the same column, other rocks
    "rock_BA1B": {"xrf": BA1B, "sample_name": "BA1B"},
    "rock_BA1B_noMgCarb": {"xrf": BA1B, "sample_name": "BA1B", "secondary_phases": NO_MG_CARB},
    "rock_BA1B_MgSil": {"xrf": BA1B, "sample_name": "BA1B", "mg_silicate_sinks": MGSIL},
    "rock_BHVO1": {"xrf": BHVO1, "sample_name": "BHVO-1"},
    "rock_BHVO1_noMgCarb": {"xrf": BHVO1, "sample_name": "BHVO-1", "secondary_phases": NO_MG_CARB},
    "rock_BHVO1_endmembers": {"xrf": BHVO1, "sample_name": "BHVO-1", "plagioclase": "endmembers"},
    "rock_G2": {"xrf": G2, "sample_name": "G-2"},
    "rock_G2_endmembers": {"xrf": G2, "sample_name": "G-2", "plagioclase": "endmembers"},
}
# convergence studies on two cases whose result is not saturated (d_eff = 1 m; 25 degC):
# grid refinement at constant Courant number, and time-step refinement on 25 cells
for case, extra in (("d1.0", {"grain_diameter_m": 1.0}), ("T25", {"reservoir_temp_C": 25.0})):
    for n, dt in ((25, 30.0), (50, 15.0), (100, 7.5), (200, 3.75), (400, 1.875)):
        EXP[f"conv_{case}_N{n}"] = dict(extra, n_cells=n, dt_days=dt, _profiles="final")
    for dt in (60.0, 30.0, 15.0, 7.5, 3.75, 1.875):
        EXP[f"conv_{case}_dt{dt:g}"] = dict(extra, dt_days=dt, _profiles="final")
EXP["conv_d1.0_N100_upwind"] = dict(grain_diameter_m=1.0, n_cells=100, dt_days=7.5,
                                   transport_scheme="upwind", _profiles="final")


def run(name):
    if os.path.exists(os.path.join(OUT, f"{name}_summary.json")) and not os.environ.get("GEORTM_FORCE"):
        print(f"{name}: already done (set GEORTM_FORCE=1 to rerun)", flush=True)
        return
    kw = dict(BASE)
    spec = dict(EXP[name])
    prof = spec.pop("_profiles", "all")
    kw.update(spec)
    t = time.time()
    r = E.run_1d(E.SimulationParams1D(**kw))
    save_run(r, name, OUT, profiles=prof)
    s = r["summary"]
    print(f"{name}: f_min={s['mineralised_fraction_of_supplied_C']:.4f} "
          f"C_res={s['C_balance_rel_residual_max']:.1e} t={time.time() - t:.1f}s", flush=True)


if __name__ == "__main__":
    if sys.argv[1:] == ["--list"]:
        print("\n".join(EXP))
    else:
        for nm in sys.argv[1:]:
            run(nm)
