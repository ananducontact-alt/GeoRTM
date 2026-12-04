"""Shut-in (no-flow) phase of the Oman peridotite pilot test (Matter et al., 2025).

The measured injectate reacts for 45 days with the BA1B assemblage at 35 degC
(batch: one cell, no flow).  The first pulled-back sample is then represented by
mixing the day-45 model water with the measured formation water in the proportion
given by the bromide tracer, and compared with the measured sample.  Bromide is
carried as its own conservative component; Cl is the ion adjusted to make the
measured waters electroneutral (adjustments are reported).

Usage: python paper/oman_pilot.py            (all cases -> results/oman_shutin.json)
"""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "georttm")); sys.path.insert(0, HERE)
import numpy as np
import rtm_1d_engine as E
from samples import BA1B, OMAN_INJECTATE, OMAN_FORMATION

FIELD_FIRST_PULL = {"Br_mM": 0.72, "pH": 7.45, "Mg_mM": 2.64, "Ca_mM": 0.55, "DIC_mM": 6.37, "Si_mM": 0.58}
F_INJ = FIELD_FIRST_PULL["Br_mM"] / (OMAN_INJECTATE["Br"] * 1e3)     # injectate fraction in the sample
ALL = list(E.DEFAULT_SECONDARY)                                       # incl. stilbite, as in the column runs
SECONDARY = {"all": ALL,
             "noMagnesite": [m for m in ALL if m != "Magnesite"],                  # dolomite still allowed
             "noMgCarb": [m for m in ALL if m not in ("Magnesite", "Dolomite")]}   # no Mg-carbonate at all
PHI = 0.05
KMGS = {"si_crit": 0.5, "seed_area_m2_per_kgw": 0.01, "crystal_d_m": 1e-5, "rate_factor": 1.0}
CA_SILICATES = ("Diopside", "Plagioclase", "Anorthite")


def run_case(case, d, extra=None):
    kw = dict(xrf=BA1B, sample_name="BA1B_shutin", column_length_m=1.0, n_cells=1,
              dt_days=1.0, total_days=45.0, injection_days=0.0, reservoir_temp_C=35.0,
              darcy_velocity_m_s=0.0, dispersivity_m=0.0, molecular_diffusion_m2_s=0.0,
              initial_porosity=PHI, grain_diameter_m=d, secondary_phases=SECONDARY.get(case, ALL),
              formation_water=OMAN_FORMATION, injectate_water=OMAN_INJECTATE,
              initial_pore_water="injectate", porosity_feedback=False)
    kw.update(extra or {})
    r = E.run_1d(E.SimulationParams1D(**kw))
    w = r["porosity_2d"][:, 0] * 1000.0
    C0 = r["species_history"][0]["C"][0] * w[0]
    carb = sum(s * (r["minerals_2d"][m][:, 0] - r["minerals_2d"][m][0, 0]) for m, s in E.CARBONATES.items())
    end = {e: float(r["species_history"][-1][e][0]) for e in E.ELEMENTS}
    end["pH"] = float(r["pH_2d"][-1, 0])
    kin = r["kinetic_minerals"]
    area_per_kgw = sum(r["reactive_area0_m2"][m] for m in kin) / w[0]
    # Ca released by the Ca-silicates over 45 d (mol per kg water)
    ca_rel = sum((r["minerals_2d"][m][0, 0] - r["minerals_2d"][m][-1, 0]) * E.MINERAL_DATA[m].get("Ca", 0.0)
                 for m in kin if m in CA_SILICATES) / w[-1]
    mg_rel = sum((r["minerals_2d"][m][0, 0] - r["minerals_2d"][m][-1, 0]) * E.MINERAL_DATA[m].get("Mg", 0.0)
                 for m in kin) / w[-1]
    s = r["summary"]
    return {"case": case, "d_eff": d, "extra": {k: v for k, v in (extra or {}).items()},
            "area_m2_per_kgw": area_per_kgw, "t_days": r["time_days"].tolist(),
            "frac_mineralised": (carb / C0).tolist(), "pH": r["pH_2d"][:, 0].tolist(),
            "Mg_mM": [1e3 * c["Mg"][0] for c in r["species_history"]],
            "Ca_mM": [1e3 * c["Ca"][0] for c in r["species_history"]],
            "DIC_mM": [1e3 * c["C"][0] for c in r["species_history"]],
            "Si_mM": [1e3 * c["Si"][0] for c in r["species_history"]],
            "SI_end": {m: float(r["si_2d"][m][-1, 0]) for m in ("Calcite", "Magnesite", "Dolomite", "Chrysotile",
                                                                  "Brucite", "Forsterite", "SiO2(am)", "Talc")},
            "SI_max": {m: float(np.nanmax(r["si_2d"][m][:, 0])) for m in ("Chrysotile", "Talc", "Forsterite", "Brucite")},
            "carb_mol_per_kgw": {m: float((r["minerals_2d"][m][-1, 0] - r["minerals_2d"][m][0, 0]) / w[-1])
                                 for m in E.CARBONATES},
            "secondary_mol_per_kgw": {m: float((r["minerals_2d"][m][-1, 0] - r["minerals_2d"][m][0, 0]) / w[-1])
                                      for m in r["secondary_minerals"]},
            "Ca_released_by_Ca_silicates_mol_kgw": float(ca_rel), "Mg_released_mol_kgw": float(mg_rel),
            "rock_Ca_mol_per_kgw": float(sum(r["mineral_M0_mol_per_cell"][m] * E.MINERAL_DATA[m].get("Ca", 0.0)
                                             for m in kin) / w[0]),
            "Cres": s["C_balance_rel_residual_max"], "Mgres": s["Mg_balance_rel_residual_max"],
            "plagioclase_x_An": s["plagioclase_x_An"], "plagioclase_rate_law": s["plagioclase_rate_law"],
            "end": end,
            "injectate": {k: v for k, v in r["injectate"].items() if not isinstance(v, str)},
            "formation": {k: v for k, v in r["formation_water"].items() if not isinstance(v, str)},
            "injectate_Cl_adjustment_mM": 1e3 * r["injectate"].get("charge_adjustment_mol_kgw", 0.0),
            "formation_Cl_adjustment_mM": 1e3 * r["formation_water"].get("charge_adjustment_mol_kgw", 0.0)}


def mix(end, fw, f, calcite=False):
    """Mixture of the model water with formation water (PHREEQC MIX); optionally
    followed by equilibrium with calcite (precipitation on mixing)."""
    ph = E.PhreeqcCells(E.DEFAULT_PHREEQC_DB, [], ["Calcite"] if calcite else [], 35.0, 0.0, 1e-8)
    sol = lambda n, w: "\n".join([f"SOLUTION {n}", " temp 35", f" pH {w['pH']:.5f} charge", " pe 0",
                                  " units mol/kgw"] + [f" {e} {max(w[e], 1e-15):.12e}" for e in E.ELEMENTS])
    extra = ["EQUILIBRIUM_PHASES 1", " Calcite 0 0"] if calcite else []
    ph.iph.run_string("\n".join([ph.punch, sol(1, end), sol(2, fw), "MIX 1", f" 1 {f:.6f}",
                                 f" 2 {1 - f:.6f}"] + extra + ["END"]))
    out = ph.iph.get_selected_output_array(); head = [str(h) for h in out[0]]
    r = dict(zip(head, out[-1]))
    return {"pH": float(r["pH"]), "Mg_mM": 1e3 * float(r["t_Mg"]), "Ca_mM": 1e3 * float(r["t_Ca"]),
            "DIC_mM": 1e3 * float(r["t_C"]), "Si_mM": 1e3 * float(r["t_Si"]), "Br_mM": 1e3 * float(r["t_Br"]),
            **{f"SI_{m}": float(r[f"si_{m}"]) for m in ("Calcite", "Magnesite", "Dolomite", "Chrysotile", "Brucite")}}


def record(rec):
    rec["first_pull_mixture"] = mix(rec["end"], rec["formation"], F_INJ)
    rec["first_pull_mixture_calcite_eq"] = mix(rec["end"], rec["formation"], F_INJ, calcite=True)
    m = rec["first_pull_mixture"]
    print(f"{rec['case']:12s} d={1e3 * rec['d_eff']:7.1f} mm {rec['extra']} A/W={rec['area_m2_per_kgw']:8.1f} "
          f"f45={rec['frac_mineralised'][-1]:.3f} Mg={rec['Mg_mM'][-1]:6.2f} Ca_rel={1e3 * rec['Ca_released_by_Ca_silicates_mol_kgw']:.2f}mM "
          f"| mix: pH={m['pH']:.2f} Mg={m['Mg_mM']:.2f} Ca={m['Ca_mM']:.2f} DIC={m['DIC_mM']:.2f} "
          f"SImgs={m['SI_Magnesite']:.2f}", flush=True)
    return rec


if __name__ == "__main__":
    out = {"phi": PHI, "f_inj_first_pull": F_INJ, "field_first_pull": FIELD_FIRST_PULL, "runs": []}
    D = [1e-3, 2e-3, 3e-3, 4e-3, 5e-3, 6e-3, 7e-3, 1e-2, 2e-2, 3e-2, 1e-1, 3e-1, 1.0]
    for case in ("all", "noMagnesite", "noMgCarb"):
        for d in D:
            out["runs"].append(record(run_case(case, d)))
    for d in (3e-3, 5e-3, 1e-2):
        out["runs"].append(record(run_case("MgSil", d, {"mg_silicate_sinks": ["Chrysotile_s", "Brucite_s"]})))
        out["runs"].append(record(run_case("kinMgs", d, {"magnesite_kinetics": KMGS})))
    # how much faster would Ca supply from the Ca-silicates have to be, without Mg-carbonates?
    for d in (5e-3,):
        for fac in (10.0, 100.0, 1e3, 1e4, 1e5):
            out["runs"].append(record(run_case("noMgCarb", d, {"rate_factors": {m: fac for m in CA_SILICATES}})))
    json.dump(out, open(os.path.join(HERE, "results", "oman_shutin.json"), "w"), indent=0)
