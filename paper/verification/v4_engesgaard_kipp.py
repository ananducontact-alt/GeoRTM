"""V4: Engesgaard and Kipp (1992) calcite-dolomite column (equilibrium chemistry),
GeoRTM 1D against PHREEQC TRANSPORT with identical inputs.  Geometry and flow as
in the PHT3D/OpenGeoSys versions of the benchmark: 0.5 m column, porosity 0.32,
Darcy flux 3e-6 m/s, dispersivity 0.0067 m, 1 mmol/kgw MgCl2 at pH 7 injected into
water at equilibrium with calcite; 21 000 s.  Writes results/V4_EK.json."""
import os, sys, json, time
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(ROOT, "georttm"))
import numpy as np
import rtm_1d_engine as E
from phreeqpy.iphreeqc.phreeqc_dll import IPhreeqc

L, PHI, Q, AL, DM, T_END = 0.5, 0.32, 3.0e-6, 0.0067, 0.0, 21000.0
CAL0 = 2.17e-4               # initial calcite, mol per kg pore water
DB = os.path.join(ROOT, "georttm", "llnl.dat")


def initial_water():
    iph = IPhreeqc(); iph.load_database(DB)
    iph.run_string("SOLUTION 1\n temp 25\n pH 7 charge\nEQUILIBRIUM_PHASES 1\n Calcite 0 10\n"
                   "SELECTED_OUTPUT 1\n -reset false\nUSER_PUNCH 1\n -headings pH Ca C\n"
                   " 10 PUNCH -LA(\"H+\"), TOT(\"Ca\"), TOT(\"C\")\nEND")
    o = iph.get_selected_output_array()
    return {"pH": float(o[-1][0]), "Ca": float(o[-1][1]), "C": float(o[-1][2])}


def georttm(N, dt_s, scheme="tvd", limiter="component", splitting="sequential"):
    w0 = initial_water()
    v = Q / PHI
    p = E.SimulationParams1D(
        xrf={"CaO": 56.0, "CO2": 44.0}, modal_mineralogy_wt={"Calcite": 100.0}, sample_name="EK",
        column_length_m=L, n_cells=N, dt_days=dt_s / 86400, injection_days=T_END / 86400 + 1,
        total_days=T_END / 86400, reservoir_temp_C=25.0, darcy_velocity_m_s=v, dispersivity_m=AL,
        molecular_diffusion_m2_s=DM, initial_porosity=PHI, porosity_feedback=False, fixed_porosity=True,
        secondary_phases=["Calcite", "Dolomite"], eq_initial_mol_per_kgw={"Calcite": CAL0, "Dolomite": 0.0},
        formation_water=w0, injectate_water={"pH": 7.0, "Mg": 1e-3, "Cl": 2e-3},
        transport_scheme=scheme, limiter=limiter, splitting=splitting)
    t = time.time(); r = E.run_1d(p); wall = time.time() - t
    wat = PHI * (L / N) * 1000.0
    return {"x": r["grid"].x_centers, "Ca": r["species_history"][-1]["Ca"], "Mg": r["species_history"][-1]["Mg"],
            "Cl": r["species_history"][-1]["Cl"], "pH": r["pH_2d"][-1],
            "calcite": r["minerals_2d"]["Calcite"][-1] / wat, "dolomite": r["minerals_2d"]["Dolomite"][-1] / wat,
            "time": r["time_days"][-1] * 86400, "wall": wall}


def phreeqc(N):
    w0 = initial_water()
    dx = L / N; ts = dx / (Q / PHI); shifts = int(round(T_END / ts))
    txt = ["SOLUTION 0\n temp 25\n pH 7 charge\n units mol/kgw\n Mg 1e-3\n Cl 2e-3",
           f"SOLUTION 1-{N}\n temp 25\n pH {w0['pH']:.6f} charge\n units mol/kgw\n Ca {w0['Ca']:.12e}\n C {w0['C']:.12e}",
           f"EQUILIBRIUM_PHASES 1-{N}\n Calcite 0 {CAL0:.6e}\n Dolomite 0 0", "END",
           "SELECTED_OUTPUT 1\n -reset false\n -step true\n -solution true\n -state true",
           "USER_PUNCH 1\n -headings pH Ca Mg Cl cal dol",
           " 10 PUNCH -LA(\"H+\"), TOT(\"Ca\"), TOT(\"Mg\"), TOT(\"Cl\"), EQUI(\"Calcite\"), EQUI(\"Dolomite\")",
           "TRANSPORT", f" -cells {N}", f" -shifts {shifts}", f" -time_step {ts:.6e}",
           " -flow_direction forward", " -boundary_conditions flux flux", f" -lengths {N}*{dx}",
           f" -dispersivities {N}*{AL}", " -correct_disp true", f" -diffusion_coefficient {DM}",
           f" -punch_cells 1-{N}", f" -punch_frequency {shifts}", "END"]
    iph = IPhreeqc(); iph.load_database(DB)
    t = time.time(); iph.run_string("\n".join(txt)); wall = time.time() - t
    o = iph.get_selected_output_array(); H = [str(h) for h in o[0]]
    rows = sorted([dict(zip(H, r)) for r in o[1:] if str(r[H.index("state")]).strip() == "transp"
                   and r[H.index("step")] == shifts], key=lambda z: z["soln"])
    g = lambda k: np.array([float(z[k]) for z in rows])
    return {"x": (np.arange(N) + 0.5) * dx, "Ca": g("Ca"), "Mg": g("Mg"), "Cl": g("Cl"), "pH": g("pH"),
            "calcite": g("cal"), "dolomite": g("dol"), "time": shifts * ts, "wall": wall}


if __name__ == "__main__":
    N = 50
    ref = phreeqc(N)
    dt = ref["time"] / round(ref["time"] / (L / N / (Q / PHI)))
    out = {"N": N, "time_s": ref["time"], "phreeqc": {k: np.asarray(v).tolist() if k != "time" else v
                                                       for k, v in ref.items()}, "georttm": {}, "errors": {}}
    for name, kw in (("tvd_component", {}), ("tvd_common", {"limiter": "common"}),
                     ("upwind", {"scheme": "upwind"})):
        g = georttm(N, dt, **kw)
        out["georttm"][name] = {k: np.asarray(v).tolist() if k not in ("time", "wall") else v for k, v in g.items()}
        e = {k: float(np.mean(np.abs(g[k] - ref[k]))) for k in ("Ca", "Mg", "Cl", "pH", "calcite", "dolomite")}
        e["calcite_rel_L1"] = e["calcite"] / CAL0
        e["max_dolomite_georttm"] = float(g["dolomite"].max()); e["max_dolomite_phreeqc"] = float(ref["dolomite"].max())
        out["errors"][name] = e
        print(name, {k: f"{v:.2e}" for k, v in e.items()}, "wall", round(g["wall"], 1), "vs", round(ref["wall"], 1))
    json.dump(out, open(os.path.join(HERE, "..", "results", "V4_EK.json"), "w"), indent=1)
