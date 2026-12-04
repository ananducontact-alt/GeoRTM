"""V3: GeoRTM 1D against PHREEQC's native TRANSPORT for an identical DTS-2b column
(porosity feedback off, Courant number 1, the same cells, minerals, rates, waters,
dispersivity and diffusion).  Variants: shared-limiter TVD (default), per-component
limiter, and first-order upwind.  Wall times of both codes are recorded.
Usage: python v3_phreeqc_transport.py [d_eff]   -> results/V3_d{d_eff}.json"""
import os, sys, json, time
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(ROOT, "georttm")); sys.path.insert(0, os.path.join(ROOT, "paper"))
import numpy as np
import rtm_1d_engine as E
from samples import DTS2B
from phreeqpy.iphreeqc.phreeqc_dll import IPhreeqc

d_eff = float(sys.argv[1]) if len(sys.argv) > 1 else 0.1
N, L, v, aL, Dm, T = 25, 50.0, 3.0e-7, 0.5, 1.0e-9, 45.0
dx = L / N; ts = dx / v; ts_d = ts / 86400
n_inj, n_chase = 9, 15


def georttm(scheme="tvd", limiter="common"):
    p = E.SimulationParams1D(xrf=DTS2B, n_cells=N, column_length_m=L, dt_days=ts_d,
                             injection_days=n_inj * ts_d, total_days=(n_inj + n_chase) * ts_d,
                             grain_diameter_m=d_eff, porosity_feedback=False, fixed_porosity=True,
                             initial_porosity=0.04, reservoir_temp_C=T, injection_pCO2_bar=10.0,
                             darcy_velocity_m_s=v, dispersivity_m=aL, molecular_diffusion_m2_s=Dm,
                             transport_scheme=scheme, limiter=limiter)
    t = time.time(); r = E.run_1d(p); return r, time.time() - t


r, wall_g = georttm()
s = r["summary"]
water = s["porosity_initial"] * dx * 1000.0
kin, eqp = r["kinetic_minerals"], r["secondary_minerals"]
M0, A0 = r["mineral_M0_mol_per_cell"], r["reactive_area0_m2"]
bg, inj = r["formation_water"], r["injectate"]


def sol(n, w):
    L_ = [f"SOLUTION {n}", f" temp {T}", f" pH {w['pH']:.6f} charge", " pe 0", " units mol/kgw",
          f" water {water:.10e}"]
    L_ += [f" {e} {max(w[e], 1e-15):.12e}" for e in E.ELEMENTS]
    return "\n".join(L_)


txt = [E.build_rates_block(kin), sol(0, inj), sol(f"1-{N}", bg), f"KINETICS 1-{N}"]
for m in kin:
    txt += [m, f" -m0 {M0[m]:.12e}", f" -m {M0[m]:.12e}", f" -parms {A0[m]:.10e}", " -tol 1e-8"]
txt += [" -runge_kutta 6", f"EQUILIBRIUM_PHASES 1-{N}"] + [f" {m} 0 0" for m in eqp]
txt += ["END", "SELECTED_OUTPUT 1", " -reset false", " -step true", " -solution true", " -state true",
        "USER_PUNCH 1", " -headings pH C Mg " + " ".join(f"e_{m}" for m in eqp),
        " 10 PUNCH -LA(\"H+\"), TOT(\"C\"), TOT(\"Mg\")",
        " 20 PUNCH " + ", ".join(f"EQUI(\"{m}\")" for m in eqp),
        "TRANSPORT", f" -cells {N}", f" -shifts {n_inj}", f" -time_step {ts:.6e}", " -flow_direction forward",
        " -boundary_conditions flux flux", f" -lengths {N}*{dx}", f" -dispersivities {N}*{aL}",
        " -correct_disp true", f" -diffusion_coefficient {Dm}", f" -punch_cells 1-{N}",
        f" -punch_frequency {n_inj}", "END", sol(0, bg), "END",
        "TRANSPORT", f" -shifts {n_chase}", f" -punch_frequency {n_chase}", "END"]
iph = IPhreeqc(); iph.load_database(os.path.join(ROOT, "georttm", "llnl.dat"))
t = time.time(); iph.run_string("\n".join(txt)); wall_p = time.time() - t
out = iph.get_selected_output_array()
H = [str(h) for h in out[0]]
rows = [dict(zip(H, rr)) for rr in out[1:] if str(rr[H.index("state")]).strip() == "transp"]
last = max(rr["step"] for rr in rows)
P = {"end_of_injection": sorted([z for z in rows if z["step"] == n_inj], key=lambda z: z["soln"]),
     "final": sorted([z for z in rows if z["step"] == last], key=lambda z: z["soln"])}
ser = lambda lst, k: np.array([float(z[k]) for z in lst])


def carb(m2d, k):
    return float(sum(sc * m2d[m][k].sum() for m, sc in E.CARBONATES.items() if m in m2d))


res = {"d_eff": d_eff, "time_step_days": ts_d, "n_inj": n_inj, "n_chase": n_chase,
       "wall_s": {"georttm_tvd_common": wall_g, "phreeqc_transport": wall_p}, "variants": {}}
variants = {"tvd_common": r}
for sch, lim in (("tvd", "component"), ("upwind", "common")):
    rv, w = georttm(sch, lim); variants[f"{sch}_{lim}"] = rv; res["wall_s"][f"georttm_{sch}_{lim}"] = w
for name, rv in variants.items():
    out_v = {}
    for label, kidx in (("end_of_injection", n_inj), ("final", -1)):
        pl = P[label]
        g_pH, p_pH = rv["pH_2d"][kidx], ser(pl, "pH")
        cg = carb(rv["minerals_2d"], kidx)
        cp = float(sum(sc * ser(pl, f"e_{m}").sum() for m, sc in E.CARBONATES.items() if m in eqp))
        d = np.abs(g_pH - p_pH)
        out_v[label] = {"x": rv["grid"].x_centers.tolist(), "pH_georttm": g_pH.tolist(), "pH_phreeqc": p_pH.tolist(),
                        "mgs_georttm": rv["minerals_2d"]["Magnesite"][kidx].tolist(),
                        "mgs_phreeqc": ser(pl, "e_Magnesite").tolist(),
                        "max_dpH": float(d.max()), "x_max_dpH": float(rv["grid"].x_centers[int(d.argmax())]),
                        "max_dpH_excl_worst_cell": float(np.sort(d)[-2]), "L1_dpH": float(d.mean()),
                        "carbonate_C_georttm_mol": cg, "carbonate_C_phreeqc_mol": cp,
                        "carbonate_rel_diff": (cg - cp) / cp}
        print(f"{name:16s} {label:17s} max|dpH|={d.max():.3f} at x={out_v[label]['x_max_dpH']:.0f} m, "
              f"2nd={np.sort(d)[-2]:.3f}, carb diff={(cg - cp) / cp:+.3%}", flush=True)
    res["variants"][name] = out_v
print("wall times (s):", {k: round(v, 1) for k, v in res["wall_s"].items()})
json.dump(res, open(os.path.join(HERE, "..", "results", f"V3_d{d_eff:g}.json"), "w"), indent=1)
