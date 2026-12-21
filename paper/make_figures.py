"""Figures (EPS for submission, PNG for the Word manuscript) and metrics.json
for the manuscript.  Reads paper/results/.  Usage: python paper/make_figures.py"""
import os, sys, json, glob
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "georttm")); sys.path.insert(0, HERE)
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from io_utils import load
import rtm_1d_engine as E

RES = os.path.join(HERE, "results"); FIG = os.path.join(HERE, "figures")
os.makedirs(FIG, exist_ok=True)
MM = 1 / 25.4
W1, W2 = 84 * MM, 174 * MM                      # Computational Geosciences column widths
plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
    "font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "legend.fontsize": 8,
    "xtick.labelsize": 8, "ytick.labelsize": 8, "axes.spines.top": False, "axes.spines.right": False,
    "xtick.direction": "out", "ytick.direction": "out", "legend.frameon": False,
    "axes.titlelocation": "left", "axes.titleweight": "normal", "lines.linewidth": 1.3,
    "savefig.dpi": 400, "savefig.bbox": "tight", "savefig.pad_inches": 0.02,
    "ps.fonttype": 42, "pdf.fonttype": 42, "axes.linewidth": 0.8})
# Okabe-Ito colours; every series also differs in line style or marker (greyscale-safe)
C = {"blue": "#0072B2", "orange": "#E69F00", "green": "#009E73", "red": "#D55E00",
     "purple": "#CC79A7", "sky": "#56B4E9", "grey": "#666666", "black": "#000000"}
CARB = [("Magnesite", C["blue"], ""), ("Dolomite", C["orange"], "///"), ("Calcite", C["green"], "..."),
        ("Siderite", C["red"], "xx")]
M = {}                                           # metrics used in the text


def letter(ax, s, dx=-0.16, dy=1.04):
    ax.text(dx, dy, s, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom", ha="left")


def save(fig, name):
    short = name.split("_")[0]                    # journal file names: Fig1.eps, Fig2.eps, ...
    fig.savefig(os.path.join(FIG, short + ".eps"))
    fig.savefig(os.path.join(FIG, short + ".png"), dpi=600)
    return fig


def plain_log_x(ax, ticks):
    from matplotlib.ticker import FixedLocator, NullFormatter, FuncFormatter
    ax.xaxis.set_major_locator(FixedLocator(ticks))
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.xaxis.set_minor_formatter(NullFormatter())


def S(name):
    return json.load(open(os.path.join(RES, f"{name}_summary.json")))


def carb_profile(pr, vcell):
    last = pr[pr.time_days == pr.time_days.max()]
    c = sum(sc * last[f"{m}_mol"].values for m, sc in E.CARBONATES.items() if f"{m}_mol" in last)
    return last.x_m.values, c / vcell                # mol C per m3 rock


# --------------------------------------------------------------------------- Fig 1
def fig1():
    fig, ax = plt.subplots(figsize=(W2, 2.6))
    ax.set_axis_off(); ax.set_xlim(0, 100); ax.set_ylim(0, 30)
    boxes = [(1, "Flux $q^n$\nfixed rate, or fixed head\nwith harmonic-mean $k(\\phi^n)$"),
             (21, "Transport sub-steps\nTVD finite volume\n$Cr(2-Cr)+2Dn \\leq 0.95$"),
             (41, "Reaction (IPhreeqc)\ncharge-balanced speciation,\nkinetic + equilibrium phases"),
             (61, "Porosity $\\phi^{n+1}$ from\nsolid volume; pore-water\nrenormalisation"),
             (81, "Budgets\ninflow, outflow,\naqueous, solid")]
    for x, t in boxes:
        ax.add_patch(FancyBboxPatch((x, 9), 17, 13, boxstyle="round,pad=0.4", fc="white", ec="black", lw=0.8))
        ax.text(x + 8.5, 15.5, t, ha="center", va="center", fontsize=8)
    for x in (18.6, 38.6, 58.6, 78.6):
        ax.annotate("", xy=(x + 2.0, 15.5), xytext=(x, 15.5), arrowprops=dict(arrowstyle="-|>", lw=0.8))
    ax.annotate("", xy=(9.5, 8.2), xytext=(89.5, 8.2),
                arrowprops=dict(arrowstyle="-|>", lw=0.8, connectionstyle="bar,fraction=-0.08"))
    ax.text(49.5, 2.3, "next time step  $t^{n+1} = t^n + \\Delta t$ (Strang option: transport $\\Delta t/2$, reaction $\\Delta t$, transport $\\Delta t/2$)",
            ha="center", fontsize=8)
    ax.text(1, 27, "Initialisation: oxide analysis $\\rightarrow$ TAS class $\\rightarrow$ norm or Mg-Si-H$_2$O allocation "
            "$\\rightarrow$ mineral inventory; formation water and injectate (computed or measured)", fontsize=8)
    return save(fig, "Fig1_algorithm")


# --------------------------------------------------------------------------- Fig 2
def fig2():
    v1 = json.load(open(os.path.join(RES, "V1_tracer.json")))
    fig, (a, b) = plt.subplots(1, 2, figsize=(W2, 2.5))
    p = v1["profile_N25_tvd_component"]; pu = v1["profile_N25_upwind_common"]
    xf = np.linspace(0, 50, 400)
    from rtm_1d_transport import third_type_analytical
    a.plot(xf, third_type_analytical(xf, 720 * 86400, 3e-7, 0.5 * 3e-7 + 1e-9), color=C["black"], lw=1.0, label="analytical")
    a.plot(p["x"], p["c"], "o", color=C["blue"], ms=4, label="TVD, $N$ = 25")
    a.plot(pu["x"], pu["c"], "s", mfc="none", color=C["red"], ms=4, label="upwind, $N$ = 25")
    a.set_xlabel("Distance from inlet (m)"); a.set_ylabel("Relative concentration $C/C_0$")
    a.legend(loc="upper right"); a.margins(0.03); letter(a, "a")
    for key, col, mk, lab in (("tvd_component", C["blue"], "o", "TVD, per-component limiter"),
                              ("tvd_common", C["green"], "^", "TVD, shared limiter"),
                              ("upwind_common", C["red"], "s", "upwind")):
        g = v1["grid"][key]
        dx = np.array([50.0 / z["N"] for z in g]); e = np.array([z["L1"] for z in g])
        b.loglog(dx, e, marker=mk, color=col, ls="-" if key != "tvd_common" else "--", ms=4,
                 mfc="none" if key == "tvd_common" else col, label=lab)
    dx = np.array([0.25, 0.0625])
    b.loglog(dx, 1.2e-2 * dx, ":", color=C["grey"], lw=0.8); b.text(0.075, 5.5e-4, "slope 1", fontsize=8, color=C["grey"])
    b.loglog(dx, 2.5e-3 * dx ** 2, ":", color=C["grey"], lw=0.8); b.text(0.075, 4.5e-6, "slope 2", fontsize=8, color=C["grey"])
    b.set_ylim(2e-6, 6e-2)
    b.set_xlabel("Cell size $\\Delta x$ (m)"); b.set_ylabel("$L_1$ error"); b.legend(loc="lower right", fontsize=8)
    letter(b, "b")
    fig.tight_layout(w_pad=2)
    M["V1"] = {k: v1["grid"][k] for k in v1["grid"]}; M["V1_time"] = v1["time"]; M["V1_stability"] = v1["stability"]
    return save(fig, "Fig1_tracer")


# --------------------------------------------------------------------------- Fig 3
def fig3():
    v2 = json.load(open(os.path.join(RES, "V2_decay.json")))
    fig, (a, b) = plt.subplots(1, 2, figsize=(W2, 2.5))
    ps, pt = v2["profile_sequential_dt30"], v2["profile_strang_dt30"]
    a.plot(ps["x"], ps["analytical"], color=C["black"], lw=1.0, label="analytical")
    a.plot(ps["x"][::3], ps["c"][::3], "o", color=C["blue"], ms=3.5, label="sequential, $\\Delta t$ = 30 d")
    a.plot(pt["x"][::3], pt["c"][::3], "^", mfc="none", color=C["orange"], ms=3.5, label="Strang, $\\Delta t$ = 30 d")
    a.set_xlabel("Distance from inlet (m)"); a.set_ylabel("$C/C_0$ (Br, first-order decay)")
    a.legend(loc="upper right"); a.margins(0.03); letter(a, "a")
    for sp, col, mk, ls in (("sequential", C["blue"], "o", "-"), ("strang", C["orange"], "^", "--")):
        g = v2["runs"][sp]
        b.loglog([z["dt_days"] for z in g], [z["L1_vs_ref"] for z in g], marker=mk, color=col, ls=ls, ms=4,
                 mfc=col if sp == "sequential" else "none", label=sp.capitalize())
    dtg = np.array([3.75, 60.0])                  # guide lines of slope 1 and 2
    b.loglog(dtg, 0.5 * v2["runs"]["sequential"][0]["L1_vs_ref"] * dtg / 60, ":", color=C["grey"], lw=0.8)
    b.loglog(dtg, 0.4 * v2["runs"]["strang"][0]["L1_vs_ref"] * (dtg / 60) ** 2, ":", color=C["grey"], lw=0.8)
    b.text(12, 0.5 * v2["runs"]["sequential"][0]["L1_vs_ref"] * 12 / 60 * 0.45, "slope 1", fontsize=8, color=C["grey"])
    b.text(12, 0.4 * v2["runs"]["strang"][0]["L1_vs_ref"] * (12 / 60) ** 2 * 0.35, "slope 2", fontsize=8, color=C["grey"])
    plain_log_x(b, [3.75, 7.5, 15, 30, 60])
    b.set_xlabel("Time step $\\Delta t$ (d)"); b.set_ylabel("$L_1$ splitting error")
    b.legend(loc="lower right"); letter(b, "b")
    fig.tight_layout(w_pad=2)
    M["V2"] = v2["runs"]
    return save(fig, "Fig2_splitting")


# --------------------------------------------------------------------------- Fig 4
def fig4():
    ek = json.load(open(os.path.join(RES, "V4_EK.json")))
    v3 = json.load(open(os.path.join(RES, "V3_d0.1.json")))
    v3b = json.load(open(os.path.join(RES, "V3_d0.01.json")))
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(W2, 2.5))
    P, G = ek["phreeqc"], ek["georttm"]["tvd_component"]
    x = np.array(P["x"])
    # all four quantities in one unit, mmol per kg of pore water (minerals per kg of water in the cell)
    for k, col, lab, ls, mk in (("Mg", C["blue"], "Mg", "-", "o"), ("Ca", C["green"], "Ca", "-", "o"),
                                ("calcite", C["orange"], "calcite", "--", "s"), ("dolomite", C["red"], "dolomite", "-.", "s")):
        a.plot(x, np.array(G[k]) * 1e3, color=col, ls=ls, label=lab)
        a.plot(x[::2], np.array(P[k])[::2] * 1e3, mk, mfc="none", color=col, ms=3.5)
    a.set_xlabel("Distance (m)"); a.set_ylabel("mmol kg$^{-1}$ water")
    a.legend(loc="center right", bbox_to_anchor=(1.02, 0.5), fontsize=8, handlelength=1.8)
    a.margins(0.03); letter(a, "a")
    vv = v3["variants"]["tvd_component"]
    for lab, key, col, mk in (("1.9 yr", "end_of_injection", C["blue"], "o"), ("5.1 yr", "final", C["orange"], "^")):
        b.plot(vv[key]["x"], vv[key]["pH_georttm"], color=col, marker=mk, mfc="none", ms=3.5, markevery=[], label=lab)
        b.plot(vv[key]["x"], vv[key]["pH_phreeqc"], mk, mfc="none", color=col, ms=3.5)
        vcell = 50.0 / len(vv[key]["x"])            # m3 per cell (50 m column, 1 m2 cross-section)
        c.plot(vv[key]["x"], np.array(vv[key]["mgs_georttm"]) / vcell, color=col)
        c.plot(vv[key]["x"], np.array(vv[key]["mgs_phreeqc"]) / vcell, mk, mfc="none", color=col, ms=3.5)
    b.set_xlabel("Distance (m)"); b.set_ylabel("pH"); b.legend(loc="lower right", fontsize=8, handlelength=1.8); letter(b, "b")
    c.set_xlabel("Distance (m)"); c.set_ylabel("Magnesite (mol m$^{-3}$ rock)"); letter(c, "c")
    fig.tight_layout(w_pad=1.5)
    M["EK"] = ek["errors"]; M["EK_wall"] = {k: v["wall"] for k, v in ek["georttm"].items()}
    M["EK_wall"]["phreeqc"] = ek["phreeqc"]["wall"]
    M["V3"] = {d: {var: {k: {kk: vv2 for kk, vv2 in z.items() if not isinstance(vv2, list)} for k, z in rec.items()}
                   for var, rec in V["variants"].items()} for d, V in (("0.1", v3), ("0.01", v3b))}
    M["V3_wall"] = {"0.1": v3["wall_s"], "0.01": v3b["wall_s"]}
    return save(fig, "Fig3_benchmarks")


# --------------------------------------------------------------------------- Fig 5
def conv_metrics(case):
    out = {"grid": [], "time": []}
    s_ref = S(f"conv_{case}_N400"); _, _, pr = load(f"conv_{case}_N400", RES)
    xr, cr = carb_profile(pr, s_ref["cell_volume_m3"])
    for n in (25, 50, 100, 200):
        s = S(f"conv_{case}_N{n}"); _, _, p = load(f"conv_{case}_N{n}", RES)
        x, c = carb_profile(p, s["cell_volume_m3"])
        ref = cr.reshape(n, -1).mean(axis=1)
        out["grid"].append({"N": n, "L1_rel": float(np.mean(np.abs(c - ref)) / np.mean(np.abs(ref))),
                            "Linf_rel": float(np.max(np.abs(c - ref)) / np.max(np.abs(ref))),
                            "f_min": s["mineralised_fraction_of_supplied_C"]})
    out["grid_ref_f_min"] = s_ref["mineralised_fraction_of_supplied_C"]
    s_ref = S(f"conv_{case}_dt1.875"); _, _, pr = load(f"conv_{case}_dt1.875", RES)
    xr, cr = carb_profile(pr, s_ref["cell_volume_m3"])
    for dt in (60, 30, 15, 7.5, 3.75):
        s = S(f"conv_{case}_dt{dt:g}"); _, _, p = load(f"conv_{case}_dt{dt:g}", RES)
        x, c = carb_profile(p, s["cell_volume_m3"])
        out["time"].append({"dt": dt, "L1_rel": float(np.mean(np.abs(c - cr)) / np.mean(np.abs(cr))),
                            "Linf_rel": float(np.max(np.abs(c - cr)) / np.max(np.abs(cr))),
                            "f_min": s["mineralised_fraction_of_supplied_C"]})
    out["time_ref_f_min"] = s_ref["mineralised_fraction_of_supplied_C"]
    for key in ("grid", "time"):
        g = out[key]
        for k in range(1, len(g)):
            g[k]["order_L1"] = float(np.log2(g[k - 1]["L1_rel"] / g[k]["L1_rel"]))
            g[k]["order_Linf"] = float(np.log2(g[k - 1]["Linf_rel"] / g[k]["Linf_rel"]))
    return out


def fig5():
    fig, (a, b) = plt.subplots(1, 2, figsize=(W2, 2.5))
    M["conv"] = {}
    for case, col, mk, lab in (("d1.0", C["blue"], "o", "$d_{eff}$ = 1 m"), ("T25", C["orange"], "^", "25 °C")):
        cm = conv_metrics(case); M["conv"][case] = cm
        a.loglog([50 / z["N"] for z in cm["grid"]], [z["L1_rel"] for z in cm["grid"]], marker=mk, color=col, ms=4,
                 label=f"{lab}, $L_1$")
        a.loglog([50 / z["N"] for z in cm["grid"]], [z["Linf_rel"] for z in cm["grid"]], marker=mk, color=col, ms=4,
                 ls="--", mfc="none", label=f"{lab}, $L_\\infty$")
        b.loglog([z["dt"] for z in cm["time"]], [z["L1_rel"] for z in cm["time"]], marker=mk, color=col, ms=4, label=f"{lab}, $L_1$")
        b.loglog([z["dt"] for z in cm["time"]], [z["Linf_rel"] for z in cm["time"]], marker=mk, color=col, ms=4,
                 ls="--", mfc="none", label=f"{lab}, $L_\\infty$")
    plain_log_x(a, [0.25, 0.5, 1, 2]); plain_log_x(b, [3.75, 7.5, 15, 30, 60])
    a.set_xlabel("Cell size $\\Delta x$ (m), Courant number fixed"); a.set_ylabel("Relative error, carbonate profile")
    b.set_xlabel("Time step $\\Delta t$ (d), $N$ = 25"); b.set_ylabel("Relative error, carbonate profile")
    a.legend(fontsize=8, loc="lower right"); letter(a, "a"); letter(b, "b")
    s = S("conv_d1.0_N100_upwind"); _, _, p = load("conv_d1.0_N100_upwind", RES)
    M["conv"]["d1.0_N100_upwind_f_min"] = s["mineralised_fraction_of_supplied_C"]
    fig.tight_layout(w_pad=2)
    return save(fig, "Fig4_reactive_convergence")


# --------------------------------------------------------------------------- Fig 6
def fig6():
    s, ts, pr = load("base", RES); vc = s["cell_volume_m3"]
    t = np.sort(pr.time_days.unique()); x = np.sort(pr.x_m.unique())
    pH = pr.pivot(index="time_days", columns="x_m", values="pH").values
    fig, axs = plt.subplots(2, 2, figsize=(W2, 4.6))
    a, b, c, d = axs.ravel()
    im = a.pcolormesh(x, t / 365.25, pH, cmap="viridis", shading="nearest")
    a.axhline(2.0, color="white", ls="--", lw=0.8)
    cb = fig.colorbar(im, ax=a, pad=0.02); cb.set_label("pH")
    a.set_xlabel("Distance from inlet (m)"); a.set_ylabel("Time (yr)"); letter(a, "a")
    for tt, col, ls in ((365.25, C["sky"], ":"), (730.5, C["blue"], "-"), (1095.75, C["orange"], "--"), (t.max(), C["black"], "-.")):
        k = t[np.argmin(np.abs(t - tt))]
        sub = pr[pr.time_days == k]
        b.plot(sub.x_m, sub["Magnesite_mol"] / vc, color=col, ls=ls, label=f"{k / 365.25:.0f} yr")
    b.set_xlabel("Distance from inlet (m)"); b.set_ylabel("Magnesite (mol m$^{-3}$ rock)"); b.legend(loc="upper right")
    b.set_xlim(0, 25); b.margins(0.03); letter(b, "b")
    ty = ts.time_days / 365.25; kg = 44.01e-3
    cin = ts.C_cum_in_mol * kg; cout = ts.C_cum_out_mol * kg
    carb = sum(sc * (ts[f"{m}_mol_column"] - ts[f"{m}_mol_column"].iloc[0]) for m, sc in E.CARBONATES.items()) * kg
    aq = (ts.C_aqueous_mol - ts.C_aqueous_mol.iloc[0]) * kg
    c.plot(ty, cin, color=C["black"], label="injected")
    c.plot(ty, carb, color=C["blue"], ls="--", label="in carbonates")
    c.plot(ty, aq, color=C["orange"], ls="-.", label="dissolved (change)")
    c.plot(ty, cout, color=C["red"], ls=":", label="left the column")
    c.axvline(2.0, color=C["grey"], lw=0.6, ls="--")
    c.set_xlabel("Time (yr)"); c.set_ylabel("CO$_2$ (kg m$^{-2}$)"); c.legend(loc="center right", fontsize=8); letter(c, "c")
    last = pr[pr.time_days == t.max()]
    for m, col, ls in (("Magnesite", C["blue"], "-"), ("SiO2(am)", C["green"], "--"), ("Siderite", C["red"], "-."),
                       ("Dolomite", C["orange"], ":")):
        y = last[f"{m}_mol"].values / vc
        d.semilogy(last.x_m, np.where(y > 1e-6, y, np.nan), color=col, ls=ls, label=m.replace("SiO2(am)", "SiO$_2$(am)"))
    d.set_xlabel("Distance from inlet (m)"); d.set_ylabel("mol m$^{-3}$ rock at 5 yr"); d.legend(loc="upper right", fontsize=8)
    d.set_xlim(0, 50); letter(d, "d")
    fig.tight_layout(h_pad=1.2, w_pad=1.5)
    k2 = int(np.argmin(np.abs(ts.time_days - 730.5)))
    M["base"] = {"summary": {k: s[k] for k in s if not isinstance(s[k], (dict, list))},
                 "inflow_kg": float(cin.iloc[-1]), "carb_kg": float(carb.iloc[-1]), "aq_kg": float(aq.iloc[-1]),
                 "out_kg": float(cout.iloc[-1]), "inflow_kg_2yr": float(cin.iloc[k2]), "carb_kg_2yr": float(carb.iloc[k2]),
                 "aq_kg_2yr": float(aq.iloc[k2]),
                 "partition_mol": {m: float(ts[f"{m}_mol_column"].iloc[-1] - ts[f"{m}_mol_column"].iloc[0]) for m in E.CARBONATES},
                 "pH_inlet_2yr": float(pH[np.argmin(np.abs(t - 730.5)), 0]),
                 "front_pH7_2yr_m": float(x[np.argmax(pH[np.argmin(np.abs(t - 730.5))] > 7.0)]),
                 "por_min": float(last.porosity.min()), "x_por_min": float(last.x_m.values[last.porosity.values.argmin()]),
                 "q_final_ratio": s["darcy_flux_final_ratio"],
                 "fo_dissolved_inlet": float(1 - last["Forsterite_mol"].values[0] / s["mineral_M0_mol_per_cell"]["Forsterite"]),
                 "fo_dissolved_column": float(1 - last["Forsterite_mol"].sum() / (s["mineral_M0_mol_per_cell"]["Forsterite"] * len(x))),
                 "SI_ahead_2yr": {m: float(pr[(pr.time_days == t[np.argmin(np.abs(t - 730.5))])][f"SI_{m}"].iloc[-1])
                                  for m in ("Chrysotile", "Talc", "Forsterite", "Brucite")}}
    return save(fig, "Fig5_base_case")


# --------------------------------------------------------------------------- Fig 7
SCEN = [("base", "Base (d$_{eff}$ 10 cm, 45 °C, 10 bar)"), ("d0.001", "d$_{eff}$ = 1 mm"), ("d0.01", "d$_{eff}$ = 1 cm"),
        ("d0.3", "d$_{eff}$ = 30 cm"), ("d1.0", "d$_{eff}$ = 1 m"), ("T25", "25 °C"), ("T75", "75 °C"),
        ("p3bar", "pCO$_2$ = 3 bar"), ("p30bar", "pCO$_2$ = 30 bar"), ("rateflow", "Fixed flow rate"),
        ("noFeedback", "No porosity feedback"), ("MgSil", "+ chrysotile, brucite sink"),
        ("MgSil_talc", "+ chrysotile, brucite, talc"), ("kinMgs", "Kinetic magnesite"),
        ("kinMgs_seed1e-3", "Kin. Mgs, seed area ÷10"), ("kinMgs_seed0.1", "Kin. Mgs, seed area ×10"),
        ("kinMgs_si0.25", "Kin. Mgs, SI$_{crit}$ 0.25"), ("kinMgs_si1.0", "Kin. Mgs, SI$_{crit}$ 1.0"),
        ("kinMgs_k0.01", "Kin. Mgs, rate ×0.01"), ("kinMgs_T75", "Kin. Mgs, 75 °C"),
        ("kinMgs_d0.01", "Kin. Mgs, d$_{eff}$ = 1 cm"), ("noMgCarb", "No Mg-carbonates"),
        ("noMgCarb_d0.01", "No Mg-carbonates, d$_{eff}$ = 1 cm")]


def fig7():
    fig, (a, b) = plt.subplots(1, 2, figsize=(W2, 3.6), gridspec_kw={"width_ratios": [1, 1.15]})
    for nm, lab, col, ls in (("d0.001", "1 mm", C["purple"], ":"), ("d0.01", "1 cm", C["sky"], "--"),
                             ("base", "10 cm", C["blue"], "-"), ("d0.3", "30 cm", C["orange"], "-."),
                             ("d1.0", "1 m", C["red"], (0, (5, 1, 1, 1)))):
        s, _, pr = load(nm, RES)
        x, cp = carb_profile(pr, s["cell_volume_m3"])
        a.semilogy(x, np.where(cp > 1e-4, cp, np.nan), color=col, ls=ls, label=f"$d_{{eff}}$ = {lab}")
    a.set_xlabel("Distance from inlet (m)"); a.set_ylabel("Carbonate C after 5 yr (mol m$^{-3}$)")
    a.legend(loc="upper right", fontsize=8); letter(a, "a")
    M["scen"] = {}
    vals = []
    for nm, lab in SCEN:
        s = S(nm); f = s["mineralised_fraction_of_supplied_C"]
        M["scen"][nm] = {k: s[k] for k in s if not isinstance(s[k], (dict, list))}
        vals.append((lab, 100 * f, nm))
    y = np.arange(len(vals))[::-1]
    cols = [C["red"] if v[2].startswith("noMg") else C["orange"] if v[2].startswith("kinMgs") else
            C["green"] if v[2].startswith("MgSil") else C["blue"] for v in vals]
    b.hlines(y, 0, [v[1] for v in vals], color=cols, lw=1.2)
    b.plot([v[1] for v in vals], y, "o", color=C["black"], ms=3)
    for yy, v in zip(y, vals):
        b.text(v[1] + 1.5, yy, f"{v[1]:.0f}", va="center", fontsize=8)
    b.set_yticks(y); b.set_yticklabels([v[0] for v in vals], fontsize=8)
    b.set_xlim(0, 112); b.set_xlabel("Supplied carbon mineralised in 5 yr (%)"); letter(b, "b", dx=-0.62)
    fig.tight_layout(w_pad=1.0)
    return save(fig, "Fig6_controls")


# --------------------------------------------------------------------------- Fig 8
def fig8():
    gsa = json.load(open(os.path.join(RES, "gsa_morris.json")))
    fig, (a, b) = plt.subplots(1, 2, figsize=(W2, 2.7))
    dk = json.load(open(os.path.join(RES, "damkohler.json")))
    gx = [z["Da"] for z in dk["gsa"]]; gy = [100 * z["f_min"] for z in dk["gsa"]]
    a.semilogx(gx, gy, ".", color=C["grey"], ms=3, label="Morris sample (eq. magnesite)")
    rows = []
    for nm, z in dk["experiments"].items():
        if nm.startswith("rock_") or nm in ("upwind", "strang", "commonlimiter", "rateflow", "noFeedback"):
            continue
        mg = "Magnesite" in z["secondary"]; kin = z["kinetic_magnesite"]
        rows.append((nm, z["Da"], z["f_min"], mg, kin))
    for nm, da, f, mg, kin in rows:
        mk, col = ("o", C["blue"]) if mg and not kin else ("^", C["orange"]) if kin else ("s", C["red"])
        a.semilogx(da, 100 * f, mk, color=col, ms=4, mfc=col if mg and not kin else "none")
    a.plot([], [], "o", color=C["blue"], label="equilibrium magnesite"); a.plot([], [], "^", mfc="none", color=C["orange"], label="kinetic magnesite")
    a.plot([], [], "s", mfc="none", color=C["red"], label="no Mg-carbonates")
    a.set_xlabel("Damköhler number Da"); a.set_ylabel("Mineralised in 5 yr (%)"); a.legend(fontsize=8, loc="center right", bbox_to_anchor=(1.02, 0.47), handletextpad=0.3, borderaxespad=0.2)
    a.margins(0.04); letter(a, "a")
    M["Da"] = {"rows": [{"name": r[0], "Da": r[1], "f_min": r[2], "mg": r[3], "kin": r[4]} for r in rows],
               "gsa": dk["gsa"], "all": dk["experiments"]}
    ind = gsa["indices"]["f_min"]
    mk = ["o", "s", "^", "D", "v", "P"]
    for k, z in enumerate(ind):
        b.plot(100 * z["mu_star"], 100 * z["sigma"], mk[k], color=list(C.values())[k], ms=5,
               label=z["factor"].replace("log10 ", "log ").replace("d_eff", "$d_{eff}$").replace("alpha_L", "$\\alpha_L$")
               .replace("phi0", "$\\phi_0$").replace("v0", "$v_0$").replace("pCO2", "pCO$_2$").replace("degC", "°C"))
    b.set_xlabel("$\\mu^*$ (percentage points)"); b.set_ylabel("$\\sigma$ (percentage points)")
    b.legend(fontsize=8, loc="lower right"); b.margins(0.1); letter(b, "b")
    fig.tight_layout(w_pad=2)
    M["gsa"] = {"indices": gsa["indices"], "n_runs": gsa["n_runs"], "r": gsa["r"], "wall_s": gsa["wall_s"],
                "f_min_range": [float(np.min(np.array(gsa["outputs"])[:, 0])), float(np.max(np.array(gsa["outputs"])[:, 0]))]}
    return save(fig, "Fig7_damkohler_gsa")


# --------------------------------------------------------------------------- Fig 9
ROCKS = [("base", "DTS-2b\ndunite"), ("rock_BA1B", "BA1B\nharzburgite"), ("rock_BHVO1", "BHVO-1\nbasalt"), ("rock_G2", "G-2\ngranite")]


def fig9():
    fig, (a, b) = plt.subplots(1, 2, figsize=(W2, 2.8))
    xs = np.arange(len(ROCKS)); bottom = np.zeros(len(ROCKS)); M["rocks"] = {}
    for m, col, hatch in CARB:
        vals = []
        for nm, _ in ROCKS:
            _, ts, _ = load(nm, RES)
            sc = E.CARBONATES[m]
            vals.append(sc * (ts[f"{m}_mol_column"].iloc[-1] - ts[f"{m}_mol_column"].iloc[0]) * 44.01e-3)
        a.bar(xs, vals, 0.6, bottom=bottom, color=col, hatch=hatch, edgecolor="black", lw=0.5, label=m)
        bottom += np.array(vals)
    a.set_xticks(xs); a.set_xticklabels([r[1] for r in ROCKS], fontsize=8)
    a.set_ylabel("Carbonate CO$_2$ after 5 yr (kg m$^{-2}$)"); a.legend(fontsize=8, loc="upper right"); letter(a, "a")
    groups = [("base", "noMgCarb", None), ("rock_BA1B", "rock_BA1B_noMgCarb", None),
              ("rock_BHVO1", "rock_BHVO1_noMgCarb", "rock_BHVO1_endmembers"), ("rock_G2", None, "rock_G2_endmembers")]
    w = 0.26
    for j, (lab, col, hatch, off) in enumerate((("all secondary phases", C["blue"], "", -w),
                                               ("no Mg-carbonates", C["red"], "///", 0.0),
                                               ("plagioclase as Ab + An end-members", C["grey"], "...", w))):
        vals = [100 * S(g[j])["mineralised_fraction_of_supplied_C"] if g[j] else np.nan for g in groups]
        b.bar(xs + off, vals, w, color=col, hatch=hatch, edgecolor="black", lw=0.5, label=lab)
    b.set_xticks(xs); b.set_xticklabels([r[1] for r in ROCKS], fontsize=8)
    b.set_ylabel("Mineralised in 5 yr (%)"); b.set_ylim(0, 142); b.set_yticks([0, 20, 40, 60, 80, 100])
    b.legend(fontsize=8, loc="upper right"); letter(b, "b")
    for nm in [g for grp in groups for g in grp if g]:
        s = S(nm); M["rocks"][nm] = {k: s[k] for k in s if not isinstance(s[k], (dict, list))}
        M["rocks"][nm]["allocation"] = s["allocation_mol_per_100g"]
        _, ts, _ = load(nm, RES)
        M["rocks"][nm]["partition_kgCO2"] = {m: float(E.CARBONATES[m] * (ts[f"{m}_mol_column"].iloc[-1] - ts[f"{m}_mol_column"].iloc[0]) * 44.01e-3) for m in E.CARBONATES}
    fig.tight_layout(w_pad=2)
    return save(fig, "Fig8_rocks")


# --------------------------------------------------------------------------- Fig 10
def fig10():
    om = json.load(open(os.path.join(RES, "oman_shutin.json")))
    runs = om["runs"]
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(W2, 3.0))
    alls = sorted([r for r in runs if r["case"] == "all" and not r["extra"]], key=lambda r: r["area_m2_per_kgw"])
    sel = [r for r in alls if 1e-3 <= r["d_eff"] <= 1e-2 and r["d_eff"] in (2e-3, 5e-3, 1e-2)]
    for r, ls in zip(sel, ("-", "--", ":")):
        a.plot(r["t_days"], 100 * np.array(r["frac_mineralised"]), color=C["blue"], ls=ls,
               label=f"{r['area_m2_per_kgw']:.0f} m$^2$ kg$^{{-1}}$")
    nm = [r for r in runs if r["case"] == "noMgCarb" and not r["extra"] and r["d_eff"] == 1e-3][0]
    a.plot(nm["t_days"], 100 * np.array(nm["frac_mineralised"]), color=C["red"], ls="-.",
           label=f"no Mg-carb., {nm['area_m2_per_kgw']:.0f} m$^2$ kg$^{{-1}}$")
    a.plot([45], [88], "D", color=C["black"], ms=5, label="field estimate")
    a.set_xlabel("Shut-in time (d)"); a.set_ylabel("DIC mineralised (%)")
    a.legend(fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.3), ncol=2, handlelength=1.8, columnspacing=0.8)
    a.set_ylim(-3, 105); letter(a, "a")
    for case, col, mk, lab in (("all", C["blue"], "o", "all"), ("noMagnesite", C["orange"], "^", "no magnesite"),
                               ("noMgCarb", C["red"], "s", "no Mg-carb.")):
        rr = sorted([r for r in runs if r["case"] == case and not r["extra"]], key=lambda r: r["area_m2_per_kgw"])
        b.semilogx([r["area_m2_per_kgw"] for r in rr], [100 * r["frac_mineralised"][-1] for r in rr], marker=mk,
                   color=col, ms=3.5, mfc=col if case == "all" else "none", label=lab)
    b.axhline(88, color=C["grey"], ls=":", lw=0.8)
    b.set_xlabel("Reactive area (m$^2$ per kg water)"); b.set_ylabel("DIC mineralised in 45 d (%)")
    b.legend(fontsize=8, loc="upper center", bbox_to_anchor=(0.5, -0.3), ncol=2, handlelength=1.8, columnspacing=0.8); letter(b, "b")
    sc = sorted([r for r in runs if r["case"] == "noMgCarb" and r["extra"].get("rate_factors")],
                key=lambda r: list(r["extra"]["rate_factors"].values())[0])
    base5 = [r for r in runs if r["case"] == "noMgCarb" and not r["extra"] and r["d_eff"] == 5e-3][0]
    fac = [1.0] + [list(r["extra"]["rate_factors"].values())[0] for r in sc]
    ff = [100 * base5["frac_mineralised"][-1]] + [100 * r["frac_mineralised"][-1] for r in sc]
    c.semilogx(fac, ff, "s-", color=C["red"], ms=3.5, mfc="none")
    c.axhline(88, color=C["grey"], ls=":", lw=0.8)
    c.set_xlabel("Ca-silicate rate factor"); c.set_ylabel("DIC mineralised in 45 d (%)"); letter(c, "c")
    c.set_xlim(0.4, 2.5e5)
    fig.tight_layout(w_pad=1.2)
    M["oman"] = {"f_inj": om["f_inj_first_pull"], "field": om["field_first_pull"],
                 "runs": [{k: r[k] for k in r if k not in ("t_days", "frac_mineralised", "pH", "Mg_mM", "Ca_mM", "DIC_mM", "Si_mM")}
                          | {"f45": r["frac_mineralised"][-1], "Mg45": r["Mg_mM"][-1], "Ca45": r["Ca_mM"][-1],
                             "DIC45": r["DIC_mM"][-1], "pH45": r["pH"][-1]} for r in runs],
                 "ca_scan": list(zip(fac, ff))}
    return save(fig, "Fig9_oman")


def perf():
    p = json.load(open(os.path.join(RES, "V5_performance.json")))
    M["perf"] = p


if __name__ == "__main__":
    which = sys.argv[1:] or ["fig2", "fig3", "fig4", "fig5", "fig6", "fig7", "fig8", "fig9", "fig10", "perf"]
    mpath = os.path.join(FIG, "metrics.json")
    if os.path.exists(mpath):
        M.update(json.load(open(mpath)))
    for w in which:
        try:
            r = globals()[w]()
            if r is not None:
                plt.close(r)
            print("ok", w, flush=True)
        except FileNotFoundError as e:
            print("missing data for", w, e, flush=True)
    json.dump(M, open(mpath, "w"), indent=1, default=float)
