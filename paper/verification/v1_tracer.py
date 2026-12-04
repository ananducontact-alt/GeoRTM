"""V1: conservative tracer against the third-type analytical solution
(van Genuchten and Alves, 1982).  Grid refinement at constant Courant number,
L1 and Linf errors with observed orders; time-step refinement; a check of the
stability condition (Harten 1983) and of the positivity clip.
Writes results/V1_tracer.json."""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(ROOT, "georttm"))
import numpy as np
from rtm_1d_transport import advect_disperse, third_type_analytical, transport_substeps

L, v, aL, Dm, phi0, T = 50.0, 3.0e-7, 0.5, 1e-9, 0.04, 720.0 * 86400
D = aL * v + Dm
q = v * phi0


def run(N, dt_days, scheme="tvd", limiter="common", forced_h=None):
    dx = L / N
    x = (np.arange(N) + 0.5) * dx
    c = {"T": np.zeros(N), "U": np.zeros(N)}     # two identical tracers (common limiter path)
    phi = np.full(N, phi0)
    stats = {}
    dt = dt_days * 86400
    nst = int(round(T / dt))
    mi = mo = 0.0
    for _ in range(nst):
        if forced_h is None:
            c, fin, fout, _ = advect_disperse(c, phi, q, aL, Dm, dx, dt, {"T": 1.0, "U": 1.0},
                                              scheme=scheme, limiter=limiter, stats=stats)
        else:   # single sub-step of prescribed length (stability test only)
            c, fin, fout, _ = _one_step(c, phi, dx, forced_h, scheme)
        mi += fin["T"]; mo += fout["T"]
    ana = third_type_analytical(x, nst * dt, v, D)
    err = c["T"] - ana
    mass_err = (mi - mo) - np.sum(c["T"] * phi * dx) * 1000.0
    return {"N": N, "dt_days": dt_days, "Cr": v * dt / dx, "L1": float(np.mean(np.abs(err))),
            "Linf": float(np.max(np.abs(err))), "RMSE": float(np.sqrt(np.mean(err ** 2))),
            "mass_error_rel": float(mass_err / max(mi, 1e-30)), "clipped": int(stats.get("n_negative", 0)),
            "x": x.tolist(), "c": c["T"].tolist(), "analytical": ana.tolist()}


def _one_step(c, phi, dx, h, scheme):
    from rtm_1d_transport import _limiter_ratio, _van_leer
    N = len(phi); vv = q / phi; Dd = aL * vv + Dm
    phiD = 0.5 * (phi[1:] * Dd[1:] + phi[:-1] * Dd[:-1]); cr = q / phi0 * h / dx
    out = {}
    for s, cc in c.items():
        r, d1 = _limiter_ratio(cc, 1.0)
        psi = _van_leer(r) if scheme == "tvd" else 0 * r
        F = np.empty(N + 1); F[0] = q
        F[1:-1] = q * (cc[:-1] + 0.5 * psi * (1 - cr) * d1) - phiD * d1 / dx
        F[-1] = q * cc[-1]
        out[s] = cc + h / (phi * dx) * (F[:-1] - F[1:])
    return out, {"T": 0.0}, {"T": 0.0}, 1


def tv(a):
    return float(np.sum(np.abs(np.diff(np.concatenate(([1.0], a))))))


if __name__ == "__main__":
    res = {"grid": {}, "time": {}, "stability": {}}
    Cr0 = v * 30 * 86400 / 2.0
    for scheme, lim in (("tvd", "common"), ("tvd", "component"), ("upwind", "common")):
        key = f"{scheme}_{lim}"
        res["grid"][key] = []
        for N in (25, 50, 100, 200, 400, 800):
            dt = 30.0 * 25 / N
            rr = run(N, dt, scheme, lim)
            res["grid"][key].append({k: rr[k] for k in ("N", "dt_days", "Cr", "L1", "Linf", "RMSE",
                                                        "mass_error_rel", "clipped")})
            if N == 25:
                res["profile_N25_" + key] = {k: rr[k] for k in ("x", "c", "analytical")}
        g = res["grid"][key]
        for k in range(1, len(g)):
            g[k]["order_L1"] = float(np.log2(g[k - 1]["L1"] / g[k]["L1"]))
            g[k]["order_Linf"] = float(np.log2(g[k - 1]["Linf"] / g[k]["Linf"]))
    res["time"] = [{k: rr[k] for k in ("N", "dt_days", "Cr", "L1", "Linf")}
                   for rr in (run(25, dt) for dt in (30.0, 15.0, 7.5, 3.75, 1.875))]
    # stability: one sub-step at grid Peclet 4.  Cr + 2Dn = 0.9 (old criterion) vs Harten condition.
    dx = 2.0; Dn_per_Cr = D / (v * dx)          # Dn = Cr * D/(v dx)
    for Cr in (0.39, 0.5, 0.6, 0.65):
        h = Cr * dx / v
        x = (np.arange(25) + 0.5) * dx
        c0 = {"T": np.where(x < 10, 1.0, 0.0), "U": np.where(x < 10, 1.0, 0.0)}
        c = c0
        tv0 = tv(c0["T"]); tvmax = tv0; cmin = 0.0; cmax = 1.0
        for _ in range(200):
            c, _, _, _ = _one_step(c, np.full(25, phi0), dx, h, "tvd")
            tvmax = max(tvmax, tv(c["T"])); cmin = min(cmin, float(c["T"].min())); cmax = max(cmax, float(c["T"].max()))
        Dn = Cr * Dn_per_Cr
        res["stability"][f"Cr{Cr}"] = {"Cr": Cr, "Dn": Dn, "old_lhs": Cr + 2 * Dn,
                                       "harten_lhs": Cr * (2 - Cr) + 2 * Dn,
                                       "TV_increase": tvmax - tv0, "min_c": cmin, "max_c": cmax}
    json.dump(res, open(os.path.join(HERE, "..", "results", "V1_tracer.json"), "w"), indent=1)
    for key, g in res["grid"].items():
        print(key, [(z["N"], f"{z['L1']:.2e}", round(z.get("order_L1", 0), 2), z["clipped"]) for z in g])
    print("time", [(z["dt_days"], f"{z['L1']:.2e}") for z in res["time"]])
    for k, z in res["stability"].items():
        print(k, {a: round(b, 4) for a, b in z.items()})
