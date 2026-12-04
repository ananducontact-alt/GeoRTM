"""Global sensitivity analysis (Morris elementary effects; Morris, 1991; Campolongo
et al., 2007) of the DTS-2b column.  Six factors, 4-level grid, r trajectories.
Output: mineralised fraction of the supplied carbon after 5 years and the carbonate
front position.  Usage: python paper/gsa_morris.py [r] [n_proc] -> results/gsa_morris.json"""
import os, sys, json, time
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(ROOT, "georttm")); sys.path.insert(0, HERE)
import numpy as np
from multiprocessing import get_context

FACTORS = [("log10 d_eff (m)", -3.0, 0.0), ("T (degC)", 25.0, 75.0),
           ("log10 pCO2 (bar)", np.log10(3.0), np.log10(30.0)),
           ("log10 v0 (m/s)", np.log10(3e-8), np.log10(3e-6)),
           ("phi0 (-)", 0.02, 0.10), ("log10 alpha_L (m)", np.log10(0.05), np.log10(5.0))]
LEVELS = 4
DELTA = LEVELS / (2.0 * (LEVELS - 1))


def trajectories(r, seed=20261204):
    rng = np.random.default_rng(seed)
    k = len(FACTORS); grid = np.arange(LEVELS) / (LEVELS - 1)
    out = []
    for _ in range(r):
        x = rng.choice(grid[:LEVELS // 2], size=k)          # start so that +Delta stays inside
        flip = rng.random(k) < 0.5
        x = np.where(flip, x + DELTA, x)                     # start at upper half for some factors
        order = rng.permutation(k)
        pts = [x.copy()]
        for j in order:
            x = x.copy()
            x[j] = x[j] - DELTA if x[j] + DELTA > 1 + 1e-9 else x[j] + DELTA
            pts.append(x)
        out.append((np.array(pts), order))
    return out


def to_params(u):
    vals = [lo + ui * (hi - lo) for ui, (_, lo, hi) in zip(u, FACTORS)]
    return dict(grain_diameter_m=10 ** vals[0], reservoir_temp_C=vals[1], injection_pCO2_bar=10 ** vals[2],
                darcy_velocity_m_s=10 ** vals[3], initial_porosity=vals[4], dispersivity_m=10 ** vals[5])


def model(u):
    import rtm_1d_engine as E
    from samples import DTS2B
    kw = dict(xrf=DTS2B, sample_name="gsa", column_length_m=50.0, n_cells=25, dt_days=30.0,
              injection_days=730.5, total_days=1826.25)
    kw.update(to_params(u))
    s = E.run_1d(E.SimulationParams1D(**kw))["summary"]
    return [s["mineralised_fraction_of_supplied_C"], s["carbonate_front_m"]]


if __name__ == "__main__":
    r = int(sys.argv[1]) if len(sys.argv) > 1 else 10
    nproc = int(sys.argv[2]) if len(sys.argv) > 2 else 2
    trajs = trajectories(r)
    pts = np.concatenate([t[0] for t in trajs])
    t0 = time.time()
    with get_context("spawn").Pool(nproc) as pool:
        Y = np.array(pool.map(model, list(pts)))
    k = len(FACTORS); EE = {j: [[], []] for j in range(k)}
    for ti, (P, order) in enumerate(trajs):
        y = Y[ti * (k + 1):(ti + 1) * (k + 1)]
        for step, j in enumerate(order):
            sgn = np.sign(P[step + 1][j] - P[step][j])
            for o in range(2):
                EE[j][o].append(sgn * (y[step + 1][o] - y[step][o]) / DELTA)
    res = {"factors": [f[0] for f in FACTORS], "ranges": [[f[1], f[2]] for f in FACTORS], "r": r,
           "levels": LEVELS, "n_runs": len(pts), "wall_s": time.time() - t0,
           "points": pts.tolist(), "outputs": Y.tolist(), "indices": {}}
    for o, nm in enumerate(("f_min", "front_m")):
        res["indices"][nm] = [{"factor": FACTORS[j][0], "mu_star": float(np.mean(np.abs(EE[j][o]))),
                               "mu": float(np.mean(EE[j][o])), "sigma": float(np.std(EE[j][o], ddof=1))}
                              for j in range(k)]
    json.dump(res, open(os.path.join(HERE, "results", "gsa_morris.json"), "w"), indent=1)
    for nm, lst in res["indices"].items():
        print(nm); [print(f"  {z['factor']:20s} mu*={z['mu_star']:.3g} mu={z['mu']:.3g} sigma={z['sigma']:.3g}") for z in lst]
    print("runs", len(pts), "wall", round(res["wall_s"]), "s")
