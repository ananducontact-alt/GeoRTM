"""Transport operator: accuracy, conservation, stability condition, positivity."""
import numpy as np
from rtm_1d_transport import (advect_disperse, third_type_analytical, third_type_decay,
                              transport_substeps)

L, v, aL, Dm, phi0 = 50.0, 3e-7, 0.5, 1e-9, 0.04


def _tracer(N, scheme="tvd", limiter="component", days=720.0):
    dx = L / N; x = (np.arange(N) + 0.5) * dx; phi = np.full(N, phi0); q = v * phi0
    c = {"T": np.zeros(N), "U": np.zeros(N)}
    dt = 30.0 * 25 / N * 86400; stats = {}; mi = mo = 0.0
    for _ in range(int(round(days * 86400 / dt))):
        c, fi, fo, _ = advect_disperse(c, phi, q, aL, Dm, dx, dt, {"T": 1.0, "U": 1.0},
                                       scheme=scheme, limiter=limiter, stats=stats)
        mi += fi["T"]; mo += fo["T"]
    t = days * 86400
    return x, c["T"], third_type_analytical(x, t, v, aL * v + Dm), mi, mo, stats, dx


def test_tvd_accuracy_and_convergence():
    e = []
    for N in (50, 100, 200):
        x, c, a, *_ = _tracer(N)
        e.append(np.mean(np.abs(c - a)))
    assert e[0] < 3e-3
    assert np.log2(e[1] / e[2]) > 1.3          # better than first order on fine grids


def test_mass_conservation_and_positivity():
    for lim in ("component", "common"):
        x, c, a, mi, mo, stats, dx = _tracer(25, limiter=lim)
        stored = np.sum(c * phi0 * dx) * 1000.0
        assert abs((mi - mo) - stored) / mi < 1e-12
        assert stats.get("n_negative", 0) == 0


def test_substeps_satisfy_harten_condition():
    phi = np.full(25, phi0); D = np.full(25, aL * v + Dm); q = v * phi0; dx = 2.0
    for dt_days in (1.0, 30.0, 300.0, 3000.0):
        n = transport_substeps(q, phi, D, dx, dt_days * 86400)
        h = dt_days * 86400 / n; cr = v * h / dx; dn = D[0] * h / dx ** 2
        assert cr * (2 - cr) + 2 * dn <= 0.95 + 1e-12


def test_decay_solution_limits():
    x = np.linspace(0.5, 49.5, 50); D = aL * v + Dm; t = 720 * 86400
    assert np.allclose(third_type_decay(x, t, v, D, 1e-13), third_type_analytical(x, t, v, D), atol=5e-3)
    assert np.all(third_type_decay(x, t, v, D, 1e-7) <= third_type_analytical(x, t, v, D) + 1e-12)
