"""Coupled benchmarks (short versions of paper/verification)."""
import numpy as np


def test_engesgaard_kipp_against_phreeqc_transport():
    import v4_engesgaard_kipp as ek
    ref = ek.phreeqc(25)
    dt = ref["time"] / round(ref["time"] / (ek.L / 25 / (ek.Q / ek.PHI)))
    g = ek.georttm(25, dt)
    assert np.mean(np.abs(g["calcite"] - ref["calcite"])) / ek.CAL0 < 0.03
    assert np.mean(np.abs(g["Mg"] - ref["Mg"])) < 2e-5
    assert abs(g["dolomite"].max() - ref["dolomite"].max()) / ref["dolomite"].max() < 0.15


def test_first_order_decay_through_phreeqc():
    import v2_decay_splitting as v2
    from rtm_1d_transport import third_type_decay
    x, c, t, _ = v2.run(7.5, "strang")
    a = third_type_decay(x, t, v2.v, v2.aL * v2.v + v2.Dm, v2.MU)
    assert np.mean(np.abs(c - a)) < 0.02
