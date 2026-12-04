"""Mineral allocation, plagioclase solid solution and short coupled runs."""
import numpy as np
import rtm_1d_engine as E
from presets import DTS2B, BHVO1, G2, BA1B


def _wt(x):
    r = E.classify_rock_type(x); a = E.allocate_minerals(x, r["family"])["moles_per_100g"]
    return {k: v * E.MINERAL_DATA[k]["MW"] for k, v in a.items()}


def test_classification():
    assert E.classify_rock_type(DTS2B)["family"] == "ultramafic"
    assert E.classify_rock_type(BHVO1)["name"] == "Basalt"


def test_dunite_has_no_quartz_and_is_olivine_dominated():
    w = _wt(DTS2B)
    assert "Quartz" not in w
    assert (w["Forsterite"] + w["Fayalite"]) / sum(w.values()) > 0.9


def test_basalt_norm_close_to_published_cipw():
    w = _wt(BHVO1); tot = sum(w.values())
    plag = (w["Albite"] + w["Anorthite"]) / tot
    assert 0.40 < plag < 0.50
    assert w["Anorthite"] / (w["Anorthite"] + w["Albite"]) > 0.5


def test_plagioclase_phase_is_balanced_and_accepted_by_phreeqc():
    for x in (0.2, 0.56, 0.95):
        d = E.plagioclase_definition(x, E.DEFAULT_PHREEQC_DB)
        ph = E.PhreeqcCells(E.DEFAULT_PHREEQC_DB, [], [], 25.0, 0.0, 1e-8, defs=d["text"])
        assert ph is not None
    assert E.plagioclase_definition(0.56, E.DEFAULT_PHREEQC_DB)["rate_law_of"] == "labradorite"
    assert E.plagioclase_definition(0.21, E.DEFAULT_PHREEQC_DB)["rate_law_of"] == "oligoclase"


def _short(**kw):
    p = dict(xrf=DTS2B, column_length_m=50.0, n_cells=10, dt_days=30.0, injection_days=90.0,
             total_days=150.0, reservoir_temp_C=45.0, injection_pCO2_bar=10.0, grain_diameter_m=0.1,
             initial_porosity=0.04, darcy_velocity_m_s=3e-7, dispersivity_m=0.5)
    p.update(kw)
    return E.run_1d(E.SimulationParams1D(**p))["summary"]


def test_budgets_close_in_column_runs():
    for kw in ({}, {"splitting": "strang"}, {"limiter": "common"}, {"flow_control": "rate"},
               {"magnesite_kinetics": {"si_crit": 0.5, "seed_area_m2_per_kgw": 0.01}},
               {"mg_silicate_sinks": ["Chrysotile_s", "Brucite_s"]}):
        s = _short(**kw)
        assert s["C_balance_rel_residual_max"] < 1e-6, kw
        assert s["Mg_balance_rel_residual_max"] < 1e-6, kw
        assert 0.0 <= s["mineralised_fraction_of_supplied_C"] <= 1.0
        assert s["transport_negative_values_clipped"] == 0


def test_batch_mode_closes_budgets():
    from presets import OMAN_INJECTATE, OMAN_FORMATION
    s = E.run_1d(E.SimulationParams1D(
        xrf=BA1B, column_length_m=1.0, n_cells=1, dt_days=1.0, total_days=5.0, injection_days=0.0,
        reservoir_temp_C=35.0, darcy_velocity_m_s=0.0, dispersivity_m=0.0, molecular_diffusion_m2_s=0.0,
        initial_porosity=0.05, grain_diameter_m=5e-3, formation_water=OMAN_FORMATION,
        injectate_water=OMAN_INJECTATE, initial_pore_water="injectate", porosity_feedback=False))["summary"]
    assert s["C_balance_rel_residual_max"] < 1e-6
    assert abs(s["injectate_charge_adjustment"]) < 5e-3
