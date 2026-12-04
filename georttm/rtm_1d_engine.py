"""
GeoRTM 1D - Reactive Transport Engine (v1.2.0)
==============================================
One-dimensional advection-dispersion-reaction model for CO2-charged water
flowing through a mafic or ultramafic column.  Aqueous component totals are
transported by a mass-conservative explicit finite-volume operator
(rtm_1d_transport.py); the reaction step in every cell is solved by IPhreeqc
(Parkhurst and Appelo, 2013) with the LLNL thermodynamic database.

Sequential non-iterative operator splitting (optionally Strang splitting),
per time step:
  1. uniform Darcy flux: fixed rate, or fixed head with the harmonic-mean
     Kozeny-Carman permeability;
  2. advection-dispersion of the element totals (sub-stepped for stability);
  3. per-cell PHREEQC batch reaction: charge-balanced speciation, kinetic
     dissolution of primary silicates (Palandri and Kharaka, 2004, with a
     (1 - Omega) affinity term), equilibrium precipitation/dissolution of
     secondary phases, and optionally kinetic magnesite growth with a
     nucleation threshold (Saldi et al., 2012);
  4. porosity from the solid volume, and renormalisation of the aqueous
     concentrations to the new pore-water mass (solute moles conserved).

Every step records inflow and outflow of each element so that carbon and
magnesium budgets can be closed exactly (see run_1d()["mass_balance"]).

The changes relative to v1.0.0-1DRTM are listed in CHANGELOG.md.
"""

from __future__ import annotations

import os
import re
import time
import multiprocessing as mp
from dataclasses import dataclass, field
from typing import Any, Callable, Dict, List, Optional, Tuple

import numpy as np
import pandas as pd
from phreeqpy.iphreeqc.phreeqc_dll import IPhreeqc

from rtm_1d_transport import Grid1D, advect_disperse, darcy_flux_uniform, kozeny_carman_ratio
from mineralogy import (iron_speciation, volatile_budget, theoretical_rco2,
                        allocate_ultramafic_hydrous, MINERAL)

__version__ = "1.2.0"
MODEL_DIMENSIONALITY = "1D"
IS_REACTIVE_TRANSPORT_MODEL = True
TRANSPORT_SCHEME = ("Sequential non-iterative (default) or Strang operator splitting; explicit "
                    "finite-volume advection-dispersion, van Leer-limited TVD advection with "
                    "per-component limiter (one shared limiter per face optional; first-order upwind optional); "
                    "IPhreeqc reaction step")
_HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_PHREEQC_DB = os.path.join(_HERE, "llnl.dat")

R_GAS = 8.314       # J mol-1 K-1
RHO_W = 1000.0      # kg m-3
MW_CO2 = 44.01      # g mol-1
VERBOSE = False

ELEMENTS = ["C", "Ca", "Mg", "Fe", "Si", "Na", "K", "Al", "Cl", "Br"]   # Cl: charge-balance anion; Br: tracer

# ---------------------------------------------------------------------------
# Mineral data (PHREEQC/llnl.dat names)
#   MW  g/mol; Vm cm3/mol; rho g/cm3 derived as MW/Vm
#   cations: moles per formula unit used for budgets
# ---------------------------------------------------------------------------
MINERAL_DATA: Dict[str, Dict[str, float]] = {
    "Forsterite":  {"MW": 140.69, "Vm": 43.79,  "Mg": 2, "Si": 1},
    "Fayalite":    {"MW": 203.77, "Vm": 46.39,  "Fe": 2, "Si": 1},
    "Enstatite":   {"MW": 100.39, "Vm": 31.33,  "Mg": 1, "Si": 1},
    "Ferrosilite": {"MW": 131.93, "Vm": 32.95,  "Fe": 1, "Si": 1},
    "Diopside":    {"MW": 216.55, "Vm": 66.09,  "Ca": 1, "Mg": 1, "Si": 2},
    "Chrysotile":  {"MW": 277.11, "Vm": 108.5,  "Mg": 3, "Si": 2},
    "Brucite":     {"MW": 58.32,  "Vm": 24.63,  "Mg": 1},
    "Magnetite":   {"MW": 231.53, "Vm": 44.52,  "Fe": 3},
    "Anorthite":   {"MW": 278.21, "Vm": 100.79, "Ca": 1, "Al": 2, "Si": 2},
    "Albite":      {"MW": 262.22, "Vm": 100.07, "Na": 1, "Al": 1, "Si": 3},
    "K-feldspar":  {"MW": 278.33, "Vm": 108.72, "K": 1, "Al": 1, "Si": 3},
    "Quartz":      {"MW": 60.08,  "Vm": 22.69,  "Si": 1},
    # secondary phases
    "Calcite":     {"MW": 100.09, "Vm": 36.93,  "Ca": 1, "C": 1},
    "Magnesite":   {"MW": 84.31,  "Vm": 28.02,  "Mg": 1, "C": 1},
    "Dolomite":    {"MW": 184.40, "Vm": 64.34,  "Ca": 1, "Mg": 1, "C": 2},
    "Siderite":    {"MW": 115.86, "Vm": 29.38,  "Fe": 1, "C": 1},
    "Chalcedony":  {"MW": 60.08,  "Vm": 22.69,  "Si": 1},
    "SiO2(am)":    {"MW": 60.08,  "Vm": 27.36,  "Si": 1},
    "Kaolinite":   {"MW": 258.16, "Vm": 99.52,  "Al": 2, "Si": 2},
    # Ca-zeolite, llnl.dat formula Ca1.019Na.136K.006Al2.18Si6.82O18:7.33H2O; rho = 2.16 g/cm3
    "Stilbite":    {"MW": 714.6,  "Vm": 330.8,  "Ca": 1.019, "Na": 0.136, "K": 0.006, "Al": 2.18, "Si": 6.82},
    "Talc":        {"MW": 379.27, "Vm": 136.25, "Mg": 3, "Si": 4},
    "Sepiolite":   {"MW": 647.83, "Vm": 285.6,  "Mg": 4, "Si": 6},
}
for _k, _v in {"Chrysotile_s": "Chrysotile", "Brucite_s": "Brucite", "Talc_s": "Talc",
               "Sepiolite_s": "Sepiolite"}.items():
    MINERAL_DATA[_k] = dict(MINERAL_DATA[_v])

# Palandri and Kharaka (2004) rate parameters, 25 degC, mol m-2 s-1.
#   acid: (log k, Ea J/mol, n wrt a_H+); neutral: (log k, Ea);
#   base: (log k, Ea, n wrt a_H+, negative by convention).
KINETICS_PK: Dict[str, Dict[str, Optional[Tuple]]] = {
    "Forsterite": {"acid": (-6.85, 67200, 0.470), "neutral": (-10.64, 79000), "base": None},
    "Fayalite":   {"acid": (-4.80, 94400, 1.000), "neutral": (-12.80, 94400), "base": None},
    "Enstatite":  {"acid": (-9.02, 80000, 0.600), "neutral": (-12.72, 80000), "base": None},
    # no compiled rate: the enstatite (orthopyroxene) parameters are used
    "Ferrosilite": {"acid": (-9.02, 80000, 0.600), "neutral": (-12.72, 80000), "base": None},
    "Diopside":   {"acid": (-6.36, 96100, 0.710), "neutral": (-11.11, 40600), "base": None},
    "Chrysotile": {"acid": None, "neutral": (-12.00, 73500), "base": (-13.58, 73500, -0.230)},
    "Brucite":    {"acid": (-4.73, 59000, 0.500), "neutral": (-8.24, 42000), "base": None},
    "Magnetite":  {"acid": (-8.59, 18600, 0.279), "neutral": (-10.78, 18600), "base": None},
    "Anorthite":  {"acid": (-3.50, 16600, 1.411), "neutral": (-9.12, 17800), "base": None},
    "Albite":     {"acid": (-10.16, 65000, 0.457), "neutral": (-12.56, 69800), "base": (-15.60, 71000, -0.572)},
    "K-feldspar": {"acid": (-10.06, 51700, 0.500), "neutral": (-12.41, 38000), "base": (-21.20, 94100, -0.823)},
    "Quartz":     {"acid": None, "neutral": (-13.40, 90900), "base": None},
}
# Plagioclase of intermediate composition: one solid-solution phase per rock
# (ideal mixing of albite and anorthite), dissolving with the Palandri and
# Kharaka (2004, Table 13) parameters of the named plagioclase nearest in
# composition.  (upper An bound, name, acid, neutral)
PLAGIOCLASE_PK = [
    (0.10, "albite",      (-10.16, 65000, 0.457), (-12.56, 69800)),
    (0.30, "oligoclase",  (-9.67, 65000, 0.457),  (-11.84, 69800)),
    (0.50, "andesine",    (-8.88, 53500, 0.541),  (-11.47, 57400)),
    (0.70, "labradorite", (-7.87, 42100, 0.626),  (-10.91, 45200)),
    (0.90, "bytownite",   (-5.85, 29300, 1.018),  (-9.82, 31500)),
    (1.01, "anorthite",   (-3.50, 16600, 1.411),  (-9.12, 17800)),
]
# Magnesite dissolution (Palandri and Kharaka, 2004, Table 33): acid, neutral
MAGNESITE_DISS_PK = {"acid": (-6.38, 14400, 1.0), "neutral": (-9.34, 23500)}
# Magnesite growth (Saldi et al., 2012): r = k (Omega - 1)^2 per m2 of magnesite,
# k = A exp(-Ea/RT), A = 5.9e-5 mol cm-2 s-1 = 0.59 mol m-2 s-1, Ea = 80.2 kJ/mol.
# The surface-speciation term of Saldi et al. is set to 1 (upper bound).
MAGNESITE_GROWTH = {"A_mol_m2_s": 0.59, "Ea_J_mol": 80200.0, "order": 2.0}
PRIMARY_MINERALS = list(KINETICS_PK.keys())
INERT_DENSITY = {"Ilmenite": 4.72, "Chromite": 4.79, "Apatite": 3.19}   # g/cm3, non-reactive accessories
DEFAULT_SECONDARY = ["Calcite", "Magnesite", "Dolomite", "Siderite", "SiO2(am)", "Kaolinite", "Stilbite"]
# Optional Mg-silicate / hydroxide sinks (copies of the llnl.dat phases under
# separate names, so that a rock's primary serpentine or brucite, dissolving
# kinetically, is tracked separately from newly precipitated material)
MG_SILICATE_SINKS = {"Chrysotile_s": "Chrysotile", "Brucite_s": "Brucite", "Talc_s": "Talc",
                     "Sepiolite_s": "Sepiolite"}
CARBONATES = {"Calcite": 1.0, "Magnesite": 1.0, "Dolomite": 2.0, "Siderite": 1.0}
SI_REPORT = ["Forsterite", "Fayalite", "Diopside", "Calcite", "Magnesite", "Dolomite",
             "Siderite", "Chalcedony", "SiO2(am)", "Chrysotile", "Brucite", "Talc"]

# Map mineralogy.py allocation names -> kinetic phase names.  Phases not
# listed are carried as inert solid volume and reported.
ALLOC_TO_PHREEQC = {
    "Forsterite": "Forsterite", "Fayalite": "Fayalite", "Serpentine": "Chrysotile",
    "Brucite": "Brucite", "Diopside": "Diopside", "Enstatite": "Enstatite", "Ferrosilite": "Ferrosilite",
    "Anorthite": "Anorthite", "Albite": "Albite", "Orthoclase": "K-feldspar",
    "Quartz": "Quartz", "Magnetite": "Magnetite",
    "Calcite": "Calcite", "Magnesite": "Magnesite", "Dolomite": "Dolomite",
    "Siderite": "Siderite",
}


@dataclass
class SimulationParams1D:
    """Inputs for a GeoRTM 1D run.  Units are SI unless stated."""
    xrf: Dict[str, float]
    sample_name: str = "Sample_1"
    column_length_m: float = 50.0
    n_cells: int = 25
    injection_days: float = 730.5
    total_days: float = 1826.25
    dt_days: float = 30.0
    reservoir_temp_C: float = 45.0
    injection_pCO2_bar: float = 10.0
    # Reference average linear (pore-water) velocity v0 at phi0.  The legacy
    # name is kept for GUI compatibility; set velocity_is_darcy_flux=True to
    # interpret the value as a Darcy flux q0 instead.
    darcy_velocity_m_s: Optional[float] = None
    velocity_is_darcy_flux: bool = False
    dispersivity_m: Optional[float] = None
    molecular_diffusion_m2_s: float = 1.0e-9
    initial_porosity: Optional[float] = None
    grain_diameter_m: float = 1.0e-3           # geometric surface area basis
    reactive_area_factor: float = 1.0           # multiplier on geometric area
    secondary_phases: List[str] = field(default_factory=lambda: list(DEFAULT_SECONDARY))
    formation_water_log_pCO2: float = -3.5
    # Optional measured waters, e.g. {"pH": 11.02, "Ca": 3.61e-3, "Na": 5.49e-3, "C": 1.548e-4}
    # (mol/kgw).  They are made electroneutral by adjusting Cl (or Na if the
    # imbalance is anionic).  None -> computed as described in the paper.
    formation_water: Optional[Dict[str, float]] = None
    injectate_water: Optional[Dict[str, float]] = None
    initial_pore_water: str = "formation"       # 'formation' or 'injectate' (batch tests)
    pe: float = 0.0
    modal_mineralogy_wt: Optional[Dict[str, float]] = None   # bypasses the norm
    porosity_feedback: bool = True
    transport_scheme: str = "tvd"            # 'tvd' (default) or 'upwind'
    limiter: str = "component"               # "component" (default) or "common" (one psi per face)
    splitting: str = "sequential"            # 'sequential' (T then R) or 'strang' (T/2 R T/2)
    flow_control: str = "pressure"           # 'pressure': fixed head, q from k_eff; 'rate': fixed q
    plagioclase: str = "solid_solution"      # 'solid_solution' or 'endmembers' (albite + anorthite)
    mg_silicate_sinks: List[str] = field(default_factory=list)   # e.g. ["Chrysotile_s", "Brucite_s"]
    # Kinetic magnesite: None (magnesite at equilibrium if in secondary_phases) or a
    # dict {"si_crit": 0.5, "seed_area_m2_per_kgw": 0.01, "crystal_d_m": 1e-5,
    #       "rate_factor": 1.0}.  Magnesite is then removed from the equilibrium set.
    magnesite_kinetics: Optional[Dict[str, float]] = None
    rate_factors: Dict[str, float] = field(default_factory=dict)  # multiplies a mineral's rate
    # Hooks used by verification problems: extra RATES text, extra KINETICS
    # lines for every cell, and initial equilibrium-phase amounts (mol per kg
    # pore water) that override the rock-derived inventory.
    user_rates: str = ""
    user_kinetics: str = ""
    eq_initial_mol_per_kgw: Optional[Dict[str, float]] = None
    n_workers: int = 1                       # processes for the reaction step
    fixed_porosity: bool = False             # keep porosity (and pore-water mass) constant
    kinetics_tol: float = 1e-8
    db_path: str = DEFAULT_PHREEQC_DB
    output_dir: str = ""


# ===========================================================================
# Rock classification
# ===========================================================================
def classify_rock_type(xrf: dict) -> dict:
    """Total-alkali-silica (TAS) classification on the volatile-free composition
    (Le Bas et al., 1986), with an ultramafic class for SiO2 < 45 wt% and
    MgO > 18 wt% and a picrite class for MgO > 12 wt% and Na2O + K2O < 3 wt%
    (Le Maitre, 2002).  Volcanic names are used; plutonic equivalents apply.
    The class only selects default physical parameters and, for ultramafic and
    picritic rocks, the hydration-constrained mineral allocation."""
    keys = ["SiO2", "TiO2", "Al2O3", "Fe2O3", "FeO", "MnO", "MgO", "CaO", "Na2O", "K2O", "P2O5",
            "Cr2O3", "NiO"]
    tot = sum(max(0.0, float(xrf.get(k, 0.0) or 0.0)) for k in keys)
    f = 100.0 / tot if tot > 0 else 1.0
    SiO2 = float(xrf.get("SiO2", 0.0)) * f
    MgO = float(xrf.get("MgO", 0.0)) * f
    TA = (float(xrf.get("Na2O", 0.0)) + float(xrf.get("K2O", 0.0))) * f
    fe = iron_speciation(xrf)
    mg = float(xrf.get("MgO", 0.0)) / 40.30
    Mg_number = 100.0 * mg / (mg + fe["Fe_total"]) if (mg + fe["Fe_total"]) > 0 else 0.0
    if SiO2 < 45.0 and MgO > 18.0:
        name, family = "Ultramafic", "ultramafic"
    elif MgO > 12.0 and TA < 3.0 and SiO2 < 52.0:
        name, family = "Picrite", "ultramafic"
    elif SiO2 < 45.0:
        name, family = "Basanite/Foidite", "mafic_alkaline"
    elif SiO2 < 52.0:
        name, family = ("Basalt" if TA < 5.0 else "Trachybasalt"), ("mafic" if TA < 5.0 else "mafic_alkaline")
    elif SiO2 < 57.0:
        name, family = ("Basaltic andesite" if TA < 5.9 else "Basaltic trachyandesite"), "intermediate"
    elif SiO2 < 63.0:
        name, family = ("Andesite" if TA < 7.0 else "Trachyandesite"), "intermediate"
    elif SiO2 < 69.0 and TA < 8.0:
        name, family = "Dacite", "felsic"
    elif TA > 10.0 and SiO2 < 69.0:
        name, family = "Trachyte", "intermediate_alkaline"
    else:
        name, family = "Rhyolite", "felsic"
    return {"name": name, "family": family, "SiO2": SiO2, "total_alkali": TA,
            "Mg_number": Mg_number, "MgO": MgO}


# Default physical parameters by rock family.  These are scenario defaults,
# not site data; every one can be overridden in SimulationParams1D.
ROCK_PARAMS = {
    "ultramafic": {"porosity_initial": 0.04, "velocity_m_s": 3.0e-7, "alpha_L_m": 0.5},
    "mafic": {"porosity_initial": 0.10, "velocity_m_s": 1.0e-6, "alpha_L_m": 1.0},
    "mafic_alkaline": {"porosity_initial": 0.10, "velocity_m_s": 8.0e-7, "alpha_L_m": 1.0},
    "intermediate": {"porosity_initial": 0.07, "velocity_m_s": 3.0e-7, "alpha_L_m": 0.7},
    "intermediate_alkaline": {"porosity_initial": 0.06, "velocity_m_s": 2.0e-7, "alpha_L_m": 0.6},
    "felsic": {"porosity_initial": 0.04, "velocity_m_s": 1.0e-7, "alpha_L_m": 0.5},
}


def get_rock_params(rock_type_name: str) -> dict:
    lookup = {"Ultramafic": "ultramafic", "Picrite": "ultramafic", "Basanite/Foidite": "mafic_alkaline",
              "Basalt": "mafic", "Trachybasalt": "mafic_alkaline", "Basaltic andesite": "intermediate",
              "Basaltic trachyandesite": "intermediate", "Andesite": "intermediate",
              "Trachyandesite": "intermediate_alkaline", "Dacite": "felsic", "Trachyte": "intermediate_alkaline",
              "Rhyolite": "felsic"}
    return ROCK_PARAMS[lookup.get(rock_type_name, "mafic")]


def compute_rco2_summary(xrf: dict) -> dict:
    """Theoretical carbonation capacity (Mg + Ca + Fe(II)), kg CO2 per tonne."""
    rco2 = theoretical_rco2(xrf, exclude_preexisting=True)
    vol = volatile_budget(xrf)
    fe = iron_speciation(xrf)
    return {"RCO2_kg_per_t": rco2["RCO2_kg_per_t"], "Mg_mol_per_kg": rco2["Mg_mol_per_kg"],
            "Ca_mol_per_kg": rco2["Ca_mol_per_kg"], "Fe2_mol_per_kg": rco2["Fe2_mol_per_kg"],
            "iron_source": fe["source"], "volatile_source": vol["source"],
            "has_water": vol["has_water"]}


# ===========================================================================
# Mineral allocation
# ===========================================================================
def cipw_moles_per_100g(xrf: dict) -> Dict[str, float]:
    """Simplified anhydrous norm for non-ultramafic rocks (mol per 100 g)."""
    mw = {"SiO2": 60.08, "Al2O3": 101.96, "MgO": 40.30, "CaO": 56.08,
          "Na2O": 61.98, "K2O": 94.20, "TiO2": 79.87}
    p = {k: max(0.0, float(xrf.get(k, 0.0))) / v for k, v in mw.items()}
    fe = iron_speciation(xrf)
    Si, Al = p["SiO2"], 2 * p["Al2O3"]
    Mg, Ca, Na, K = p["MgO"], p["CaO"], 2 * p["Na2O"], 2 * p["K2O"]
    Fe2, Fe3 = fe["Fe2"], fe["Fe3"]
    out: Dict[str, float] = {}
    n = min(K, Al); out["Orthoclase"] = n; Al -= n; Si -= 3 * n
    n = min(Na, Al); out["Albite"] = n; Al -= n; Si -= 3 * n
    n = min(Ca, Al / 2); out["Anorthite"] = n; Ca -= n; Al -= 2 * n; Si -= 2 * n
    n = min(Ca, Mg); out["Diopside"] = n; Ca -= n; Mg -= n; Si -= 2 * n
    n = min(p["TiO2"], Fe2); out["Ilmenite"] = n; Fe2 -= n          # inert accessory
    n = min(Fe3 / 2, Fe2); out["Magnetite"] = n; Fe2 -= n
    out["Enstatite"] = Mg; Si -= Mg
    out["Fayalite"] = Fe2 / 2.0; Si -= Fe2 / 2.0                    # remaining Fe(II)
    if Si < 0:   # silica-undersaturated: convert enstatite to forsterite
        conv = min(out["Enstatite"], -2 * Si)
        out["Enstatite"] -= conv
        out["Forsterite"] = conv / 2.0
        Si += conv / 2.0
    if Si > 0 and out.get("Fayalite", 0.0) > 0:   # silica-saturated: Fe(II) as ferrosilite
        k = min(Si, out["Fayalite"])
        out["Fayalite"] -= k
        out["Ferrosilite"] = 2.0 * k
        Si -= k
    out["Quartz"] = max(Si, 0.0)
    return {k: v for k, v in out.items() if v > 1e-12}


def allocate_minerals(xrf: dict, rock_family: str,
                      modal_wt: Optional[Dict[str, float]] = None) -> Dict[str, Any]:
    """Return mol per 100 g of kinetic/initial phases (PHREEQC names) plus notes."""
    notes: List[str] = []
    if modal_wt:
        tot = sum(modal_wt.values())
        mol = {m: (w / tot * 100.0) / MINERAL_DATA[m]["MW"] for m, w in modal_wt.items()}
        return {"moles_per_100g": mol, "provenance": "measured modal mineralogy",
                "inert": {}, "notes": notes, "raw": None}
    if rock_family == "ultramafic":
        res = allocate_ultramafic_hydrous(xrf)
        raw = res["moles"]
        notes += res.get("warnings", [])
        provenance = res["provenance"]
    else:
        raw = cipw_moles_per_100g(xrf)
        provenance = "simplified anhydrous CIPW-type norm"
    mol, inert = {}, {}
    for name, n in raw.items():
        ph = ALLOC_TO_PHREEQC.get(name)
        if ph:
            mol[ph] = mol.get(ph, 0.0) + n
        elif n > 1e-12:
            inert[name] = n
    return {"moles_per_100g": mol, "provenance": provenance, "inert": inert,
            "notes": notes, "raw": raw}


def _llnl_phase(db_path: str, name: str) -> Dict[str, Any]:
    """Read a PHASES entry (reaction, log_k, -analytic) from llnl.dat."""
    lines = open(db_path, encoding="latin-1").read().splitlines()
    for k, ln in enumerate(lines):
        if ln.strip() == name and k + 1 < len(lines) and "=" in lines[k + 1]:
            out = {"rxn": lines[k + 1].strip(), "log_k": None, "analytic": None}
            for ln2 in lines[k + 2:k + 10]:
                t = ln2.split("#")[0].split()
                if not t:
                    continue
                if t[0] == "log_k":
                    out["log_k"] = float(t[1])
                elif t[0] == "-analytic":
                    out["analytic"] = [float(v) for v in t[1:6]]
                elif not t[0].startswith("-") and t[0] != "log_k":
                    break
            return out
    raise KeyError(f"phase {name} not found in {db_path}")


def plagioclase_definition(x_an: float, db_path: str) -> Dict[str, Any]:
    """PHASES text, stoichiometry and rate law for plagioclase An(100 x).
    log K = x log K_An + (1 - x) log K_Ab + x log x + (1 - x) log(1 - x)
    (ideal molecular mixing); the analytic expressions are combined in the
    same way, the mixing term entering the constant coefficient."""
    # x is rounded to a multiple of 1/64 so that every stoichiometric coefficient
    # is exact in binary floating point (PHREEQC checks the balance strictly)
    x = min(max(round(float(x_an) * 64.0) / 64.0, 1.0 / 64.0), 63.0 / 64.0)
    ab, an = _llnl_phase(db_path, "Albite"), _llnl_phase(db_path, "Anorthite")
    mix = x * np.log10(x) + (1 - x) * np.log10(1 - x)
    logk = x * an["log_k"] + (1 - x) * ab["log_k"] + mix
    anl = [x * a + (1 - x) * b for a, b in zip(an["analytic"], ab["analytic"])]
    anl[0] += mix
    f = lambda v: f"{v:.6f}".rstrip("0").rstrip(".")
    formula = f"Ca{f(x)}Na{f(1 - x)}Al{f(1 + x)}Si{f(3 - x)}O8"
    rxn = (f"{formula} + {f(4 + 4 * x)} H+ = {f(x)} Ca+2 + {f(1 - x)} Na+ + {f(1 + x)} Al+3 "
           f"+ {f(3 - x)} SiO2 + {f(2 + 2 * x)} H2O")
    text = ("PHASES\nPlagioclase\n    " + rxn + f"\n    log_k {logk:.6f}\n    -analytic "
            + " ".join(f"{v:.6e}" for v in anl) + "\nEND")
    for ub, name, acid, neut in PLAGIOCLASE_PK:
        if x < ub:
            break
    data = {"MW": x * 278.21 + (1 - x) * 262.22, "Vm": x * 100.79 + (1 - x) * 100.07,
            "Ca": x, "Na": 1 - x, "Al": 1 + x, "Si": 3 - x}
    kin = {"acid": acid, "neutral": neut, "base": None}
    return {"x_An": x, "text": text, "data": data, "kinetics": kin, "rate_law_of": name,
            "log_k_25C": logk}


def sink_phases_text(db_path: str, sinks: List[str]) -> str:
    """PHASES copies of llnl.dat Mg-silicates/hydroxides under new names."""
    if not sinks:
        return ""
    L = ["PHASES"]
    for nm in sinks:
        ph = _llnl_phase(db_path, MG_SILICATE_SINKS[nm])
        L += [nm, "    " + ph["rxn"], f"    log_k {ph['log_k']}"]
        if ph["analytic"]:
            L.append("    -analytic " + " ".join(f"{v:.6e}" for v in ph["analytic"]))
    L.append("END")
    return "\n".join(L)


def geometric_ssa_m2_per_g(mineral: str, d_m: float) -> float:
    rho = MINERAL_DATA[mineral]["MW"] / MINERAL_DATA[mineral]["Vm"] * 1000.0  # kg/m3
    return 6.0 / (rho * d_m) / 1000.0


# ===========================================================================
# PHREEQC input builders
# ===========================================================================
def _pk_terms(p: Dict[str, Optional[Tuple]]) -> List[str]:
    terms = []
    if p.get("acid"):
        lk, ea, n = p["acid"]
        terms.append(f"10^({lk})*EXP(-{ea}/{R_GAS}*dT)*ACT(\"H+\")^({n})")
    if p.get("neutral"):
        lk, ea = p["neutral"]
        terms.append(f"10^({lk})*EXP(-{ea}/{R_GAS}*dT)")
    if p.get("base"):
        lk, ea, n = p["base"]
        terms.append(f"10^({lk})*EXP(-{ea}/{R_GAS}*dT)*ACT(\"H+\")^({n})")
    return terms


def build_rates_block(minerals: List[str], kinetics: Optional[Dict[str, Dict]] = None,
                      rate_factors: Optional[Dict[str, float]] = None,
                      magnesite_kinetic: bool = False) -> str:
    """RATES with Palandri-Kharaka mechanisms and a (1 - Omega) affinity term.
    PARM(1) = initial reactive surface area (m2); area scales as (M/M0)^(2/3).
    Dissolution only: the rate is zero at or above saturation.

    Kinetic magnesite (if requested): growth r = k_g (Omega - 1)^2 on the
    magnesite area, k_g = A exp(-Ea/RT) (Saldi et al., 2012), only once
    SI > SI_crit (nucleation threshold) unless magnesite is already present;
    area = seed area (m2 per kg water) * water + specific area (m2/mol) * M.
    Dissolution of magnesite when Omega < 1 follows Palandri and Kharaka.
    PARM(1) seed area per kgw, PARM(2) specific area m2/mol, PARM(3) SI_crit,
    PARM(4) rate factor."""
    kinetics = kinetics or KINETICS_PK
    rate_factors = rate_factors or {}
    L = ["RATES"]
    for m in minerals:
        terms = _pk_terms(kinetics[m])
        fac = float(rate_factors.get(m, 1.0))
        L += [m, "-start",
              "10 moles = 0",
              "20 IF (M <= 0) THEN GOTO 200",
              f"30 om = SR(\"{m}\")",
              "40 IF (om >= 1) THEN GOTO 200",
              "50 dT = 1/TK - 1/298.15",
              f"60 kk = {fac:.6e} * ({' + '.join(terms)})",
              "70 area = PARM(1) * (M/M0)^0.6667",
              "80 moles = area * kk * (1 - om) * TIME",
              "90 IF (moles > M) THEN moles = M",
              "200 SAVE moles",
              "-end"]
    if magnesite_kinetic:
        g = MAGNESITE_GROWTH
        dterms = _pk_terms(MAGNESITE_DISS_PK)
        L += ["Magnesite", "-start",
              "10 moles = 0",
              "20 om = SR(\"Magnesite\")",
              "30 dT = 1/TK - 1/298.15",
              "40 area = PARM(1) * TOT(\"water\") + PARM(2) * M",
              "50 IF (om >= 1) THEN GOTO 100",
              "60 IF (M <= 0) THEN GOTO 200",
              f"70 kd = {' + '.join(dterms)}",
              "80 moles = PARM(2) * M * kd * (1 - om) * TIME",
              "90 IF (moles > M) THEN moles = M",
              "95 GOTO 200",
              "100 IF (M <= 0) AND (SI(\"Magnesite\") < PARM(3)) THEN GOTO 200",
              f"120 kg = PARM(4) * {g['A_mol_m2_s']} * EXP(-{g['Ea_J_mol']}/({R_GAS}*TK))",
              f"130 moles = -area * kg * (om - 1)^{g['order']} * TIME",
              "200 SAVE moles",
              "-end"]
    L.append("END")
    return "\n".join(L)


def _punch_block(kin: List[str], eqp: List[str], si_list: List[str]) -> Tuple[str, List[str]]:
    heads = ["pH", "water", "alk"] + [f"t_{e}" for e in ELEMENTS] \
        + [f"k_{m}" for m in kin] + [f"e_{m}" for m in eqp] + [f"si_{m}" for m in si_list]
    exprs = ["-LA(\"H+\")", "TOT(\"water\")", "ALK"] + [f"TOT(\"{e}\")" for e in ELEMENTS] \
        + [f"KIN(\"{m}\")" for m in kin] + [f"EQUI(\"{m}\")" for m in eqp] \
        + [f"SI(\"{m}\")" for m in si_list]
    lines = ["SELECTED_OUTPUT 1", " -reset false", " -state true", " -solution true",
             "USER_PUNCH 1", " -headings " + " ".join(heads)]
    # PHREEQC BASIC lines must stay short; punch in chunks
    for j in range(0, len(exprs), 6):
        lines.append(f" {10 + j} PUNCH " + ", ".join(exprs[j:j + 6]))
    return "\n".join(lines), heads


class PhreeqcCells:
    """Thin wrapper that solves the reaction step for all cells in one call."""

    def __init__(self, db_path: str, kin: List[str], eqp: List[str], temp_C: float,
                 pe: float, tol: float, defs: str = "", user_kinetics: str = "",
                 kin_extra: Optional[List[str]] = None):
        self.iph = IPhreeqc()
        self.iph.load_database(db_path)
        self.kin, self.eqp, self.T, self.pe, self.tol = kin, eqp, temp_C, pe, tol
        self.kin_extra = list(kin_extra or [])          # kinetic secondary phases
        self.user_kinetics = user_kinetics
        self.si_list = [m for m in SI_REPORT]
        self.defs = defs
        if defs:
            self.iph.run_string(defs)
        self.punch, self.heads = _punch_block(kin + self.kin_extra, eqp, self.si_list)
        self.timing = {"build_s": 0.0, "phreeqc_s": 0.0, "parse_s": 0.0, "retries": 0}

    def _cell_block(self, n: int, pH: float, conc: Dict[str, float], water: float,
                    kin_m: Dict[str, float], kin_m0: Dict[str, float], area0: Dict[str, float],
                    eq_amt: Dict[str, float], dt_s: float, step_divide: int = 1) -> str:
        L = [f"SOLUTION {n}", f" temp {self.T:.3f}", f" pH {pH:.5f} charge", f" pe {self.pe}",
             " units mol/kgw", f" water {water:.10e}"]
        for e in ELEMENTS:
            # totals below 1e-13 mol/kgw are numerically zero for the speciation
            # solver; omitting them (< 1e-11 mol per cell) is recorded by the budgets
            if conc[e] >= 1e-13:
                L.append(f" {e} {conc[e]:.12e}")
        if dt_s > 0 and (self.kin or self.kin_extra or self.user_kinetics):
            L.append(f"KINETICS {n}")
            for m in self.kin:
                L += [f"{m}", f" -m0 {max(kin_m0[m], 1e-30):.12e}", f" -m {max(kin_m[m], 0.0):.12e}",
                      f" -parms {area0[m]:.10e}", f" -tol {self.tol:.1e}"]
            for m in self.kin_extra:
                parms = area0[m] if isinstance(area0[m], (list, tuple)) else [area0[m]]
                L += [f"{m}", f" -m0 {max(kin_m0[m], 1e-30):.12e}", f" -m {max(kin_m[m], 0.0):.12e}",
                      " -parms " + " ".join(f"{p:.10e}" for p in parms), f" -tol {self.tol:.1e}"]
            if self.user_kinetics:
                L.append(self.user_kinetics)
            L += [f" -steps {dt_s:.6e} in 1", f" -step_divide {step_divide}", " -runge_kutta 6"]
        L.append(f"EQUILIBRIUM_PHASES {n}")
        for m in self.eqp:
            L.append(f" {m} 0.0 {max(eq_amt[m], 0.0):.12e}")
        L.append("END")
        return "\n".join(L)

    def _parse(self, out) -> List[Dict[str, float]]:
        head = [str(h) for h in out[0]]
        i_state = head.index("state")
        rows = []
        for r in out[1:]:
            if str(r[i_state]).strip() == "react":
                rows.append({h: r[head.index(h)] for h in self.heads})
        return rows

    def react(self, cells: List[dict], dt_s: float) -> List[Dict[str, float]]:
        t0 = time.perf_counter()
        text = "\n".join([self.punch] + [self._cell_block(i + 1, **c, dt_s=dt_s)
                                         for i, c in enumerate(cells)])
        t1 = time.perf_counter()
        self.timing["build_s"] += t1 - t0
        try:
            self.iph.run_string(text)
            t2 = time.perf_counter()
            self.timing["phreeqc_s"] += t2 - t1
            rows = self._parse(self.iph.get_selected_output_array())
            self.timing["parse_s"] += time.perf_counter() - t2
            if len(rows) == len(cells):
                return rows
            raise RuntimeError(f"expected {len(cells)} reaction rows, got {len(rows)}")
        except Exception as first_err:
            # Retry cell by cell with a finer kinetic subdivision; never skip.
            self.timing["phreeqc_s"] += time.perf_counter() - t1
            self.timing["retries"] += 1
            t_retry = time.perf_counter()
            rows = []
            for i, c in enumerate(cells):
                ok = False
                kn = "KNOBS\n -iterations 2000\n -diagonal_scale true\n"
                # retries: finer kinetic sub-division, scaled Newton iterations, CVODE,
                # and a neutral starting estimate for the charge-balance pH
                tries = [(10, "", False, None), (100, kn, False, None), (1, kn, True, None),
                         (1, kn, False, 7.0), (100, kn, False, 7.0), (1, kn, True, 9.0)]
                for sd, knobs, cv, pH_guess in tries:
                    try:
                        cc = dict(c) if pH_guess is None else dict(c, pH=pH_guess)
                        blk = self._cell_block(i + 1, **cc, dt_s=dt_s, step_divide=sd)
                        if cv:
                            blk = blk.replace(" -runge_kutta 6", " -cvode true")
                        self.iph.run_string(knobs + self.punch + "\n" + blk)
                        rr = self._parse(self.iph.get_selected_output_array())
                        if len(rr) == 1:
                            rows.append(rr[0]); ok = True
                            break
                    except Exception:
                        continue
                # restore default solver settings for subsequent calls
                self.iph.run_string("KNOBS\n -iterations 100\n -diagonal_scale false\nEND")
                if not ok:
                    raise RuntimeError(f"PHREEQC failed in cell {i + 1}: {first_err}; "
                                       f"{self.iph.get_error_string()[:500]}")
            self.timing["phreeqc_s"] += time.perf_counter() - t_retry
            return rows

    def define_water(self, spec: Dict[str, float]) -> Dict[str, float]:
        """Speciate a measured water at its measured pH, made electroneutral by
        adjusting Cl (cationic excess) or Na (anionic excess)."""
        last_err = None
        for bal in ("Cl", "Na"):
            L = [self.punch, "SOLUTION 1", f" temp {self.T:.3f}", f" pH {spec['pH']}", f" pe {self.pe}",
                 " units mol/kgw", " water 1.0"]
            for e in ELEMENTS:
                v = float(spec.get(e, 0.0))
                if e == bal:
                    L.append(f" {e} {max(v, 1e-6):.12e} charge")
                elif v > 0:
                    L.append(f" {e} {v:.12e}")
            L.append("END")
            try:
                self.iph.run_string("\n".join(L))
                out = self.iph.get_selected_output_array()
                head = [str(h) for h in out[0]]
                r = dict(zip(head, out[-1]))
                res = {"pH": float(r["pH"]), "alk": float(r["alk"]), "water": float(r["water"]),
                       **{e: float(r[f"t_{e}"]) for e in ELEMENTS}, "charge_balanced_on": bal}
                res["charge_adjustment_mol_kgw"] = res[bal] - float(spec.get(bal, 0.0))
                if res[bal] >= float(spec.get(bal, 0.0)) * 0.999 or bal == "Na":
                    return res
            except Exception as err:   # negative balancing amount -> try the other ion
                last_err = err
        raise RuntimeError(f"could not make water electroneutral: {last_err}")

    def equilibrate_water(self, log_pCO2: Optional[float], base: Optional[Dict[str, float]] = None,
                          extra_eq: Optional[Dict[str, Tuple[float, float]]] = None,
                          pH_guess: float = 7.0) -> Dict[str, float]:
        """Speciate a water (optionally at fixed pCO2 and with extra phases)."""
        L = [self.punch, "SOLUTION 1", f" temp {self.T:.3f}", f" pH {pH_guess} charge",
             f" pe {self.pe}", " units mol/kgw", " water 1.0"]
        for e, v in (base or {}).items():
            L.append(f" {e} {v:.12e}")
        L.append("EQUILIBRIUM_PHASES 1")
        if log_pCO2 is not None:
            L.append(f" CO2(g) {log_pCO2:.4f} 100")
        for m, (si, amt) in (extra_eq or {}).items():
            L.append(f" {m} {si} {amt:.6e}")
        L.append("END")
        self.iph.run_string("\n".join(L))
        rows = self._parse(self.iph.get_selected_output_array())
        r = rows[-1]
        w = float(r["water"])
        return {"pH": float(r["pH"]), "alk": float(r["alk"]),
                **{e: float(r[f"t_{e}"]) for e in ELEMENTS}, "water": w}


# ---------------------------------------------------------------------------
# Parallel reaction step: cells are independent, so contiguous blocks of cells
# are solved by worker processes, each holding its own IPhreeqc instance.
# ---------------------------------------------------------------------------
_WORKER: Dict[str, Any] = {}


def _worker_init(args):
    _WORKER["ph"] = PhreeqcCells(*args[:6], defs=args[6], user_kinetics=args[7], kin_extra=args[8])


def _worker_react(job):
    cells, dt_s = job
    ph = _WORKER["ph"]
    rows = ph.react(cells, dt_s)
    return rows, dict(ph.timing)


class ParallelReactor:
    def __init__(self, n_workers: int, init_args: tuple):
        ctx = mp.get_context("spawn")
        self.n = n_workers
        self.pool = ctx.Pool(n_workers, initializer=_worker_init, initargs=(init_args,))
        self.timing = {"build_s": 0.0, "phreeqc_s": 0.0, "parse_s": 0.0, "retries": 0}

    def react(self, cells, dt_s):
        k = int(np.ceil(len(cells) / self.n))
        chunks = [cells[i:i + k] for i in range(0, len(cells), k)]
        res = self.pool.map(_worker_react, [(c, dt_s) for c in chunks])
        rows = []
        for r, _ in res:
            rows.extend(r)
        return rows

    def close(self):
        self.pool.close()
        self.pool.join()


# ===========================================================================
# Main driver
# ===========================================================================

def intrinsic_cation_release_rate(result: Dict[str, Any]) -> float:
    """Far-from-equilibrium release rate of Mg + Ca + Fe (mol per kg water per s)
    in a cell of fresh rock flushed with injectate: the Palandri-Kharaka rate laws
    of all kinetic primary minerals at the injectate pH (a_H+ = 10^-pH) and the
    reservoir temperature, with the initial reactive areas and rate factors and
    without the affinity term.  It depends on inputs only, so it can be compared
    between runs; the Damkohler number is Da = r* t_c / DIC_inj, with t_c the
    residence time L/v0 or the simulated period, whichever is shorter."""
    s = result["summary"]; p = result["params"]
    T = s["temperature_C"] + 273.15
    dT = 1.0 / T - 1.0 / 298.15
    aH = 10.0 ** (-result["injectate"]["pH"])
    w0 = result["porosity_2d"][0, 0] * result["grid"].cell_volume_m3 * RHO_W   # kg water per cell
    kin = dict(KINETICS_PK)
    if s.get("plagioclase_x_An") is not None:
        kin["Plagioclase"] = plagioclase_definition(s["plagioclase_x_An"], DEFAULT_PHREEQC_DB)["kinetics"]
    tot = 0.0
    for m in result["kinetic_minerals"]:
        if m not in kin or m not in result["reactive_area0_m2"]:
            continue
        k = 0.0
        for mech in ("acid", "neutral", "base"):
            par = kin[m].get(mech)
            if not par:
                continue
            k += 10.0 ** par[0] * np.exp(-par[1] / R_GAS * dT) * (aH ** par[2] if len(par) > 2 else 1.0)
        nu = sum(MINERAL_DATA[m].get(e, 0.0) for e in ("Mg", "Ca", "Fe"))
        tot += (p.rate_factors or {}).get(m, 1.0) * result["reactive_area0_m2"][m] * k * nu
    return tot / w0

def run_1d(params: SimulationParams1D,
           progress_callback: Optional[Callable[[float, str], None]] = None,
           cancel_flag: Optional[Callable[[], bool]] = None) -> Dict[str, Any]:
    t_start = time.time()
    rock = classify_rock_type(params.xrf)
    family = rock["family"]
    defaults = get_rock_params(rock["name"])

    phi0 = params.initial_porosity if params.initial_porosity is not None else defaults["porosity_initial"]
    vel = params.darcy_velocity_m_s if params.darcy_velocity_m_s is not None else defaults["velocity_m_s"]
    q0 = vel if params.velocity_is_darcy_flux else vel * phi0
    alpha_L = params.dispersivity_m if params.dispersivity_m is not None else defaults["alpha_L_m"]
    rco2 = compute_rco2_summary(params.xrf)

    grid = Grid1D(n_cells=params.n_cells, length_m=params.column_length_m)
    N, dx, Vc, A = grid.n_cells, grid.dx, grid.cell_volume_m3, grid.cross_section_m2
    dt_s = params.dt_days * 86400.0
    n_steps = max(1, int(round(params.total_days / params.dt_days)))

    # ---- mineral inventory: solids fill (1 - phi0) of each cell ----
    alloc = allocate_minerals(params.xrf, family, params.modal_mineralogy_wt)
    mol100 = dict(alloc["moles_per_100g"])
    db = params.db_path if os.path.exists(params.db_path) else DEFAULT_PHREEQC_DB
    if not os.path.exists(db):
        raise FileNotFoundError(f"PHREEQC database not found: {params.db_path}")
    kinetics = dict(KINETICS_PK)
    defs: List[str] = []
    plag = None
    n_an, n_ab = mol100.get("Anorthite", 0.0), mol100.get("Albite", 0.0)
    if params.plagioclase == "solid_solution" and n_an + n_ab > 0 and n_an > 0 and n_ab > 0:
        plag = plagioclase_definition(n_an / (n_an + n_ab), db)
        MINERAL_DATA["Plagioclase"] = plag["data"]
        kinetics["Plagioclase"] = plag["kinetics"]
        mol100.pop("Anorthite"); mol100.pop("Albite")
        mol100["Plagioclase"] = n_an + n_ab
        defs.append(plag["text"])
    inert_vol_100 = 0.0
    for name, n in alloc["inert"].items():
        mw = MINERAL.get(name, {}).get("MW", 100.0)
        inert_vol_100 += n * mw / INERT_DENSITY.get(name, 3.0)   # g/cm3
    vol_100 = sum(n * MINERAL_DATA[m]["Vm"] for m, n in mol100.items()) + inert_vol_100  # cm3/100 g
    mass_100 = sum(n * MINERAL_DATA[m]["MW"] for m, n in mol100.items()) + \
        sum(n * MINERAL.get(k, {}).get("MW", 100.0) for k, n in alloc["inert"].items())
    scale = (1.0 - phi0) * Vc * 1e6 / vol_100          # (100 g units) per cell
    grain_density = mass_100 / vol_100 * 1000.0         # kg/m3
    rock_mass_cell = mass_100 * scale / 1000.0          # kg
    inert_vol_cell = inert_vol_100 * scale * 1e-6       # m3

    kin = [m for m in PRIMARY_MINERALS + (["Plagioclase"] if plag else []) if mol100.get(m, 0.0) > 0]
    eqp = [m for m in params.secondary_phases if m in MINERAL_DATA]
    for m in params.mg_silicate_sinks:
        if m not in eqp:
            eqp.append(m)
    kin_extra: List[str] = []
    mk = params.magnesite_kinetics
    if mk is not None:
        eqp = [m for m in eqp if m != "Magnesite"]
        kin_extra = ["Magnesite"]
    if params.mg_silicate_sinks:
        defs.append(sink_phases_text(db, params.mg_silicate_sinks))
    defs.append(build_rates_block(kin, kinetics, params.rate_factors, magnesite_kinetic=bool(kin_extra)))
    if params.user_rates:
        defs.append(params.user_rates)
    init_secondary = {m: mol100.get(m, 0.0) * scale for m in eqp}
    if params.eq_initial_mol_per_kgw:
        w0 = phi0 * Vc * RHO_W
        for m, v in params.eq_initial_mol_per_kgw.items():
            init_secondary[m] = v * w0
    M0 = {m: mol100[m] * scale for m in kin}
    area0 = {m: geometric_ssa_m2_per_g(m, params.grain_diameter_m) * params.reactive_area_factor
             * M0[m] * MINERAL_DATA[m]["MW"] for m in kin}
    if kin_extra:
        rho_mgs = MINERAL_DATA["Magnesite"]["MW"] / MINERAL_DATA["Magnesite"]["Vm"] * 1000.0
        spec = 6.0 / (rho_mgs * float(mk.get("crystal_d_m", 1e-5))) * MINERAL_DATA["Magnesite"]["MW"] / 1000.0
        area0["Magnesite"] = [float(mk.get("seed_area_m2_per_kgw", 0.01)), spec,
                              float(mk.get("si_crit", 0.5)), float(mk.get("rate_factor", 1.0))]
        M0["Magnesite"] = 0.0

    minerals = {m: np.full(N, M0[m]) for m in kin}
    minerals.update({m: np.full(N, init_secondary[m]) for m in eqp})
    for m in kin_extra:
        minerals[m] = np.zeros(N)

    def solid_volume(i):
        return sum(minerals[m][i] * MINERAL_DATA[m]["Vm"] * 1e-6 for m in minerals) + inert_vol_cell

    # ---- PHREEQC ----
    defs_text = "\n".join(d for d in defs if d)
    init_args = (db, kin, eqp, params.reservoir_temp_C, params.pe, params.kinetics_tol,
                 defs_text, params.user_kinetics, kin_extra)
    ph = PhreeqcCells(*init_args[:6], defs=defs_text, user_kinetics=params.user_kinetics,
                      kin_extra=kin_extra)
    reactor = ParallelReactor(params.n_workers, init_args) if params.n_workers > 1 else ph

    # formation water: CO2-bearing recharge water reacted to saturation with
    # the dominant primary phase, with secondary carbonates and silica allowed
    # (the same formation water is used whatever secondary set is active, so
    #  that scenarios differ only in what may precipitate during the run)
    if params.formation_water is not None:
        bg = ph.define_water(params.formation_water)
    else:
        fw_extra = {m: (0.0, 0.0) for m in DEFAULT_SECONDARY}
        dom = max(kin, key=lambda m: M0[m] * MINERAL_DATA[m]["MW"]) if kin else None   # most abundant by mass
        if dom:
            fw_extra[dom] = (0.0, 0.05)
        fw = ph.equilibrate_water(params.formation_water_log_pCO2, extra_eq=fw_extra)
        # close the system (no further CO2 exchange) and re-speciate
        bg = ph.equilibrate_water(None, base={e: fw[e] for e in ELEMENTS}, pH_guess=fw["pH"])
    background = {e: bg[e] for e in ELEMENTS}
    if params.injectate_water is not None:
        inj = ph.define_water(params.injectate_water)
    else:
        # formation water equilibrated with CO2(g) at the injection pCO2
        inj = ph.equilibrate_water(np.log10(params.injection_pCO2_bar), base=background, pH_guess=4.0)
    inlet_conc = {e: inj[e] for e in ELEMENTS}
    bg_conc = {e: bg[e] for e in ELEMENTS}

    init_w = inj if params.initial_pore_water == "injectate" else bg
    conc = {e: np.full(N, init_w[e]) for e in ELEMENTS}
    pH = np.full(N, init_w["pH"])
    phi = np.full(N, phi0)
    water = phi * Vc * RHO_W

    # ---- histories ----
    T_hist = [0.0]
    pH_h, phi_h = [pH.copy()], [phi.copy()]
    conc_h = [{e: conc[e].copy() for e in ELEMENTS}]
    alk_h = [np.full(N, init_w["alk"])]
    min_h = {m: [minerals[m].copy()] for m in minerals}
    si_h = {m: [np.full(N, np.nan)] for m in SI_REPORT}
    q_h, kr_h, nsub_h = [q0], [np.ones(N)], [0]
    tstats: Dict[str, Any] = {}
    t_transport = 0.0
    t_prepare = 0.0
    r0_inlet = None   # divalent-cation release rate in the inlet cell, first step (mol/kgw/s)
    cum_in = {e: 0.0 for e in ELEMENTS}
    cum_out = {e: 0.0 for e in ELEMENTS}
    cin_h = [dict(cum_in)]
    cout_h = [dict(cum_out)]

    def aq_moles(e):
        return float(np.sum(conc[e] * water))

    def solid_moles(e):
        tot = 0.0
        for m, arr in minerals.items():
            tot += MINERAL_DATA[m].get(e, 0.0) * float(np.sum(arr))
        return tot

    aq0 = {e: aq_moles(e) for e in ELEMENTS}
    sol0 = {e: solid_moles(e) for e in ELEMENTS}

    for step in range(1, n_steps + 1):
        if cancel_flag and cancel_flag():
            break
        t_now = step * params.dt_days
        # fraction of this step that lies inside the injection period; the
        # inflow concentration is time-weighted (exact for the linear
        # transport operator, so the injected mass does not depend on dt)
        f_inj = min(max((params.injection_days - (t_now - params.dt_days)) / params.dt_days, 0.0), 1.0)
        # 1. flow
        if params.porosity_feedback:
            qh, kr = darcy_flux_uniform(phi, phi0, q0)
        else:
            qh, kr = q0, np.ones(N)
        q = q0 if params.flow_control == "rate" else qh
        # 2. transport (whole step, or the first half for Strang splitting)
        bc = {e: f_inj * inlet_conc[e] + (1.0 - f_inj) * bg_conc[e] for e in ELEMENTS}
        strang = params.splitting == "strang"
        tt = time.perf_counter()
        conc_new, fin, fout, nsub = advect_disperse(conc, phi, q, alpha_L,
                                                    params.molecular_diffusion_m2_s, dx,
                                                    dt_s * (0.5 if strang else 1.0), bc,
                                                    scheme=params.transport_scheme,
                                                    limiter=params.limiter, stats=tstats)
        t_transport += time.perf_counter() - tt
        for e in ELEMENTS:
            cum_in[e] += fin[e] * A
            cum_out[e] += fout[e] * A
        conc = conc_new
        # 3. reaction
        tt = time.perf_counter()
        cells = []
        for i in range(N):
            cells.append({"pH": float(pH[i]), "conc": {e: float(conc[e][i]) for e in ELEMENTS},
                          "water": float(water[i]),
                          "kin_m": {m: float(minerals[m][i]) for m in kin + kin_extra},
                          "kin_m0": M0, "area0": area0,
                          "eq_amt": {m: float(minerals[m][i]) for m in eqp}})
        t_prepare += time.perf_counter() - tt
        before0 = {m: float(minerals[m][0]) for m in kin}
        rows = reactor.react(cells, dt_s)
        alk = np.zeros(N)
        si_step = {m: np.full(N, np.nan) for m in SI_REPORT}
        for i, r in enumerate(rows):
            w_after = float(r["water"])
            moles = {e: float(r[f"t_{e}"]) * w_after for e in ELEMENTS}
            pH[i] = float(r["pH"])
            alk[i] = float(r["alk"])
            for m in kin + kin_extra:
                minerals[m][i] = max(float(r[f"k_{m}"]), 0.0)
            for m in eqp:
                minerals[m][i] = max(float(r[f"e_{m}"]), 0.0)
            for m in SI_REPORT:
                v = float(r[f"si_{m}"])
                si_step[m][i] = v if v > -900 else np.nan
            # 4. porosity and pore-water renormalisation (solute moles conserved)
            if not params.fixed_porosity:
                phi_i = 1.0 - solid_volume(i) / Vc
                phi[i] = min(max(phi_i, 1e-4), 0.999)
            water[i] = phi[i] * Vc * RHO_W
            for e in ELEMENTS:
                conc[e][i] = moles[e] / water[i]
        if r0_inlet is None:
            rel = sum((before0[m] - minerals[m][0]) * sum(MINERAL_DATA[m].get(e, 0.0)
                      for e in ("Mg", "Ca", "Fe")) for m in kin)
            r0_inlet = rel / (float(water[0]) * dt_s)
        # 5. second transport half-step (Strang)
        if strang:
            tt = time.perf_counter()
            conc_new, fin, fout, nsub2 = advect_disperse(conc, phi, q, alpha_L,
                                                         params.molecular_diffusion_m2_s, dx,
                                                         0.5 * dt_s, bc, scheme=params.transport_scheme,
                                                         limiter=params.limiter, stats=tstats)
            t_transport += time.perf_counter() - tt
            for e in ELEMENTS:
                cum_in[e] += fin[e] * A
                cum_out[e] += fout[e] * A
            conc = conc_new
            nsub = nsub + nsub2
        # record
        T_hist.append(t_now)
        pH_h.append(pH.copy()); phi_h.append(phi.copy()); alk_h.append(alk)
        conc_h.append({e: conc[e].copy() for e in ELEMENTS})
        for m in minerals:
            min_h[m].append(minerals[m].copy())
        for m in SI_REPORT:
            si_h[m].append(si_step[m])
        q_h.append(q); kr_h.append(kr.copy()); nsub_h.append(nsub)
        cin_h.append(dict(cum_in)); cout_h.append(dict(cum_out))
        if progress_callback:
            progress_callback(step / n_steps, f"step {step}/{n_steps} ({t_now / 365.25:.2f} yr)")
        if VERBOSE:
            print(f"step {step:4d} t={t_now:8.1f} d q={q:.3e} pH0={pH[0]:.2f} phi0={phi[0]:.4f}")

    if reactor is not ph:
        reactor.close()
    # ---- budgets ----
    nT = len(T_hist)
    t_days = np.array(T_hist)
    for m in CARBONATES:            # always expose the four carbonates (zeros if excluded)
        if m not in min_h:
            min_h[m] = [np.zeros(N) for _ in range(nT)]
    pH_2d = np.array(pH_h)
    phi_2d = np.array(phi_h)
    min_2d = {m: np.array(v) for m, v in min_h.items()}
    si_2d = {m: np.array(v) for m, v in si_h.items()}
    water_2d = phi_2d * Vc * RHO_W

    def budget(e):
        aq = np.array([np.sum(conc_h[k][e] * water_2d[k]) for k in range(nT)])
        so = np.zeros(nT)
        for m, arr in min_2d.items():
            so += MINERAL_DATA[m].get(e, 0.0) * arr.sum(axis=1)
        cin = np.array([c[e] for c in cin_h])
        cout = np.array([c[e] for c in cout_h])
        resid = (cin - cout) - (aq - aq[0]) - (so - so[0])
        # reference: the gross amount of the element moved between phases
        # (sum over minerals of |change| x stoichiometry), the inflow or the
        # initial aqueous inventory (batch runs), whichever is largest --
        # not the rock's whole inventory
        gross = np.zeros(nT)
        for m, arr in min_2d.items():
            nu = MINERAL_DATA[m].get(e, 0.0)
            if nu:
                gross += nu * np.abs(arr.sum(axis=1) - arr[0].sum())
        ref = max(float(np.max(np.abs(cin))), float(np.max(gross)), float(abs(aq[0])), 1e-30)
        return {"aqueous_mol": aq, "solid_mol": so, "cum_in_mol": cin, "cum_out_mol": cout,
                "residual_mol": resid, "reference_mol": ref, "gross_transfer_mol": gross,
                "rel_residual": resid / ref}

    mass_balance = {e: budget(e) for e in ("C", "Mg", "Fe", "Ca", "Si")}
    carb_mol = np.zeros(nT)
    for m, s in CARBONATES.items():
        if m in min_2d:
            carb_mol += s * (min_2d[m].sum(axis=1) - min_2d[m][0].sum())
    mbC = mass_balance["C"]
    C_inj = mbC["cum_in_mol"] - mbC["cum_in_mol"][0]
    mineral_t = carb_mol * MW_CO2 * 1e-6
    aqueous_t = (mbC["aqueous_mol"] - mbC["aqueous_mol"][0]) * MW_CO2 * 1e-6
    retained_mol = mbC["cum_in_mol"] - mbC["cum_out_mol"]
    total_rock_kg = rock_mass_cell * N

    pore_vol = float(phi0 * Vc * N)
    pv_flushed = float(np.sum(np.array(q_h[1:]) * dt_s * A) / pore_vol)

    C_supplied = C_inj[-1] + mbC["aqueous_mol"][0]   # inflow + initial pore-water DIC

    def inj_frac(x):
        return float(x / max(C_supplied, 1e-30))

    # carbonate front: furthest cell with > 1% of the max carbonate CO2 per cell
    carb_cell = np.zeros(N)
    for m, s in CARBONATES.items():
        if m in min_2d:
            carb_cell += s * (min_2d[m][-1] - min_2d[m][0])
    front_idx = np.where(carb_cell > 0.01 * max(carb_cell.max(), 1e-30))[0]
    front_m = float(grid.x_centers[front_idx[-1]] + dx / 2) if len(front_idx) else 0.0

    summary = {
        "sample_name": params.sample_name, "engine_version": __version__,
        "rock_type": rock["name"], "Mg_number": rock["Mg_number"],
        "allocation_provenance": alloc["provenance"],
        "RCO2_kg_per_t": rco2.get("RCO2_kg_per_t", 0.0),
        "iron_speciation_source": rco2.get("iron_source", ""),
        "grain_density_kg_m3": grain_density, "rock_mass_per_cell_kg": rock_mass_cell,
        "column_length_m": params.column_length_m, "n_cells": N, "dx_m": dx,
        "dt_days": params.dt_days, "n_steps": n_steps,
        "simulation_time_yr": params.total_days / 365.25,
        "injection_time_yr": params.injection_days / 365.25,
        "temperature_C": params.reservoir_temp_C, "pCO2_bar": params.injection_pCO2_bar,
        "porosity_initial": phi0, "pore_velocity_ref_m_s": q0 / phi0, "darcy_flux_ref_m_s": q0,
        "dispersivity_m": alpha_L, "transport_scheme": params.transport_scheme, "grain_diameter_m": params.grain_diameter_m,
        "reactive_area_factor": params.reactive_area_factor,
        "courant_ref": q0 / phi0 * dt_s / dx, "max_transport_substeps": int(max(nsub_h)),
        "pore_volumes_flushed": pv_flushed,
        "formation_water_pH": bg["pH"], "formation_water_DIC_mmol_kgw": bg["C"] * 1e3,
        "injectate_pH": inj["pH"], "injectate_DIC_mol_kgw": inj["C"],
        "pH_min": float(np.nanmin(pH_2d[1:])), "pH_final_inlet": float(pH_2d[-1, 0]),
        "pH_final_mid": float(pH_2d[-1, N // 2]), "pH_final_outlet": float(pH_2d[-1, -1]),
        "porosity_final_inlet": float(phi_2d[-1, 0]), "porosity_final_mean": float(phi_2d[-1].mean()),
        "porosity_final_min": float(phi_2d[-1].min()), "porosity_final_max": float(phi_2d[-1].max()),
        "darcy_flux_final_ratio": float(q_h[-1] / q0) if q0 > 0 else 1.0,
        "CO2_injected_t": float(C_inj[-1] * MW_CO2 * 1e-6),
        "CO2_outflow_t": float((mbC["cum_out_mol"][-1]) * MW_CO2 * 1e-6),
        "CO2_retained_t": float(retained_mol[-1] * MW_CO2 * 1e-6),
        "mineral_CO2_trapped_tonnes": float(mineral_t[-1]),
        "aqueous_CO2_trapped_tonnes": float(aqueous_t[-1]),
        "total_CO2_trapped_tonnes": float(mineral_t[-1] + aqueous_t[-1]),
        "mineralised_fraction_of_supplied_C": inj_frac(carb_mol[-1]),
        "initial_pore_water_C_mol": float(mbC["aqueous_mol"][0]),
        "mineralised_fraction_of_retained": float(carb_mol[-1] / max(retained_mol[-1], 1e-30)),
        "mineralized_percent": 100.0 * inj_frac(carb_mol[-1]),
        "mineral_CO2_kg_per_t_rock_column": float(carb_mol[-1] * MW_CO2 / total_rock_kg),
        "mineral_CO2_kg_per_t_rock_inlet_cell": float(carb_cell[0] * MW_CO2 / rock_mass_cell),
        "carbonate_front_m": front_m,
        "C_balance_rel_residual_max": float(np.max(np.abs(mbC["rel_residual"]))),
        "Mg_balance_rel_residual_max": float(np.max(np.abs(mass_balance["Mg"]["rel_residual"]))),
        "regime": "",
        "elapsed_seconds": time.time() - t_start,
        "limiter": params.limiter, "splitting": params.splitting, "flow_control": params.flow_control,
        "plagioclase_x_An": plag["x_An"] if plag else None,
        "plagioclase_rate_law": plag["rate_law_of"] if plag else None,
        "mg_silicate_sinks": list(params.mg_silicate_sinks),
        "magnesite_kinetics": dict(mk) if mk else None,
        "rate_factors": dict(params.rate_factors),
        "secondary_phases_used": list(eqp) + list(kin_extra),
        "transport_negative_values_clipped": int(tstats.get("n_negative", 0)),
        "transport_most_negative_value": float(tstats.get("min_negative", 0.0)),
        "time_transport_s": t_transport, "time_prepare_cells_s": t_prepare,
        "time_build_input_s": reactor.timing["build_s"] if reactor is ph else None,
        "time_phreeqc_s": reactor.timing["phreeqc_s"] if reactor is ph else None,
        "time_parse_s": reactor.timing["parse_s"] if reactor is ph else None,
        "phreeqc_retry_steps": reactor.timing["retries"] if reactor is ph else None,
        "n_workers": params.n_workers,
        "inlet_cation_release_rate_mol_kgw_s": float(r0_inlet) if r0_inlet is not None else None,
        "residence_time_s": float(params.column_length_m * phi0 / q0) if q0 > 0 else None,
        "formation_water_charge_adjustment": bg.get("charge_adjustment_mol_kgw"),
        "formation_water_charge_ion": bg.get("charge_balanced_on"),
        "injectate_charge_adjustment": inj.get("charge_adjustment_mol_kgw"),
        "injectate_charge_ion": inj.get("charge_balanced_on"),
    }
    # regime: carbon delivered versus divalent-cation inventory of the column
    cation_mol = float(sum(sol0[e] for e in ("Mg", "Ca", "Fe")))
    summary["column_cation_mol"] = cation_mol
    summary["carbon_delivered_mol"] = float(C_inj[-1])
    summary["carbon_to_cation_ratio"] = float(C_inj[-1] / max(cation_mol, 1e-30))
    summary["regime"] = ("carbon-supply-limited at column scale"
                         if C_inj[-1] < cation_mol else "cation-limited at column scale")

    # ---- tidy tables ----
    rows = []
    for k in range(nT):
        r = {"Time_days": t_days[k], "Time_years": t_days[k] / 365.25,
             "pH_inlet": pH_2d[k, 0], "pH_mid": pH_2d[k, N // 2], "pH_outlet": pH_2d[k, -1],
             "Porosity_inlet": phi_2d[k, 0], "Porosity_mid": phi_2d[k, N // 2],
             "Porosity_outlet": phi_2d[k, -1], "Darcy_flux_m_s": q_h[k],
             "CO2_injected_t": C_inj[k] * MW_CO2 * 1e-6,
             "CO2_outflow_t": mbC["cum_out_mol"][k] * MW_CO2 * 1e-6,
             "Mineral_CO2_Trapped_t": mineral_t[k], "Aqueous_CO2_Trapped_t": aqueous_t[k],
             "Total_CO2_Trapped_t": mineral_t[k] + aqueous_t[k],
             "C_balance_residual_mol": mbC["residual_mol"][k],
             "Mg_balance_residual_mol": mass_balance["Mg"]["residual_mol"][k]}
        for m in min_2d:
            r[f"{m}_mol_column"] = min_2d[m][k].sum()
        for m in ("Calcite", "Magnesite", "Dolomite", "Siderite", "Forsterite", "Fayalite", "Chalcedony"):
            if m in si_2d:
                r[f"SI_{m}_inlet"] = si_2d[m][k, 0]
                r[f"SI_{m}_mid"] = si_2d[m][k, N // 2]
                r[f"SI_{m}_outlet"] = si_2d[m][k, -1]
        rows.append(r)
    df = pd.DataFrame(rows)

    prof = []
    for k in range(nT):
        for i in range(N):
            r = {"Time_days": t_days[k], "x_m": grid.x_centers[i], "pH": pH_2d[k, i],
                 "porosity": phi_2d[k, i], "alkalinity_eq_kgw": alk_h[k][i]}
            for e in ELEMENTS:
                r[f"{e}_mol_kgw"] = conc_h[k][e][i]
            for m in min_2d:
                r[f"{m}_mol"] = min_2d[m][k, i]
            for m in SI_REPORT:
                r[f"SI_{m}"] = si_2d[m][k, i]
            prof.append(r)
    df_profiles = pd.DataFrame(prof)

    out = {
        "summary": summary, "grid": grid, "params": params,
        "allocation": alloc, "mineral_M0_mol_per_cell": M0, "reactive_area0_m2": area0,
        "kinetic_minerals": kin, "secondary_minerals": eqp,
        "formation_water": bg, "injectate": inj,
        "time_days": t_days, "pH_2d": pH_2d, "porosity_2d": phi_2d,
        "minerals_2d": min_2d, "si_2d": si_2d,
        "species_history": conc_h, "dic_2d": np.array([c["C"] for c in conc_h]),
        "alkalinity_2d": np.array(alk_h), "velocity_ms": np.array(q_h),
        "permeability_2d": np.array(kr_h), "transport_substeps": np.array(nsub_h),
        "mass_balance": mass_balance,
        "mineral_CO2_tonnes": mineral_t, "aqueous_CO2_tonnes": aqueous_t,
        "total_CO2_tonnes": mineral_t + aqueous_t,
        "CO2_injected_tonnes": C_inj * MW_CO2 * 1e-6,
        "dataframe": df, "profiles": df_profiles,
    }
    try:
        r_star = intrinsic_cation_release_rate(out)
        summary["intrinsic_cation_release_rate_mol_kgw_s"] = float(r_star)
        if summary.get("residence_time_s") and inj.get("C"):
            # contact time: the residence time, or the simulated period if shorter
            t_c = min(summary["residence_time_s"], float(t_days[-1]) * 86400.0)
            summary["contact_time_s"] = t_c
            summary["damkohler_number"] = float(r_star * t_c / inj["C"])
    except Exception:                      # diagnostic only; never stops a run
        pass
    return out
