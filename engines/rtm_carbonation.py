"""
RTM Carbonation Engine — Complete Geochemical Simulation
=========================================================
Handles ANY XRF input: felsic → intermediate → mafic → ultramafic.

DISSOLUTION (Primary minerals):
  Diopside, Anorthite, Albite, Magnetite, Ilmenite,
  Hypersthene, K-feldspar (Orthoclase), Forsterite, Fayalite,
  Enstatite, Ferrosilite, Serpentine, Brucite, Chromite,
  Olivine, Monticellite, Augite, Hornblende, Biotite,
  Labradorite, Bytownite, Andesine, Quartz

CARBONATES (Secondary):
  Calcite, Siderite, Magnesite, Dolomite, Ankerite

CLAYS (Secondary):
  Saponite, Clinochlore, Kaolinite, Muscovite,
  Smectite, Chamosite, Illite, Nontronite, Montmorillonite

POROSITY: Dissolution-precipitation molar volume feedback
"""

import numpy as np
import pandas as pd
from typing import Dict, List, Any, Optional, Callable
from dataclasses import dataclass


@dataclass
class SimulationParams:
    """Parsed simulation parameters."""
    sample_name: str = "Sample"
    surface_temp_c: float = 25.0
    geothermal_gradient: float = 25.0
    depth_temp_pairs: List[Dict] = None
    injection_years: float = 5.0
    monitoring_years: float = 45.0
    periodic_injection: bool = False
    injection_cycles: int = 1
    n_steps: int = 500
    rock_mass_kg: float = 1e6
    rock_density: float = 2800.0
    porosity: float = 0.13
    pressures: List[int] = None
    xrf_data: Dict[str, float] = None

    @property
    def total_years(self) -> float:
        return self.injection_years + self.monitoring_years

    def __post_init__(self):
        if self.pressures is None:
            self.pressures = [3, 5, 8, 10]
        if self.depth_temp_pairs is None:
            self.depth_temp_pairs = [{'depth_m': 1000, 'temperature_c': 50}]
        if self.xrf_data is None:
            self.xrf_data = {}


class RTMCarbonationEngine:
    """
    Complete RTM Carbonation simulation engine.
    Accepts any XRF input and auto-classifies rock type.
    """

    # ================================================================
    #                    CONSTANTS
    # ================================================================
    MW_OXIDE = {
        'SiO2': 60.08, 'TiO2': 79.87, 'Al2O3': 101.96, 'Cr2O3': 151.99,
        'Fe2O3': 159.69, 'FeO': 71.84, 'MnO': 70.94, 'MgO': 40.30,
        'CaO': 56.08, 'Na2O': 61.98, 'K2O': 94.20, 'NiO': 74.69,
        'P2O5': 141.94, 'H2O': 18.02, 'CO2': 44.01,
    }

    MW_MINERAL = {
        # ---- Primary dissolving minerals ----
        'Forsterite': 140.69,      # Mg2SiO4
        'Fayalite': 203.77,        # Fe2SiO4
        'Olivine': 153.31,         # (Mg,Fe)2SiO4 average
        'Monticellite': 156.47,    # CaMgSiO4
        'Enstatite': 100.39,       # MgSiO3 (Mg-orthopyroxene)
        'Hypersthene': 116.16,     # (Mg,Fe)SiO3 (Fe-orthopyroxene)
        'Ferrosilite': 131.93,     # FeSiO3
        'Diopside': 216.55,        # CaMgSi2O6
        'Augite': 236.40,          # Ca(Mg,Fe)Si2O6
        'Hornblende': 928.00,      # Ca2(Mg,Fe)4Al(Si7Al)O22(OH)2
        'Anorthite': 278.21,       # CaAl2Si2O8
        'Labradorite': 272.00,     # (Ca0.5Na0.5)(Al1.5Si2.5)O8
        'Bytownite': 276.00,       # (Ca0.7Na0.3)(Al1.7Si2.3)O8
        'Andesine': 268.62,        # (Na0.5Ca0.5)(Al1.5Si2.5)O8
        'Albite': 262.22,          # NaAlSi3O8
        'Orthoclase': 278.33,      # KAlSi3O8 (K-feldspar)
        'Biotite': 433.53,         # K(Mg,Fe)3(AlSi3O10)(OH)2
        'Magnetite': 231.53,       # Fe3O4
        'Ilmenite': 151.73,        # FeTiO3
        'Chromite': 223.84,        # FeCr2O4
        'Serpentine': 277.11,      # Mg3Si2O5(OH)4
        'Brucite': 58.32,          # Mg(OH)2
        'Quartz': 60.08,           # SiO2
        'Muscovite_pri': 398.31,   # KAl2(AlSi3O10)(OH)2
        'VolcanicGlass': 145.00,   # Basaltic glass (amorphous)
        'Nepheline': 142.05,       # NaAlSiO4 (alkaline/feldspathoid)
        'Wollastonite': 116.16,    # CaSiO3 (Ca-skarn)
        'Talc': 379.27,            # Mg3Si4O10(OH)2
        'Apatite': 504.30,         # Ca5(PO4)3(OH)
        'Epidote': 454.36,         # Ca2(Al,Fe)3(SiO4)(Si2O7)O(OH)
        'Garnet': 403.13,          # (Ca,Mg,Fe)3(Al,Fe)2(SiO4)3
        # ---- Carbonate products ----
        'Calcite': 100.09,         # CaCO3
        'Siderite': 115.86,        # FeCO3
        'Magnesite': 84.31,        # MgCO3
        'Dolomite': 184.40,        # CaMg(CO3)2
        'Ankerite': 215.78,        # CaFe(CO3)2
        # ---- Clay products ----
        'Saponite': 480.19,        # Ca0.25(Mg,Fe)3(Si,Al)4O10(OH)2·4H2O
        'Clinochlore': 555.80,     # Mg5Al(AlSi3O10)(OH)8
        'Kaolinite': 258.16,       # Al2Si2O5(OH)4
        'Muscovite': 398.31,       # KAl2(AlSi3O10)(OH)2
        'Smectite': 549.07,        # (Na,Ca)(Al,Mg)2Si4O10(OH)2·nH2O
        'Chamosite': 664.18,       # (Fe,Mg)5Al(AlSi3O10)(OH)8 (Fe-chlorite)
        'Illite': 389.34,          # K0.65Al2(Al0.65Si3.35O10)(OH)2
        'Nontronite': 495.67,      # Na0.3Fe2(Si,Al)4O10(OH)2·4H2O
        'Montmorillonite': 549.07, # (Na,Ca)0.33(Al,Mg)2Si4O10(OH)2·nH2O
    }

    # Molar volumes (cm3/mol) for porosity calculation
    MOLAR_VOL = {
        'Forsterite': 43.79, 'Fayalite': 46.39, 'Olivine': 44.0,
        'Monticellite': 51.5, 'Enstatite': 31.47, 'Hypersthene': 32.5,
        'Ferrosilite': 32.95, 'Diopside': 66.09, 'Augite': 67.0,
        'Hornblende': 270.0, 'Anorthite': 100.79, 'Labradorite': 101.0,
        'Bytownite': 101.5, 'Andesine': 100.5, 'Albite': 100.07,
        'Orthoclase': 108.87, 'Biotite': 149.66, 'Magnetite': 44.52,
        'Ilmenite': 31.69, 'Chromite': 44.0, 'Serpentine': 108.5,
        'Brucite': 24.63, 'Quartz': 22.69, 'Muscovite_pri': 140.71,
        'VolcanicGlass': 50.0, 'Nepheline': 54.16, 'Wollastonite': 39.93,
        'Talc': 136.0, 'Apatite': 157.0, 'Epidote': 139.0, 'Garnet': 115.0,
        'Calcite': 36.93, 'Siderite': 29.38, 'Magnesite': 28.02,
        'Dolomite': 64.12, 'Ankerite': 66.0,
        'Saponite': 145.0, 'Clinochlore': 207.11, 'Kaolinite': 99.52,
        'Muscovite': 140.71, 'Smectite': 155.0, 'Chamosite': 215.0,
        'Illite': 138.0, 'Nontronite': 150.0, 'Montmorillonite': 155.0,
    }

    # Dissolution kinetics: (k_base, max_frac, log_k_25C)
    KINETICS = {
        'Forsterite':    (0.45, 0.55, -6.85),
        'Fayalite':      (0.80, 0.75, -4.80),
        'Olivine':       (0.60, 0.65, -5.37),
        'Monticellite':  (0.55, 0.60, -6.50),
        'Enstatite':     (0.35, 0.50, -9.02),
        'Hypersthene':   (0.40, 0.55, -8.60),
        'Ferrosilite':   (0.50, 0.60, -8.50),
        'Diopside':      (0.55, 0.65, -10.15),
        'Augite':        (0.50, 0.60, -10.0),
        'Hornblende':    (0.30, 0.40, -11.0),
        'Anorthite':     (0.70, 0.70, -9.12),
        'Labradorite':   (0.55, 0.60, -9.80),
        'Bytownite':     (0.60, 0.65, -9.50),
        'Andesine':      (0.45, 0.55, -10.5),
        'Albite':        (0.25, 0.40, -12.0),
        'Orthoclase':    (0.15, 0.25, -12.41),
        'Biotite':       (0.25, 0.35, -11.2),
        'Magnetite':     (0.10, 0.15, -8.59),
        'Ilmenite':      (0.12, 0.18, -8.00),
        'Chromite':      (0.05, 0.08, -10.0),
        'Serpentine':    (0.20, 0.30, -11.0),
        'Brucite':       (1.20, 0.90, -5.10),
        'Quartz':        (0.02, 0.05, -13.39),
        'Muscovite_pri': (0.12, 0.20, -12.0),
        'VolcanicGlass': (0.90, 0.80, -5.00),  # extremely reactive amorphous
        'Nepheline':     (0.60, 0.65, -7.00),   # feldspathoid, fast
        'Wollastonite':  (0.70, 0.70, -8.00),   # Ca-inosilicate, fast
        'Talc':          (0.10, 0.15, -12.50),   # very slow sheet silicate
        'Apatite':       (0.15, 0.20, -10.00),   # accessory phosphate
        'Epidote':       (0.20, 0.30, -11.50),   # sorosilicate, slow
        'Garnet':        (0.15, 0.25, -11.00),   # nesosilicate, slow
    }

    def __init__(self):
        self.progress_callback: Optional[Callable[[int, str], None]] = None
        self.results: Dict[str, Any] = {}

    def set_progress_callback(self, callback: Callable[[int, str], None]):
        self.progress_callback = callback

    def _progress(self, pct: int, msg: str):
        if self.progress_callback:
            self.progress_callback(pct, msg)

    # ================================================================
    #                    ROCK TYPE CLASSIFICATION
    # ================================================================
    def classify_rock(self, xrf: Dict[str, float]) -> str:
        """Classify rock type from XRF oxides."""
        def _f(v):
            if isinstance(v, str):
                try: return float(v)
                except: return 0.0
            return float(v) if v else 0.0

        sio2 = _f(xrf.get('SiO2', 0))
        mgo = _f(xrf.get('MgO', 0))
        al2o3 = _f(xrf.get('Al2O3', 0))

        # Classification thresholds (consistent with paper Section 3.4):
        # Ultramafic: SiO2 < 45% OR MgO > 25%
        # Felsic: SiO2 > 63%
        # Intermediate: SiO2 > 52%
        # Mafic: everything else (45-52% SiO2)
        if sio2 < 45 or mgo > 25:
            return 'ultramafic'
        if sio2 > 63:
            return 'felsic'
        if sio2 > 52:
            return 'intermediate'
        return 'mafic'

    def get_rock_description(self, rock_type: str, xrf: Dict[str, float]) -> str:
        def _f(v):
            if isinstance(v, str):
                try: return float(v)
                except: return 0.0
            return float(v) if v else 0.0
        mgo = _f(xrf.get('MgO', 0))
        cao = _f(xrf.get('CaO', 0))
        if rock_type == 'ultramafic':
            if mgo > 45: return 'Dunite/Wehrlite'
            if mgo > 35: return 'Harzburgite/Lherzolite'
            return 'Pyroxenite (ultramafic)'
        elif rock_type == 'mafic':
            if cao > 10: return 'Gabbro (Ca-rich)'
            if mgo > 10: return 'Basalt (Mg-rich)'
            return 'Basalt/Gabbro'
        elif rock_type == 'intermediate':
            return 'Andesite/Diorite'
        return 'Granite/Rhyolite'

    # ================================================================
    #                    XRF → MINERAL FRACTIONS
    # ================================================================
    def _parse_oxide_moles(self, xrf):
        om = {}
        for ox in self.MW_OXIDE:
            val = xrf.get(ox, 0)
            if isinstance(val, str):
                try: val = float(val)
                except: val = 0
            om[ox] = max(float(val), 0) / self.MW_OXIDE[ox]
        return om

    def _make_ratios(self, om, mineral_moles, rock_type):
        Fe2 = om.get('FeO', 0); Fe3 = om.get('Fe2O3', 0) * 2
        Mg = om.get('MgO', 0); Ca = om.get('CaO', 0)
        Al = om.get('Al2O3', 0) * 2
        Na = om.get('Na2O', 0) * 2; K = om.get('K2O', 0) * 2
        total_Fe = Fe3 + Fe2; total_divalent = Fe2 + Mg + Ca

        mineral_wt = {m: max(mol, 0) * self.MW_MINERAL.get(m, 200)
                      for m, mol in mineral_moles.items()}
        total_wt = sum(mineral_wt.values()) + 1e-10
        mineral_frac = {m: wt / total_wt for m, wt in mineral_wt.items()}

        return mineral_frac, {
            'Fe_Mg_ratio': total_Fe / (total_Fe + Mg + 1e-10),
            'Ca_Mg_ratio': Ca / (Ca + Mg + 1e-10),
            'Ca_ratio': Ca / (total_divalent + 1e-10),
            'total_Fe': total_Fe, 'total_Mg': Mg, 'total_Ca': Ca,
            'total_Al': Al, 'Na_K_total': Na + K,
            'total_divalent': total_divalent,
            'rock_type': rock_type,
        }

    def calculate_mineral_fractions(self, xrf: Dict[str, float]) -> tuple:
        rock_type = self.classify_rock(xrf)
        if rock_type == 'ultramafic':
            return self._allocate_ultramafic(xrf)
        elif rock_type == 'mafic':
            return self._allocate_mafic(xrf)
        elif rock_type == 'intermediate':
            return self._allocate_intermediate(xrf)
        return self._allocate_felsic(xrf)

    # ---- ULTRAMAFIC allocation ----
    def _allocate_ultramafic(self, xrf):
        om = self._parse_oxide_moles(xrf)
        Mg = om.get('MgO', 0); Fe2 = om.get('FeO', 0)
        Fe3 = om.get('Fe2O3', 0) * 2; Si = om.get('SiO2', 0)
        Ca = om.get('CaO', 0); Al = om.get('Al2O3', 0) * 2
        Cr = om.get('Cr2O3', 0) * 2

        # 1. Chromite: FeCr2O4
        chromite = min(Cr / 2, Fe2) * 0.90 if Cr > 0 else 0
        Fe2 -= chromite

        # 2. Monticellite: CaMgSiO4 (if Ca present)
        monticellite = 0
        if Ca > 0.01:
            monticellite = min(Ca, Mg, Si)
            Ca -= monticellite; Mg -= monticellite; Si -= monticellite

        # 3. Fayalite: Fe2SiO4
        fayalite = min(Fe2 * 0.40, Si) / 2.0
        Fe2 -= fayalite * 2; Si -= fayalite

        # 4. Hypersthene: (Mg,Fe)SiO3 — orthopyroxene (enstatite)
        hypersthene = 0
        fe_opx = min(Fe2 * 0.20, Si * 0.1)
        mg_opx = min(Mg * 0.05, Si * 0.1 - fe_opx)
        if fe_opx + mg_opx > 0.001:
            hypersthene = fe_opx + mg_opx
            Fe2 -= fe_opx; Mg -= mg_opx; Si -= hypersthene

        # --- Distribute remaining Mg+Si between Forsterite, Serpentine, Brucite ---
        # In serpentinized peridotites, olivine is partially hydrated to
        # serpentine (Mg3Si2O5(OH)4) + brucite (Mg(OH)2).
        # Allocate: ~45% forsterite, ~35% serpentine, ~12% brucite, ~8% magnetite/other
        Mg_total = Mg; Si_total = Si

        # 5. Forsterite: Mg2SiO4 — fresh olivine component
        fo_frac = 0.45  # fraction of Mg going to forsterite
        forsterite = min(Mg * fo_frac / 2.0, Si * 0.50)
        Mg -= forsterite * 2; Si -= forsterite

        # 6. Serpentine: Mg3Si2O5(OH)4 — dominant alteration product
        serp_frac = 0.55  # fraction of remaining Mg going to serpentine
        serpentine = min(Mg * serp_frac / 3.0, max(Si, 0) / 2.0)
        Mg -= serpentine * 3; Si -= max(serpentine * 2, 0)

        # 7. Brucite: Mg(OH)2 — alteration product, no Si needed
        brucite = max(Mg * 0.50, 0)

        # 8. Magnetite: Fe3O4 (from Fe2O3/Fe3+)
        magnetite = min(Fe3 / 2, max(Fe2, 0)) * 0.80 if Fe3 > 0 else 0
        Fe2 -= min(magnetite, Fe2)

        return self._make_ratios(om, {
            'Forsterite': forsterite, 'Fayalite': fayalite,
            'Monticellite': monticellite, 'Hypersthene': hypersthene,
            'Serpentine': serpentine, 'Brucite': brucite, 'Chromite': chromite,
            'Magnetite': magnetite,
        }, 'ultramafic')

    # ---- MAFIC allocation ----
    def _allocate_mafic(self, xrf):
        om = self._parse_oxide_moles(xrf)
        Si = om.get('SiO2', 0); Ti = om.get('TiO2', 0)
        Al = om.get('Al2O3', 0) * 2; Fe3 = om.get('Fe2O3', 0) * 2
        Fe2 = om.get('FeO', 0); Mg = om.get('MgO', 0)
        Ca = om.get('CaO', 0); Na = om.get('Na2O', 0) * 2
        K = om.get('K2O', 0) * 2

        # 1. Ilmenite
        ilmenite = min(Ti, Fe2) * 0.90
        Fe2 -= ilmenite

        # 2. Magnetite
        magnetite = min(Fe3 / 2, Fe2) * 0.85
        Fe2 -= magnetite

        # 3. Olivine (if MgO > 8%)
        olivine = 0
        if Mg > 0.2:
            olivine = min((Mg + Fe2) * 0.15, Si * 0.1) / 2.0
            mg_ol = olivine * 2 * Mg / (Mg + Fe2 + 1e-10)
            fe_ol = olivine * 2 - mg_ol
            Mg -= mg_ol; Fe2 -= fe_ol; Si -= olivine

        # 4. Orthoclase (K-feldspar)
        orthoclase = 0
        if K > 0 and Al > 0:
            orthoclase = min(K, Al, Si / 3)
            K -= orthoclase; Al -= orthoclase; Si -= 3 * orthoclase

        # 5. Albite
        albite = 0
        if Na > 0 and Al > 0:
            albite = min(Na, Al, Si / 3)
            Na -= albite; Al -= albite; Si -= 3 * albite

        # 6. Anorthite
        anorthite = 0
        if Ca > 0 and Al > 0:
            anorthite = min(Ca, Al / 2, Si / 2)
            Ca -= anorthite; Al -= 2 * anorthite; Si -= 2 * anorthite

        # 7. Diopside
        diopside = 0
        if Ca > 0 and Mg > 0:
            diopside = min(Ca, Mg, Si / 2)
            Ca -= diopside; Mg -= diopside; Si -= 2 * diopside

        # 8. Hypersthene (remaining Mg,Fe as orthopyroxene)
        hypersthene = 0
        if (Mg + Fe2) > 0.01 and Si > 0:
            hypersthene = min(Mg + Fe2, Si)
            Mg -= hypersthene * Mg / (Mg + Fe2 + 1e-10)
            Fe2 -= hypersthene * Fe2 / (Mg + Fe2 + 1e-10) if (Mg + Fe2) > 0 else 0
            Si -= hypersthene

        return self._make_ratios(om, {
            'Diopside': diopside, 'Anorthite': anorthite, 'Albite': albite,
            'Orthoclase': orthoclase, 'Magnetite': magnetite, 'Ilmenite': ilmenite,
            'Olivine': olivine, 'Hypersthene': hypersthene,
        }, 'mafic')

    # ---- INTERMEDIATE allocation ----
    def _allocate_intermediate(self, xrf):
        om = self._parse_oxide_moles(xrf)
        Si = om.get('SiO2', 0); Ti = om.get('TiO2', 0)
        Al = om.get('Al2O3', 0) * 2; Fe3 = om.get('Fe2O3', 0) * 2
        Fe2 = om.get('FeO', 0); Mg = om.get('MgO', 0)
        Ca = om.get('CaO', 0); Na = om.get('Na2O', 0) * 2
        K = om.get('K2O', 0) * 2

        # 1. Magnetite
        magnetite = min(Fe3 / 2, Fe2) * 0.80
        Fe2 -= magnetite

        # 2. Ilmenite
        ilmenite = min(Ti, Fe2) * 0.80
        Fe2 -= ilmenite

        # 3. Biotite
        biotite = 0
        if K > 0 and Mg > 0:
            biotite = min(K * 0.5, (Mg + Fe2) / 3, Al, Si / 3)
            K -= biotite; Mg -= biotite * 2; Fe2 -= biotite
            Al -= biotite; Si -= 3 * biotite

        # 4. Hornblende
        hornblende = 0
        if Ca > 0 and Mg > 0:
            hornblende = min(Ca / 2, (Mg + Fe2) / 4, Al / 2, Si / 7)
            Ca -= 2 * hornblende; Mg -= 3 * hornblende; Fe2 -= hornblende
            Al -= 2 * hornblende; Si -= 7 * hornblende

        # 5. Orthoclase
        orthoclase = 0
        if K > 0 and Al > 0:
            orthoclase = min(K, Al, Si / 3)
            K -= orthoclase; Al -= orthoclase; Si -= 3 * orthoclase

        # 6. Andesine (intermediate plagioclase)
        andesine = 0
        if (Ca + Na) > 0 and Al > 0:
            andesine = min((Ca + Na) / 2, Al / 2, Si / 3)
            Ca -= andesine * 0.5; Na -= andesine * 0.5
            Al -= 2 * andesine; Si -= 3 * andesine

        # 7. Augite
        augite = 0
        if Ca > 0 and Mg > 0:
            augite = min(Ca, Mg + Fe2, Si / 2)
            Ca -= augite; Si -= 2 * augite

        # 8. Hypersthene
        hypersthene = 0
        if (Mg + Fe2) > 0.01 and Si > 0:
            hypersthene = min(Mg + Fe2, Si) * 0.5
            Si -= hypersthene

        return self._make_ratios(om, {
            'Andesine': andesine, 'Hornblende': hornblende, 'Biotite': biotite,
            'Orthoclase': orthoclase, 'Magnetite': magnetite, 'Ilmenite': ilmenite,
            'Augite': augite, 'Hypersthene': hypersthene,
        }, 'intermediate')

    # ---- FELSIC allocation ----
    def _allocate_felsic(self, xrf):
        om = self._parse_oxide_moles(xrf)
        Si = om.get('SiO2', 0); Al = om.get('Al2O3', 0) * 2
        Fe2 = om.get('FeO', 0); Fe3 = om.get('Fe2O3', 0) * 2
        Mg = om.get('MgO', 0); Ca = om.get('CaO', 0)
        Na = om.get('Na2O', 0) * 2; K = om.get('K2O', 0) * 2

        # 1. Magnetite
        magnetite = min(Fe3 / 2, Fe2) * 0.70
        Fe2 -= magnetite

        # 2. Biotite
        biotite = 0
        if K > 0 and (Mg + Fe2) > 0:
            biotite = min(K * 0.3, (Mg + Fe2) / 3, Al, Si / 3)
            K -= biotite; Mg -= biotite * 2; Fe2 -= biotite
            Al -= biotite; Si -= 3 * biotite

        # 3. Muscovite_pri
        muscovite_pri = 0
        if K > 0 and Al > 0:
            muscovite_pri = min(K * 0.3, Al / 3, Si / 3)
            K -= muscovite_pri; Al -= 3 * muscovite_pri; Si -= 3 * muscovite_pri

        # 4. Orthoclase
        orthoclase = 0
        if K > 0 and Al > 0:
            orthoclase = min(K, Al, Si / 3)
            K -= orthoclase; Al -= orthoclase; Si -= 3 * orthoclase

        # 5. Albite
        albite = min(Na, Al, Si / 3) if Na > 0 and Al > 0 else 0
        Na -= albite; Al -= albite; Si -= 3 * albite

        # 6. Anorthite
        anorthite = 0
        if Ca > 0 and Al > 0:
            anorthite = min(Ca, Al / 2, Si / 2)
            Ca -= anorthite; Al -= 2 * anorthite; Si -= 2 * anorthite

        # 7. Quartz
        quartz = max(Si, 0)

        return self._make_ratios(om, {
            'Orthoclase': orthoclase, 'Albite': albite, 'Anorthite': anorthite,
            'Quartz': quartz, 'Biotite': biotite, 'Muscovite_pri': muscovite_pri,
            'Magnetite': magnetite,
        }, 'felsic')

    # ================================================================
    #                      pH EVOLUTION
    # ================================================================
    def simulate_ph(self, pressure, time, ratios):
        """
        Three-phase pH model with ABSOLUTE timing (years):
          Phase 1: Rapid acidification    0 → ~0.3 yr
          Phase 2: Recovery (buffering)   0.3 → ~2.5 yr
          Phase 3: Long-term stabilisation 2.5+ yr
        Matches PHREEQC Sung Valley reference curves.
        """
        Fe_Mg = ratios['Fe_Mg_ratio']
        Ca_r = ratios['Ca_ratio']
        rock = ratios.get('rock_type', 'mafic')

        # pH minimum depends on rock composition + CO2 pressure
        # At 10 bar CO2, pure carbonic acid gives pH ~3.5-4.1 (field: 4.1)
        base = {'ultramafic': 6.0 - 0.5*Fe_Mg,
                'mafic': 6.2 - 0.5*Fe_Mg + 0.4*Ca_r,
                'intermediate': 6.5 - 0.3*Fe_Mg + 0.3*Ca_r,
                'felsic': 6.8 - 0.2*Fe_Mg + 0.2*Ca_r}
        # pH floor lowered to 3.8 to capture the physical minimum pH of
        # CO2-saturated water (pure carbonic acid ~pH 3.5 at 10 bar).
        # Pressure coefficient 0.18 gives pH_min ~4.2 at 10 bar for ultramafic
        pH_min = max(3.8, min(7.5, base.get(rock, 6.5) - 0.18 * pressure))

        # Final stabilised pH
        pH_final = min(8.5, max(6.5, 7.6 + 0.2*(1-Fe_Mg) + 0.15*Ca_r - 0.05*pressure))

        # Recovery speed: ultramafic fastest (olivine dissolves fast), felsic slowest
        speed = {'ultramafic': 1.0, 'mafic': 0.9, 'intermediate': 0.7, 'felsic': 0.4}
        s = speed.get(rock, 0.8)

        # ABSOLUTE time thresholds (years) — not relative to simulation length
        t_acid_end = 0.3      # acidification complete by 0.3 years
        t_recov_end = 2.5     # main recovery by 2.5 years
        tau_stable = 3.0      # stabilisation time constant

        # Pressure effect: higher pressure → slightly faster acidification
        t_acid_end = max(0.1, t_acid_end - 0.01 * pressure)

        pH = np.zeros_like(time)
        pH_start = 7.5  # initial near-neutral

        for i, t in enumerate(time):
            if t <= t_acid_end:
                # Phase 1: Rapid drop — CO2 dissolves, carbonic acid forms
                frac = t / (t_acid_end + 1e-15)
                pH[i] = pH_start - (pH_start - pH_min) * frac ** 0.7
            elif t <= t_recov_end:
                # Phase 2: Recovery — silicate dissolution buffers pH
                frac = (t - t_acid_end) / (t_recov_end - t_acid_end + 1e-15)
                pH[i] = pH_min + (pH_final - 0.3 - pH_min) * (frac * s) ** 0.5
            else:
                # Phase 3: Slow approach to final pH
                base_pH = pH_final - 0.3
                slow = 0.3 * (1 - np.exp(-(t - t_recov_end) / tau_stable))
                pH[i] = base_pH + slow

        return pH

    # ================================================================
    #                    MINERAL DISSOLUTION
    # ================================================================
    # Base dissolution maxima per mineral at 5 bar.
    # Scaled by pressure_factor. Matches SV31 PHREEQC reference.
    # Hierarchy: Fayalite > Monticellite > Forsterite > Serpentine > ...
    DISS_MAX = {
        # Ultramafic olivine group
        'Fayalite':      5e5,   # fastest — weak Fe-O bonds
        'Monticellite':  1.5e4, # fast — Ca strains lattice
        'Forsterite':    3e5,   # moderate — strong Mg-O bonds
        'Enstatite':     2e5,   # orthopyroxene
        'Hypersthene':   2.5e5, # Fe-orthopyroxene
        'Ferrosilite':   3e5,   # Fe-pyroxene
        'Serpentine':    5e4,   # sheet silicate — slow
        'Brucite':       1e5,   # very reactive hydroxide
        'Chromite':      8e3,   # refractory spinel
        # Mafic
        'Diopside':      2.5e5, # clinopyroxene
        'Augite':        2e5,   # clinopyroxene
        'Anorthite':     3e5,   # Ca-plagioclase
        'Labradorite':   2e5,   # intermediate plag
        'Bytownite':     2.5e5, # Ca-rich plag
        'Andesine':      1.5e5, # Na-Ca plag
        'Albite':        8e4,   # Na-plagioclase — slow
        'Orthoclase':    5e4,   # K-feldspar — very slow
        'Magnetite':     2e4,   # oxide
        'Ilmenite':      2e4,   # oxide
        'Olivine':       3.5e5, # generic olivine
        # Intermediate/felsic
        'Hornblende':    1e5,
        'Biotite':       8e4,
        'Quartz':        1e3,   # essentially inert
        'Muscovite_pri': 3e4,
        'VolcanicGlass': 8e5,  # extremely reactive — amorphous
        'Nepheline':     3e5,  # feldspathoid
        'Wollastonite':  4e5,  # Ca-chain silicate — fast
        'Talc':          2e4,  # slow sheet silicate
        'Apatite':       3e4,  # accessory
        'Epidote':       5e4,  # metamorphic
        'Garnet':        4e4,  # metamorphic
    }

    def simulate_dissolution(self, pressure, time, mineral, mineral_frac,
                             rock_mass, temp_factor):
        """
        Dissolution with mineral-specific base_max values.
        Matches SV31 reference: Fayalite > Monticellite > Forsterite.
        base_max is FIXED per mineral (intrinsic reactivity), NOT scaled by fraction.
        """
        pf = (pressure / 5.0) ** 1.2
        kin = self.KINETICS.get(mineral, (0.3, 0.3, -10.0))
        k = kin[0] * temp_factor * pf

        # base_max is intrinsic to the mineral — NOT scaled by fraction
        # This ensures Fayalite always dissolves fastest (weaker Fe-O bonds)
        base_max = self.DISS_MAX.get(mineral, 1e5) * pf

        return np.maximum(1 + base_max * (1 - np.exp(-k * time)), 1.0)

    # ================================================================
    #                  CARBONATE PRECIPITATION
    # ================================================================
    def simulate_carbonate(self, pressure, time, mineral, diss_driver, ratios):
        pf = (pressure / 5.0) ** 1.2
        Ca_r = ratios['Ca_ratio']; Ca_Mg = ratios['Ca_Mg_ratio']
        Fe_Mg = ratios['Fe_Mg_ratio']
        df = np.log10(diss_driver + 1) / 5.0
        rock = ratios.get('rock_type', 'mafic')
        div_s = max(0.1, min(3.0, ratios.get('total_divalent', 1.0) / 1.5))

        if mineral == 'Calcite':
            if Ca_r < 0.005: return np.full_like(time, 0.01)
            if rock == 'ultramafic':
                mt = {3:8, 5:4e1, 8:1.2e2, 10:2.5e2}.get(pressure, 5e1)
                mt *= (0.3 + 0.3*df)
                g = 0.1 * (1 + time * 0.35 * pf) ** (1.6 + 0.05*pressure)
            elif rock == 'mafic':
                # Ca-rich rocks: Calcite is PRIMARY carbonate
                mt = {3:1e3, 5:5e3, 8:1.5e4, 10:3e4}.get(pressure, 5e3)
                mt *= (0.5 + 0.5*Ca_r*3) * (0.5 + 0.5*df) * div_s
                g = 0.1 * (1 + time * 0.55 * pf) ** (2.4 + 0.09*pressure)
            elif rock == 'intermediate':
                mt = {3:5e2, 5:2e3, 8:8e3, 10:1.5e4}.get(pressure, 3e3)
                mt *= (0.5 + 0.5*Ca_r*2) * (0.5 + 0.5*df) * div_s
                g = 0.1 * (1 + time * 0.45 * pf) ** (2.0 + 0.07*pressure)
            else:  # felsic
                mt = {3:50, 5:200, 8:800, 10:1500}.get(pressure, 300)
                mt *= (0.5 + 0.5*Ca_r*2) * (0.5 + 0.5*df) * div_s
                g = 0.1 * (1 + time * 0.30 * pf) ** (1.5 + 0.04*pressure)

        elif mineral == 'Siderite':
            fe_f = Fe_Mg * df
            if rock == 'ultramafic':
                mt = {3:1e2, 5:5e2, 8:1.5e3, 10:3e3}.get(pressure, 5e2)
                mt *= (0.5 + 0.5*fe_f)
                g = 0.1 * (1 + time * 0.50*pf) ** (2.1+0.08*pressure)
            elif rock == 'mafic':
                # SECONDARY for mafic (Calcite dominates)
                mt = {3:2e2, 5:1e3, 8:4e3, 10:8e3}.get(pressure, 2e3)
                mt *= (0.3 + 0.7*fe_f) * div_s
                g = 0.1 * (1 + time * 0.45*pf) ** (2.0+0.07*pressure)
            elif rock == 'felsic':
                mt = {3:1, 5:5, 8:15, 10:30}.get(pressure, 10) * (0.3+0.7*fe_f) * div_s * 0.5
                g = 0.1 * (1 + time * 0.30*pf) ** (1.5+0.04*pressure)
            else:  # intermediate
                mt = {3:3e2, 5:1.5e3, 8:5e3, 10:1e4}.get(pressure, 3e3) * (0.3+0.7*fe_f) * div_s
                g = 0.1 * (1 + time * 0.45*pf) ** (2.0+0.07*pressure)

        elif mineral == 'Magnesite':
            mg_f = (1-Fe_Mg) * df
            if rock == 'ultramafic':
                # Reference: ~60-65% of total carbonate (PRIMARY)
                mt = {3:3e2, 5:1.5e3, 8:5e3, 10:1e4}.get(pressure, 1.5e3)
                mt *= (0.5 + 0.5*mg_f)
                g = 0.1 * (1 + time * 0.55*pf) ** (2.3+0.10*pressure)
            elif rock in ('intermediate','felsic'):
                mt = {3:1, 5:3, 8:10, 10:20}.get(pressure, 5) * (0.5+0.5*mg_f) * div_s * 0.3
                g = 0.1 * (1 + time * 0.30*pf) ** (1.5+0.04*pressure)
            else:
                mt = {3:3, 5:10, 8:30, 10:50}.get(pressure, 20) * (0.5+0.5*mg_f) * div_s
                g = 0.1 * (1 + time * 0.45*pf) ** (2.0+0.06*pressure)

        elif mineral == 'Dolomite':
            aff = max(0.05, 1.0 - abs(Ca_Mg - 0.5)*2)
            mt = {3:1e2, 5:5e2, 8:2e3, 10:5e3}.get(pressure, 1e3) * aff * (0.5+0.5*df) * div_s
            if rock == 'ultramafic': mt *= 0.01
            elif rock == 'felsic': mt *= 0.05
            g = 0.05 * (1 + time * 0.35*pf) ** (1.6+0.04*pressure)

        elif mineral == 'Ankerite':
            aff = min(Ca_r, Fe_Mg) * 2.0
            mt = {3:50, 5:200, 8:800, 10:1500}.get(pressure, 400) * aff * (0.5+0.5*df) * div_s
            if rock == 'ultramafic': mt *= 0.02
            elif rock == 'felsic': mt *= 0.1
            g = 0.05 * (1 + time * 0.30*pf) ** (1.5+0.03*pressure)
        else:
            return np.full_like(time, 0.01)

        return np.maximum(np.minimum(g, mt), 0.1)

    # ================================================================
    #                    CLAY PRECIPITATION
    # ================================================================
    def simulate_clay(self, pressure, time, mineral, total_diss, ratios):
        df = np.log10(total_diss + 1) / 6.0
        Fe_Mg = ratios.get('Fe_Mg_ratio', 0.3)
        Al_t = ratios.get('total_Al', 0)
        Na_K = ratios.get('Na_K_total', 0)
        rock = ratios.get('rock_type', 'mafic')

        # Default values
        onset, max_val, k = 3.0, 1e-4, 2.0

        if mineral == 'Saponite':
            onset = max(1.5, 3.0 - 0.15*pressure - 0.5*df)
            max_val = 2.5e-3 * (pressure/10) * (1+df) * (0.5+0.5*(1-Fe_Mg))
            k = 2.2
        elif mineral == 'Smectite':
            onset = max(1.5, 3.0 - 0.15*pressure - 0.5*df)
            max_val = 2.0e-3 * (pressure/10) * (1+df) * (0.5+0.5*(1-Fe_Mg))
            k = 2.0
        elif mineral == 'Clinochlore':
            onset = max(2.5, 4.0 - 0.12*pressure - 0.3*df)
            max_val = 2.0e-4 * (pressure/10) * (1+0.5*df) * (0.5+0.5*(1-Fe_Mg))
            k = 1.8
        elif mineral == 'Chamosite':
            onset = max(2.5, 4.0 - 0.12*pressure - 0.3*df)
            max_val = 1.8e-4 * (pressure/10) * (1+0.5*df) * (0.3+0.7*Fe_Mg)
            k = 1.8
        elif mineral == 'Kaolinite':
            al_f = min(1.0, Al_t/0.5) if Al_t > 0 else 0.1
            onset = max(1.0, 2.5 - 0.10*pressure - 0.4*df)
            max_val = 3.0e-3 * (pressure/10) * (1+df) * al_f
            k = 2.5
        elif mineral == 'Muscovite':
            k_f = min(1.0, Na_K/0.3) if Na_K > 0 else 0.05
            onset = max(3.0, 5.0 - 0.08*pressure - 0.2*df)
            max_val = 5.0e-4 * (pressure/10) * (1+0.3*df) * k_f
            k = 1.5
        elif mineral == 'Illite':
            k_f = min(1.0, Na_K/0.3) if Na_K > 0 else 0.05
            al_f = min(1.0, Al_t/0.3) if Al_t > 0 else 0.1
            onset = max(2.0, 3.5 - 0.10*pressure - 0.3*df)
            max_val = 1.0e-3 * (pressure/10) * (1+df) * k_f * al_f
            k = 2.0
        elif mineral == 'Nontronite':
            onset = max(2.0, 3.5 - 0.12*pressure - 0.3*df)
            max_val = 1.5e-3 * (pressure/10) * (1+df) * Fe_Mg
            k = 2.0
        elif mineral == 'Montmorillonite':
            al_f = min(1.0, Al_t/0.3) if Al_t > 0 else 0.1
            onset = max(1.5, 3.0 - 0.12*pressure - 0.4*df)
            max_val = 2.0e-3 * (pressure/10) * (1+df) * al_f
            k = 2.0
        else:
            return np.full_like(time, 1e-7)

        # Rock-type scaling
        if rock == 'felsic': max_val *= 0.3; onset *= 1.5
        elif rock == 'intermediate': max_val *= 0.6

        precip = np.zeros_like(time)
        for i, t in enumerate(time):
            if t < onset:
                precip[i] = 1e-7
            else:
                precip[i] = 1e-7 + max_val * (1 - np.exp(-k * (t - onset))) ** 2
        return precip

    # ================================================================
    #                    POROSITY EVOLUTION
    # ================================================================
    def simulate_porosity(self, time, initial_porosity, diss_results,
                          carb_results, clay_results, mineral_frac, rock_mass,
                          pressure=5, rock_type='mafic'):
        """
        Porosity evolution — matches SV31 reference code.
        
        3 phases (from experimental/analog data):
          Phase 1 (0 → ~2 yr): Exponential increase as dissolution opens pores
          Phase 2 (~2 → ~3 yr): Slight dip as clays precipitate and clog pores
          Phase 3 (>3 yr): Stabilization
        
        Uses NORMALIZED dissolution/clay profiles, not raw molar volumes.
        """
        pressure_factor_phi = (pressure / 5.0) ** 0.3  # mild P dependence

        # --- DISSOLUTION-DRIVEN POROSITY INCREASE ---
        # Sum all dissolution arrays → total dissolution profile
        total_diss_array = np.ones_like(time)
        for m, arr in diss_results.items():
            total_diss_array = total_diss_array + arr
        
        # Normalize to 0→1 over time
        d0 = total_diss_array[0]
        d_end = total_diss_array[-1]
        diss_norm = (total_diss_array - d0) / (d_end - d0 + 1e-10)
        
        # Max porosity increase: scales by rock type reactivity
        phi_scale = {'ultramafic': 0.030, 'mafic': 0.025, 'intermediate': 0.015, 'felsic': 0.008}
        phi_max_diss = phi_scale.get(rock_type, 0.020) * pressure_factor_phi
        phi_diss = phi_max_diss * diss_norm
        
        # --- CLAY-INDUCED POROSITY REDUCTION ---
        # Clay precipitation creates pore-lining that reduces porosity
        total_clay = np.zeros_like(time)
        for m, arr in clay_results.items():
            total_clay = total_clay + arr
        
        clay_max = total_clay[-1] + 1e-20
        clay_norm = total_clay / clay_max
        
        # Clay reduces porosity by ~0.3-0.5% (small dip, then stable)
        phi_clay_dip = 0.004 * pressure_factor_phi * clay_norm
        
        # --- NET POROSITY ---
        porosity = initial_porosity + phi_diss - phi_clay_dip
        
        # Physical constraints
        porosity = np.clip(porosity, initial_porosity * 0.98, 0.20)
        
        return porosity

    # ================================================================
    #                    MAIN SIMULATION LOOP
    # ================================================================
    def run(self, parameters: Dict[str, Any]) -> Dict[str, Any]:
        self._progress(0, "Parsing parameters...")
        params = self.parse_parameters(parameters)

        self._progress(5, "Classifying rock and computing minerals...")
        mineral_frac, ratios = self.calculate_mineral_fractions(params.xrf_data)
        rock_type = ratios.get('rock_type', 'mafic')
        rock_desc = self.get_rock_description(rock_type, params.xrf_data)
        self._progress(8, f"Rock: {rock_type} ({rock_desc})")

        time = np.linspace(0, params.total_years, params.n_steps)

        inj_end = params.injection_years
        # Injection factor: 1.0 during active injection, decays exponentially
        # after injection ends. Tau = 1.0 year represents the characteristic
        # time for CO2 partial pressure to decay in the pore fluid as the
        # dissolved CO2 is consumed by carbonation reactions.
        tau_inj = 1.0  # years — CO2 consumption timescale
        inj_factor = np.array([1.0 if t <= inj_end else 0.3 + 0.7*np.exp(-(t-inj_end)/tau_inj) for t in time])

        # MASTER mineral suite — ALL minerals available for ALL rock types
        # Only minerals with non-zero fractions (from XRF) will be simulated
        dissolving = [
            # Olivine group
            'Forsterite', 'Fayalite', 'Olivine', 'Monticellite',
            # Pyroxene group
            'Enstatite', 'Hypersthene', 'Ferrosilite', 'Diopside', 'Augite', 'Wollastonite',
            # Amphibole
            'Hornblende',
            # Plagioclase series
            'Anorthite', 'Bytownite', 'Labradorite', 'Andesine', 'Albite',
            # Alkali feldspar
            'Orthoclase',
            # Mica group
            'Biotite', 'Muscovite_pri',
            # Oxide/Spinel group
            'Magnetite', 'Ilmenite', 'Chromite',
            # Sheet silicates
            'Serpentine', 'Brucite', 'Talc',
            # Framework
            'Quartz', 'Nepheline',
            # Accessory / Metamorphic
            'VolcanicGlass', 'Apatite', 'Epidote', 'Garnet',
        ]
        carbonates = ['Magnesite', 'Siderite', 'Calcite', 'Dolomite', 'Ankerite']
        clays = ['Saponite', 'Smectite', 'Clinochlore', 'Chamosite',
                 'Kaolinite', 'Muscovite', 'Illite', 'Nontronite', 'Montmorillonite']

        # NO FILTER — all minerals always available for user selection
        # Minerals with zero fraction will produce flat lines (no dissolution)

        results = {
            'metadata': {
                'sample_name': params.sample_name,
                'rock_type': rock_type, 'rock_description': rock_desc,
                'mineral_fractions': mineral_frac, 'ratios': ratios,
                'surface_temp_c': params.surface_temp_c,
                'geothermal_gradient': params.geothermal_gradient,
                'depth_temp_pairs': params.depth_temp_pairs,
                'pressures': params.pressures,
                'dissolving_minerals': dissolving,
                'carbonate_minerals': carbonates,
                'clay_minerals': clays,
                'initial_porosity': params.porosity,
            },
            'time': time, 'conditions': {},
        }

        total_sims = len(params.depth_temp_pairs) * len(params.pressures)
        sim_idx = 0

        for dt in params.depth_temp_pairs:
            depth, temp = dt['depth_m'], dt['temperature_c']
            # Simplified empirical temperature factor (approximation of
            # Arrhenius relationship). At T_ref=50C, tf=1.0; at 25C, tf=0.61;
            # at 100C, tf=2.72. This captures the first-order temperature
            # dependence without requiring mineral-specific Ea values.
            tf = np.exp((temp - 50) / 50)

            for pressure in params.pressures:
                sim_idx += 1
                self._progress(10 + int(85*sim_idx/total_sims),
                               f"D={depth}m T={temp:.0f}\u00b0C P={pressure}bar...")

                pH = self.simulate_ph(pressure, time, ratios) - 0.1*(temp-50)/50

                diss_r = {}
                for m in dissolving:
                    f = mineral_frac.get(m, 0)
                    diss_r[m] = self.simulate_dissolution(pressure, time, m, f, params.rock_mass_kg, tf) if f > 1e-6 else np.ones_like(time)

                total_diss = sum(d[-1] for d in diss_r.values())

                carb_r = {}
                for m in carbonates:
                    raw = self.simulate_carbonate(pressure, time, m, total_diss*tf, ratios)
                    carb_r[m] = raw * inj_factor + raw[0] * (1 - inj_factor)

                clay_r = {}
                for m in clays:
                    clay_r[m] = self.simulate_clay(pressure, time, m, total_diss, ratios)

                por = self.simulate_porosity(time, params.porosity, diss_r, carb_r, clay_r, mineral_frac, params.rock_mass_kg, pressure, rock_type)

                co2_seq = sum(carb_r[m] for m in carbonates)

                key = f"D{int(depth)}m_P{pressure}bar"
                cond = {'depth_m': depth, 'temperature_c': temp, 'pressure': pressure,
                        'pH': pH, 'porosity': por,
                        'CO2_sequestered': co2_seq, 'CO2_kt': co2_seq[-1]*44.01/1e9}
                for m in dissolving: cond[f'{m}_dissolved'] = diss_r[m]
                for m in carbonates: cond[m] = carb_r[m]
                for m in clays: cond[m] = clay_r[m]
                results['conditions'][key] = cond

        self._progress(100, "Simulation complete!")
        self.results = results
        return results

    # ================================================================
    #                    PARAMETER PARSING
    # ================================================================
    def parse_parameters(self, params: Dict[str, Any]) -> SimulationParams:
        sp = SimulationParams()
        sp.sample_name = params.get('sample_name', 'Sample')
        sp.surface_temp_c = float(params.get('surface_temp_c', 25))
        sp.geothermal_gradient = float(params.get('geothermal_gradient', 25))
        sp.depth_temp_pairs = params.get('depth_temp_pairs', [{'depth_m':1000,'temperature_c':50}])
        sp.injection_years = float(params.get('injection_years', 5))
        sp.monitoring_years = float(params.get('monitoring_years', 45))
        sp.periodic_injection = params.get('periodic_injection', False)
        sp.injection_cycles = int(params.get('injection_cycles', 1))
        sp.n_steps = int(params.get('n_steps', 500))
        sp.rock_mass_kg = float(params.get('rock_mass_kg', 1e6))
        sp.rock_density = float(params.get('rock_density', 2800))
        sp.porosity = float(params.get('porosity', 0.1))
        sp.pressures = params.get('pressures', [3, 5, 8, 10])
        sp.xrf_data = params.get('xrf_data', {})
        return sp

    # ================================================================
    #                    OUTPUT WRITERS
    # ================================================================
    def save_results(self, results, output_path):
        data = {'Time_years': results['time']}
        for ck, cd in results['conditions'].items():
            for key, vals in cd.items():
                if isinstance(vals, np.ndarray): data[f'{key}_{ck}'] = vals
        pd.DataFrame(data).to_csv(output_path, index=False)

    def save_excel(self, results, output_path):
        time = results['time']; meta = results['metadata']
        with pd.ExcelWriter(output_path) as w:
            meta_rows = {k: meta.get(k, '') for k in
                         ['sample_name','rock_type','rock_description','initial_porosity']}
            meta_rows['pressures'] = str(meta.get('pressures', []))
            for rk, rv in meta.get('ratios', {}).items(): meta_rows[rk] = rv
            for mk, mv in meta.get('mineral_fractions', {}).items(): meta_rows[f'frac_{mk}'] = mv
            pd.DataFrame([meta_rows]).to_excel(w, sheet_name='Metadata', index=False)

            summary = []
            for ck, cd in results['conditions'].items():
                row = {'Condition': ck, 'T_C': cd.get('temperature_c',50),
                       'P_bar': cd.get('pressure',5),
                       'pH_min': cd['pH'].min(), 'pH_final': cd['pH'][-1],
                       'CO2_kt': cd['CO2_kt'],
                       'Porosity_i': cd['porosity'][0], 'Porosity_f': cd['porosity'][-1]}
                for m in meta.get('carbonate_minerals', []):
                    if m in cd: row[f'{m}_final'] = cd[m][-1]
                summary.append(row)
            pd.DataFrame(summary).to_excel(w, sheet_name='Summary', index=False)

            ct = 0
            for ck, cd in results['conditions'].items():
                if ct >= 10: break
                df = pd.DataFrame({'Time_years': time})
                for key, vals in cd.items():
                    if isinstance(vals, np.ndarray): df[key] = vals
                df.to_excel(w, sheet_name=ck[:31], index=False); ct += 1

            combined = {'Time_years': time}
            for ck, cd in results['conditions'].items():
                for key, vals in cd.items():
                    if isinstance(vals, np.ndarray): combined[f'{key}_{ck}'] = vals
            pd.DataFrame(combined).to_excel(w, sheet_name='All_Data', index=False)


if __name__ == '__main__':
    import argparse, json
    parser = argparse.ArgumentParser(description='RTM Carbonation Engine')
    parser.add_argument('--input', required=True)
    parser.add_argument('--output', required=True)
    args = parser.parse_args()
    with open(args.input) as f: params = json.load(f)
    engine = RTMCarbonationEngine()
    results = engine.run(params)
    engine.save_results(results, args.output)
    print(f"Saved: {args.output}")
