"""Input compositions used in the paper (wt%) and the Oman pilot waters (mol/kgw)."""
# USGS reference dunite DTS-2b (USGS certificate of analysis: SiO2 39.4, Al2O3 0.45,
# Fe2O3(T) 7.76, MgO 49.4, CaO 0.12 wt%; Mn 830, Cr 15500, Ni 3780 ug/g).  Total iron is
# split with Fe3+/sum(Fe) = 0.117, the ratio of the certified FeO and Fe2O3 of DTS-1
# (same locality, Twin Sisters, Washington); Mn, Cr and Ni are given as oxides.
_FE2O3T, _F3 = 7.76, 0.117
DTS2B = {"SiO2": 39.4, "TiO2": 0.0, "Al2O3": 0.45, "Fe2O3": round(_FE2O3T * _F3, 3),
         "FeO": round(_FE2O3T * (1 - _F3) / 1.1113, 3), "MnO": 0.107, "MgO": 49.4, "CaO": 0.12,
         "Na2O": 0.0, "K2O": 0.0, "Cr2O3": 2.265, "NiO": 0.481, "P2O5": 0.0, "anhydrous": True}
# SV31: olivine-core analysis, Sung Valley complex (kept as a GUI preset; not used in the paper)
SV31 = {"SiO2": 40.01, "TiO2": 0.0, "Al2O3": 0.0, "FeO": 12.83, "Fe2O3": 0.0, "MnO": 0.60,
        "MgO": 45.38, "CaO": 0.79, "Na2O": 0.0, "K2O": 0.0, "NiO": 0.19, "P2O5": 0.0, "anhydrous": True}
# BA1B: serpentinised harzburgite, Oman Drilling Project Hole BA1B (total iron as Fe2O3;
# LOI not reported -> taken as 100 - sum of oxides)
_BA1B_OX = {"SiO2": 40.10, "TiO2": 0.01, "Al2O3": 0.80, "Fe2O3": 8.10, "MnO": 0.12, "MgO": 43.50,
            "CaO": 1.20, "Na2O": 0.02, "K2O": 0.01}
BA1B = dict(_BA1B_OX, LOI=round(100.0 - sum(_BA1B_OX.values()), 2))
# USGS reference basalt BHVO-1 (FeO and Fe2O3 certified separately)
BHVO1 = {"SiO2": 49.94, "TiO2": 2.71, "Al2O3": 13.80, "Fe2O3": 2.82, "FeO": 8.58, "MnO": 0.17,
         "MgO": 7.23, "CaO": 11.40, "Na2O": 2.26, "K2O": 0.52, "P2O5": 0.273}
# USGS reference granite G-2
G2 = {"SiO2": 69.14, "TiO2": 0.48, "Al2O3": 15.39, "Fe2O3": 1.07, "FeO": 1.46, "MnO": 0.03,
      "MgO": 0.75, "CaO": 1.96, "Na2O": 4.08, "K2O": 4.48, "P2O5": 0.14}
# Oman pilot (Matter et al., 2025): injectate and formation water, mol/kgw.  Bromide is the
# tracer and is carried as its own component; Cl is the ion adjusted for electroneutrality.
OMAN_INJECTATE = {"pH": 4.10, "C": 122.3e-3, "Ca": 1.73e-3, "Mg": 0.55e-3, "Na": 2.23e-3,
                  "Si": 0.004e-3, "Br": 4.42e-3}
OMAN_FORMATION = {"pH": 11.02, "C": 0.1548e-3, "Ca": 3.61e-3, "Mg": 0.002e-3, "Na": 5.49e-3,
                  "Si": 0.012e-3}

# Presets offered by the graphical interface
PRESETS = {
    "USGS DTS-2b dunite": DTS2B,
    "Oman BA1B harzburgite": BA1B,
    "USGS BHVO-1 basalt": BHVO1,
    "USGS G-2 granite": G2,
    "SV31 olivine (Sung Valley)": SV31,
}
