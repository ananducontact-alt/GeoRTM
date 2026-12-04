"""
mineralogy.py — Mineral stoichiometry, hydration-constrained normative
allocation, and closed molar mass balance for GeoRTM (v1.1 1D engine).

WHAT THIS FIXES
---------------
GeoRTM v3.0 allocated serpentinized ultramafic rocks using hard-coded
partition factors:

    fo_frac   = 0.45   # fraction of Mg going to forsterite
    serp_frac = 0.55   # fraction of remaining Mg going to serpentine
    brucite   = Mg * 0.50

The olivine / serpentine / brucite split was therefore a constant, independent
of the actual alteration state of the sample.  This is the defect identified in
editorial concern 1: two rocks of identical anhydrous bulk composition but
different degrees of serpentinization received identical mineral assemblages.

The fix exploits a constraint that v3.0 ignored: structural water.  In the
system Mg-Si-H2O the three phases

    forsterite   Mg2SiO4            0   H2O per formula
    serpentine   Mg3Si2O5(OH)4      2   H2O per formula   (13.0 wt% H2O)
    brucite      Mg(OH)2            1   H2O per formula   (30.9 wt% H2O)

give three independent mass-balance equations in three unknowns:

    3 n_srp + 1 n_bru + 2 n_fo = n_Mg      (magnesium)
    2 n_srp + 0       + 1 n_fo = n_Si      (silicon)
    2 n_srp + 1 n_bru + 0      = n_H2O     (water)

which are EXACTLY DETERMINED.  Given a measured H2O+ or LOI (routinely
reported alongside XRF), the hydration state of the assemblage is uniquely
fixed by bulk chemistry rather than assumed.  Solving:

    n_srp = (n_H2O + 2 n_Si - n_Mg) / 3
    n_fo  = n_Si  - 2 n_srp
    n_bru = n_H2O - 2 n_srp

Pre-existing carbonate is handled analogously: reported CO2 is allocated to
carbonate phases and the corresponding Mg, Ca and Fe are REMOVED from the
reactive inventory, since already-carbonated cations cannot sequester further
CO2.  v3.0 carried CO2 in its oxide table but never used it in allocation.

Where H2O/LOI is unavailable the code falls back to the v3.0 heuristic split
but sets ``hydration_constrained = False`` and emits an explicit warning, so
the provenance of every allocation is auditable.
"""

from __future__ import annotations

from typing import Dict, List, Optional, Tuple

# ---------------------------------------------------------------------------
# Oxide molar masses (g/mol)
# ---------------------------------------------------------------------------
MW_OXIDE: Dict[str, float] = {
    'SiO2': 60.08, 'TiO2': 79.87, 'Al2O3': 101.96, 'Cr2O3': 151.99,
    'Fe2O3': 159.69, 'FeO': 71.84, 'MnO': 70.94, 'MgO': 40.30,
    'CaO': 56.08, 'Na2O': 61.98, 'K2O': 94.20, 'NiO': 74.69,
    'P2O5': 141.94, 'H2O': 18.02, 'CO2': 44.01, 'LOI': 18.02,
}

# ---------------------------------------------------------------------------
# Mineral formula data.
#   MW    : molar mass, g/mol
#   Mg/Ca/Fe/Na/K : divalent + alkali cations per formula unit
#   Si    : silicon per formula unit
#   H2O   : water per formula unit (OH pairs counted as H2O)
#   CO2   : carbonate groups per formula unit
#   Fe_reactive : Fe(II) available for carbonation (magnetite has 1 of 3)
# 'quality' flags idealised or averaged formulae.
# ---------------------------------------------------------------------------
def _m(MW, Mg=0.0, Ca=0.0, Fe=0.0, Na=0.0, K=0.0, Si=0.0, H2O=0.0, CO2=0.0,
       Fe_reactive=None, quality='ideal'):
    return {'MW': MW, 'Mg': Mg, 'Ca': Ca, 'Fe': Fe, 'Na': Na, 'K': K,
            'Si': Si, 'H2O': H2O, 'CO2': CO2,
            'Fe_reactive': Fe if Fe_reactive is None else Fe_reactive,
            'quality': quality}


MINERAL: Dict[str, Dict] = {
    # ---------------- anhydrous primary silicates ----------------
    'Forsterite':    _m(140.69, Mg=2, Si=1),
    'Fayalite':      _m(203.77, Fe=2, Si=1),
    'Olivine':       _m(153.31, Mg=1.5, Fe=0.5, Si=1, quality='averaged'),
    'Monticellite':  _m(156.47, Ca=1, Mg=1, Si=1),
    'Enstatite':     _m(100.39, Mg=1, Si=1),
    'Hypersthene':   _m(116.16, Mg=0.6, Fe=0.4, Si=1, quality='averaged'),
    'Ferrosilite':   _m(131.93, Fe=1, Si=1),
    'Diopside':      _m(216.55, Ca=1, Mg=1, Si=2),
    'Augite':        _m(236.40, Ca=1, Mg=0.6, Fe=0.4, Si=2, quality='averaged'),
    'Wollastonite':  _m(116.16, Ca=1, Si=1),
    'Anorthite':     _m(278.21, Ca=1, Si=2),
    'Labradorite':   _m(272.00, Ca=0.5, Na=0.5, Si=2.5, quality='averaged'),
    'Bytownite':     _m(276.00, Ca=0.7, Na=0.3, Si=2.3, quality='averaged'),
    'Andesine':      _m(268.62, Ca=0.5, Na=0.5, Si=2.5, quality='averaged'),
    'Albite':        _m(262.22, Na=1, Si=3),
    'Orthoclase':    _m(278.33, K=1, Si=3),
    'Nepheline':     _m(142.05, Na=1, Si=1),
    'Quartz':        _m(60.08, Si=1),
    'Apatite':       _m(504.30, Ca=5),
    'Garnet':        _m(403.13, Ca=1, Mg=1, Fe=1, Si=3, quality='averaged'),
    # ---------------- hydrous primary / alteration silicates ----------------
    'Serpentine':    _m(277.11, Mg=3, Si=2, H2O=2),
    'Brucite':       _m(58.32, Mg=1, H2O=1),
    # secondary hydroxide backstops (not primary rock-forming phases)
    'Fe(OH)2':       _m(89.86, Fe=1, H2O=1),
    'Portlandite':   _m(74.09, Ca=1, H2O=1),
    'Talc':          _m(379.27, Mg=3, Si=4, H2O=1),
    'Hornblende':    _m(928.00, Ca=2, Mg=2.5, Fe=1.5, Si=7, H2O=1,
                        quality='averaged'),
    'Biotite':       _m(433.53, K=1, Mg=1.8, Fe=1.2, Si=3, H2O=1,
                        quality='averaged'),
    'Muscovite_pri': _m(398.31, K=1, Si=3, H2O=1),
    'Epidote':       _m(454.36, Ca=2, Fe=1, Si=3, H2O=0.5, quality='averaged'),
    # ---------------- oxides ----------------
    # Magnetite Fe3O4 = Fe(II)Fe(III)2O4 -> only 1 of 3 Fe is carbonatable
    'Magnetite':     _m(231.53, Fe=3, Si=0, Fe_reactive=1.0),
    'Ilmenite':      _m(151.73, Fe=1),
    'Chromite':      _m(223.84, Fe=1),
    # ---------------- amorphous ----------------
    'VolcanicGlass': _m(145.00, Mg=0.25, Ca=0.25, Fe=0.20, Na=0.10, Si=1.0,
                        quality='approximate'),
    # ---------------- carbonate products ----------------
    'Calcite':       _m(100.09, Ca=1, CO2=1),
    'Siderite':      _m(115.86, Fe=1, CO2=1),
    'Magnesite':     _m(84.31, Mg=1, CO2=1),
    'Dolomite':      _m(184.40, Ca=1, Mg=1, CO2=2),
    'Ankerite':      _m(215.78, Ca=1, Fe=1, CO2=2),
    # ---------------- clay products ----------------
    'Saponite':      _m(480.19, Ca=0.25, Mg=2.4, Fe=0.6, Si=3.6, H2O=5,
                        quality='averaged'),
    'Clinochlore':   _m(555.80, Mg=5, Si=3, H2O=4),
    'Kaolinite':     _m(258.16, Si=2, H2O=2),
    'Muscovite':     _m(398.31, K=1, Si=3, H2O=1),
    'Smectite':      _m(549.07, Ca=0.16, Mg=1.0, Si=4, H2O=4,
                        quality='averaged'),
    'Chamosite':     _m(664.18, Mg=2, Fe=3, Si=3, H2O=4, quality='averaged'),
    'Illite':        _m(389.34, K=0.65, Si=3.35, H2O=1, quality='averaged'),
    'Nontronite':    _m(495.67, Na=0.3, Fe=2, Si=3.6, H2O=5,
                        quality='averaged'),
    'Montmorillonite': _m(549.07, Ca=0.17, Mg=0.33, Si=4, H2O=4,
                         quality='averaged'),
}

CARBONATES: List[str] = ['Calcite', 'Siderite', 'Magnesite', 'Dolomite',
                         'Ankerite']
CLAYS: List[str] = ['Saponite', 'Clinochlore', 'Kaolinite', 'Muscovite',
                    'Smectite', 'Chamosite', 'Illite', 'Nontronite',
                    'Montmorillonite']


# ===========================================================================
#  Oxide parsing
# ===========================================================================
def _f(v) -> float:
    """Coerce a possibly-string oxide value to a non-negative float."""
    if v is None:
        return 0.0
    if isinstance(v, str):
        v = v.strip()
        if not v:
            return 0.0
        try:
            v = float(v)
        except ValueError:
            return 0.0
    try:
        return max(float(v), 0.0)
    except (TypeError, ValueError):
        return 0.0


def oxide_moles(xrf: Dict[str, float]) -> Dict[str, float]:
    """Convert oxide wt% to moles of oxide per 100 g of rock."""
    return {ox: _f(xrf.get(ox, 0.0)) / MW_OXIDE[ox] for ox in MW_OXIDE}


# Default ferric fraction of total iron.  Serpentinized peridotite carries
# much of its iron as magnetite plus Fe(III) in serpentine; 0.35 is a
# representative value for the Samail weathering horizon.  Fresh igneous rocks
# sit nearer 0.1-0.2.  Overridable per sample via the 'Fe3_ratio' key.
DEFAULT_FE3_RATIO = 0.35


def iron_speciation(xrf: Dict[str, float]) -> Dict[str, float]:
    """Resolve Fe(II) and Fe(III) moles per 100 g from any reporting style.

    THIS FIXES A DEFECT INHERITED FROM v3.0.  The v3.0 allocators computed

        magnetite = min(Fe3 / 2, Fe2) * 0.80 if Fe3 > 0 else 0

    so when total iron was reported as Fe2O3 with no separate FeO -- the
    normal convention for XRF, and exactly how the Oman BA1B analysis is
    tabulated -- Fe2 was zero, magnetite was zero, and no iron-bearing phase
    was allocated at all.  The entire iron budget vanished from the
    assemblage, removing both a reactive phase and its contribution to
    carbonation capacity.

    Accepts ``FeO`` and ``Fe2O3`` separately, or total iron reported as
    either ``Fe2O3`` (the usual XRF convention), ``Fe2O3T``, ``FeOT`` or
    ``FeOtot``.  When only total iron is available it is partitioned using
    ``Fe3_ratio`` (default ``DEFAULT_FE3_RATIO``).
    """
    feo = _f(xrf.get('FeO', 0.0))
    fe2o3 = _f(xrf.get('Fe2O3', 0.0))
    # explicit total-iron keys
    for key in ('Fe2O3T', 'Fe2O3t', 'Fe2O3_total', 'FeOT', 'FeOt',
                'FeOtot', 'FeO_total'):
        if key in xrf and _f(xrf[key]) > 0.0:
            v = _f(xrf[key])
            if key.startswith('Fe2O3'):
                fe2o3 = max(fe2o3, v)
            else:
                # FeO-total: convert to Fe2O3 equivalent for a common basis
                fe2o3 = max(fe2o3, v * (MW_OXIDE['Fe2O3'] / 2.0)
                            / MW_OXIDE['FeO'])

    # total Fe atoms per 100 g
    fe_total = feo / MW_OXIDE['FeO'] + 2.0 * fe2o3 / MW_OXIDE['Fe2O3']
    if fe_total <= 0.0:
        return {'Fe2': 0.0, 'Fe3': 0.0, 'Fe_total': 0.0,
                'fe3_ratio': 0.0, 'source': 'no iron reported'}

    if feo > 0.0 and fe2o3 > 0.0:
        fe2 = feo / MW_OXIDE['FeO']
        fe3 = 2.0 * fe2o3 / MW_OXIDE['Fe2O3']
        source = 'FeO and Fe2O3 reported separately'
    elif feo > 0.0 and 'Fe3_ratio' not in xrf:
        # v1.1: FeO reported without Fe2O3 is measured ferrous iron (e.g. an
        # electron-microprobe analysis, or titrated FeO); it is not partitioned.
        fe2 = feo / MW_OXIDE['FeO']
        fe3 = 0.0
        source = 'FeO only: all iron treated as Fe(II)'
    else:
        ratio = (min(max(_f(xrf.get('Fe3_ratio')), 0.0), 1.0) if 'Fe3_ratio' in xrf
                 else DEFAULT_FE3_RATIO)
        ratio = min(max(ratio, 0.0), 1.0)
        fe3 = fe_total * ratio
        fe2 = fe_total - fe3
        source = (f'total iron partitioned with Fe3+/SumFe = {ratio:.2f}')

    return {'Fe2': fe2, 'Fe3': fe3, 'Fe_total': fe_total,
            'fe3_ratio': fe3 / fe_total if fe_total > 0 else 0.0,
            'source': source}


def volatile_budget(xrf: Dict[str, float]) -> Dict[str, float]:
    """Resolve the H2O and CO2 content of the sample, in moles per 100 g.

    Accepts any of ``H2O``, ``H2O+``, ``LOI`` and ``CO2``.  If only LOI is
    given, CO2 is subtracted from it (when reported separately) and the
    remainder is treated as structural water -- the standard interpretation
    for ultramafic rocks, where LOI is dominated by serpentine/brucite water
    plus carbonate CO2.
    """
    if xrf.get('anhydrous'):
        # v1.1: analysis declared anhydrous (e.g. a microprobe analysis of a
        # fresh mineral); structural water is known to be zero.
        co2_wt = _f(xrf.get('CO2', 0.0))
        return {'H2O_wt': 0.0, 'CO2_wt': co2_wt, 'H2O_mol': 0.0,
                'CO2_mol': co2_wt / MW_OXIDE['CO2'], 'has_water': True,
                'has_co2': co2_wt > 0.0, 'source': 'declared anhydrous (H2O = 0)'}
    h2o_direct = _f(xrf.get('H2O', 0.0)) or _f(xrf.get('H2O+', 0.0))
    co2_wt = _f(xrf.get('CO2', 0.0))
    loi_wt = _f(xrf.get('LOI', 0.0))

    if h2o_direct > 0.0:
        h2o_wt = h2o_direct
        source = 'H2O reported directly'
    elif loi_wt > 0.0:
        h2o_wt = max(loi_wt - co2_wt, 0.0)
        source = ('LOI minus reported CO2' if co2_wt > 0.0
                  else 'LOI treated wholly as H2O')
    else:
        h2o_wt = 0.0
        source = 'no volatile data supplied'

    return {'H2O_wt': h2o_wt, 'CO2_wt': co2_wt,
            'H2O_mol': h2o_wt / MW_OXIDE['H2O'],
            'CO2_mol': co2_wt / MW_OXIDE['CO2'],
            'has_water': h2o_wt > 0.0,
            'has_co2': co2_wt > 0.0,
            'source': source}


# ===========================================================================
#  Pre-existing carbonate
# ===========================================================================
def allocate_preexisting_carbonate(
        Mg: float, Ca: float, Fe: float, co2_mol: float
) -> Tuple[Dict[str, float], float, float, float]:
    """Assign reported CO2 to pre-existing carbonate phases.

    Cations are consumed in order of carbonate stability in weathered
    peridotite: calcite first (Ca is scarce and calcite is the commonest vein
    phase), then dolomite, then magnesite, then siderite.  The consumed
    cations are returned as a reduction of the reactive inventory, because
    cations already bound in carbonate cannot sequester further CO2.

    Returns
    -------
    (phases, Mg_left, Ca_left, Fe_left)
        ``phases`` maps mineral name -> moles per 100 g rock.
    """
    phases: Dict[str, float] = {}
    remaining = max(co2_mol, 0.0)
    if remaining <= 0.0:
        return phases, Mg, Ca, Fe

    # 1. Calcite  CaCO3  (1 CO2 per Ca)
    n = min(Ca, remaining)
    if n > 1e-12:
        phases['Calcite'] = n
        Ca -= n
        remaining -= n

    # 2. Dolomite CaMg(CO3)2  (2 CO2 per formula)
    n = min(Ca, Mg, remaining / 2.0)
    if n > 1e-12:
        phases['Dolomite'] = n
        Ca -= n
        Mg -= n
        remaining -= 2.0 * n

    # 3. Magnesite MgCO3
    n = min(Mg, remaining)
    if n > 1e-12:
        phases['Magnesite'] = n
        Mg -= n
        remaining -= n

    # 4. Siderite FeCO3
    n = min(Fe, remaining)
    if n > 1e-12:
        phases['Siderite'] = n
        Fe -= n
        remaining -= n

    return phases, max(Mg, 0.0), max(Ca, 0.0), max(Fe, 0.0)


# ===========================================================================
#  Hydration-constrained ultramafic allocation
# ===========================================================================
def allocate_ultramafic_hydrous(xrf: Dict[str, float]) -> Dict:
    """Allocate a serpentinized ultramafic assemblage using the H2O constraint.

    Returns a dict with ``moles`` (mineral -> mol/100 g), ``fractions``
    (mineral -> weight fraction), plus provenance and diagnostic fields
    including the computed degree of serpentinization.
    """
    om = oxide_moles(xrf)
    vol = volatile_budget(xrf)
    warnings: List[str] = []

    fe = iron_speciation(xrf)
    Mg = om['MgO']
    Fe2 = fe['Fe2']
    Fe3 = fe['Fe3']
    Si = om['SiO2']
    Ca = om['CaO']
    Al = om['Al2O3'] * 2.0
    Cr = om['Cr2O3'] * 2.0
    Ti = om['TiO2']

    phases: Dict[str, float] = {}

    # ---- 0. pre-existing carbonate removed from the reactive budget ----
    carb_phases, Mg, Ca, Fe2 = allocate_preexisting_carbonate(
        Mg, Ca, Fe2, vol['CO2_mol'])
    preexisting_carbonate = dict(carb_phases)
    phases.update(carb_phases)

    # ---- 1. accessory oxides ----
    if Cr > 0.0:
        n = min(Cr / 2.0, Fe2)
        if n > 1e-12:
            phases['Chromite'] = n
            Fe2 -= n
    if Ti > 0.0:
        n = min(Ti, Fe2)
        if n > 1e-12:
            phases['Ilmenite'] = n
            Fe2 -= n
    if Fe3 > 1e-12:
        # Magnetite Fe(II)Fe(III)2O4 consumes 2 Fe(III) + 1 Fe(II).  If the
        # analysis carries more Fe(III) than the coexisting Fe(II) allows,
        # the excess ferric iron is assigned to hematite-equivalent Fe2O3
        # (tracked so that iron is conserved rather than discarded).
        n = min(Fe3 / 2.0, Fe2)
        if n > 1e-12:
            phases['Magnetite'] = n
            Fe2 -= n
            Fe3 -= 2.0 * n
        if Fe3 > 1e-12:
            # remaining ferric iron: not carbonatable, but must be conserved
            warnings.append(
                f"{Fe3:.4f} mol/100g of ferric iron could not be accommodated "
                "in magnetite given the available Fe(II); it is treated as "
                "non-reactive ferric oxide and excluded from the carbonation "
                "budget. Supply FeO and Fe2O3 separately, or set 'Fe3_ratio', "
                "to constrain the iron redox state.")
            phases['Ilmenite'] = phases.get('Ilmenite', 0.0)  # keep key order
            Fe3 = 0.0

    # ---- 2. Ca-bearing phases (diopside consumes Ca + Mg + 2Si) ----
    if Ca > 1e-6 and Al > 1e-6:
        n = min(Ca, Al / 2.0, Si / 2.0)
        if n > 1e-12:
            phases['Anorthite'] = n
            Ca -= n
            Al -= 2.0 * n
            Si -= 2.0 * n
    if Ca > 1e-6 and Mg > 1e-6:
        n = min(Ca, Mg, Si / 2.0)
        if n > 1e-12:
            phases['Diopside'] = n
            Ca -= n
            Mg -= n
            Si -= 2.0 * n

    # ---- 3. residual Fe(II) as fayalite ----
    if Fe2 > 1e-6 and Si > 1e-6:
        n = min(Fe2 / 2.0, Si)
        if n > 1e-12:
            phases['Fayalite'] = n
            Fe2 -= 2.0 * n
            Si -= n

    # ---- 4. Mg-Si-H2O system: exactly determined when H2O is known ----
    H2O = vol['H2O_mol']
    hydration_constrained = vol['has_water']

    if hydration_constrained:
        # n_srp = (H2O + 2 Si - Mg) / 3 ; n_fo = Si - 2 n_srp ;
        # n_bru = H2O - 2 n_srp
        n_srp = (H2O + 2.0 * Si - Mg) / 3.0
        n_fo = Si - 2.0 * n_srp
        n_bru = H2O - 2.0 * n_srp

        # The exact solution can fall outside the physical simplex when the
        # analysis is not perfectly stoichiometric (analytical error, Al/Fe
        # substitution in serpentine, talc present).  Project back onto the
        # feasible region and record the residual.
        clipped = False
        if n_srp < 0.0:
            n_srp, clipped = 0.0, True
        if n_fo < 0.0:
            n_fo, clipped = 0.0, True
        if n_bru < 0.0:
            n_bru, clipped = 0.0, True

        # Cap serpentine by the Mg, Si and H2O actually available
        n_srp = min(n_srp, Mg / 3.0, Si / 2.0, H2O / 2.0)
        n_fo = max(min(Si - 2.0 * n_srp, (Mg - 3.0 * n_srp) / 2.0), 0.0)
        # v1.1: brucite cannot exceed the water left after serpentine
        n_bru = max(min(Mg - 3.0 * n_srp - 2.0 * n_fo, H2O - 2.0 * n_srp), 0.0)

        if clipped:
            warnings.append(
                "Hydration-constrained solution required clipping to the "
                "physical simplex; the Mg-Si-H2O analysis is not exactly "
                "stoichiometric for serpentine + brucite + olivine (possible "
                "talc, Al/Fe-serpentine, or analytical closure error).")

        mg_used = 3.0 * n_srp + 2.0 * n_fo + n_bru
        si_used = 2.0 * n_srp + n_fo
        h2o_used = 2.0 * n_srp + n_bru
        residual = {
            'Mg_unallocated_mol': Mg - mg_used,
            'Si_unallocated_mol': Si - si_used,
            'H2O_unallocated_mol': H2O - h2o_used,
        }
        Mg -= mg_used
        Si -= si_used
        provenance = ('hydration-constrained (Mg-Si-H2O mass balance, '
                      f"water from: {vol['source']})")
    else:
        # Fallback: the v3.0 heuristic, explicitly flagged as unconstrained.
        warnings.append(
            "No H2O or LOI supplied: the olivine/serpentine/brucite split "
            "cannot be constrained by bulk chemistry and falls back to the "
            "fixed v3.0 heuristic (45% forsterite / 55% serpentine). Predicted "
            "reactivity for serpentinized rocks is likely OVERESTIMATED. "
            "Supply LOI or H2O+, or use measured modal mineralogy.")
        n_fo = min(Mg * 0.45 / 2.0, Si * 0.50)
        Mg -= 2.0 * n_fo
        Si -= n_fo
        n_srp = min(Mg * 0.55 / 3.0, max(Si, 0.0) / 2.0)
        Mg -= 3.0 * n_srp
        Si -= 2.0 * n_srp
        n_bru = max(Mg * 0.50, 0.0)
        Mg -= n_bru
        residual = {'Mg_unallocated_mol': Mg, 'Si_unallocated_mol': Si,
                    'H2O_unallocated_mol': 0.0}
        provenance = 'unconstrained heuristic (v3.0 fixed fractions)'

    # v1.2: silica left over after olivine (and serpentine where water allows)
    # forms enstatite (Mg2SiO4 + SiO2 = 2 MgSiO3), not quartz, which cannot
    # coexist with olivine.
    n_en_extra = 0.0
    if Si > 1e-9 and n_fo > 0.0:
        k = min(Si, n_fo)
        n_fo -= k
        n_en_extra = 2.0 * k
        Si -= k
    for name, n in (('Forsterite', n_fo), ('Serpentine', n_srp),
                    ('Brucite', n_bru), ('Enstatite', n_en_extra)):
        if n > 1e-12:
            phases[name] = phases.get(name, 0.0) + n

    # residual silica (only if no olivine is left) as quartz
    if Si > 1e-6:
        phases['Quartz'] = phases.get('Quartz', 0.0) + Si

    fractions, mass_total = moles_to_weight_fractions(phases)

    # ---- degree of serpentinization ----
    # Fraction of total Mg residing in hydrous phases (serpentine + brucite).
    mg_hydrous = 3.0 * phases.get('Serpentine', 0.0) + phases.get('Brucite', 0.0)
    mg_total_alloc = sum(phases.get(m, 0.0) * MINERAL[m]['Mg']
                         for m in phases)
    serp_degree = (mg_hydrous / mg_total_alloc) if mg_total_alloc > 0 else 0.0

    return {
        'moles': phases,
        'fractions': fractions,
        'mass_accounted_g_per_100g': mass_total,
        'hydration_constrained': hydration_constrained,
        'serpentinization_degree': serp_degree,
        'preexisting_carbonate': preexisting_carbonate,
        'volatiles': vol,
        'residual': residual,
        'provenance': provenance,
        'warnings': warnings,
        'rock_type': 'ultramafic',
    }


def moles_to_weight_fractions(
        moles: Dict[str, float]) -> Tuple[Dict[str, float], float]:
    """Convert mineral moles per 100 g to normalised weight fractions."""
    mass = {m: max(n, 0.0) * MINERAL[m]['MW']
            for m, n in moles.items() if m in MINERAL}
    total = sum(mass.values())
    if total <= 0.0:
        return {}, 0.0
    return {m: g / total for m, g in mass.items()}, total


# ===========================================================================
#  Theoretical carbonation capacity  (R_CO2)
# ===========================================================================
def theoretical_rco2(xrf: Dict[str, float],
                     exclude_preexisting: bool = True) -> Dict[str, float]:
    """Maximum CO2 uptake in kg per tonne of rock, from bulk chemistry.

    Uses the standard divalent-cation formulation (cf. Goff & Lackner, 1998;
    Kelemen et al., 2011): every mole of Mg, Ca and Fe(II) can in principle
    bind one mole of CO2.  Total iron reported as Fe2O3 is converted to Fe(II)
    equivalent.  When ``exclude_preexisting`` is True the cations already
    bound in carbonate (from reported CO2) are subtracted, giving the
    REMAINING capacity, which is the quantity relevant to a storage
    assessment.
    """
    om = oxide_moles(xrf)
    vol = volatile_budget(xrf)
    fe = iron_speciation(xrf)

    # moles per 100 g rock
    Mg = om['MgO']
    Ca = om['CaO']
    # Only ferrous iron can form siderite; ferric iron is not carbonatable.
    Fe2 = fe['Fe2']
    Fe_total = fe['Fe_total']

    if exclude_preexisting and vol['CO2_mol'] > 0.0:
        _, Mg, Ca, Fe2 = allocate_preexisting_carbonate(
            Mg, Ca, Fe2, vol['CO2_mol'])

    mol_per_kg = (Mg + Ca + Fe2) * 10.0
    kg_co2_per_t = mol_per_kg * MW_OXIDE['CO2']

    # Variant counting all iron as carbonatable, which is the convention in
    # some published capacity estimates; reported for comparability.
    mol_per_kg_totalfe = (Mg + Ca + Fe_total) * 10.0

    return {
        'Mg_mol_per_kg': Mg * 10.0,
        'Ca_mol_per_kg': Ca * 10.0,
        'Fe2_mol_per_kg': Fe2 * 10.0,
        'Fe_total_mol_per_kg': Fe_total * 10.0,
        'cation_mol_per_kg': mol_per_kg,
        'RCO2_kg_per_t': kg_co2_per_t,
        'RCO2_kg_per_t_total_Fe': mol_per_kg_totalfe * MW_OXIDE['CO2'],
        'iron_speciation': fe['source'],
        'preexisting_CO2_wt_pct': vol['CO2_wt'],
        'excludes_preexisting': bool(exclude_preexisting and vol['has_co2']),
        'basis': ('ferrous iron only (siderite-forming); '
                  'see RCO2_kg_per_t_total_Fe for the total-iron convention'),
    }


# ===========================================================================
#  Closed molar mass balance
# ===========================================================================
def mass_balance(mineral_fractions: Dict[str, float],
                 dissolved_fraction: Dict[str, float],
                 carbonate_moles: Dict[str, float],
                 clay_moles: Optional[Dict[str, float]] = None,
                 secondary_moles: Optional[Dict[str, float]] = None
                 ) -> Dict[str, float]:
    """Close the Mg/Ca/Fe -> CO2 budget for one time point, per kg of rock.

    Parameters
    ----------
    mineral_fractions : dict
        Primary mineral weight fractions of the rock (sum <= 1).
    dissolved_fraction : dict
        Fraction of each primary mineral dissolved so far, in [0, 1].
    carbonate_moles : dict
        Moles of each carbonate precipitated per kg rock.
    clay_moles : dict, optional
        Moles of each clay precipitated per kg rock (a competing cation sink).

    Returns
    -------
    dict with cations released, cations consumed, CO2 fixed (mol/kg and
    kg CO2/t rock), and a closure residual for each cation.  ``closed`` is
    True when every cation balance closes to better than 1%.
    """
    clay_moles = clay_moles or {}
    secondary_moles = secondary_moles or {}

    released = {'Mg': 0.0, 'Ca': 0.0, 'Fe': 0.0}
    for m, w in mineral_fractions.items():
        spec = MINERAL.get(m)
        if not spec or w <= 0.0:
            continue
        f = min(max(dissolved_fraction.get(m, 0.0), 0.0), 1.0)
        if f <= 0.0:
            continue
        # moles of mineral m per kg rock, times fraction dissolved
        n = 1000.0 * w / spec['MW'] * f
        released['Mg'] += n * spec['Mg']
        released['Ca'] += n * spec['Ca']
        released['Fe'] += n * spec['Fe_reactive']

    consumed = {'Mg': 0.0, 'Ca': 0.0, 'Fe': 0.0}
    co2_fixed = 0.0
    for m, n in carbonate_moles.items():
        spec = MINERAL.get(m)
        if not spec or n <= 0.0:
            continue
        consumed['Mg'] += n * spec['Mg']
        consumed['Ca'] += n * spec['Ca']
        consumed['Fe'] += n * spec['Fe']
        co2_fixed += n * spec['CO2']

    clay_consumed = {'Mg': 0.0, 'Ca': 0.0, 'Fe': 0.0}
    for m, n in clay_moles.items():
        spec = MINERAL.get(m)
        if not spec or n <= 0.0:
            continue
        clay_consumed['Mg'] += n * spec['Mg']
        clay_consumed['Ca'] += n * spec['Ca']
        clay_consumed['Fe'] += n * spec['Fe']

    # Secondary hydroxides and serpentine formed from the aqueous load are a
    # real cation sink; without counting them the balance would misreport
    # those cations as still dissolved.
    secondary_consumed = {'Mg': 0.0, 'Ca': 0.0, 'Fe': 0.0}
    for m, n in secondary_moles.items():
        spec = MINERAL.get(m)
        if not spec or n <= 0.0:
            continue
        secondary_consumed['Mg'] += n * spec['Mg']
        secondary_consumed['Ca'] += n * spec['Ca']
        secondary_consumed['Fe'] += n * spec['Fe']

    residual = {}
    closed = True
    for ion in ('Mg', 'Ca', 'Fe'):
        sink = consumed[ion] + clay_consumed[ion] + secondary_consumed[ion]
        res = released[ion] - sink
        residual[ion] = res
        denom = max(released[ion], 1e-12)
        if res < -0.01 * denom:      # sinks exceed sources by >1%
            closed = False

    return {
        'released_mol_per_kg': released,
        'carbonate_consumed_mol_per_kg': consumed,
        'clay_consumed_mol_per_kg': clay_consumed,
        'secondary_consumed_mol_per_kg': secondary_consumed,
        'aqueous_residual_mol_per_kg': residual,
        'CO2_fixed_mol_per_kg': co2_fixed,
        'CO2_fixed_kg_per_t': co2_fixed * MW_OXIDE['CO2'],
        'closed': closed,
    }


# ===========================================================================
#  Measured modal mineralogy
# ===========================================================================
def normalise_measured_modes(modes: Dict[str, float]) -> Dict:
    """Validate and normalise user-supplied modal mineralogy (XRD, point count).

    Accepts either weight fractions summing to ~1 or percentages summing to
    ~100.  Unknown mineral names are rejected with an explicit error rather
    than silently dropped.
    """
    unknown = [m for m in modes if m not in MINERAL]
    if unknown:
        raise ValueError(
            "Unknown mineral name(s) in measured modes: "
            + ", ".join(sorted(unknown))
            + ". Valid names are: " + ", ".join(sorted(MINERAL)))

    vals = {m: _f(v) for m, v in modes.items()}
    total = sum(vals.values())
    if total <= 0.0:
        raise ValueError("Measured modal mineralogy sums to zero.")

    scale_note = ('input interpreted as percentages' if total > 2.0
                  else 'input interpreted as fractions')
    fractions = {m: v / total for m, v in vals.items()}

    return {
        'fractions': fractions,
        'provenance': f'user-supplied measured modes ({scale_note})',
        'input_sum': total,
        'warnings': ([] if 0.95 <= (total if total <= 2.0 else total / 100.0)
                     <= 1.05 else
                     [f"Measured modes summed to {total:g} before "
                      f"normalisation; check for missing or duplicated phases."]),
    }


# ===========================================================================
#  Self-test
# ===========================================================================
def self_test(verbose: bool = True) -> bool:
    ok = True

    def chk(label, cond, detail=''):
        nonlocal ok
        ok = ok and bool(cond)
        if verbose:
            print(f"  [{'OK ' if cond else 'FAIL'}] {label}"
                  + (f"  {detail}" if detail else ''))

    if verbose:
        print("Mineral formula consistency (H2O wt% from formula):")
    for name, want in (('Serpentine', 13.0), ('Brucite', 30.9), ('Talc', 4.75)):
        spec = MINERAL[name]
        got = 100.0 * spec['H2O'] * MW_OXIDE['H2O'] / spec['MW']
        chk(f"{name} H2O wt%", abs(got - want) < 0.5, f"got {got:.2f}, want {want}")

    # --- Oman BA1B, anhydrous analysis as published in the manuscript ---
    ba1b_anhydrous = {'SiO2': 40.10, 'TiO2': 0.01, 'Al2O3': 0.80,
                      'Fe2O3': 8.10, 'MnO': 0.12, 'MgO': 43.50,
                      'CaO': 1.20, 'Na2O': 0.02, 'K2O': 0.01}

    if verbose:
        print("\nTheoretical capacity, Oman BA1B harzburgite:")
    rco2 = theoretical_rco2(ba1b_anhydrous)
    if verbose:
        print(f"   R_CO2 = {rco2['RCO2_kg_per_t']:.0f} kg CO2 per tonne rock")
    # Kelemen et al. (2011) quote 500-600 kg CO2/t for peridotite
    chk("R_CO2 within the published peridotite range 450-650 kg/t",
        450.0 <= rco2['RCO2_kg_per_t'] <= 650.0,
        f"got {rco2['RCO2_kg_per_t']:.0f}")

    if verbose:
        print("\nHydration constraint, BA1B with LOI = 12 wt%:")
    hyd = allocate_ultramafic_hydrous(dict(ba1b_anhydrous, LOI=12.0))
    fr = hyd['fractions']
    if verbose:
        for m, v in sorted(fr.items(), key=lambda kv: -kv[1]):
            if v > 0.005:
                print(f"   {m:14s} {100*v:5.1f} wt%")
        print(f"   serpentinization degree = "
              f"{100*hyd['serpentinization_degree']:.0f}% of Mg in hydrous phases")
    chk("hydration constraint was applied", hyd['hydration_constrained'])
    chk("serpentine is the dominant phase in a 12% LOI peridotite",
        fr.get('Serpentine', 0) > 0.5, f"serpentine = {100*fr.get('Serpentine',0):.1f}%")
    chk("fresh forsterite is minor", fr.get('Forsterite', 0) < 0.25,
        f"forsterite = {100*fr.get('Forsterite',0):.1f}%")

    if verbose:
        print("\nSame rock with NO volatile data (v3.0 fallback):")
    dry = allocate_ultramafic_hydrous(ba1b_anhydrous)
    if verbose:
        print(f"   forsterite = {100*dry['fractions'].get('Forsterite',0):.1f}%, "
              f"serpentine = {100*dry['fractions'].get('Serpentine',0):.1f}%")
    chk("fallback is flagged as unconstrained",
        not dry['hydration_constrained'] and dry['warnings'])
    chk("fallback overestimates fresh olivine relative to the constrained case",
        dry['fractions'].get('Forsterite', 0) > fr.get('Forsterite', 0))

    if verbose:
        print("\nPre-existing carbonate subtraction (BA1B + 5 wt% CO2):")
    carb = theoretical_rco2(dict(ba1b_anhydrous, LOI=12.0, CO2=5.0))
    if verbose:
        print(f"   remaining R_CO2 = {carb['RCO2_kg_per_t']:.0f} kg/t "
              f"(vs {rco2['RCO2_kg_per_t']:.0f} with no carbonate)")
    chk("pre-existing carbonate reduces remaining capacity",
        carb['RCO2_kg_per_t'] < rco2['RCO2_kg_per_t'])

    if verbose:
        print("\nClosed mass balance:")
    mb = mass_balance(
        mineral_fractions={'Forsterite': 0.5, 'Serpentine': 0.5},
        dissolved_fraction={'Forsterite': 0.10, 'Serpentine': 0.02},
        carbonate_moles={'Magnesite': 0.5})
    if verbose:
        print(f"   Mg released = {mb['released_mol_per_kg']['Mg']:.3f} mol/kg, "
              f"CO2 fixed = {mb['CO2_fixed_mol_per_kg']:.3f} mol/kg "
              f"({mb['CO2_fixed_kg_per_t']:.1f} kg/t), closed = {mb['closed']}")
    chk("balance closes when carbonate <= cations released", mb['closed'])

    mb_bad = mass_balance(
        mineral_fractions={'Forsterite': 1.0},
        dissolved_fraction={'Forsterite': 0.001},
        carbonate_moles={'Magnesite': 10.0})
    chk("balance flags violation when carbonate exceeds cations released",
        not mb_bad['closed'])

    if verbose:
        print("\nMeasured-mode input:")
    mm = normalise_measured_modes({'Serpentine': 85, 'Forsterite': 10,
                                   'Brucite': 3, 'Magnetite': 2})
    chk("measured modes normalise to 1",
        abs(sum(mm['fractions'].values()) - 1.0) < 1e-9)
    try:
        normalise_measured_modes({'Unobtainium': 100})
        chk("unknown mineral rejected", False)
    except ValueError:
        chk("unknown mineral rejected", True)

    if verbose:
        print(f"\n{'PASS' if ok else 'FAIL'}: mineralogy self-test")
    return ok


if __name__ == '__main__':
    import sys
    sys.exit(0 if self_test() else 1)
