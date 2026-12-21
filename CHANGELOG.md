# GeoRTM 1D — CHANGELOG

## v1.2.1 (December 2026)

No change to the model: every model function is identical to v1.2.0, and the stored
results of v1.2.0 are unchanged except V2_decay.json.
- Splitting test (paper/verification/v2_decay_splitting.py): every run, the reference
  included, now uses the same transport sub-step (h = 0.234375 d), so that the difference
  from the reference is the splitting error alone. Strang splitting now shows clean second
  order (observed orders 1.99-2.05); sequential splitting is unchanged (0.95-1.21).
- Figures: Fig. 2 (slope guides, sub-step note), Fig. 3 (one unit, mmol per kg of water, in
  panel a; magnesite per m3 of rock in panel c), Fig. 9 (x-axis label of panel c).
- pyproject.toml: PhreeqPy pinned to >= 0.6, the version used for the paper.
- The tag of the earlier screening tool is renamed from v1 to v3.0-screening.

## v1.2.0 (December 2026)

Numerics
- Sub-stepping now enforces the Harten (1983) condition Cr(2 - Cr) + 2 Dn <= 0.95 for the
  limited scheme (v1.1 used Cr + 2 Dn <= 0.9, which is not sufficient for a van Leer-limited
  Lax-Wendroff flux: at a grid Peclet number of 4 it admitted Cr = 0.6, where the Harten
  sum is 1.14).
- Optional shared limiter (one value per face, the minimum over components), which keeps
  the transported totals a common mixture and so conserves charge; per-component limiter
  remains the default (compared in the paper).
- A counter reports whether the positivity clip ever acts (it never did in the paper's runs).
- Optional Strang splitting (transport dt/2, reaction dt, transport dt/2).
- Analytical solution with first-order decay (van Genuchten and Alves, 1982) for the
  splitting-error test; hooks for user RATES/KINETICS used by the verification problems.
- Flow control by fixed rate as well as fixed head.
- Parallel reaction step (worker processes, one IPhreeqc instance each); timing breakdown
  (transport, input building, PHREEQC, parsing) in every run summary.

Chemistry
- Plagioclase is one solid-solution phase at the normative composition (ideal mixing of
  albite and anorthite; Palandri and Kharaka rate parameters of the nearest named
  plagioclase). Separate end-members remain available as an option.
- Optional Mg-silicate/hydroxide sinks (chrysotile, brucite, talc, sepiolite) as separate
  phases, and optional kinetic magnesite growth (Saldi et al., 2012) with a nucleation
  threshold, seed area and rate factor.
- Silica left over after olivine in ultramafic rocks forms enstatite (not quartz); in the
  norm of silica-saturated rocks, Fe(II) left after magnetite forms ferrosilite.
- Bromide is a separate conservative component; Cl remains the ion adjusted for
  electroneutrality of measured waters, and the adjustment is reported.
- Budget residuals are normalised by the largest of the inflow, the initial aqueous inventory
  and the gross amount of an element moved between phases, not by the rock's whole inventory.
- Every run summary reports the far-from-equilibrium cation release rate of fresh rock at the
  injectate pH and a Damkohler number Da = r* t_c / DIC_inj (t_c: residence time or simulated
  period, whichever is shorter); `paper/damkohler.py` evaluates it for all paper runs.

Software
- Package layout (`georttm/`), `pyproject.toml`, MIT licence, CITATION.cff.
- Automated tests (`tests/`, pytest) and GitHub Actions CI on Linux and Windows.
- Results written as CSV/JSON instead of pickle files.
- Paper base case is the USGS reference dunite DTS-2b; SV31 remains a GUI preset.

## v1.1.0 (November 2026)

This release fixes defects in v1.0.0-1DRTM. Together they made the v1.0 SV31 outputs
(`SV31_Olivine_Core_1D_results.csv`, `SV31_simulation_summary.json`) unusable. None of the
v1.0 SV31 numbers should be quoted.

### Defects found in v1.0 and how they were fixed

| # | v1.0 behaviour | Consequence | v1.1 fix |
|---|---|---|---|
| 1 | Each cell's SOLUTION was rebuilt every step from transported totals with **pH fixed** at the previous value and no charge balance. | The injected carbon became large spurious alkalinity: the inlet pH was 9.7 during injection at 10 bar CO2. PHREEQC then stopped converging ("C has not converged") from step 8 onward. | Every SOLUTION is speciated with `pH ... charge`, so pH comes from electroneutrality. Benchmarked against PHREEQC TRANSPORT, which carries H, O and charge explicitly (verification V3). |
| 2 | PHREEQC exceptions were caught silently. After 50 errors every cell was skipped. | The state froze after 240 days. The "5-year" results were 8 real steps followed by 53 copies; SI = 0 from step 9. | A failed cell is retried with finer kinetic sub-steps. If it still fails, the run stops with an error. Cells are never skipped. |
| 3 | Changes in secondary-phase inventories were clipped to ±5 % per step of max(M, 1e-12) mol, *after* PHREEQC had already removed the ions from solution. | Carbonate growth was capped at about 1.05^n × a tiny seed, and mass was destroyed every step. Mineral trapping was ≈ 0. This is the "carbonate vs trapping-plot inconsistency". | Limiter removed. Secondary phases start at zero (no artificial seeds) and are equilibrium phases. Carbon and Mg budgets close to round-off (V2). |
| 4 | No olivine: Forsterite and Serpentine were mapped to Enstatite 1:1 by moles; Fayalite, Ilmenite and Chromite to Magnetite. | Half of the Mg was lost from the reactive inventory; Fe(II) silicate became Fe3O4; wrong rate laws were used. | Forsterite, Fayalite, Chrysotile and Brucite from llnl.dat are used directly, with Palandri & Kharaka (2004) parameters. |
| 5 | The RATES block had no affinity term, although the header documented (1 − Ω). Base mechanism used a_OH^\|n\| instead of a_H^n. | Dissolution continued beyond saturation; the base-mechanism rates were wrong by ~Kw^n. | (1 − Ω) term added; dissolution only below saturation; base term uses a_H+^n (n < 0). Surface area scales as (M/M0)^(2/3). The 5 %-per-step and depletion-factor hacks are removed. |
| 6 | Henry coefficient `exp(-1405.3/T + 24.35 - 0.033T)·1e-4`, clipped to [0.015, 0.045]. | The expression always hits the 0.045 clip. Injected DIC was 450 mmol/kgw at 10 bar instead of ≈ 215. | The injectate is obtained by equilibrating the formation water with CO2(g) at the injection pCO2 in PHREEQC. |
| 7 | Formation-water pH was clamped to [7.5, 9.0]; DIC, Ca and Mg were clamped as well. | Prescribed rather than computed chemistry. | No clamps. The formation water is computed (Section 2.6 of the manuscript) and reported. |
| 8 | Darcy velocity varied cell by cell (v_i = v0·K_i). | Violates water continuity in 1D. | Uniform Darcy flux from the harmonic-mean Kozeny–Carman permeability under a fixed head drop; v_i = q/φ_i. |
| 9 | First-order upwind with interface-averaged velocity; Dirichlet value written into cell 1; inlet cell never advected. | Injected mass was not accounted for, and numerical dispersion exceeded physical dispersion at the default grid. | Conservative finite-volume update of φC, with an inflow-flux boundary and free outflow. TVD (van Leer) advection by default; sub-stepping keeps Cr + 2Dn ≤ 0.9. Inflow and outflow are recorded. |
| 10 | Pore volumes = v·t·A / (φ0·V_cell), using **one** cell's pore volume. | Reported 591.7 PV instead of ≈ 0.95 PV. | Column pore volume used. |
| 11 | The SV31 driver passed FeO = 12.83 **and** a synthesised Fe2O3 = 14.26 (the same iron). | Iron counted twice; the norm allocated about 21 wt % fictitious magnetite. | No Fe2O3 is synthesised. FeO without Fe2O3 is treated as measured Fe(II). |
| 12 | The driver set LOI = 100 − analytical total (0.2 wt %). | A closure deficit was treated as structural water. | The analysis is declared anhydrous; no LOI is inferred. |
| 13 | Assemblage "scaling factors" (e.g. ×4 pyroxene for ultramafics). | Not mass-conservative. | Removed. Solids fill (1 − φ0) of each cell using the mineral molar volumes. |
| 14 | Mineral-CO2 diagnostic subtracted arbitrary initial carbonate seeds; aqueous diagnostic included the initial DIC. | Neither diagnostic was a budget. | Full element budgets per step (inflow, outflow, aqueous, solid, residual) for C, Mg, Fe, Ca and Si. |

### Further changes in v1.1.0 (applies to all rock types)
| # | Change | Reason |
|---|---|---|
| 15 | Rock classification rewritten on the total-alkali–silica scheme (Le Bas et al., 1986), on volatile-free composition, with ultramafic (SiO2 < 45, MgO > 18) and picrite classes. | v1.0 called BHVO-1 basalt (SiO2 49.9) a "basaltic andesite" and used the raw (not volatile-free) composition. |
| 16 | CIPW-type norm: ilmenite (inert) takes Ti; Fe(II) left after magnetite is allocated to fayalite. | v1.0 silently discarded the remaining Fe(II). |
| 17 | Default silica sink changed from chalcedony to amorphous silica. | Low-temperature olivine/pyroxene dissolution produces amorphous silica (Béarat et al., 2006; Daval et al., 2011). |
| 18 | Ca-zeolite stilbite added as a default secondary Al sink. | Without a Ca–Al–Si sink, plagioclase dissolution at high pH accumulated Ca to ~0.4 mol/kgw and made PHREEQC diverge in basalt runs. |
| 19 | Measured formation water and injectate can be supplied; they are made electroneutral by adjusting Cl (or Na). Cl added as a transported component. | Needed for field comparisons (Oman pilot). |
| 20 | `initial_pore_water="injectate"` and zero flow give a closed batch reactor. | Shut-in phase of push–pull tests. |
| 21 | Robust PHREEQC retries: finer kinetic sub-steps, scaled Newton iterations, CVODE and a neutral starting pH. Totals below 1e-13 mol/kgw are omitted from the speciation input. | Convergence failures in Al-bearing, high-pH cells. A cell is still never skipped; the run stops if every retry fails. |
| 22 | GUI: inputs for FeO, Cr2O3, NiO and CO2; initial porosity; effective reactive diameter; a Mg-carbonate switch; an "anhydrous" flag; presets replaced by the four traceable compositions used in the paper. Fixed a regression in which the input panel was never built. | Tested end to end under a virtual display: all 14 diagnostic plots render. |
| 23 | GUI runner: the simulation runs in a separate process and reports through a queue polled by the window (no Tk calls from a worker thread); progress after every step, live elapsed time and time-left estimate; Abort terminates the run at once; closing the window stops a running simulation. | Long basalt runs looked frozen, and Tk calls from a worker thread can hang on Windows. |
| 24 | GUI: Results Explorer page – any variable on X, any number on Y, three data views, log axes, panels, figure and table export. | Restores the custom-plot capability of GeoRTM 0D. |
| 25 | GUI: secondary phases now identical to the engine/paper default (stilbite was missing); run summary used a non-existent key (`pH_initial`) and failed after successful runs; mineral profiles were labelled "mol/L rock" but plotted mol per cell – now converted to mol per m³ rock; DIC/alkalinity labelled per kg water. | Bugs found in testing. |

### Verification added (folder `paper/verification/`)
* V1 – conservative tracer against the third-type analytical solution (van Genuchten & Alves, 1982).
* V2 – element mass balance for every run (reported in each summary JSON).
* V3 – benchmark against PHREEQC's native TRANSPORT for the same SV31 column.
* V4 – grid (N = 25, 50, 100) and time-step (Δt = 30, 15, 7.5 d) refinement of the reactive problem.
