"""
GeoRTM 1D - Diagnostics & Visualization Module
=============================================
Generates comprehensive diagnostic figures:
- Plots 1-12: Full spatial & temporal dynamics from master v6
- Plot 13: Saturation Indices vs Distance & Time (Fixes Issue 4)
- Plot 14: Saturation Index 2D Space-Time Heatmap
"""

import os
import matplotlib.pyplot as plt
import numpy as np


def plot_all_1d_diagnostics(results: dict, output_dir: str = "", sample_name: str = "Sample") -> dict:
    """
    Generate and save all 14 diagnostic figures from 1D RTM simulation results.
    Returns a dict mapping plot name to saved file path.
    """
    if not output_dir:
        output_dir = os.getcwd()
    os.makedirs(output_dir, exist_ok=True)
    
    grid = results["grid"]
    x = grid.x_centers
    t_days = results["time_days"]
    t_yr = t_days / 365.25
    pH_2d = results["pH_2d"]
    por_2d = results["porosity_2d"]
    min_2d = results["minerals_2d"]
    si_2d = results["si_2d"]
    min_CO2 = results["mineral_CO2_tonnes"]
    aq_CO2 = results["aqueous_CO2_tonnes"]
    tot_CO2 = results["total_CO2_tonnes"]
    
    saved_plots = {}
    
    def savefig(fig, name):
        p = os.path.join(output_dir, f"{name}.png")
        fig.savefig(p, dpi=180, bbox_inches="tight")
        plt.close(fig)
        saved_plots[name] = p
        
    # Snapshots indices: 0, 25%, 50%, 75%, 100%
    n_t = len(t_days)
    snap_indices = [0, n_t // 4, n_t // 2, (3 * n_t) // 4, n_t - 1]
    snap_colors = ["#2b5c8f", "#3c91e6", "#f18f01", "#c73e1d", "#582c4d"]
    
    # -------------------------------------------------------------
    # PLOT 1: pH vs TIME
    # -------------------------------------------------------------
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.plot(t_yr, pH_2d[:, 0], label="Inlet (0 m)", color="#c73e1d", lw=2)
    ax.plot(t_yr, pH_2d[:, grid.n_cells // 2], label=f"Midpoint ({grid.length_m/2:.0f} m)", color="#f18f01", lw=2)
    ax.plot(t_yr, pH_2d[:, -1], label=f"Outlet ({grid.length_m:.0f} m)", color="#2b5c8f", lw=2)
    ax.set_xlabel("Time (years)")
    ax.set_ylabel("pH")
    ax.set_title(f"Plot 1: pH Evolution over Time ({sample_name})")
    ax.grid(True, alpha=0.3)
    ax.legend()
    savefig(fig, "plot_1_pH_vs_time")
    
    # -------------------------------------------------------------
    # PLOT 2: pH vs DISTANCE
    # -------------------------------------------------------------
    fig, ax = plt.subplots(figsize=(8, 5))
    for idx, c in zip(snap_indices, snap_colors):
        ax.plot(x, pH_2d[idx, :], label=f"{t_yr[idx]:.1f} yr", color=c, lw=2)
    ax.set_xlabel("Distance along column (m)")
    ax.set_ylabel("pH")
    ax.set_title(f"Plot 2: Spatial pH Front Propagation ({sample_name})")
    ax.grid(True, alpha=0.3)
    ax.legend()
    savefig(fig, "plot_2_pH_vs_distance")
    
    # -------------------------------------------------------------
    # PLOT 3: Porosity vs TIME
    # -------------------------------------------------------------
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.plot(t_yr, por_2d[:, 0], label="Inlet", color="#c73e1d", lw=2)
    ax.plot(t_yr, por_2d[:, grid.n_cells // 2], label="Midpoint", color="#f18f01", lw=2)
    ax.plot(t_yr, por_2d[:, -1], label="Outlet", color="#2b5c8f", lw=2)
    ax.set_xlabel("Time (years)")
    ax.set_ylabel("Porosity")
    ax.set_title("Plot 3: Porosity Evolution over Time")
    ax.grid(True, alpha=0.3)
    ax.legend()
    savefig(fig, "plot_3_porosity_vs_time")
    
    # -------------------------------------------------------------
    # PLOT 4: Porosity vs DISTANCE
    # -------------------------------------------------------------
    fig, ax = plt.subplots(figsize=(8, 5))
    for idx, c in zip(snap_indices, snap_colors):
        ax.plot(x, por_2d[idx, :], label=f"{t_yr[idx]:.1f} yr", color=c, lw=2)
    ax.set_xlabel("Distance (m)")
    ax.set_ylabel("Porosity")
    ax.set_title("Plot 4: Spatial Porosity Profiles")
    ax.grid(True, alpha=0.3)
    ax.legend()
    savefig(fig, "plot_4_porosity_vs_distance")
    
    # -------------------------------------------------------------
    # PLOT 7: Carbonate Precipitation vs TIME
    # -------------------------------------------------------------
    fig, ax = plt.subplots(figsize=(8, 5))
    for carb, col in [("Calcite", "#2b5c8f"), ("Magnesite", "#3c91e6"), ("Dolomite", "#f18f01"), ("Siderite", "#c73e1d")]:
        delta_mol = [np.sum(np.maximum(0.0, min_2d[carb][i] - min_2d[carb][0])) for i in range(n_t)]
        ax.plot(t_yr, delta_mol, label=carb, color=col, lw=2)
    ax.set_xlabel("Time (years)")
    ax.set_ylabel("Total Precipitated Moles across Column")
    ax.set_title("Plot 7: Carbonate Mineral Trapping over Time")
    ax.grid(True, alpha=0.3)
    ax.legend()
    savefig(fig, "plot_7_carbonates_vs_time")
    
    # -------------------------------------------------------------
    # PLOT 11: CO2 Trapping Summary (Aqueous vs Mineral)
    # -------------------------------------------------------------
    fig, ax = plt.subplots(figsize=(8, 5))
    ax.plot(t_yr, tot_CO2, label="Total Trapped CO2", color="#1b4965", lw=2.5)
    ax.plot(t_yr, min_CO2, label="Mineralized CO2 (Permanent)", color="#2b9348", lw=2)
    ax.plot(t_yr, aq_CO2, label="Aqueous Dissolved CO2 (Solubility)", color="#0077b6", lw=2, linestyle="--")
    ax.set_xlabel("Time (years)")
    ax.set_ylabel("CO2 Trapped (metric tonnes)")
    ax.set_title("Plot 11: 1D Column CO2 Trapping Partitioning")
    ax.grid(True, alpha=0.3)
    ax.legend()
    savefig(fig, "plot_11_co2_trapping_summary")
    
    # -------------------------------------------------------------
    # PLOT 5: Primary Minerals vs TIME
    # -------------------------------------------------------------
    # Primary minerals that are actually tracked by the engine (ALL_MINERALS)
    primary_minerals_all = [
        "Forsterite", "Fayalite", "Chrysotile", "Brucite",
        "Albite", "K-feldspar", "Anorthite", "Diopside",
        "Enstatite", "Magnetite", "Quartz",
    ]
    # Keep only those present in the results (non-zero throughout)
    primary_minerals = [m for m in primary_minerals_all if m in min_2d]
    n_pri = max(len(primary_minerals), 1)

    # --- PLOT 5: Primary Minerals vs TIME ---
    fig, axes = plt.subplots(1, n_pri, figsize=(4 * n_pri, 4))
    if n_pri == 1:
        axes = [axes]
    for j, m in enumerate(primary_minerals):
        ax = axes[j]
        ax.plot(t_yr, min_2d[m][:, 0], label="Inlet", color="#c73e1d", lw=1.8)
        ax.plot(t_yr, min_2d[m][:, grid.n_cells // 2], label="Mid", color="#f18f01", lw=1.8)
        ax.plot(t_yr, min_2d[m][:, -1], label="Outlet", color="#2b5c8f", lw=1.8)
        ax.set_title(m, fontsize=10, weight="bold")
        ax.set_xlabel("Time (yr)")
        ax.set_ylabel("mol/cell")
        ax.grid(True, alpha=0.3)
        if j == 0:
            ax.legend(fontsize=8)
    fig.suptitle("Plot 5: Primary Mineral Dissolution vs Time", fontsize=12)
    plt.tight_layout()
    savefig(fig, "plot_5_primary_minerals_vs_time")

    # --- PLOT 6: Primary Minerals vs DISTANCE ---
    fig, axes = plt.subplots(1, n_pri, figsize=(4 * n_pri, 4))
    if n_pri == 1:
        axes = [axes]
    for j, m in enumerate(primary_minerals):
        ax = axes[j]
        for idx, c in zip(snap_indices, snap_colors):
            ax.plot(x, min_2d[m][idx, :], label=f"{t_yr[idx]:.1f} yr", color=c, lw=1.8)
        ax.set_title(m, fontsize=10, weight="bold")
        ax.set_xlabel("Distance (m)")
        ax.set_ylabel("mol/cell")
        ax.grid(True, alpha=0.3)
        if j == 0:
            ax.legend(fontsize=8)
    fig.suptitle("Plot 6: Primary Mineral Dissolution Fronts vs Distance", fontsize=12)
    plt.tight_layout()
    savefig(fig, "plot_6_primary_minerals_vs_distance")

    # -------------------------------------------------------------
    # PLOT 8: Carbonate Precipitation vs DISTANCE
    # -------------------------------------------------------------
    fig, axes = plt.subplots(1, 4, figsize=(18, 4))
    carbs = ["Calcite", "Magnesite", "Dolomite", "Siderite"]
    for j, m in enumerate(carbs):
        ax = axes[j]
        if m in min_2d:
            for idx, c in zip(snap_indices, snap_colors):
                ax.plot(x, min_2d[m][idx, :], label=f"{t_yr[idx]:.1f} yr", color=c, lw=1.8)
        ax.set_title(m, fontsize=10, weight="bold")
        ax.set_xlabel("Distance (m)")
        ax.set_ylabel("mol/cell")
        ax.grid(True, alpha=0.3)
        if j == 0:
            ax.legend(fontsize=8)
    fig.suptitle("Plot 8: Carbonate Precipitation Fronts vs Distance", fontsize=12)
    plt.tight_layout()
    savefig(fig, "plot_8_carbonates_vs_distance")

    # -------------------------------------------------------------
    # PLOT 9 & 10: Clays (Kaolinite & Illite)
    # -------------------------------------------------------------
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12, 4.5))
    for m, c in [("Kaolinite", "#0284c7"), ("Illite", "#0d9488")]:
        if m in min_2d:
            ax1.plot(t_yr, min_2d[m][:, 0], label=f"{m} Inlet", color=c, lw=2)
            ax1.plot(t_yr, min_2d[m][:, -1], label=f"{m} Outlet", color=c, lw=1.5, linestyle="--")
            ax2.plot(x, min_2d[m][-1, :], label=f"{m} Final", color=c, lw=2)
    ax1.set_title("Plot 9: Clay Evolution vs Time")
    ax1.set_xlabel("Time (years)")
    ax1.set_ylabel("mol/cell")
    ax1.grid(True, alpha=0.3)
    ax1.legend()

    ax2.set_title("Plot 10: Clay Spatial Profile at Final Time")
    ax2.set_xlabel("Distance (m)")
    ax2.set_ylabel("mol/cell")
    ax2.grid(True, alpha=0.3)
    ax2.legend()
    plt.tight_layout()
    savefig(fig, "plot_9_10_clay_precipitation")

    # -------------------------------------------------------------
    # PLOT 12: Per-Mineral Carbonate Contribution (Pie / Bar)
    # -------------------------------------------------------------
    fig, ax = plt.subplots(figsize=(6, 5))
    carb_mols = []
    carb_labels = []
    for m in carbs:
        if m in min_2d:
            tot = np.sum(np.maximum(0.0, min_2d[m][-1, :] - min_2d[m][0, :]))
            if tot > 0:
                carb_mols.append(tot)
                carb_labels.append(m)
    if carb_mols and sum(carb_mols) > 0:
        ax.pie(carb_mols, labels=carb_labels, autopct="%1.1f%%", colors=["#60a5fa", "#34d399", "#fbbf24", "#f87171"])
    else:
        ax.text(0.5, 0.5, "Carbonate precipitation initiation stage", ha="center", va="center")
    ax.set_title(f"Plot 12: Carbonate Partitioning at {t_yr[-1]:.1f} yr")
    savefig(fig, "plot_12_carbonate_partitioning")

    # -------------------------------------------------------------
    # PLOT 13: Saturation Indices vs Distance (Fixes Issue 4)
    # -------------------------------------------------------------
    fig, ax = plt.subplots(figsize=(9, 5))
    final_idx = -1
    for m, col in [("Calcite", "#2b5c8f"), ("Magnesite", "#3c91e6"), ("Dolomite", "#f18f01"), ("Siderite", "#c73e1d")]:
        ax.plot(x, si_2d[m][final_idx, :], label=f"SI {m}", color=col, lw=2)
    ax.axhline(0.0, color="black", linestyle="--", alpha=0.7, label="Equilibrium (SI=0)")
    ax.set_xlabel("Distance along column (m)")
    ax.set_ylabel("Saturation Index (log IAP/Ksp)")
    ax.set_title(f"Plot 13: Carbonate Saturation Indices at Final Time ({t_yr[-1]:.1f} yr)")
    ax.grid(True, alpha=0.3)
    ax.legend()
    savefig(fig, "plot_13_saturation_indices_spatial")
    
    # -------------------------------------------------------------
    # PLOT 14: Saturation Index Space-Time Heatmap (Fixes Issue 4)
    # -------------------------------------------------------------
    fig, ax = plt.subplots(figsize=(9, 5))
    X, T = np.meshgrid(x, t_yr)
    im = ax.pcolormesh(X, T, si_2d["Calcite"], shading="auto", cmap="coolwarm", vmin=-2, vmax=2)
    cbar = fig.colorbar(im, ax=ax)
    cbar.set_label("Calcite Saturation Index (SI)")
    ax.set_xlabel("Distance (m)")
    ax.set_ylabel("Time (years)")
    ax.set_title("Plot 14: Space-Time Calcite Saturation Dynamics (PHREEQC Computed)")
    savefig(fig, "plot_14_calcite_si_heatmap")
    
    return saved_plots
