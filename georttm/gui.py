"""
GeoRTM 1D - Graphical User Interface
====================================
1D Reactive Transport Modeling Application for CO2 Geological Mineralisation.
Couples IPhreeqc geochemical thermodynamics with Darcy-Fickian transport
and Kozeny-Carman porosity-permeability dynamics.
"""

import os
import sys
import multiprocessing as mp
import queue as queue_mod
import threading
import time
import traceback
from typing import Any, Dict, List, Optional
import numpy as np
import pandas as pd
import customtkinter as ctk
import tkinter.messagebox as tkmsg
import tkinter.filedialog as tkfd
import matplotlib
matplotlib.use("TkAgg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
from matplotlib.figure import Figure

# Import 1D engine & plotting
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from rtm_1d_transport import Grid1D, compute_courant_number
from rtm_1d_engine import (
    SimulationParams1D,
    run_1d,
    classify_rock_type,
    get_rock_params,
    __version__,
    MODEL_DIMENSIONALITY,
    IS_REACTIVE_TRANSPORT_MODEL,
    DEFAULT_PHREEQC_DB,
    DEFAULT_SECONDARY,
)
from rtm_1d_plots import plot_all_1d_diagnostics
from presets import PRESETS

ctk.set_appearance_mode("Dark")
ctk.set_default_color_theme("blue")


class InputConfigFrame(ctk.CTkFrame):
    """Configuration panel for 1D RTM inputs: XRF, rock properties, and transport parameters."""
    def __init__(self, parent, controller):
        super().__init__(parent, fg_color="transparent")
        self.controller = controller
        self.xrf_entries: Dict[str, ctk.CTkEntry] = {}
        # Presets are the compositions used in the accompanying paper (paper/samples.py)
        self.preset_samples = {
            **{k: dict(v) for k, v in PRESETS.items()},
        }
        self._create_widgets()

    def _create_widgets(self):
        scroll = ctk.CTkScrollableFrame(self, fg_color="transparent")
        scroll.pack(fill="both", expand=True, padx=25, pady=20)

        # Header Banner
        header = ctk.CTkFrame(scroll, corner_radius=12, fg_color="#1f2937")
        header.pack(fill="x", pady=(0, 15), padx=5)
        h_inner = ctk.CTkFrame(header, fg_color="transparent")
        h_inner.pack(fill="x", padx=20, pady=15)

        ctk.CTkLabel(
            h_inner,
            text="GeoRTM 1D - Reactive Transport Model",
            font=ctk.CTkFont(size=24, weight="bold"),
            text_color="#60a5fa",
        ).pack(anchor="w")

        ctk.CTkLabel(
            h_inner,
            text="1D advection-dispersion-reaction with IPhreeqc chemistry, Kozeny-Carman feedback and element budgets",
            font=ctk.CTkFont(size=13),
            text_color="#9ca3af",
        ).pack(anchor="w", pady=(4, 0))

        # 1. Preset & File Input
        self._section(scroll, "1. Sample Identification & XRF Input")
        s_frame = ctk.CTkFrame(scroll, corner_radius=12)
        s_frame.pack(fill="x", pady=(0, 15))
        s_inner = ctk.CTkFrame(s_frame, fg_color="transparent")
        s_inner.pack(fill="x", padx=20, pady=15)

        row1 = ctk.CTkFrame(s_inner, fg_color="transparent")
        row1.pack(fill="x", pady=(0, 10))

        ctk.CTkLabel(row1, text="Sample Name:", font=ctk.CTkFont(size=13, weight="bold")).pack(side="left", padx=(0, 10))
        self.name_entry = ctk.CTkEntry(row1, width=180, height=35)
        self.name_entry.insert(0, "DTS-2b")
        self.name_entry.pack(side="left", padx=(0, 20))

        ctk.CTkLabel(row1, text="Load Preset:", font=ctk.CTkFont(size=13, weight="bold")).pack(side="left", padx=(0, 10))
        self.preset_combo = ctk.CTkComboBox(
            row1,
            values=list(self.preset_samples.keys()),
            width=220,
            height=35,
            command=self._on_preset_selected,
        )
        self.preset_combo.set("USGS DTS-2b dunite")
        self.preset_combo.pack(side="left")

        ctk.CTkButton(
            row1,
            text="📂 Import from Excel",
            height=35,
            font=ctk.CTkFont(size=12),
            fg_color="#0f766e",
            hover_color="#115e59",
            command=self._import_xrf_excel,
        ).pack(side="left", padx=(15, 0))

        # 2. XRF Composition Grid
        self._section(scroll, "2. Oxide Analysis (wt%)  -  leave Fe2O3 = 0 if FeO is measured total iron")
        x_frame = ctk.CTkFrame(scroll, corner_radius=12)
        x_frame.pack(fill="x", pady=(0, 15))
        x_inner = ctk.CTkFrame(x_frame, fg_color="transparent")
        x_inner.pack(fill="x", padx=20, pady=15)

        oxides = ["SiO2", "TiO2", "Al2O3", "Fe2O3", "FeO", "MnO", "MgO", "CaO", "Na2O", "K2O", "P2O5", "Cr2O3",
                  "NiO", "CO2", "LOI"]
        grid = ctk.CTkFrame(x_inner, fg_color="transparent")
        grid.pack(fill="x")

        for i, ox in enumerate(oxides):
            r, c = i // 4, i % 4
            cell = ctk.CTkFrame(grid, fg_color="transparent")
            cell.grid(row=r, column=c, padx=8, pady=6, sticky="ew")
            ctk.CTkLabel(cell, text=ox, font=ctk.CTkFont(size=12, weight="bold")).pack(anchor="w")
            e = ctk.CTkEntry(cell, height=32)
            e.pack(fill="x")
            self.xrf_entries[ox] = e

        grid.columnconfigure((0, 1, 2, 3), weight=1, uniform="xrf")
        self.anhydrous_var = ctk.BooleanVar(value=True)
        ctk.CTkCheckBox(x_inner, text="Analysis is anhydrous (fresh mineral or rock, H2O = 0; LOI ignored)",
                        variable=self.anhydrous_var).pack(anchor="w", pady=(10, 0))
        self._load_preset_values("USGS DTS-2b dunite")

        # 3. 1D Transport & Grid Settings (Editorial Issue 1 & 2)
        self._section(scroll, "3. 1D Column Transport & Spatial Discretisation")
        t_frame = ctk.CTkFrame(scroll, corner_radius=12)
        t_frame.pack(fill="x", pady=(0, 15))
        t_inner = ctk.CTkFrame(t_frame, fg_color="transparent")
        t_inner.pack(fill="x", padx=20, pady=15)

        t_grid = ctk.CTkFrame(t_inner, fg_color="transparent")
        t_grid.pack(fill="x")

        # Column length & Cells
        c1 = ctk.CTkFrame(t_grid, fg_color="transparent")
        c1.grid(row=0, column=0, padx=8, pady=6, sticky="ew")
        ctk.CTkLabel(c1, text="Column Length (m):", font=ctk.CTkFont(size=12, weight="bold")).pack(anchor="w")
        self.length_entry = ctk.CTkEntry(c1, height=32)
        self.length_entry.insert(0, "50.0")
        self.length_entry.pack(fill="x")

        c2 = ctk.CTkFrame(t_grid, fg_color="transparent")
        c2.grid(row=0, column=1, padx=8, pady=6, sticky="ew")
        ctk.CTkLabel(c2, text="Spatial Grid Cells (N):", font=ctk.CTkFont(size=12, weight="bold")).pack(anchor="w")
        self.cells_entry = ctk.CTkEntry(c2, height=32)
        self.cells_entry.insert(0, "25")
        self.cells_entry.pack(fill="x")

        # Darcy Velocity & Dispersivity
        c3 = ctk.CTkFrame(t_grid, fg_color="transparent")
        c3.grid(row=0, column=2, padx=8, pady=6, sticky="ew")
        ctk.CTkLabel(c3, text="Pore-water velocity v0 (m/s):", font=ctk.CTkFont(size=12, weight="bold")).pack(anchor="w")
        self.velocity_entry = ctk.CTkEntry(c3, height=32)
        self.velocity_entry.insert(0, "3.0e-7")
        self.velocity_entry.pack(fill="x")

        c4 = ctk.CTkFrame(t_grid, fg_color="transparent")
        c4.grid(row=0, column=3, padx=8, pady=6, sticky="ew")
        ctk.CTkLabel(c4, text="Dispersivity alpha_L (m):", font=ctk.CTkFont(size=12, weight="bold")).pack(anchor="w")
        self.dispersivity_entry = ctk.CTkEntry(c4, height=32)
        self.dispersivity_entry.insert(0, "0.5")
        self.dispersivity_entry.pack(fill="x")

        c5 = ctk.CTkFrame(t_grid, fg_color="transparent")
        c5.grid(row=1, column=0, padx=8, pady=6, sticky="ew")
        ctk.CTkLabel(c5, text="Initial porosity (-):", font=ctk.CTkFont(size=12, weight="bold")).pack(anchor="w")
        self.porosity_entry = ctk.CTkEntry(c5, height=32)
        self.porosity_entry.insert(0, "0.04")
        self.porosity_entry.pack(fill="x")

        c6 = ctk.CTkFrame(t_grid, fg_color="transparent")
        c6.grid(row=1, column=1, padx=8, pady=6, sticky="ew")
        ctk.CTkLabel(c6, text="Effective reactive diameter d_eff (m):", font=ctk.CTkFont(size=12, weight="bold")).pack(anchor="w")
        self.deff_entry = ctk.CTkEntry(c6, height=32)
        self.deff_entry.insert(0, "0.1")
        self.deff_entry.pack(fill="x")

        c7 = ctk.CTkFrame(t_grid, fg_color="transparent")
        c7.grid(row=1, column=2, columnspan=2, padx=8, pady=6, sticky="ew")
        self.mgcarb_var = ctk.BooleanVar(value=True)
        ctk.CTkCheckBox(c7, text="Allow magnesite and dolomite to precipitate (equilibrium)",
                        variable=self.mgcarb_var).pack(anchor="w", pady=(18, 0))

        t_grid.columnconfigure((0, 1, 2, 3), weight=1, uniform="trans")

        # Auto parameter checkbox
        self.auto_rock_params = ctk.BooleanVar(value=False)
        cb = ctk.CTkCheckBox(
            t_inner,
            text="Use rock-class defaults for velocity, dispersivity and porosity instead of the values above",
            variable=self.auto_rock_params,
            command=self._on_toggle_auto_rock,
        )
        cb.pack(anchor="w", pady=(10, 0))

        # 4. Reservoir & Time Settings
        self._section(scroll, "4. Reservoir Conditions & Simulation Schedule")
        r_frame = ctk.CTkFrame(scroll, corner_radius=12)
        r_frame.pack(fill="x", pady=(0, 15))
        r_inner = ctk.CTkFrame(r_frame, fg_color="transparent")
        r_inner.pack(fill="x", padx=20, pady=15)

        r_grid = ctk.CTkFrame(r_inner, fg_color="transparent")
        r_grid.pack(fill="x")

        r1 = ctk.CTkFrame(r_grid, fg_color="transparent")
        r1.grid(row=0, column=0, padx=8, pady=6, sticky="ew")
        ctk.CTkLabel(r1, text="Temperature (°C):", font=ctk.CTkFont(size=12, weight="bold")).pack(anchor="w")
        self.temp_entry = ctk.CTkEntry(r1, height=32)
        self.temp_entry.insert(0, "45.0")
        self.temp_entry.pack(fill="x")

        r2 = ctk.CTkFrame(r_grid, fg_color="transparent")
        r2.grid(row=0, column=1, padx=8, pady=6, sticky="ew")
        ctk.CTkLabel(r2, text="Injection pCO2 (bar):", font=ctk.CTkFont(size=12, weight="bold")).pack(anchor="w")
        self.pco2_entry = ctk.CTkEntry(r2, height=32)
        self.pco2_entry.insert(0, "10.0")
        self.pco2_entry.pack(fill="x")

        r3 = ctk.CTkFrame(r_grid, fg_color="transparent")
        r3.grid(row=0, column=2, padx=8, pady=6, sticky="ew")
        ctk.CTkLabel(r3, text="Injection Duration (years):", font=ctk.CTkFont(size=12, weight="bold")).pack(anchor="w")
        self.dur_entry = ctk.CTkEntry(r3, height=32)
        self.dur_entry.insert(0, "2.0")
        self.dur_entry.pack(fill="x")

        r4 = ctk.CTkFrame(r_grid, fg_color="transparent")
        r4.grid(row=0, column=3, padx=8, pady=6, sticky="ew")
        ctk.CTkLabel(r4, text="Time Step (days):", font=ctk.CTkFont(size=12, weight="bold")).pack(anchor="w")
        self.dt_entry = ctk.CTkEntry(r4, height=32)
        self.dt_entry.insert(0, "30.0")
        self.dt_entry.pack(fill="x")

        # Row 1: Monitoring Years
        r5 = ctk.CTkFrame(r_grid, fg_color="transparent")
        r5.grid(row=1, column=0, padx=8, pady=6, sticky="ew")
        ctk.CTkLabel(r5, text="Monitoring Years (post-injection):", font=ctk.CTkFont(size=12, weight="bold")).pack(anchor="w")
        self.monitoring_entry = ctk.CTkEntry(r5, height=32)
        self.monitoring_entry.insert(0, "3.0")
        self.monitoring_entry.pack(fill="x")

        r_grid.columnconfigure((0, 1, 2, 3), weight=1, uniform="res")

        # Database path
        db_row = ctk.CTkFrame(r_inner, fg_color="transparent")
        db_row.pack(fill="x", pady=(12, 0))
        ctk.CTkLabel(db_row, text="PHREEQC Database:", font=ctk.CTkFont(size=12, weight="bold")).pack(side="left", padx=(0, 10))
        self.db_entry = ctk.CTkEntry(db_row, height=32)
        self.db_entry.insert(0, DEFAULT_PHREEQC_DB)
        self.db_entry.pack(side="left", fill="x", expand=True)

        # Action Button: Proceed to Simulation
        act_row = ctk.CTkFrame(scroll, fg_color="transparent")
        act_row.pack(fill="x", pady=(15, 30))

        btn = ctk.CTkButton(
            act_row,
            text="Proceed to Simulation Runner  ➔",
            height=45,
            font=ctk.CTkFont(size=15, weight="bold"),
            fg_color="#2563eb",
            hover_color="#1d4ed8",
            command=self._proceed_to_runner,
        )
        btn.pack(side="right")

    def _section(self, parent, text):
        ctk.CTkLabel(parent, text=text, font=ctk.CTkFont(size=16, weight="bold"), text_color="#e5e7eb").pack(anchor="w", pady=(10, 8))

    def _load_preset_values(self, preset_name):
        data = self.preset_samples.get(preset_name, {})
        for ox, entry in self.xrf_entries.items():
            entry.delete(0, "end")
            entry.insert(0, str(data.get(ox, 0.0)))
        if hasattr(self, "anhydrous_var"):
            self.anhydrous_var.set(bool(data.get("anhydrous", False)))

    def _on_preset_selected(self, choice):
        self._load_preset_values(choice)
        self.name_entry.delete(0, "end")
        self.name_entry.insert(0, choice.replace(" ", "_"))

    def _on_toggle_auto_rock(self):
        state = "disabled" if self.auto_rock_params.get() else "normal"
        self.velocity_entry.configure(state=state)
        self.dispersivity_entry.configure(state=state)

    def _import_xrf_excel(self):
        """Load XRF oxide wt% from an Excel file for a user-selected sample column."""
        path = tkfd.askopenfilename(
            title="Select XRF Excel File",
            filetypes=[("Excel files", "*.xlsx *.xls"), ("All files", "*.*")],
        )
        if not path:
            return
        try:
            df = pd.read_excel(path, sheet_name=0, header=0)
            df.columns = [str(c).strip() for c in df.columns]
            first_col = df.columns[0]
            df = df.set_index(first_col)

            # Ask user which sample column to load
            col_names = list(df.columns)
            if not col_names:
                tkmsg.showerror("No Columns", "No sample columns found in the Excel file.")
                return

            # Build a simple column-picker dialog
            picker = ctk.CTkToplevel(self)
            picker.title("Select Sample Column")
            picker.geometry("360x200")
            picker.grab_set()
            ctk.CTkLabel(picker, text="Select the sample column to load:",
                         font=ctk.CTkFont(size=13, weight="bold")).pack(pady=(20, 8))
            col_var = ctk.StringVar(value=col_names[0])
            col_combo = ctk.CTkComboBox(picker, values=col_names, variable=col_var, width=280)
            col_combo.pack(pady=4)

            def _load_col():
                col = col_var.get()
                xrf_data = {}
                for row_idx in df.index:
                    try:
                        xrf_data[str(row_idx).strip()] = float(df.at[row_idx, col])
                    except (ValueError, TypeError):
                        pass
                # Populate GUI fields
                for ox, entry in self.xrf_entries.items():
                    if ox in xrf_data:
                        entry.delete(0, "end")
                        entry.insert(0, f"{xrf_data[ox]:.3f}")
                # Set sample name from column
                self.name_entry.delete(0, "end")
                self.name_entry.insert(0, str(col).replace(" ", "_"))
                picker.destroy()
                tkmsg.showinfo("XRF Loaded", f"Loaded XRF for sample: {col}\nOxides filled: {len(xrf_data)}")

            ctk.CTkButton(picker, text="Load", command=_load_col,
                          fg_color="#0f766e", hover_color="#115e59").pack(pady=12)
        except Exception as e:
            tkmsg.showerror("Import Error", f"Failed to load XRF Excel file:\n{str(e)}")

    def get_simulation_params(self) -> SimulationParams1D:
        xrf: Dict[str, float] = {}
        for ox, entry in self.xrf_entries.items():
            try:
                xrf[ox] = float(entry.get())
            except ValueError:
                xrf[ox] = 0.0

        dur_yr = float(self.dur_entry.get())
        dur_days = dur_yr * 365.25
        monitoring_yr = float(self.monitoring_entry.get())
        monitoring_days = monitoring_yr * 365.25
        total_days_val = dur_days + monitoring_days
        dt_days = float(self.dt_entry.get())

        auto = self.auto_rock_params.get()
        v_m_s = None if auto else float(self.velocity_entry.get())
        alpha_m = None if auto else float(self.dispersivity_entry.get())
        phi0 = None if auto else float(self.porosity_entry.get())
        if self.anhydrous_var.get():
            xrf["anhydrous"] = True
            xrf.pop("LOI", None)
        if xrf.get("Fe2O3", 0.0) == 0.0:
            xrf.pop("Fe2O3", None)
        # same secondary assemblage as the paper; optionally without Mg-carbonates
        secondary = list(DEFAULT_SECONDARY)
        if not self.mgcarb_var.get():
            secondary = [m for m in secondary if m not in ("Magnesite", "Dolomite")]

        return SimulationParams1D(
            xrf=xrf,
            sample_name=self.name_entry.get().strip() or "Sample",
            column_length_m=float(self.length_entry.get()),
            n_cells=int(self.cells_entry.get()),
            injection_days=dur_days,
            total_days=total_days_val,
            dt_days=dt_days,
            reservoir_temp_C=float(self.temp_entry.get()),
            injection_pCO2_bar=float(self.pco2_entry.get()),
            darcy_velocity_m_s=v_m_s,
            dispersivity_m=alpha_m,
            initial_porosity=phi0,
            grain_diameter_m=float(self.deff_entry.get()),
            secondary_phases=secondary,
            db_path=self.db_entry.get().strip(),
        )

    def _proceed_to_runner(self):
        params = self.get_simulation_params()
        self.controller.current_params = params
        self.controller.show_frame("RunnerFrame")


class RunnerFrame(ctk.CTkFrame):
    """Simulation execution panel with live logging and metrics cards."""
    def __init__(self, parent, controller):
        super().__init__(parent, fg_color="transparent")
        self.controller = controller
        self.cancel_requested = False
        self._create_widgets()

    def _create_widgets(self):
        scroll = ctk.CTkScrollableFrame(self, fg_color="transparent")
        scroll.pack(fill="both", expand=True, padx=25, pady=20)

        # Title
        ctk.CTkLabel(scroll, text="1D Simulation Runner", font=ctk.CTkFont(size=24, weight="bold"), text_color="#60a5fa").pack(anchor="w", pady=(0, 5))
        ctk.CTkLabel(scroll, text="Execute reactive transport solver and monitor spatial front evolution", font=ctk.CTkFont(size=13), text_color="#9ca3af").pack(anchor="w", pady=(0, 15))

        # Model status badge
        badge = ctk.CTkFrame(scroll, corner_radius=8, fg_color="#064e3b")
        badge.pack(fill="x", pady=(0, 15))
        ctk.CTkLabel(
            badge,
            text="✓ Model Status: 1D Reactive Transport Active (IPhreeqc / llnl.dat / Kozeny-Carman Coupling)",
            font=ctk.CTkFont(size=13, weight="bold"),
            text_color="#34d399",
        ).pack(padx=15, pady=8, anchor="w")

        # Pre-simulation Parameter Summary Card
        self.summary_box = ctk.CTkTextbox(scroll, height=120, font=ctk.CTkFont(family="Consolas", size=12))
        self.summary_box.pack(fill="x", pady=(0, 15))

        # Action Buttons
        btn_row = ctk.CTkFrame(scroll, fg_color="transparent")
        btn_row.pack(fill="x", pady=(0, 15))

        self.run_btn = ctk.CTkButton(
            btn_row,
            text="▶ Start 1D Simulation",
            height=42,
            font=ctk.CTkFont(size=14, weight="bold"),
            fg_color="#059669",
            hover_color="#047857",
            command=self._start_simulation,
        )
        self.run_btn.pack(side="left", padx=(0, 15))

        self.cancel_btn = ctk.CTkButton(
            btn_row,
            text="⏹ Abort",
            height=42,
            font=ctk.CTkFont(size=14, weight="bold"),
            fg_color="#dc2626",
            hover_color="#b91c1c",
            state="disabled",
            command=self._abort_simulation,
        )
        self.cancel_btn.pack(side="left")

        # Progress bar
        self.prog_bar = ctk.CTkProgressBar(scroll, height=14)
        self.prog_bar.pack(fill="x", pady=(10, 5))
        self.prog_bar.set(0.0)

        self.status_lbl = ctk.CTkLabel(scroll, text="Ready to simulate.", font=ctk.CTkFont(size=12), text_color="#9ca3af")
        self.status_lbl.pack(anchor="w", pady=(0, 2))
        self.heartbeat_lbl = ctk.CTkLabel(scroll, text="", font=ctk.CTkFont(size=12), text_color="#fbbf24")
        self.heartbeat_lbl.pack(anchor="w", pady=(0, 4))
        ctk.CTkLabel(
            scroll,
            text=("Typical run times for the default 25-cell, 5-year column: dunite (DTS-2b) about 10 s, "
                  "harzburgite and granite about 1-2 min, basalt 5-30 min (eight dissolving minerals "
                  "and Al-bearing products make the chemistry slow). The elapsed-time line above keeps updating "
                  "while a step is being solved, so the program is working as long as it counts."),
            font=ctk.CTkFont(size=11), text_color="#9ca3af", wraplength=900, justify="left",
        ).pack(anchor="w", pady=(0, 12))
        self._running = False

        # Live Console Output
        ctk.CTkLabel(scroll, text="Simulation Logs:", font=ctk.CTkFont(size=14, weight="bold")).pack(anchor="w", pady=(5, 5))
        self.log_box = ctk.CTkTextbox(scroll, height=180, font=ctk.CTkFont(family="Consolas", size=11))
        self.log_box.pack(fill="x", pady=(0, 15))

        # View Results Button
        self.results_btn = ctk.CTkButton(
            scroll,
            text="View Diagnostics & Spatial Profiles  ➔",
            height=42,
            font=ctk.CTkFont(size=14, weight="bold"),
            fg_color="#2563eb",
            hover_color="#1d4ed8",
            state="disabled",
            command=lambda: self.controller.show_frame("OutputViewerFrame"),
        )
        self.results_btn.pack(fill="x", pady=(10, 8))
        self.explorer_btn = ctk.CTkButton(
            scroll,
            text="Open Results Explorer (choose X and Y axes)  ➔",
            height=42,
            font=ctk.CTkFont(size=14, weight="bold"),
            fg_color="#7c3aed",
            hover_color="#6d28d9",
            state="disabled",
            command=lambda: self.controller.show_frame("ResultsExplorerFrame"),
        )
        self.explorer_btn.pack(fill="x", pady=(0, 20))

    def on_show(self):
        params = self.controller.current_params
        if params is None:
            return
        rock = classify_rock_type(params.xrf)
        dx = params.column_length_m / params.n_cells
        dt_s = params.dt_days * 86400.0
        rp = get_rock_params(rock["name"])
        v = params.darcy_velocity_m_s or rp["velocity_m_s"]
        cr = compute_courant_number(v, dx, dt_s)

        self.summary_box.delete("1.0", "end")
        self.summary_box.insert(
            "end",
            f"Sample: {params.sample_name} | Classified Rock: {rock['name']} ({rock['family']})\n"
            f"Domain: {params.column_length_m:.1f} m column discretised into {params.n_cells} cells (dx = {dx:.2f} m)\n"
            f"Pore-water velocity v0: {v:.2e} m/s | Timestep: {params.dt_days:.1f} days | Courant number (Cr): {cr:.3f}\n"
            f"Reservoir T: {params.reservoir_temp_C:.1f} °C | Injection pCO2: {params.injection_pCO2_bar:.1f} bar\n"
            f"Injection: {params.injection_days/365.25:.2f} yr | Monitoring: {(params.total_days - params.injection_days)/365.25:.2f} yr | Total: {params.total_days/365.25:.2f} yr\n"
            f"Thermodynamic solver: IPhreeqc ({os.path.basename(params.db_path)})\n"
        )

    def _log(self, text):
        self.log_box.insert("end", text + "\n")
        self.log_box.see("end")

    # ------------------------------------------------------------------
    # Running the solver. The simulation runs in a separate process
    # (gui_worker.py) and reports through a queue that the window polls,
    # so the interface never freezes and Abort stops the run immediately.
    # ------------------------------------------------------------------
    def _start_simulation(self):
        if self.controller.current_params is None:
            tkmsg.showwarning("No input", "Set up the inputs first (Input Config page).")
            return
        self.cancel_requested = False
        self.run_btn.configure(state="disabled")
        self.cancel_btn.configure(state="normal")
        self.results_btn.configure(state="disabled")
        self.explorer_btn.configure(state="disabled")
        self.prog_bar.set(0.0)
        self.log_box.delete("1.0", "end")
        self._log("Initialising 1D reactive transport model (speciating formation water and injectate)...")
        self._t_start = time.time()
        self._t_last = self._t_start
        self._last_frac = 0.0
        self._running = True
        self._queue = None
        self._proc = None
        try:
            ctx = mp.get_context("spawn")
            self._queue = ctx.Queue()
            import gui_worker
            self._proc = ctx.Process(target=gui_worker.run_simulation,
                                     args=(self.controller.current_params, self._queue), daemon=True)
            self._proc.start()
        except Exception:
            # fall back to a thread if a separate process cannot be started
            self._proc = None
            self._queue = queue_mod.Queue()
            import gui_worker
            threading.Thread(target=gui_worker.run_simulation,
                             args=(self.controller.current_params, self._queue), daemon=True).start()
        self.after(200, self._poll_queue)
        self.after(1000, self._heartbeat)

    def _poll_queue(self):
        if not self._running:
            return
        try:
            while True:
                msg = self._queue.get_nowait()
                kind = msg[0]
                if kind == "progress":
                    self._update_progress(msg[1], msg[2])
                elif kind == "done":
                    self._running = False
                    self.controller.current_results = msg[1]
                    self._finish_process()
                    self._on_success()
                    return
                elif kind == "error":
                    self._running = False
                    self._finish_process()
                    self._on_error(msg[1])
                    return
        except queue_mod.Empty:
            pass
        except Exception as err:   # broken queue
            self._running = False
            self._on_error(f"{err}\n{traceback.format_exc()}")
            return
        if self._proc is not None and not self._proc.is_alive() and self._queue.empty():
            self._running = False
            self._on_error(f"The solver process stopped unexpectedly (exit code {self._proc.exitcode}).")
            return
        self.after(200, self._poll_queue)

    def _finish_process(self):
        if self._proc is not None:
            self._proc.join(timeout=2)

    @staticmethod
    def _fmt(sec):
        sec = int(round(sec))
        h, rem = divmod(sec, 3600)
        m, s = divmod(rem, 60)
        return f"{h:d}:{m:02d}:{s:02d}" if h else f"{m:d}:{s:02d}"

    def _heartbeat(self):
        if not self._running:
            return
        now = time.time()
        txt = f"Running - elapsed {self._fmt(now - self._t_start)}"
        if self._last_frac > 0:
            done_t = self._t_last - self._t_start
            remaining = done_t * (1.0 - self._last_frac) / self._last_frac
            txt += f" | estimated time left ~{self._fmt(remaining)}"
        txt += f" | solving chemistry for the next step ({self._fmt(now - self._t_last)})"
        self.heartbeat_lbl.configure(text=txt)
        self.after(1000, self._heartbeat)

    def _abort_simulation(self):
        if not self._running:
            return
        self._running = False
        if self._proc is not None and self._proc.is_alive():
            self._proc.terminate()
            self._proc.join(timeout=5)
            self._log("Simulation aborted by user.")
        else:
            self._log("Abort requested (the current step will finish in the background).")
        self.run_btn.configure(state="normal")
        self.cancel_btn.configure(state="disabled")
        self.status_lbl.configure(text="Aborted.")
        self.heartbeat_lbl.configure(text="")

    def _update_progress(self, pct, msg):
        self._last_frac = pct
        self._t_last = time.time()
        self.prog_bar.set(pct)
        self.status_lbl.configure(text=msg)
        self._log(f"[{pct*100:5.1f}%] {msg}   (elapsed {self._fmt(self._t_last - self._t_start)})")

    def _on_success(self):
        res = self.controller.current_results
        s = res["summary"]
        self.run_btn.configure(state="normal")
        self.cancel_btn.configure(state="disabled")
        self.results_btn.configure(state="normal")
        self.explorer_btn.configure(state="normal")
        self.heartbeat_lbl.configure(text=f"Finished in {self._fmt(time.time() - self._t_start)}")
        self.prog_bar.set(1.0)
        self.status_lbl.configure(text="Simulation finished successfully!")

        A = res["grid"].cross_section_m2
        L = [
            "", "=" * 60, "SIMULATION COMPLETE - SUMMARY",
            f"  Rock type:                      {s['rock_type']}",
            f"  Theoretical capacity R_CO2:     {s.get('RCO2_kg_per_t', 0.0):.0f} kg CO2 per tonne rock",
            f"  Pore volumes flushed:           {s['pore_volumes_flushed']:.2f}",
            f"  Formation water / injectate pH: {s['formation_water_pH']:.2f} / {s['injectate_pH']:.2f}",
            f"  Lowest pH in column:            {s['pH_min']:.2f}",
            f"  Final pH inlet / mid / outlet:  {s['pH_final_inlet']:.2f} / {s['pH_final_mid']:.2f} / {s['pH_final_outlet']:.2f}",
            f"  CO2 injected:                   {1e3 * s['CO2_injected_t'] / A:.3f} kg per m2 of cross-section",
            f"  CO2 in carbonate minerals:      {1e3 * s['mineral_CO2_trapped_tonnes'] / A:.3f} kg per m2",
            f"  CO2 left the column (outflow):  {1e3 * s['CO2_outflow_t'] / A:.3f} kg per m2",
            f"  Mineralised fraction:           {100 * s['mineralised_fraction_of_supplied_C']:.1f} % of supplied carbon",
            f"  Carbonate front:                {s['carbonate_front_m']:.1f} m from inlet (furthest cell >1% of peak)",
            f"  Final porosity min / max:       {s['porosity_final_min']:.4f} / {s['porosity_final_max']:.4f}",
            f"  Carbon budget residual:         {s['C_balance_rel_residual_max']:.1e} (relative)",
            f"  Regime:                         {s['regime']}",
            f"  Solver time:                    {s['elapsed_seconds']:.1f} s",
            "=" * 60,
        ]
        for line in L:
            self._log(line)

    def _on_error(self, err_msg):
        self.run_btn.configure(state="normal")
        self.cancel_btn.configure(state="disabled")
        self.status_lbl.configure(text="Simulation failed.")
        self.heartbeat_lbl.configure(text="")
        self._log(f"\n[ERROR] Simulation halted:\n{err_msg}")


class OutputViewerFrame(ctk.CTkFrame):
    """Diagnostic plot visualizer and export hub for 1D spatial and temporal results."""
    def __init__(self, parent, controller):
        super().__init__(parent, fg_color="transparent")
        self.controller = controller
        self.current_figure = None
        self.canvas = None
        self.toolbar = None
        self._create_widgets()

    def _create_widgets(self):
        # Top Controls Bar
        ctrl = ctk.CTkFrame(self, corner_radius=10, height=50)
        ctrl.pack(fill="x", padx=20, pady=(15, 10))

        ctk.CTkLabel(ctrl, text="Diagnostic Figure:", font=ctk.CTkFont(size=13, weight="bold")).pack(side="left", padx=(15, 10))

        self.plot_options = [
            "Plot 1:  pH vs Time (Inlet, Mid, Outlet)",
            "Plot 2:  Spatial pH Front Propagation (Distance)",
            "Plot 3:  Porosity vs Time",
            "Plot 4:  Spatial Porosity Profiles",
            "Plot 5:  Primary Mineral Dissolution Fronts (Spatial)",
            "Plot 6:  Primary Mineral Dissolution vs Time",
            "Plot 7:  Carbonate Precipitation vs Time",
            "Plot 8:  Secondary Clay Mineral Evolution vs Time",
            "Plot 9:  Clay Mineral Spatial Distribution",
            "Plot 10: Darcy Velocity & Permeability (Kozeny-Carman)",
            "Plot 11: CO2 Trapping Partitioning (Aqueous vs Mineral)",
            "Plot 12: DIC & Alkalinity Spatial Profiles",
            "Plot 13: Saturation Indices vs Distance (PHREEQC computed)",
            "Plot 14: Space-Time Calcite Saturation Heatmap",
        ]
        self.plot_combo = ctk.CTkComboBox(ctrl, values=self.plot_options, width=480, height=35, command=self._on_plot_selected)
        self.plot_combo.set(self.plot_options[0])
        self.plot_combo.pack(side="left", padx=5)

        self.export_csv_btn = ctk.CTkButton(
            ctrl, text="Export CSV", width=100, height=35, fg_color="#0f766e", hover_color="#115e59", command=self._export_csv
        )
        self.export_csv_btn.pack(side="right", padx=(5, 15))

        self.export_png_btn = ctk.CTkButton(
            ctrl, text="Save All Plots", width=110, height=35, fg_color="#1d4ed8", hover_color="#1e40af", command=self._export_all_plots
        )
        self.export_png_btn.pack(side="right", padx=5)

        # Plot Canvas Container
        self.canvas_container = ctk.CTkFrame(self, corner_radius=10)
        self.canvas_container.pack(fill="both", expand=True, padx=20, pady=(0, 15))

    def on_show(self):
        if self.controller.current_results is not None:
            self._render_current_plot()

    def _on_plot_selected(self, _):
        self._render_current_plot()

    def _render_current_plot(self):
        res = self.controller.current_results
        if res is None:
            return

        choice = self.plot_combo.get()
        grid = res["grid"]
        x = grid.x_centers
        vcell = grid.cross_section_m2 * grid.dx   # bulk volume of one cell (m3)
        t_yr = res["time_days"] / 365.25
        n_t = len(t_yr)
        snap_indices = [0, n_t // 4, n_t // 2, (3 * n_t) // 4, n_t - 1]
        snap_colors = ["#2b5c8f", "#3c91e6", "#f18f01", "#c73e1d", "#582c4d"]

        # Clear existing
        if self.canvas is not None:
            self.canvas.get_tk_widget().destroy()
        if self.toolbar is not None:
            self.toolbar.destroy()
        if self.current_figure is not None:
            plt.close(self.current_figure)

        fig, ax = plt.subplots(figsize=(9, 5.5), facecolor="#1e293b")
        ax.set_facecolor("#0f172a")
        ax.tick_params(colors="white")
        for spine in ax.spines.values():
            spine.set_color("#475569")
        ax.xaxis.label.set_color("white")
        ax.yaxis.label.set_color("white")
        ax.title.set_color("white")

        if "Plot 1:" in choice:
            pH = res["pH_2d"]
            ax.plot(t_yr, pH[:, 0], label="Inlet (0 m)", color="#f87171", lw=2)
            ax.plot(t_yr, pH[:, grid.n_cells // 2], label=f"Midpoint ({grid.length_m/2:.0f} m)", color="#fbbf24", lw=2)
            ax.plot(t_yr, pH[:, -1], label=f"Outlet ({grid.length_m:.0f} m)", color="#60a5fa", lw=2)
            ax.set_xlabel("Time (years)")
            ax.set_ylabel("pH (Thermodynamic)")
            ax.set_title("Plot 1: pH Evolution at Inlet, Midpoint, and Outlet")
            ax.grid(True, alpha=0.25, color="gray")
            ax.legend(facecolor="#1e293b", edgecolor="#475569", labelcolor="white")

        elif "Plot 2:" in choice:
            pH = res["pH_2d"]
            for idx, c in zip(snap_indices, snap_colors):
                ax.plot(x, pH[idx, :], label=f"{t_yr[idx]:.1f} yr", color=c, lw=2)
            ax.set_xlabel("Distance along column (m)")
            ax.set_ylabel("pH")
            ax.set_title("Plot 2: Spatial pH Neutralisation Front Propagation")
            ax.grid(True, alpha=0.25, color="gray")
            ax.legend(facecolor="#1e293b", edgecolor="#475569", labelcolor="white")

        elif "Plot 3:" in choice:
            por = res["porosity_2d"]
            ax.plot(t_yr, por[:, 0], label="Inlet (0 m)", color="#f87171", lw=2)
            ax.plot(t_yr, por[:, grid.n_cells // 2], label="Midpoint", color="#fbbf24", lw=2)
            ax.plot(t_yr, por[:, -1], label="Outlet", color="#60a5fa", lw=2)
            ax.set_xlabel("Time (years)")
            ax.set_ylabel("Porosity")
            ax.set_title("Plot 3: Porosity Evolution (Kozeny-Carman Coupling)")
            ax.grid(True, alpha=0.25, color="gray")
            ax.legend(facecolor="#1e293b", edgecolor="#475569", labelcolor="white")

        elif "Plot 4:" in choice:
            por = res["porosity_2d"]
            for idx, c in zip(snap_indices, snap_colors):
                ax.plot(x, por[idx, :], label=f"{t_yr[idx]:.1f} yr", color=c, lw=2)
            ax.set_xlabel("Distance along column (m)")
            ax.set_ylabel("Porosity")
            ax.set_title("Plot 4: Spatial Porosity Profiles Across Column")
            ax.grid(True, alpha=0.25, color="gray")
            ax.legend(facecolor="#1e293b", edgecolor="#475569", labelcolor="white")

        elif "Plot 5:" in choice:
            min_2d = res["minerals_2d"]
            primary = [("Forsterite", "#34d399"), ("Fayalite", "#f87171"),
                       ("Chrysotile", "#fbbf24"), ("Brucite", "#e879f9"),
                       ("Albite", "#fca5a5"), ("K-feldspar", "#fde68a"),
                       ("Anorthite", "#6ee7b7"), ("Diopside", "#60a5fa"),
                       ("Enstatite", "#a78bfa"), ("Magnetite", "#f472b6")]
            for mineral, col in primary:
                if mineral in min_2d:
                    last_snap = min_2d[mineral][-1, :] / vcell
                    ax.plot(x, last_snap, label=mineral, color=col, lw=2)
            ax.set_xlabel("Distance along column (m)")
            ax.set_ylabel("Mineral amount (mol per m³ rock)")
            ax.set_title("Plot 5: Primary Mineral Dissolution Front (End of Simulation)")
            ax.grid(True, alpha=0.25, color="gray")
            ax.legend(facecolor="#1e293b", edgecolor="#475569", labelcolor="white")

        elif "Plot 6:" in choice:
            min_2d = res["minerals_2d"]
            primary = [("Forsterite", "#34d399"), ("Fayalite", "#f87171"),
                       ("Chrysotile", "#fbbf24"), ("Brucite", "#e879f9"),
                       ("Albite", "#fca5a5"), ("K-feldspar", "#fde68a"),
                       ("Anorthite", "#6ee7b7"), ("Diopside", "#60a5fa"),
                       ("Enstatite", "#a78bfa"), ("Magnetite", "#f472b6")]
            for mineral, col in primary:
                if mineral in min_2d:
                    # column-integrated dissolution (initial - current)
                    dissolved = [np.sum(np.maximum(0.0, min_2d[mineral][0] - min_2d[mineral][i]))
                                 for i in range(len(t_yr))]
                    ax.plot(t_yr, dissolved, label=mineral, color=col, lw=2)
            ax.set_xlabel("Time (years)")
            ax.set_ylabel("Total Dissolved (mol across column)")
            ax.set_title("Plot 6: Primary Mineral Dissolution Rate over Time")
            ax.grid(True, alpha=0.25, color="gray")
            ax.legend(facecolor="#1e293b", edgecolor="#475569", labelcolor="white")

        elif "Plot 7:" in choice:
            min_2d = res["minerals_2d"]
            for carb, col in [("Calcite", "#60a5fa"), ("Magnesite", "#34d399"), ("Dolomite", "#fbbf24"), ("Siderite", "#f87171")]:
                delta = [np.sum(np.maximum(0.0, min_2d[carb][i] - min_2d[carb][0])) for i in range(n_t)]
                ax.plot(t_yr, delta, label=carb, color=col, lw=2)
            ax.set_xlabel("Time (years)")
            ax.set_ylabel("Total Precipitated Moles across Column")
            ax.set_title("Plot 7: Carbonate Mineral Trapping Dynamics")
            ax.grid(True, alpha=0.25, color="gray")
            ax.legend(facecolor="#1e293b", edgecolor="#475569", labelcolor="white")

        elif "Plot 8:" in choice:
            min_2d = res["minerals_2d"]
            clays = [("Kaolinite", "#60a5fa"), ("Illite", "#fbbf24"),
                     ("Smectite", "#34d399"), ("Chlorite", "#f87171"), ("Montmorillonite", "#a78bfa")]
            any_found = False
            for mineral, col in clays:
                if mineral in min_2d:
                    any_found = True
                    precipitated = [np.sum(np.maximum(0.0, min_2d[mineral][i] - min_2d[mineral][0]))
                                    for i in range(len(t_yr))]
                    ax.plot(t_yr, precipitated, label=mineral, color=col, lw=2)
            if not any_found:
                ax.text(0.5, 0.5, "No clay minerals tracked in this simulation",
                        transform=ax.transAxes, ha="center", va="center", color="#9ca3af", fontsize=12)
            ax.set_xlabel("Time (years)")
            ax.set_ylabel("Total Precipitated (mol across column)")
            ax.set_title("Plot 8: Secondary Clay Mineral Formation vs Time")
            ax.grid(True, alpha=0.25, color="gray")
            ax.legend(facecolor="#1e293b", edgecolor="#475569", labelcolor="white")

        elif "Plot 9:" in choice:
            min_2d = res["minerals_2d"]
            clays = [("Kaolinite", "#60a5fa"), ("Illite", "#fbbf24"),
                     ("Smectite", "#34d399"), ("Chlorite", "#f87171"), ("Montmorillonite", "#a78bfa")]
            any_found = False
            for mineral, col in clays:
                if mineral in min_2d:
                    any_found = True
                    for idx, c in zip(snap_indices[-2:], snap_colors[-2:]):
                        ax.plot(x, min_2d[mineral][idx, :] / vcell,
                                label=f"{mineral} @ {t_yr[idx]:.1f} yr", color=c, lw=2,
                                linestyle="-" if mineral == "Kaolinite" else "--")
            if not any_found:
                ax.text(0.5, 0.5, "No clay minerals tracked in this simulation",
                        transform=ax.transAxes, ha="center", va="center", color="#9ca3af", fontsize=12)
            ax.set_xlabel("Distance along column (m)")
            ax.set_ylabel("Mineral amount (mol per m³ rock)")
            ax.set_title("Plot 9: Clay Mineral Spatial Distribution across Column")
            ax.grid(True, alpha=0.25, color="gray")
            ax.legend(facecolor="#1e293b", edgecolor="#475569", labelcolor="white")

        elif "Plot 10:" in choice:
            vel = res.get("velocity_ms", None)
            perm = res.get("permeability_2d", None)
            por = res["porosity_2d"]
            ax2 = ax.twinx()
            ax2.tick_params(colors="white")
            ax2.yaxis.label.set_color("white")
            ax2.spines["right"].set_color("#475569")
            # Porosity (always available)
            ax.plot(t_yr, por[:, 0], color="#60a5fa", lw=2, label="Porosity Inlet")
            ax.plot(t_yr, por[:, -1], color="#93c5fd", lw=2, linestyle="--", label="Porosity Outlet")
            ax.set_ylabel("Porosity", color="#60a5fa")
            ax.set_xlabel("Time (years)")
            if perm is not None:
                ax2.plot(t_yr, perm[:, 0], color="#f59e0b", lw=2, label="k/k0 inlet")
                ax2.set_ylabel("Permeability ratio k/k0", color="#f59e0b")
            elif vel is not None:
                ax2.plot(t_yr, np.full_like(t_yr, vel), color="#f59e0b", lw=2,
                         linestyle=":", label="Darcy velocity (const)")
                ax2.set_ylabel("Darcy Velocity (m/s)", color="#f59e0b")
            ax.set_title("Plot 10: Kozeny-Carman Porosity-Permeability Coupling")
            ax.grid(True, alpha=0.25, color="gray")
            lines1, lbl1 = ax.get_legend_handles_labels()
            lines2, lbl2 = ax2.get_legend_handles_labels()
            ax.legend(lines1 + lines2, lbl1 + lbl2, facecolor="#1e293b",
                      edgecolor="#475569", labelcolor="white")

        elif "Plot 11:" in choice:
            tot = res["total_CO2_tonnes"]
            min_co2 = res["mineral_CO2_tonnes"]
            aq_co2 = res["aqueous_CO2_tonnes"]
            ax.plot(t_yr, tot, label="Total Trapped CO2", color="#93c5fd", lw=2.5)
            ax.plot(t_yr, min_co2, label="Solid Mineral Carbonation", color="#34d399", lw=2)
            ax.plot(t_yr, aq_co2, label="Aqueous Dissolved DIC", color="#38bdf8", lw=2, linestyle="--")
            ax.set_xlabel("Time (years)")
            ax.set_ylabel("CO2 Trapped (metric tonnes)")
            ax.set_title("Plot 11: CO2 Trapping Partitioning (Solubility vs Mineralisation)")
            ax.grid(True, alpha=0.25, color="gray")
            ax.legend(facecolor="#1e293b", edgecolor="#475569", labelcolor="white")

        elif "Plot 12:" in choice:
            dic_2d = res.get("dic_2d", None)
            alk_2d = res.get("alkalinity_2d", None)
            if dic_2d is not None:
                for idx, c in zip(snap_indices, snap_colors):
                    ax.plot(x, dic_2d[idx, :] * 1000.0, label=f"DIC {t_yr[idx]:.1f} yr",
                            color=c, lw=2)
                ax.set_ylabel("DIC (mmol/kgw)", color="#60a5fa")
                ax.yaxis.label.set_color("#60a5fa")
            if alk_2d is not None:
                ax2 = ax.twinx()
                ax2.tick_params(colors="white")
                ax2.yaxis.label.set_color("#f59e0b")
                ax2.spines["right"].set_color("#475569")
                ax2.plot(x, alk_2d[-1, :] * 1000.0, color="#f59e0b", lw=2.5,
                         linestyle="--", label=f"Alkalinity @ {t_yr[-1]:.1f} yr")
                ax2.set_ylabel("Total alkalinity (meq/kgw)", color="#f59e0b")
            if dic_2d is None and alk_2d is None:
                ax.text(0.5, 0.5, "DIC/Alkalinity data not stored in results\n(enable store_dic=True in engine)",
                        transform=ax.transAxes, ha="center", va="center",
                        color="#9ca3af", fontsize=11)
            ax.set_xlabel("Distance along column (m)")
            ax.set_title("Plot 12: DIC & Total Alkalinity Spatial Profiles")
            ax.grid(True, alpha=0.25, color="gray")
            ax.legend(facecolor="#1e293b", edgecolor="#475569", labelcolor="white")

        elif "Plot 13:" in choice:
            si_2d = res["si_2d"]
            for m, col in [("Calcite", "#60a5fa"), ("Magnesite", "#34d399"), ("Dolomite", "#fbbf24"), ("Siderite", "#f87171")]:
                ax.plot(x, si_2d[m][-1, :], label=f"SI {m}", color=col, lw=2)
            ax.axhline(0.0, color="#cbd5e1", linestyle="--", alpha=0.8, label="Equilibrium (SI=0)")
            ax.set_xlabel("Distance along column (m)")
            ax.set_ylabel("Saturation Index (log IAP/Ksp)")
            ax.set_title(f"Plot 13: Carbonate Saturation Indices across Column (t = {t_yr[-1]:.1f} yr)")
            ax.grid(True, alpha=0.25, color="gray")
            ax.legend(facecolor="#1e293b", edgecolor="#475569", labelcolor="white")

        elif "Plot 14:" in choice:
            si_calcite = res["si_2d"]["Calcite"]
            X, T = np.meshgrid(x, t_yr)
            im = ax.pcolormesh(X, T, si_calcite, shading="auto", cmap="coolwarm", vmin=-2, vmax=2)
            cbar = fig.colorbar(im, ax=ax)
            cbar.set_label("Calcite SI", color="white")
            cbar.ax.yaxis.set_tick_params(color="white")
            plt.setp(plt.getp(cbar.ax.axes, "yticklabels"), color="white")
            ax.set_xlabel("Distance along column (m)")
            ax.set_ylabel("Time (years)")
            ax.set_title("Plot 14: Space-Time Calcite Saturation Dynamics (IPhreeqc)")

        self.current_figure = fig
        self.canvas = FigureCanvasTkAgg(fig, master=self.canvas_container)
        self.canvas.draw()
        self.canvas.get_tk_widget().pack(fill="both", expand=True)

        self.toolbar = NavigationToolbar2Tk(self.canvas, self.canvas_container)
        self.toolbar.update()

    def _export_csv(self):
        res = self.controller.current_results
        if res is None:
            return
        out_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "outputs")
        os.makedirs(out_dir, exist_ok=True)
        csv_path = os.path.join(out_dir, f"{res['summary']['sample_name']}_1D_results.csv")
        res["dataframe"].to_csv(csv_path, index=False)
        tkmsg.showinfo("Export Complete", f"Results exported to:\n{csv_path}")

    def _export_all_plots(self):
        res = self.controller.current_results
        if res is None:
            return
        out_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "outputs")
        plots = plot_all_1d_diagnostics(res, output_dir=out_dir, sample_name=res["summary"]["sample_name"])
        tkmsg.showinfo("Plots Saved", f"Saved {len(plots)} diagnostic figures in:\n{out_dir}")




# ----------------------------------------------------------------------
# Results Explorer: choose the data view, the X axis and any number of Y
# variables, as in GeoRTM 0D. Every table can be exported.
# ----------------------------------------------------------------------
VIEW_TIME = "Time series at one location"
VIEW_PROFILE = "Profile along the column at one time"
VIEW_COLUMN = "Whole-column totals vs time"


def _cell_variables(res: Dict[str, Any], t_idx=None, c_idx=None) -> Dict[str, np.ndarray]:
    """Per-cell variables, sliced either at one time (t_idx) or one cell (c_idx)."""
    grid = res["grid"]
    vcell = grid.cross_section_m2 * grid.dx

    def sl(a):
        a = np.asarray(a, dtype=float)
        return a[t_idx, :] if t_idx is not None else a[:, c_idx]

    out: Dict[str, np.ndarray] = {}
    out["pH"] = sl(res["pH_2d"])
    out["Porosity (-)"] = sl(res["porosity_2d"])
    if "permeability_2d" in res:
        out["Permeability ratio k/k0 (-)"] = sl(res["permeability_2d"])
    out["DIC (mmol/kgw)"] = sl(res["dic_2d"]) * 1e3
    out["Alkalinity (meq/kgw)"] = sl(res["alkalinity_2d"]) * 1e3
    for e in ("Ca", "Mg", "Fe", "Si", "Na", "K", "Al", "Cl"):
        hist = res.get("species_history")
        if hist and e in hist[0]:
            arr = np.array([h[e] for h in hist])
            out[f"Dissolved {e} (mmol/kgw)"] = sl(arr) * 1e3
    for m, a in res["minerals_2d"].items():
        out[f"{m} (mol per m³ rock)"] = sl(a) / vcell
    for m, a in res["minerals_2d"].items():
        a = np.asarray(a, dtype=float)
        out[f"{m} change since t=0 (mol per m³ rock)"] = sl(a - a[0:1, :]) / vcell
    for m, a in res["si_2d"].items():
        out[f"SI {m}"] = sl(a)
    return out


def build_explorer_table(res: Dict[str, Any], view: str, index: int) -> pd.DataFrame:
    t_d = np.asarray(res["time_days"], dtype=float)
    x = res["grid"].x_centers
    if view == VIEW_TIME:
        d = {"Time (yr)": t_d / 365.25, "Time (days)": t_d}
        d.update(_cell_variables(res, c_idx=index))
        d["Darcy flux q (m/s)"] = np.asarray(res["velocity_ms"], dtype=float)
        return pd.DataFrame(d)
    if view == VIEW_PROFILE:
        d = {"Distance from inlet (m)": x}
        d.update(_cell_variables(res, t_idx=index))
        return pd.DataFrame(d)
    # whole-column totals
    d = {"Time (yr)": t_d / 365.25, "Time (days)": t_d}
    d["CO2 injected, cumulative (t)"] = np.asarray(res["CO2_injected_tonnes"], dtype=float)
    d["CO2 in carbonate minerals (t)"] = np.asarray(res["mineral_CO2_tonnes"], dtype=float)
    d["CO2 change in pore water (t)"] = np.asarray(res["aqueous_CO2_tonnes"], dtype=float)
    mbC = res["mass_balance"]["C"]
    d["Carbon inflow, cumulative (mol)"] = np.asarray(mbC["cum_in_mol"], dtype=float)
    d["Carbon outflow, cumulative (mol)"] = np.asarray(mbC["cum_out_mol"], dtype=float)
    d["Carbon dissolved in column (mol)"] = np.asarray(mbC["aqueous_mol"], dtype=float)
    d["Carbon in solids (mol)"] = np.asarray(mbC["solid_mol"], dtype=float)
    for e, mb in res["mass_balance"].items():
        d[f"{e} budget residual, relative (-)"] = np.abs(np.asarray(mb["rel_residual"], dtype=float))
    for m, a in res["minerals_2d"].items():
        a = np.asarray(a, dtype=float)
        d[f"{m}, column total (mol)"] = a.sum(axis=1)
        d[f"{m}, change since t=0 (mol)"] = a.sum(axis=1) - a[0].sum()
    d["Mean porosity (-)"] = np.asarray(res["porosity_2d"], dtype=float).mean(axis=1)
    d["Darcy flux q (m/s)"] = np.asarray(res["velocity_ms"], dtype=float)
    d["pH at inlet cell"] = np.asarray(res["pH_2d"], dtype=float)[:, 0]
    d["pH at outlet cell"] = np.asarray(res["pH_2d"], dtype=float)[:, -1]
    n = min(len(v) for v in d.values())
    return pd.DataFrame({k: np.asarray(v)[:n] for k, v in d.items()})


class ResultsExplorerFrame(ctk.CTkFrame):
    """Choose the data view, the X axis and the Y variables; plot, save and export."""
    PALETTE = ["#1f77b4", "#d62728", "#2ca02c", "#ff7f0e", "#9467bd", "#8c564b",
               "#e377c2", "#17becf", "#7f7f7f", "#bcbd22"]

    def __init__(self, parent, controller):
        super().__init__(parent, fg_color="transparent")
        self.controller = controller
        self.table: Optional[pd.DataFrame] = None
        self.y_checks: Dict[str, ctk.CTkCheckBox] = {}
        self.y_vars: Dict[str, ctk.BooleanVar] = {}
        self.canvas = None
        self.toolbar = None
        self.figure = None
        self._shown_results = None
        self._build()

    # ---------------- layout ----------------
    def _build(self):
        self.grid_columnconfigure(1, weight=1)
        self.grid_rowconfigure(0, weight=1)
        left = ctk.CTkScrollableFrame(self, width=330, corner_radius=10)
        left.grid(row=0, column=0, sticky="nsew", padx=(15, 8), pady=15)
        L = lambda t: ctk.CTkLabel(left, text=t, font=ctk.CTkFont(size=13, weight="bold")).pack(anchor="w", pady=(10, 3))

        ctk.CTkLabel(left, text="Results Explorer", font=ctk.CTkFont(size=20, weight="bold"),
                     text_color="#60a5fa").pack(anchor="w", pady=(4, 2))
        self.info_lbl = ctk.CTkLabel(left, text="Run a simulation first.", font=ctk.CTkFont(size=11),
                                     text_color="#9ca3af", wraplength=300, justify="left")
        self.info_lbl.pack(anchor="w")

        L("1. Data view")
        self.view_combo = ctk.CTkComboBox(left, values=[VIEW_TIME, VIEW_PROFILE, VIEW_COLUMN], width=310,
                                          command=lambda _: self._rebuild_table(reset=True))
        self.view_combo.set(VIEW_TIME)
        self.view_combo.pack(anchor="w")

        self.where_lbl = ctk.CTkLabel(left, text="Location", font=ctk.CTkFont(size=13, weight="bold"))
        self.where_lbl.pack(anchor="w", pady=(10, 3))
        self.where_combo = ctk.CTkComboBox(left, values=[""], width=310,
                                           command=lambda _: self._rebuild_table(reset=False))
        self.where_combo.pack(anchor="w")

        L("2. X axis")
        self.x_combo = ctk.CTkComboBox(left, values=[""], width=310)
        self.x_combo.pack(anchor="w")

        L("3. Y axis (tick one or more)")
        self.search_var = ctk.StringVar()
        self.search_var.trace_add("write", lambda *a: self._filter_y())
        ctk.CTkEntry(left, textvariable=self.search_var, placeholder_text="Search variables (e.g. SI, Magnesite, pH)",
                     width=310).pack(anchor="w", pady=(0, 4))
        qrow = ctk.CTkFrame(left, fg_color="transparent")
        qrow.pack(anchor="w", pady=(0, 4))
        for txt, cat in (("Clear", None), ("Carbonates", "carb"), ("SI", "si"), ("Water", "water")):
            ctk.CTkButton(qrow, text=txt, width=72, height=26, command=lambda c=cat: self._quick(c)).pack(side="left", padx=2)
        self.y_frame = ctk.CTkScrollableFrame(left, width=300, height=260)
        self.y_frame.pack(anchor="w", fill="x")

        L("4. Options")
        self.logx = ctk.BooleanVar(value=False)
        self.logy = ctk.BooleanVar(value=False)
        self.panels = ctk.BooleanVar(value=False)
        self.markers = ctk.BooleanVar(value=True)
        ctk.CTkCheckBox(left, text="Log X axis", variable=self.logx).pack(anchor="w", pady=2)
        ctk.CTkCheckBox(left, text="Log Y axis", variable=self.logy).pack(anchor="w", pady=2)
        ctk.CTkCheckBox(left, text="One panel per variable", variable=self.panels).pack(anchor="w", pady=2)
        ctk.CTkCheckBox(left, text="Show markers", variable=self.markers).pack(anchor="w", pady=2)

        ctk.CTkButton(left, text="Plot", height=38, fg_color="#059669", hover_color="#047857",
                      font=ctk.CTkFont(size=14, weight="bold"), command=self._plot).pack(fill="x", pady=(14, 4))
        ctk.CTkButton(left, text="Save figure (PNG / PDF / SVG)", height=32, command=self._save_fig).pack(fill="x", pady=4)
        ctk.CTkButton(left, text="Export this table (CSV / Excel)", height=32, fg_color="#0f766e",
                      hover_color="#115e59", command=self._export_table).pack(fill="x", pady=4)

        self.plot_area = ctk.CTkFrame(self, corner_radius=10, fg_color="white")
        self.plot_area.grid(row=0, column=1, sticky="nsew", padx=(8, 15), pady=15)

    # ---------------- data ----------------
    def on_show(self):
        res = self.controller.current_results
        if res is None:
            self.info_lbl.configure(text="Run a simulation first.")
            return
        if res is not self._shown_results:
            self._shown_results = res
            s = res["summary"]
            self.info_lbl.configure(text=f"{s['sample_name']} | {s['n_cells']} cells, "
                                         f"{len(res['time_days'])} time levels, {s['simulation_time_yr']:.2f} yr")
            self._rebuild_table(reset=True)

    def _where_values(self, view):
        res = self.controller.current_results
        if view == VIEW_TIME:
            return [f"x = {xx:.2f} m (cell {i + 1})" for i, xx in enumerate(res["grid"].x_centers)]
        if view == VIEW_PROFILE:
            return [f"t = {t / 365.25:.3f} yr (step {k})" for k, t in enumerate(res["time_days"])]
        return ["(whole column)"]

    def _rebuild_table(self, reset: bool):
        res = self.controller.current_results
        if res is None:
            return
        view = self.view_combo.get()
        vals = self._where_values(view)
        if reset:
            self.where_combo.configure(values=vals)
            self.where_combo.set(vals[0] if view != VIEW_PROFILE else vals[-1])
            self.where_lbl.configure(text={VIEW_TIME: "Location (cell)", VIEW_PROFILE: "Time",
                                           VIEW_COLUMN: "Location"}[view])
        try:
            idx = vals.index(self.where_combo.get())
        except ValueError:
            idx = 0
        previous = [c for c, v in self.y_vars.items() if v.get()]
        self.table = build_explorer_table(res, view, idx)
        cols = list(self.table.columns)
        old_x = self.x_combo.get()
        self.x_combo.configure(values=cols)
        self.x_combo.set(old_x if (old_x in cols and not reset) else cols[0])
        for w in self.y_frame.winfo_children():
            w.destroy()
        self.y_checks.clear()
        self.y_vars.clear()
        default = previous if not reset else ([c for c in ("pH",) if c in cols] or
                                               [c for c in cols if "carbonate" in c.lower()][:1])
        for c in cols:
            if self.table[c].isna().all():
                continue
            v = ctk.BooleanVar(value=c in default)
            cb = ctk.CTkCheckBox(self.y_frame, text=c, variable=v, font=ctk.CTkFont(size=11),
                                 checkbox_width=16, checkbox_height=16)
            cb.pack(anchor="w", pady=1)
            self.y_checks[c] = cb
            self.y_vars[c] = v
        self._filter_y()
        self._plot()

    def _filter_y(self):
        q = self.search_var.get().strip().lower()
        for c, cb in self.y_checks.items():
            cb.pack_forget()
        for c, cb in self.y_checks.items():
            if not q or q in c.lower():
                cb.pack(anchor="w", pady=1)

    def _quick(self, cat):
        carb = ("Calcite", "Magnesite", "Dolomite", "Siderite")
        for c, v in self.y_vars.items():
            if cat is None:
                v.set(False)
            elif cat == "carb":
                v.set(any(c.startswith(m) for m in carb) and "change" in c)
            elif cat == "si":
                v.set(c.startswith("SI "))
            elif cat == "water":
                v.set(c.startswith("pH") or c.startswith("DIC") or c.startswith("Dissolved"))

    # ---------------- plotting ----------------
    def _plot(self):
        if self.table is None:
            return
        xcol = self.x_combo.get()
        ycols = [c for c, v in self.y_vars.items() if v.get() and c != xcol]
        if xcol not in self.table.columns:
            return
        if self.canvas is not None:
            self.canvas.get_tk_widget().destroy()
        if self.toolbar is not None:
            self.toolbar.destroy()
        n = len(ycols)
        if self.panels.get() and n > 1:
            ncol = 2 if n > 1 else 1
            nrow = int(np.ceil(n / ncol))
            fig = Figure(figsize=(9, max(4.0, 2.4 * nrow)), layout="constrained")
            axes = fig.subplots(nrow, ncol, squeeze=False, sharex=True).ravel()
            for a in axes[n:]:
                a.set_visible(False)
        else:
            fig = Figure(figsize=(9, 5.5), layout="constrained")
            ax = fig.subplots()
            axes = [ax] * max(n, 1)
        x = self.table[xcol].to_numpy(dtype=float)
        order = np.argsort(x) if not xcol.startswith(("Time", "Distance")) else np.arange(len(x))
        for k, c in enumerate(ycols):
            a = axes[k]
            y = self.table[c].to_numpy(dtype=float)
            a.plot(x[order], y[order], color=self.PALETTE[k % len(self.PALETTE)], lw=1.8,
                   marker="o" if self.markers.get() else None, ms=3, label=c)
            if self.panels.get() and n > 1:
                a.set_ylabel(c, fontsize=8)
        multi = self.panels.get() and n > 1
        for k, a in enumerate(axes[:max(n, 1)] if multi else axes[:1]):
            a.grid(True, alpha=0.3)
            if self.logx.get():
                a.set_xscale("log")
            if self.logy.get():
                a.set_yscale("log")
            if not multi or k >= n - 2:   # x label on the bottom panels only
                a.set_xlabel(xcol)
        if not (self.panels.get() and n > 1):
            ax = axes[0]
            if n == 1:
                ax.set_ylabel(ycols[0])
            elif n > 1:
                ax.legend(fontsize=8, loc="best")
            else:
                ax.text(0.5, 0.5, "Tick one or more variables for the Y axis", transform=ax.transAxes,
                        ha="center", va="center", color="#6b7280")
        res = self.controller.current_results
        where = self.where_combo.get() if self.view_combo.get() != VIEW_COLUMN else "whole column"
        fig.suptitle(f"{res['summary']['sample_name']} - {where}", fontsize=11)
        self.figure = fig
        self.canvas = FigureCanvasTkAgg(fig, master=self.plot_area)
        self.canvas.draw()
        self.toolbar = NavigationToolbar2Tk(self.canvas, self.plot_area)
        self.toolbar.update()
        self.canvas.get_tk_widget().pack(fill="both", expand=True)

    def _save_fig(self):
        if self.figure is None:
            return
        path = tkfd.asksaveasfilename(defaultextension=".png",
                                      filetypes=[("PNG", "*.png"), ("PDF", "*.pdf"), ("SVG", "*.svg")])
        if path:
            self.figure.savefig(path, dpi=300, bbox_inches="tight")
            tkmsg.showinfo("Saved", f"Figure saved:\n{path}")

    def _export_table(self):
        if self.table is None:
            return
        path = tkfd.asksaveasfilename(defaultextension=".csv",
                                      filetypes=[("CSV", "*.csv"), ("Excel", "*.xlsx")])
        if not path:
            return
        if path.lower().endswith(".xlsx"):
            self.table.to_excel(path, index=False)
        else:
            self.table.to_csv(path, index=False)
        tkmsg.showinfo("Exported", f"Table exported:\n{path}")



class GeoRTM1DApp(ctk.CTk):
    """Main window for GeoRTM 1D application."""
    def __init__(self):
        super().__init__()
        self.title("GeoRTM 1D - Reactive Transport Model for CO2 Mineralisation")
        self.geometry("1180x820")
        self.minsize(1000, 700)

        self.current_params: Optional[SimulationParams1D] = None
        self.current_results: Optional[Dict[str, Any]] = None

        self._build_layout()
        self.protocol("WM_DELETE_WINDOW", self._on_close)

    def _on_close(self):
        runner = self.frames.get("RunnerFrame")
        proc = getattr(runner, "_proc", None)
        if proc is not None and proc.is_alive():
            proc.terminate()
            proc.join(timeout=5)
        plt.close("all")
        self.quit()
        self.destroy()

    def _build_layout(self):
        self.grid_rowconfigure(0, weight=1)
        self.grid_columnconfigure(1, weight=1)

        # Sidebar
        sidebar = ctk.CTkFrame(self, width=220, corner_radius=0, fg_color="#0f172a")
        sidebar.grid(row=0, column=0, sticky="nsew")
        sidebar.grid_rowconfigure(6, weight=1)

        ctk.CTkLabel(sidebar, text="GeoRTM 1D", font=ctk.CTkFont(size=22, weight="bold"), text_color="#60a5fa").pack(padx=20, pady=(25, 5), anchor="w")
        ctk.CTkLabel(sidebar, text=f"Version {__version__}", font=ctk.CTkFont(size=11), text_color="#64748b").pack(padx=20, pady=(0, 20), anchor="w")

        nav_items = [
            ("Input Config", "InputConfigFrame"),
            ("Simulation Runner", "RunnerFrame"),
            ("Diagnostic Plots", "OutputViewerFrame"),
            ("Results Explorer", "ResultsExplorerFrame"),
        ]
        self.nav_buttons = {}
        for text, frame_name in nav_items:
            btn = ctk.CTkButton(
                sidebar,
                text=text,
                height=38,
                anchor="w",
                font=ctk.CTkFont(size=13, weight="bold"),
                fg_color="transparent",
                text_color="#e2e8f0",
                hover_color="#1e293b",
                command=lambda fn=frame_name: self.show_frame(fn),
            )
            btn.pack(fill="x", padx=12, pady=4)
            self.nav_buttons[frame_name] = btn

        # Content frames
        self.container = ctk.CTkFrame(self, fg_color="#0b1120")
        self.container.grid(row=0, column=1, sticky="nsew")
        self.container.grid_rowconfigure(0, weight=1)
        self.container.grid_columnconfigure(0, weight=1)

        self.frames = {}
        for F in (InputConfigFrame, RunnerFrame, OutputViewerFrame, ResultsExplorerFrame):
            page_name = F.__name__
            frame = F(parent=self.container, controller=self)
            self.frames[page_name] = frame
            frame.grid(row=0, column=0, sticky="nsew")

        self.show_frame("InputConfigFrame")

    def show_frame(self, page_name: str):
        frame = self.frames[page_name]
        frame.tkraise()
        if hasattr(frame, "on_show"):
            frame.on_show()

        for fn, btn in self.nav_buttons.items():
            if fn == page_name:
                btn.configure(fg_color="#1e293b", text_color="#60a5fa")
            else:
                btn.configure(fg_color="transparent", text_color="#e2e8f0")


def main():
    mp.freeze_support()
    app = GeoRTM1DApp()
    app.mainloop()


if __name__ == "__main__":
    main()
