"""
Input Configuration Frame
==========================
Dynamic parameter input panel with temperature modes and injection phases.
"""

import customtkinter as ctk
from tkinter import filedialog
import json
import os
from typing import Dict, Any, List, Optional, TYPE_CHECKING
import pandas as pd

if TYPE_CHECKING:
    from gui.app import RTMApp


class InputConfigFrame(ctk.CTkFrame):
    """Dynamic input configuration panel."""
    
    def __init__(self, parent, controller: 'RTMApp'):
        super().__init__(parent, fg_color="transparent")
        self.controller = controller
        
        # State
        self.xrf_data: Dict[str, float] = {}
        self.xrf_file_path: str = ""
        self.available_samples: List[str] = []
        
        self._create_widgets()
    
    def _create_widgets(self):
        """Create all widgets."""
        # Scrollable main area
        scroll = ctk.CTkScrollableFrame(self, fg_color="transparent")
        scroll.pack(fill="both", expand=True, padx=20, pady=20)
        
        # Title
        title = ctk.CTkLabel(scroll, text="📥 Input Configuration",
                            font=ctk.CTkFont(size=28, weight="bold"))
        title.pack(anchor="w", pady=(0, 5))
        
        subtitle = ctk.CTkLabel(scroll, text="Universal RTM Configuration - CO2 Geological Sequestration",
                               font=ctk.CTkFont(size=13), text_color=("gray50", "gray50"))
        subtitle.pack(anchor="w", pady=(0, 20))
        
        # === DATA INPUT ===
        self._create_section(scroll, "📂 XRF Data Input")
        self._create_data_input(scroll)
        
        # === XRF COMPOSITION ===
        self._create_section(scroll, "🧪 XRF Composition (wt%)")
        self._create_xrf_grid(scroll)
        
        # === TIME PHASES ===
        self._create_section(scroll, "⏱️ Simulation Time Phases")
        self._create_time_phases(scroll)
        
        # === TEMPERATURE SETTINGS ===
        self._create_section(scroll, "🌡️ Temperature Settings")
        self._create_temperature_settings(scroll)
        
        # === PRESSURE SETTINGS ===
        self._create_section(scroll, "💨 CO2 Pressure Settings")
        self._create_pressure_settings(scroll)
        
        # === ROCK PROPERTIES ===
        self._create_section(scroll, "🪨 Rock Properties")
        self._create_rock_properties(scroll)
        
        # === ACTION BUTTONS ===
        self._create_action_buttons(scroll)
    
    def _create_section(self, parent, text: str):
        """Create section header."""
        lbl = ctk.CTkLabel(parent, text=text, font=ctk.CTkFont(size=18, weight="bold"))
        lbl.pack(anchor="w", pady=(15, 10))
    
    def _create_data_input(self, scroll):
        """Create data input section."""
        frame = ctk.CTkFrame(scroll, corner_radius=12)
        frame.pack(fill="x", pady=(0, 10))
        inner = ctk.CTkFrame(frame, fg_color="transparent")
        inner.pack(fill="x", padx=20, pady=15)
        
        # Input method
        method_row = ctk.CTkFrame(inner, fg_color="transparent")
        method_row.pack(fill="x", pady=(0, 10))
        
        self.method_var = ctk.StringVar(value="excel")
        for val, txt in [("excel", "Load Excel"), ("manual", "Manual Entry"), ("json", "Load JSON")]:
            rb = ctk.CTkRadioButton(method_row, text=txt, variable=self.method_var, 
                                   value=val, command=self._on_method_change)
            rb.pack(side="left", padx=(0, 15))
        
        # File browser
        file_row = ctk.CTkFrame(inner, fg_color="transparent")
        file_row.pack(fill="x", pady=(0, 10))
        
        self.file_entry = ctk.CTkEntry(file_row, placeholder_text="Select data file...", height=38)
        self.file_entry.pack(side="left", fill="x", expand=True, padx=(0, 10))
        
        self.browse_btn = ctk.CTkButton(file_row, text="Browse", width=80, height=38,
                                       fg_color="#0f3460", command=self._browse_file)
        self.browse_btn.pack(side="right")
        
        # Sample selector
        sample_row = ctk.CTkFrame(inner, fg_color="transparent")
        sample_row.pack(fill="x")
        
        ctk.CTkLabel(sample_row, text="Sample:", font=ctk.CTkFont(size=13)).pack(side="left")
        self.sample_dropdown = ctk.CTkComboBox(sample_row, values=["Load file first..."],
                                               height=35, state="disabled", command=self._on_sample_select)
        self.sample_dropdown.pack(side="left", padx=(10, 0), fill="x", expand=True)
        
        # Sample name
        self.name_entry = ctk.CTkEntry(inner, placeholder_text="Sample Name", height=38)
        self.name_entry.pack(fill="x", pady=(10, 0))
        self.name_entry.insert(0, "Sample")
    
    def _create_xrf_grid(self, scroll):
        """Create XRF oxide entry grid."""
        frame = ctk.CTkFrame(scroll, corner_radius=12)
        frame.pack(fill="x", pady=(0, 10))
        inner = ctk.CTkFrame(frame, fg_color="transparent")
        inner.pack(fill="x", padx=20, pady=15)
        
        self.xrf_entries: Dict[str, ctk.CTkEntry] = {}
        oxides = ['SiO2', 'TiO2', 'Al2O3', 'Cr2O3', 'Fe2O3', 'FeO',
                  'MnO', 'MgO', 'CaO', 'Na2O', 'K2O', 'NiO']
        
        grid = ctk.CTkFrame(inner, fg_color="transparent")
        grid.pack(fill="x")
        
        for i, oxide in enumerate(oxides):
            row, col = i // 4, i % 4
            cell = ctk.CTkFrame(grid, fg_color="transparent")
            cell.grid(row=row, column=col, padx=5, pady=5, sticky="ew")
            
            ctk.CTkLabel(cell, text=oxide, font=ctk.CTkFont(size=12)).pack(anchor="w")
            entry = ctk.CTkEntry(cell, width=80, height=32)
            entry.insert(0, "0")
            entry.pack(fill="x")
            self.xrf_entries[oxide] = entry
        
        grid.columnconfigure((0,1,2,3), weight=1, uniform="xrf")
    
    def _create_time_phases(self, scroll):
        """Create time phases section with injection/monitoring."""
        frame = ctk.CTkFrame(scroll, corner_radius=12)
        frame.pack(fill="x", pady=(0, 10))
        inner = ctk.CTkFrame(frame, fg_color="transparent")
        inner.pack(fill="x", padx=20, pady=15)
        inner.columnconfigure((0, 1, 2), weight=1, uniform="time")
        
        # Injection period
        ctk.CTkLabel(inner, text="CO2 Injection Period:", 
                    font=ctk.CTkFont(size=13, weight="bold")).grid(row=0, column=0, sticky="w")
        inj_row = ctk.CTkFrame(inner, fg_color="transparent")
        inj_row.grid(row=1, column=0, sticky="ew", padx=(0, 10))
        self.injection_entry = ctk.CTkEntry(inj_row, width=60, height=35)
        self.injection_entry.insert(0, "50")
        self.injection_entry.pack(side="left")
        self.injection_unit = ctk.CTkComboBox(inj_row, values=["days", "months", "years"], 
                                              width=80, height=35)
        self.injection_unit.set("days")
        self.injection_unit.pack(side="left", padx=5)
        
        # Monitoring period
        ctk.CTkLabel(inner, text="Monitoring Period:", 
                    font=ctk.CTkFont(size=13, weight="bold")).grid(row=0, column=1, sticky="w")
        mon_row = ctk.CTkFrame(inner, fg_color="transparent")
        mon_row.grid(row=1, column=1, sticky="ew", padx=(0, 10))
        self.monitoring_entry = ctk.CTkEntry(mon_row, width=60, height=35)
        self.monitoring_entry.insert(0, "5")
        self.monitoring_entry.pack(side="left")
        self.monitoring_unit = ctk.CTkComboBox(mon_row, values=["days", "months", "years"], 
                                               width=80, height=35)
        self.monitoring_unit.set("years")
        self.monitoring_unit.pack(side="left", padx=5)
        
        # Time steps
        ctk.CTkLabel(inner, text="Time Steps:", 
                    font=ctk.CTkFont(size=13, weight="bold")).grid(row=0, column=2, sticky="w")
        self.steps_entry = ctk.CTkEntry(inner, width=80, height=35)
        self.steps_entry.insert(0, "500")
        self.steps_entry.grid(row=1, column=2, sticky="w")
        
        # Total display
        total_frame = ctk.CTkFrame(inner, fg_color="transparent")
        total_frame.grid(row=2, column=0, columnspan=3, sticky="w", pady=(10, 0))
        self.total_label = ctk.CTkLabel(total_frame, text="→ Total: 50 years (5yr injection + 45yr monitoring)",
                                        font=ctk.CTkFont(size=12, weight="bold"), text_color="#00d9ff")
        self.total_label.pack(anchor="w")
        
        # Bind entry changes to update total
        self.injection_entry.bind("<KeyRelease>", self._update_total_time)
        self.monitoring_entry.bind("<KeyRelease>", self._update_total_time)
        
        # Periodic injection (advanced)
        periodic_frame = ctk.CTkFrame(inner, fg_color="transparent")
        periodic_frame.grid(row=3, column=0, columnspan=3, sticky="w", pady=(10, 0))
        
        self.periodic_var = ctk.BooleanVar(value=False)
        periodic_cb = ctk.CTkCheckBox(periodic_frame, text="Periodic Injection (cycles)",
                                      variable=self.periodic_var, command=self._toggle_periodic)
        periodic_cb.pack(side="left")
        
        self.cycles_entry = ctk.CTkEntry(periodic_frame, width=50, height=30, state="disabled")
        self.cycles_entry.insert(0, "2")
        self.cycles_entry.pack(side="left", padx=(10, 5))
        ctk.CTkLabel(periodic_frame, text="cycles", font=ctk.CTkFont(size=11)).pack(side="left")
    
    def _create_temperature_settings(self, scroll):
        """Create temperature settings with Manual/Geothermal toggle."""
        frame = ctk.CTkFrame(scroll, corner_radius=12)
        frame.pack(fill="x", pady=(0, 10))
        inner = ctk.CTkFrame(frame, fg_color="transparent")
        inner.pack(fill="x", padx=20, pady=15)
        
        # Mode selector
        mode_row = ctk.CTkFrame(inner, fg_color="transparent")
        mode_row.pack(fill="x", pady=(0, 10))
        
        ctk.CTkLabel(mode_row, text="Mode:", font=ctk.CTkFont(size=13, weight="bold")).pack(side="left")
        
        self.temp_mode_var = ctk.StringVar(value="manual")
        
        manual_rb = ctk.CTkRadioButton(mode_row, text="Manual Temperature",
                                       variable=self.temp_mode_var, value="manual",
                                       command=self._on_temp_mode_change)
        manual_rb.pack(side="left", padx=(15, 20))
        
        geo_rb = ctk.CTkRadioButton(mode_row, text="Geothermal Gradient",
                                    variable=self.temp_mode_var, value="geothermal",
                                    command=self._on_temp_mode_change)
        geo_rb.pack(side="left")
        
        # Manual temperature frame
        self.manual_temp_frame = ctk.CTkFrame(inner, fg_color=("gray90", "gray17"), corner_radius=8)
        self.manual_temp_frame.pack(fill="x", pady=(5, 5))
        manual_inner = ctk.CTkFrame(self.manual_temp_frame, fg_color="transparent")
        manual_inner.pack(fill="x", padx=15, pady=12)
        
        ctk.CTkLabel(manual_inner, text="Temperatures (C):", font=ctk.CTkFont(size=12)).pack(anchor="w")
        temp_row = ctk.CTkFrame(manual_inner, fg_color="transparent")
        temp_row.pack(fill="x", pady=(5, 0))
        
        self.temp_vars = {}
        for t in [25, 50, 75, 100, 150, 200]:
            var = ctk.BooleanVar(value=(t == 50))
            self.temp_vars[t] = var
            cb = ctk.CTkCheckBox(temp_row, text=str(t), variable=var, width=55)
            cb.pack(side="left", padx=(0, 8))
        
        # Geothermal frame
        self.geo_temp_frame = ctk.CTkFrame(inner, fg_color=("gray90", "gray17"), corner_radius=8)
        # Initially hidden
        geo_inner = ctk.CTkFrame(self.geo_temp_frame, fg_color="transparent")
        geo_inner.pack(fill="x", padx=15, pady=12)
        
        params_row = ctk.CTkFrame(geo_inner, fg_color="transparent")
        params_row.pack(fill="x", pady=(0, 10))
        params_row.columnconfigure((0, 1, 2), weight=1, uniform="geo")
        
        ctk.CTkLabel(params_row, text="Surface T (C):").grid(row=0, column=0, sticky="w")
        self.surface_temp_entry = ctk.CTkEntry(params_row, width=70, height=32)
        self.surface_temp_entry.insert(0, "25")
        self.surface_temp_entry.grid(row=1, column=0, sticky="w")
        self.surface_temp_entry.bind("<KeyRelease>", self._update_geo_temps)
        
        ctk.CTkLabel(params_row, text="Gradient (C/km):").grid(row=0, column=1, sticky="w")
        self.gradient_entry = ctk.CTkEntry(params_row, width=70, height=32)
        self.gradient_entry.insert(0, "25")
        self.gradient_entry.grid(row=1, column=1, sticky="w")
        self.gradient_entry.bind("<KeyRelease>", self._update_geo_temps)
        
        self.geo_calc_label = ctk.CTkLabel(params_row, text="→ Select depths below",
                                           font=ctk.CTkFont(size=11, weight="bold"), text_color="#00d9ff")
        self.geo_calc_label.grid(row=1, column=2, sticky="w")
        
        ctk.CTkLabel(geo_inner, text="Depths (m):", font=ctk.CTkFont(size=12)).pack(anchor="w")
        depth_row = ctk.CTkFrame(geo_inner, fg_color="transparent")
        depth_row.pack(fill="x", pady=(5, 0))
        
        self.depth_vars = {}
        for d in [500, 1000, 1500, 2000, 2500, 3000]:
            var = ctk.BooleanVar(value=(d == 1000))
            self.depth_vars[d] = var
            cb = ctk.CTkCheckBox(depth_row, text=str(d), variable=var, width=60,
                                command=self._update_geo_temps)
            cb.pack(side="left", padx=(0, 5))
    
    def _create_pressure_settings(self, scroll):
        """Create pressure settings."""
        frame = ctk.CTkFrame(scroll, corner_radius=12)
        frame.pack(fill="x", pady=(0, 10))
        inner = ctk.CTkFrame(frame, fg_color="transparent")
        inner.pack(fill="x", padx=20, pady=15)
        
        ctk.CTkLabel(inner, text="CO2 Pressures (bar):", font=ctk.CTkFont(size=13)).pack(anchor="w")
        
        press_row = ctk.CTkFrame(inner, fg_color="transparent")
        press_row.pack(fill="x", pady=(5, 0))
        
        self.pressure_vars = {}
        for p in [3, 5, 8, 10, 15, 20]:
            var = ctk.BooleanVar(value=(p in [3, 5, 8, 10]))
            self.pressure_vars[p] = var
            cb = ctk.CTkCheckBox(press_row, text=str(p), variable=var, width=55)
            cb.pack(side="left", padx=(0, 10))
    
    def _create_rock_properties(self, scroll):
        """Create rock properties section."""
        frame = ctk.CTkFrame(scroll, corner_radius=12)
        frame.pack(fill="x", pady=(0, 10))
        inner = ctk.CTkFrame(frame, fg_color="transparent")
        inner.pack(fill="x", padx=20, pady=15)
        inner.columnconfigure((0, 1), weight=1, uniform="rock")
        
        # Rock Mass
        ctk.CTkLabel(inner, text="Rock Mass (kg):", font=ctk.CTkFont(size=13, weight="bold")).grid(row=0, column=0, sticky="w")
        self.mass_entry = ctk.CTkEntry(inner, height=38)
        self.mass_entry.insert(0, "1000000")
        self.mass_entry.grid(row=1, column=0, sticky="ew", padx=(0, 10))
        
        # Density
        ctk.CTkLabel(inner, text="Density (kg/m3):", font=ctk.CTkFont(size=13, weight="bold")).grid(row=0, column=1, sticky="w")
        self.density_entry = ctk.CTkEntry(inner, height=38)
        self.density_entry.insert(0, "2800")
        self.density_entry.grid(row=1, column=1, sticky="ew")
        
        # Porosity
        ctk.CTkLabel(inner, text="Initial Porosity (0–1):", font=ctk.CTkFont(size=13, weight="bold")).grid(row=2, column=0, sticky="w", pady=(10, 0))
        self.porosity_entry = ctk.CTkEntry(inner, height=38, placeholder_text="e.g. 0.13 = 13%")
        self.porosity_entry.insert(0, "0.13")
        self.porosity_entry.grid(row=3, column=0, sticky="ew", padx=(0, 10))
        
        # Porosity hint
        ctk.CTkLabel(inner, text="Typical: 0.05–0.20 (5–20%)", font=ctk.CTkFont(size=10),
                     text_color="gray50").grid(row=3, column=1, sticky="w")
    
    def _create_action_buttons(self, scroll):
        """Create action buttons."""
        btn_frame = ctk.CTkFrame(scroll, fg_color="transparent")
        btn_frame.pack(fill="x", pady=(15, 20))
        
        self.proceed_btn = ctk.CTkButton(btn_frame, text="▶️ Proceed to Run",
                                        font=ctk.CTkFont(size=16, weight="bold"),
                                        height=50, fg_color="#00d9ff", hover_color="#00b8d9",
                                        text_color="black", command=self._proceed)
        self.proceed_btn.pack(side="right")
        
        save_btn = ctk.CTkButton(btn_frame, text="💾 Save Template", font=ctk.CTkFont(size=14),
                                height=50, fg_color="transparent", hover_color=("gray80", "gray30"),
                                border_width=2, command=self._save_template)
        save_btn.pack(side="right", padx=(0, 10))
    
    # === Event Handlers ===
    
    def _on_method_change(self):
        """Handle input method change."""
        method = self.method_var.get()
        state = "disabled" if method == "manual" else "normal"
        self.file_entry.configure(state=state)
        self.browse_btn.configure(state=state)
        self.sample_dropdown.configure(state="disabled" if method != "excel" else "readonly")
    
    def _browse_file(self):
        """Browse for input file."""
        method = self.method_var.get()
        filetypes = [("Excel files", "*.xlsx *.xls")] if method == "excel" else [("JSON files", "*.json")]
        filetypes.append(("All files", "*.*"))
        
        path = filedialog.askopenfilename(title="Select Input File", filetypes=filetypes)
        if path:
            self.file_entry.delete(0, "end")
            self.file_entry.insert(0, path)
            self.xrf_file_path = path
            
            if method == "excel":
                self._load_excel_samples(path)
            elif method == "json":
                self._load_json(path)
    
    def _load_excel_samples(self, path: str):
        """Load sample names from Excel."""
        try:
            df = pd.read_excel(path)
            self.available_samples = [str(c) for c in df.columns[1:] if not str(c).startswith('Unnamed')]
            if self.available_samples:
                self.sample_dropdown.configure(values=self.available_samples, state="readonly")
                self.sample_dropdown.set(self.available_samples[0])
                self._on_sample_select(self.available_samples[0])
        except Exception as e:
            print(f"Error loading Excel: {e}")
    
    def _on_sample_select(self, sample: str):
        """Handle sample selection."""
        if not self.xrf_file_path:
            return
        try:
            df = pd.read_excel(self.xrf_file_path)
            oxide_col = df.columns[0]
            
            oxide_map = {'SiO2': 'SiO2', 'SiO₂': 'SiO2',
                        'TiO2': 'TiO2', 'TiO₂': 'TiO2',
                        'Al2O3': 'Al2O3', 'Al₂O₃': 'Al2O3',
                        'Cr2O3': 'Cr2O3', 'Cr₂O₃': 'Cr2O3',
                        'Fe2O3': 'Fe2O3', 'Fe₂O₃': 'Fe2O3',
                        'FeO': 'FeO', 'MnO': 'MnO',
                        'MgO': 'MgO', 'CaO': 'CaO',
                        'Na2O': 'Na2O', 'Na₂O': 'Na2O',
                        'K2O': 'K2O', 'K₂O': 'K2O',
                        'NiO': 'NiO'}
            
            for _, row in df.iterrows():
                oxide_name = str(row[oxide_col]).strip()
                for pattern, key in oxide_map.items():
                    if pattern in oxide_name and key in self.xrf_entries:
                        try:
                            value = float(row[sample])
                            self.xrf_entries[key].delete(0, "end")
                            self.xrf_entries[key].insert(0, f"{value:.2f}")
                        except:
                            pass
                        break
            
            self.name_entry.delete(0, "end")
            self.name_entry.insert(0, sample)
        except Exception as e:
            print(f"Error reading sample: {e}")
    
    def _load_json(self, path: str):
        """Load parameters from JSON file."""
        try:
            with open(path) as f:
                data = json.load(f)
            for oxide, value in data.get('xrf_data', {}).items():
                if oxide in self.xrf_entries:
                    self.xrf_entries[oxide].delete(0, "end")
                    self.xrf_entries[oxide].insert(0, str(value))
            if 'sample_name' in data:
                self.name_entry.delete(0, "end")
                self.name_entry.insert(0, data['sample_name'])
        except Exception as e:
            print(f"Error loading JSON: {e}")
    
    def _update_total_time(self, event=None):
        """Update total time display."""
        try:
            inj_val = float(self.injection_entry.get() or 0)
            inj_unit = self.injection_unit.get()
            mon_val = float(self.monitoring_entry.get() or 0)
            mon_unit = self.monitoring_unit.get()
            
            # Convert to years
            inj_years = self._to_years(inj_val, inj_unit)
            mon_years = self._to_years(mon_val, mon_unit)
            total_years = inj_years + mon_years
            
            # Display in appropriate format
            if total_years < 1:
                total_str = f"{total_years*365:.0f} days"
            else:
                total_str = f"{total_years:.1f} years"
            
            self.total_label.configure(text=f"→ Total: {total_str} ({inj_val:.0f} {inj_unit} injection + {mon_val:.0f} {mon_unit} monitoring)")
        except:
            self.total_label.configure(text="→ Invalid input")
    
    def _to_years(self, value: float, unit: str) -> float:
        """Convert time value to years."""
        if unit == "days":
            return value / 365
        elif unit == "months":
            return value / 12
        else:  # years
            return value
    
    def _toggle_periodic(self):
        """Toggle periodic injection mode."""
        state = "normal" if self.periodic_var.get() else "disabled"
        self.cycles_entry.configure(state=state)
    
    def _on_temp_mode_change(self):
        """Handle temperature mode change."""
        mode = self.temp_mode_var.get()
        if mode == "manual":
            self.manual_temp_frame.pack(fill="x", pady=(5, 5))
            self.geo_temp_frame.pack_forget()
        else:
            self.manual_temp_frame.pack_forget()
            self.geo_temp_frame.pack(fill="x", pady=(5, 5))
            self._update_geo_temps()
    
    def _update_geo_temps(self, event=None):
        """Update geothermal temperature calculations."""
        try:
            surface = float(self.surface_temp_entry.get() or 25)
            gradient = float(self.gradient_entry.get() or 25)
            depths = [d for d, var in self.depth_vars.items() if var.get()]
            
            if depths:
                temps = [f"{surface + (d/1000)*gradient:.0f}C@{d}m" for d in sorted(depths)]
                self.geo_calc_label.configure(text=f"→ {', '.join(temps)}")
            else:
                self.geo_calc_label.configure(text="→ Select depths")
        except:
            self.geo_calc_label.configure(text="→ Invalid input")
    
    def _get_all_parameters(self) -> Dict[str, Any]:
        """Collect all parameters."""
        # XRF data
        xrf = {}
        for oxide, entry in self.xrf_entries.items():
            try:
                xrf[oxide] = float(entry.get())
            except:
                xrf[oxide] = 0.0
        
        # Time phases - convert to years
        inj_val = float(self.injection_entry.get() or 50)
        inj_unit = self.injection_unit.get()
        mon_val = float(self.monitoring_entry.get() or 5)
        mon_unit = self.monitoring_unit.get()
        
        injection_years = self._to_years(inj_val, inj_unit)
        monitoring_years = self._to_years(mon_val, mon_unit)
        periodic = self.periodic_var.get()
        cycles = int(self.cycles_entry.get() or 1) if periodic else 1
        
        # Temperature
        temp_mode = self.temp_mode_var.get()
        if temp_mode == "manual":
            temperatures = [t for t, var in self.temp_vars.items() if var.get()]
            if not temperatures:
                temperatures = [50]
            depth_temp_pairs = [{'depth_m': 1000, 'temperature_c': t} for t in temperatures]
            surface_temp = 25
            gradient = 25
        else:
            surface_temp = float(self.surface_temp_entry.get() or 25)
            gradient = float(self.gradient_entry.get() or 25)
            depths = [d for d, var in self.depth_vars.items() if var.get()]
            if not depths:
                depths = [1000]
            depth_temp_pairs = [{'depth_m': d, 'temperature_c': surface_temp + (d/1000)*gradient} for d in sorted(depths)]
            temperatures = [dt['temperature_c'] for dt in depth_temp_pairs]
        
        # Pressures
        pressures = [p for p, var in self.pressure_vars.items() if var.get()]
        if not pressures:
            pressures = [5]
        
        return {
            'sample_name': self.name_entry.get(),
            'xrf_data': xrf,
            'injection_years': injection_years,
            'monitoring_years': monitoring_years,
            'total_years': injection_years + monitoring_years,
            'periodic_injection': periodic,
            'injection_cycles': cycles,
            'n_steps': int(self.steps_entry.get() or 500),
            'temp_mode': temp_mode,
            'surface_temp_c': surface_temp,
            'geothermal_gradient': gradient,
            'depth_temp_pairs': depth_temp_pairs,
            'temperatures': temperatures,
            'pressures': pressures,
            'rock_mass_kg': float(self.mass_entry.get() or 1e6),
            'rock_density': float(self.density_entry.get() or 2800),
            'porosity': float(self.porosity_entry.get() or 0.13),
        }
    
    def _proceed(self):
        """Proceed to run frame."""
        params = self._get_all_parameters()
        self.controller.input_parameters = params
        self.controller.show_frame("runner")
    
    def _save_template(self):
        """Save current config as template."""
        params = self._get_all_parameters()
        path = filedialog.asksaveasfilename(title="Save Template", defaultextension=".json",
                                           filetypes=[("JSON files", "*.json")])
        if path:
            with open(path, 'w') as f:
                json.dump(params, f, indent=2)
