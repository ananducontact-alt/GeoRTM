"""
RTM GUI v2 - Universal Black Box Application
=============================================
Main application with sidebar navigation.
"""

import customtkinter as ctk
from typing import Dict, Optional, Any
import sys
import os

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))


class RTMApp(ctk.CTk):
    """GeoRTM — Reactive Transport Model for CO₂ Geological Sequestration."""
    
    VERSION = "3.0"
    CONTACT = "jmallik@iiserb.ac.in"
    
    def __init__(self):
        super().__init__()
        
        # Appearance
        ctk.set_appearance_mode("dark")
        ctk.set_default_color_theme("blue")
        
        # Window
        self.title("GeoRTM v3.0 — Reactive Transport Simulator")
        self.geometry("1450x920")
        self.minsize(1200, 800)
        
        # State
        self.input_parameters: Optional[Dict[str, Any]] = None
        self.simulation_results = None
        self.output_file: Optional[str] = None
        self.output_dir: Optional[str] = None
        self.frames: Dict[str, ctk.CTkFrame] = {}
        
        # Build UI
        self._create_layout()
        self._create_sidebar()
        self._create_frames()
        self._create_statusbar()
        
        self.show_frame("input")
    
    def _create_layout(self):
        """Configure grid layout."""
        self.grid_columnconfigure(1, weight=1)
        self.grid_rowconfigure(0, weight=1)
    
    def _create_sidebar(self):
        """Create navigation sidebar with labels."""
        self.sidebar = ctk.CTkFrame(
            self, width=80, corner_radius=0,
            fg_color=("#0d1117", "#0d1117")
        )
        self.sidebar.grid(row=0, column=0, rowspan=2, sticky="nsw")
        self.sidebar.grid_propagate(False)
        
        # Logo + App Name
        logo = ctk.CTkLabel(
            self.sidebar, text="⚗️",
            font=ctk.CTkFont(size=28)
        )
        logo.pack(pady=(12, 2))
        app_lbl = ctk.CTkLabel(
            self.sidebar, text="GeoRTM",
            font=ctk.CTkFont(size=10, weight="bold"),
            text_color="#00d9ff"
        )
        app_lbl.pack(pady=(0, 15))
        
        # Nav buttons with labels
        self.nav_buttons = {}
        
        nav_items = [
            ("input", "📥", "Input"),
            ("runner", "▶️", "Run"),
            ("output", "📊", "Output"),
        ]
        
        for key, icon, label in nav_items:
            nav_frame = ctk.CTkFrame(self.sidebar, fg_color="transparent")
            nav_frame.pack(pady=3)
            btn = ctk.CTkButton(
                nav_frame, text=icon,
                font=ctk.CTkFont(size=22),
                width=54, height=44, corner_radius=10,
                fg_color="transparent",
                hover_color=("#1a3a5c", "#1a3a5c"),
                command=lambda k=key: self.show_frame(k)
            )
            btn.pack()
            lbl = ctk.CTkLabel(
                nav_frame, text=label,
                font=ctk.CTkFont(size=9),
                text_color=("gray55", "gray55")
            )
            lbl.pack(pady=(0, 2))
            self.nav_buttons[key] = btn
        
        # Spacer
        ctk.CTkFrame(self.sidebar, fg_color="transparent").pack(expand=True)
        
        # Help button
        help_btn = ctk.CTkButton(
            self.sidebar, text="❓",
            font=ctk.CTkFont(size=18),
            width=40, height=36, corner_radius=8,
            fg_color="transparent",
            hover_color=("#1a3a5c", "#1a3a5c"),
            command=self._show_about
        )
        help_btn.pack(pady=(0, 3))
        ctk.CTkLabel(
            self.sidebar, text="Help",
            font=ctk.CTkFont(size=9), text_color="gray55"
        ).pack(pady=(0, 5))
        
        # Theme toggle
        theme_btn = ctk.CTkButton(
            self.sidebar, text="🌓",
            font=ctk.CTkFont(size=18),
            width=40, height=36, corner_radius=8,
            fg_color="transparent",
            hover_color=("#1a3a5c", "#1a3a5c"),
            command=self._toggle_theme
        )
        theme_btn.pack(pady=(0, 3))
        ctk.CTkLabel(
            self.sidebar, text="Theme",
            font=ctk.CTkFont(size=9), text_color="gray55"
        ).pack(pady=(0, 12))
    
    def _create_frames(self):
        """Create content frames."""
        from gui.frames.input_config import InputConfigFrame
        from gui.frames.runner import RunnerFrame
        from gui.frames.output_viewer import OutputViewerFrame
        
        self.container = ctk.CTkFrame(self, fg_color="transparent")
        self.container.grid(row=0, column=1, sticky="nsew")
        self.container.grid_columnconfigure(0, weight=1)
        self.container.grid_rowconfigure(0, weight=1)
        
        frame_classes = {
            "input": InputConfigFrame,
            "runner": RunnerFrame,
            "output": OutputViewerFrame,
        }
        
        for name, FrameClass in frame_classes.items():
            frame = FrameClass(self.container, self)
            frame.grid(row=0, column=0, sticky="nsew")
            self.frames[name] = frame
    
    def _create_statusbar(self):
        """Create status bar with manual info and contact."""
        self.statusbar = ctk.CTkFrame(
            self, height=32, corner_radius=0,
            fg_color=("#0d1117", "#0d1117")
        )
        self.statusbar.grid(row=1, column=1, sticky="ew")
        self.statusbar.grid_propagate(False)
        
        self.status_label = ctk.CTkLabel(
            self.statusbar,
            text="Ready │ Input XRF → Run Simulation → View/Export Results",
            font=ctk.CTkFont(size=11),
            text_color=("#6ea8d9", "#6ea8d9"), padx=15
        )
        self.status_label.pack(side="left")
        
        # Contact email
        contact_label = ctk.CTkLabel(
            self.statusbar,
            text=f"📧 {self.CONTACT}",
            font=ctk.CTkFont(size=11),
            text_color=("#8899aa", "#8899aa"), padx=10
        )
        contact_label.pack(side="right")
        
        # Separator
        ctk.CTkLabel(
            self.statusbar, text="│",
            font=ctk.CTkFont(size=11),
            text_color=("gray40", "gray40")
        ).pack(side="right")
        
        version_label = ctk.CTkLabel(
            self.statusbar,
            text=f"GeoRTM v{self.VERSION}",
            font=ctk.CTkFont(size=11, weight="bold"),
            text_color=("#00d9ff", "#00d9ff"), padx=10
        )
        version_label.pack(side="right")
    
    def show_frame(self, name: str):
        """Show specified frame."""
        for key, btn in self.nav_buttons.items():
            if key == name:
                btn.configure(fg_color="#00d9ff", text_color="black")
            else:
                btn.configure(fg_color="transparent", text_color="white")
        
        frame = self.frames[name]
        frame.tkraise()
        
        if hasattr(frame, 'on_show'):
            frame.on_show()
    
    def _toggle_theme(self):
        """Toggle theme."""
        current = ctk.get_appearance_mode()
        ctk.set_appearance_mode("light" if current == "Dark" else "dark")
    
    def _show_about(self):
        """Show comprehensive user manual dialog."""
        import tkinter as tk
        win = ctk.CTkToplevel(self)
        win.title("GeoRTM v3.0 \u2014 User Manual")
        win.geometry("720x700")
        win.transient(self)
        win.grab_set()
        
        ctk.CTkLabel(win, text="GeoRTM v3.0 \u2014 User Manual",
                     font=ctk.CTkFont(size=22, weight="bold"),
                     text_color="#00d9ff").pack(pady=(15, 3))
        ctk.CTkLabel(win, text="Reactive Transport Simulator for CO\u2082 Mineral Carbonation",
                     font=ctk.CTkFont(size=12),
                     text_color="gray60").pack(pady=(0, 10))
        
        tb = ctk.CTkTextbox(win, font=ctk.CTkFont(family="Consolas", size=11), wrap="word")
        tb.pack(fill="both", expand=True, padx=15, pady=(0, 8))
        manual = """
\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550
 1. QUICK START
\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550

 INPUT tab  \u2192  Load XRF / set parameters
 RUN tab    \u2192  Click "Run Simulation"
 OUTPUT tab \u2192  Select columns, plot, export

\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550
 2. XRF DATA FORMAT
\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550

 Your XRF data must be in WEIGHT PERCENT (wt.%).
 Do NOT enter ppm, mol%, or normalised values.
 Total should ideally sum to 95\u2013101 wt.%.

 Supported Oxides:
 \u250c\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u252c\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2510
 \u2502  Oxide   \u2502  Role in Simulation          \u2502
 \u251c\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u253c\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2524
 \u2502  SiO2    \u2502  Maficity index              \u2502
 \u2502  TiO2    \u2502  Ilmenite allocation         \u2502
 \u2502  Al2O3   \u2502  Feldspar / clay control     \u2502
 \u2502  Cr2O3   \u2502  Chromite (optional, 0 OK)   \u2502
 \u2502  Fe2O3   \u2502  Siderite / fayalite         \u2502
 \u2502  FeO     \u2502  Ferrous iron (optional)     \u2502
 \u2502  MnO     \u2502  Minor component             \u2502
 \u2502  MgO     \u2502  Maficity index              \u2502
 \u2502  CaO     \u2502  Calcite precipitation       \u2502
 \u2502  Na2O    \u2502  Albite / nepheline          \u2502
 \u2502  K2O     \u2502  Orthoclase / muscovite      \u2502
 \u2502  NiO     \u2502  Nickel phases (optional)    \u2502
 \u2514\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2534\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2500\u2518

 Excel Format:
   Column A = Oxide names (SiO2, TiO2, ...)
   Columns B, C, ... = Sample values
   Multiple samples OK \u2014 select from dropdown.

\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550
 3. INPUT PARAMETERS
\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550

 Temperature (\u00b0C):
   Select MULTIPLE temperatures \u2014 each generates
   separate output columns: pH | 50\u00b0C | 10 bar

 CO\u2082 Pressure (bar): 3, 5, 8, 10, 15, 20
 Injection Period: Active CO\u2082 injection duration
 Monitoring Period: Post-injection observation
 Time Steps: Default 500 (more = smoother)

\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550
 4. UNDERSTANDING OUTPUTS
\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550

 \u25cf pH: 3-phase model (acidification \u2192 recovery
   \u2192 stabilisation)
 \u25cf Dissolution: Primary mineral breakdown
 \u25cf Carbonates: Magnesite, Calcite, Siderite
   (permanently trap CO\u2082)
 \u25cf Clays: Saponite, smectite, etc.
 \u25cf Porosity: Net of dissolution + clay fill
 \u25cf CO\u2082 Seq.: Total carbonate accumulation

 Column format: pH_D1000m_T50C_P10bar
 Display: pH | 50\u00b0C | 10 bar

\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550
 5. MINERAL LIBRARY (44 MINERALS)
\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550

 Olivine:    Forsterite, Fayalite, Monticellite
 Pyroxene:   Enstatite, Diopside, Augite
 Amphibole:  Hornblende
 Plagioclase: Anorthite \u2192 Albite
 Carbonates: Magnesite, Siderite, Calcite,
             Dolomite, Ankerite
 Clays:      Saponite, Smectite, Kaolinite,
             Illite + 5 more

\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550
 6. TROUBLESHOOTING
\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550\u2550

 GUI won't open \u2192 pip install customtkinter
 All outputs identical \u2192 Check XRF data loaded
 pH stays 7.5 \u2192 Increase CO\u2082 pressure
 No carbonates \u2192 Increase monitoring time

 GitHub: github.com/ananducontact-alt/GeoRTM
 Contact: jmallik@iiserb.ac.in
"""
        tb.insert("1.0", manual.strip())
        tb.configure(state="disabled")
        ctk.CTkButton(win, text="Close", width=140, height=36,
                      command=win.destroy).pack(pady=(0, 12))


def main():
    app = RTMApp()
    app.mainloop()


if __name__ == "__main__":
    main()
