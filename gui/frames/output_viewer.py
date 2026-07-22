"""
Output Viewer Frame
===================
Universal CSV/Excel viewer with dynamic plotting.
Can plot ANY columns from ANY output file.
Supports: embedded matplotlib (white theme) + interactive HTML (Plotly).
HTML plots can be rendered inside the GUI via tkinterweb.
"""

import customtkinter as ctk
from tkinter import filedialog
import tkinter as tk
import matplotlib.pyplot as plt
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from matplotlib.figure import Figure
import os
import webbrowser
import tempfile
from typing import Optional, List, Dict, TYPE_CHECKING

# Try to import tkinterweb for embedded HTML rendering
try:
    from tkinterweb import HtmlFrame
    HAS_TKINTERWEB = True
except ImportError:
    HAS_TKINTERWEB = False

if TYPE_CHECKING:
    from gui.app import RTMApp


class OutputViewerFrame(ctk.CTkFrame):
    """Universal output viewer with dynamic plotting."""
    
    def __init__(self, parent, controller: 'RTMApp'):
        super().__init__(parent, fg_color="transparent")
        self.controller = controller
        
        self.parser = None
        self.figure: Optional[Figure] = None
        self.canvas = None
        self.webview = None  # tkinterweb HtmlFrame widget
        self._browser_btn_frame = None  # Frame for "Open in Browser" button
        self.selected_y_columns: List[str] = []
        self._last_html_path: Optional[str] = None
        
        self._create_widgets()
    
    def _create_widgets(self):
        """Create widgets."""
        # Use grid for split layout
        self.grid_columnconfigure(1, weight=1)
        self.grid_rowconfigure(0, weight=1)
        
        # Left panel - controls (wider for 44 minerals)
        left = ctk.CTkFrame(self, width=300, corner_radius=0,
                           fg_color=("#f0f2f5", "#141922"))
        left.grid(row=0, column=0, sticky="nsw")
        left.grid_propagate(False)
        
        left_inner = ctk.CTkFrame(left, fg_color="transparent")
        left_inner.pack(fill="both", expand=True, padx=15, pady=15)
        
        # Title with accent
        title_frame = ctk.CTkFrame(left_inner, fg_color="transparent")
        title_frame.pack(fill="x", pady=(0, 12))
        ctk.CTkLabel(
            title_frame, text="📊 Output Viewer",
            font=ctk.CTkFont(size=18, weight="bold"),
            text_color=("#1a1a2e", "#00d9ff")
        ).pack(anchor="w")
        ctk.CTkLabel(
            title_frame, text="Select columns • Generate plots • Export",
            font=ctk.CTkFont(size=10),
            text_color=("gray50", "gray50")
        ).pack(anchor="w")
        
        # ── File selection ──
        self._section_sep(left_inner, "DATA SOURCE")
        
        self.file_btn = ctk.CTkButton(
            left_inner, text="📂 Load CSV / Excel",
            fg_color=("#1a5276", "#0f3460"), hover_color=("#1a6a9a", "#1a4a7a"),
            height=36, corner_radius=8,
            command=self._browse_file
        )
        self.file_btn.pack(fill="x", pady=(5, 5))
        
        self.file_label = ctk.CTkLabel(
            left_inner, text="No file loaded",
            font=ctk.CTkFont(size=10, slant="italic"),
            text_color=("gray50", "gray50"),
            wraplength=260
        )
        self.file_label.pack(anchor="w", pady=(0, 8))
        
        # ── X-axis selector ──
        self._section_sep(left_inner, "X-AXIS")
        
        self.x_dropdown = ctk.CTkComboBox(
            left_inner, values=["Load file first..."],
            height=32, state="disabled", corner_radius=8,
            fg_color=("#e8edf2", "#1e2530"),
            border_color=("#bcc3cd", "#2a3444")
        )
        self.x_dropdown.pack(fill="x", pady=(5, 8))
        
        # ── Y-axis selector with search ──
        self._section_sep(left_inner, "Y-AXIS (select multiple)")
        
        # Search bar
        self.search_var = ctk.StringVar()
        self.search_var.trace_add("write", self._filter_y_columns)
        search_frame = ctk.CTkFrame(left_inner, fg_color="transparent")
        search_frame.pack(fill="x", pady=(5, 3))
        
        self.search_entry = ctk.CTkEntry(
            search_frame, placeholder_text="🔍 Search minerals...",
            height=30, corner_radius=8, textvariable=self.search_var,
            fg_color=("#e8edf2", "#1e2530"),
            border_color=("#bcc3cd", "#2a3444")
        )
        self.search_entry.pack(side="left", fill="x", expand=True)
        
        clear_btn = ctk.CTkButton(
            search_frame, text="✕", width=30, height=30,
            fg_color="transparent", hover_color=("gray80", "gray30"),
            command=lambda: self.search_var.set("")
        )
        clear_btn.pack(side="right", padx=(3, 0))
        
        # Quick select buttons
        quick_frame = ctk.CTkFrame(left_inner, fg_color="transparent")
        quick_frame.pack(fill="x", pady=(2, 3))
        ctk.CTkButton(
            quick_frame, text="All", width=45, height=24,
            font=ctk.CTkFont(size=10), corner_radius=6,
            fg_color=("gray75", "gray35"), hover_color=("gray65", "gray45"),
            text_color=("black", "white"),
            command=lambda: self._select_all_y(True)
        ).pack(side="left", padx=(0, 3))
        ctk.CTkButton(
            quick_frame, text="None", width=50, height=24,
            font=ctk.CTkFont(size=10), corner_radius=6,
            fg_color=("gray75", "gray35"), hover_color=("gray65", "gray45"),
            text_color=("black", "white"),
            command=lambda: self._select_all_y(False)
        ).pack(side="left", padx=(0, 3))
        ctk.CTkButton(
            quick_frame, text="pH", width=35, height=24,
            font=ctk.CTkFont(size=10), corner_radius=6,
            fg_color=("#2ecc71", "#27ae60"), hover_color=("#27ae60", "#229954"),
            text_color="white",
            command=lambda: self._quick_select("ph")
        ).pack(side="left", padx=(0, 3))
        ctk.CTkButton(
            quick_frame, text="Carb.", width=45, height=24,
            font=ctk.CTkFont(size=10), corner_radius=6,
            fg_color=("#e74c3c", "#c0392b"), hover_color=("#c0392b", "#a93226"),
            text_color="white",
            command=lambda: self._quick_select("carb")
        ).pack(side="left", padx=(0, 3))
        ctk.CTkButton(
            quick_frame, text="Diss.", width=45, height=24,
            font=ctk.CTkFont(size=10), corner_radius=6,
            fg_color=("#3498db", "#2980b9"), hover_color=("#2980b9", "#2471a3"),
            text_color="white",
            command=lambda: self._quick_select("diss")
        ).pack(side="left")
        
        # Scrollable checkbox list (taller for 44 minerals)
        self.y_frame = ctk.CTkScrollableFrame(left_inner, height=200,
                                               fg_color=("#e8edf2", "#1a2030"),
                                               corner_radius=8)
        self.y_frame.pack(fill="both", expand=True, pady=(3, 8))
        
        self.y_checkboxes: Dict[str, ctk.CTkCheckBox] = {}
        
        # ── Options ──
        self._section_sep(left_inner, "OPTIONS")
        
        opts_frame = ctk.CTkFrame(left_inner, fg_color="transparent")
        opts_frame.pack(fill="x")
        
        self.log_x_var = ctk.BooleanVar(value=False)
        self.log_y_var = ctk.BooleanVar(value=True)
        
        ctk.CTkCheckBox(
            opts_frame, text="Log X", variable=self.log_x_var,
            font=ctk.CTkFont(size=11), checkbox_width=18, checkbox_height=18
        ).pack(side="left", padx=(0, 15))
        ctk.CTkCheckBox(
            opts_frame, text="Log Y", variable=self.log_y_var,
            font=ctk.CTkFont(size=11), checkbox_width=18, checkbox_height=18
        ).pack(side="left")
        
        # ── Plot buttons ──
        self.plot_btn = ctk.CTkButton(
            left_inner, text="📈  Generate Plot",
            font=ctk.CTkFont(size=14, weight="bold"),
            height=42, corner_radius=10,
            fg_color=("#00c4e6", "#00d9ff"),
            hover_color=("#00a8c6", "#00b8d9"),
            text_color=("black", "black"),
            command=self._generate_plot
        )
        self.plot_btn.pack(fill="x", pady=(10, 4))
        
        self.html_btn = ctk.CTkButton(
            left_inner, text="✨  Interactive HTML",
            font=ctk.CTkFont(size=13, weight="bold"),
            height=38, corner_radius=10,
            fg_color=("#7c5ce7", "#6c5ce7"),
            hover_color=("#6b4cdb", "#5b4cdb"),
            text_color="white",
            command=self._generate_interactive_html
        )
        self.html_btn.pack(fill="x", pady=(0, 4))
        
        self.open_browser_btn = ctk.CTkButton(
            left_inner, text="🌐  Open in Browser",
            font=ctk.CTkFont(size=12),
            height=32, corner_radius=8,
            fg_color=("gray75", "#2d3436"),
            hover_color=("gray65", "#636e72"),
            text_color=("black", "white"),
            command=self._open_last_html_in_browser
        )
        self.open_browser_btn.pack(fill="x", pady=(0, 4))
        
        # Export row
        exp_frame = ctk.CTkFrame(left_inner, fg_color="transparent")
        exp_frame.pack(fill="x", pady=(2, 0))
        
        export_png = ctk.CTkButton(
            exp_frame, text="PNG", width=80, height=30,
            font=ctk.CTkFont(size=11), corner_radius=8,
            fg_color="transparent", hover_color=("gray80", "gray30"),
            border_width=1, command=self._export_png
        )
        export_png.pack(side="left", fill="x", expand=True, padx=(0, 3))
        
        export_excel = ctk.CTkButton(
            exp_frame, text="Excel", width=80, height=30,
            font=ctk.CTkFont(size=11), corner_radius=8,
            fg_color="transparent", hover_color=("gray80", "gray30"),
            border_width=1, command=self._export_excel
        )
        export_excel.pack(side="left", fill="x", expand=True)
        
        open_excel = ctk.CTkButton(
            left_inner, text="Open Results Excel",
            fg_color="transparent", hover_color=("gray80", "gray30"),
            border_width=1, command=self._open_excel
        )
        open_excel.pack(fill="x", pady=3)
        
        open_folder = ctk.CTkButton(
            left_inner, text="Open Output Folder",
            fg_color="transparent", hover_color=("gray80", "gray30"),
            border_width=1, command=self._open_folder
        )
        open_folder.pack(fill="x", pady=3)
        
        # Right panel - plot area
        right = ctk.CTkFrame(self, fg_color="transparent")
        right.grid(row=0, column=1, sticky="nsew", padx=20, pady=20)
        
        # Plot frame
        self.plot_frame = ctk.CTkFrame(right, corner_radius=12)
        self.plot_frame.pack(fill="both", expand=True)
        
        # Placeholder
        self.placeholder = ctk.CTkLabel(
            self.plot_frame, text="Load a file and select columns to plot",
            font=ctk.CTkFont(size=16),
            text_color=("gray50", "gray50")
        )
        self.placeholder.pack(expand=True)
    
    def _section_sep(self, parent, text):
        """Create a subtle section separator label."""
        frame = ctk.CTkFrame(parent, fg_color="transparent")
        frame.pack(fill="x", pady=(8, 2))
        ctk.CTkLabel(
            frame, text=text,
            font=ctk.CTkFont(size=10, weight="bold"),
            text_color=("gray45", "gray55")
        ).pack(anchor="w")
    
    def _filter_y_columns(self, *args):
        """Filter Y-axis checkboxes based on search text."""
        query = self.search_var.get().lower().strip()
        for col, cb in self.y_checkboxes.items():
            display = self._format_column_name(col).lower()
            if not query or query in display or query in col.lower():
                cb.pack(anchor="w", pady=1)
            else:
                cb.pack_forget()
    
    def _select_all_y(self, state: bool):
        """Select or deselect all visible Y checkboxes."""
        for col, cb in self.y_checkboxes.items():
            if cb.winfo_ismapped():  # only affect visible ones
                if state:
                    cb.select()
                else:
                    cb.deselect()
    
    def _quick_select(self, category: str):
        """Quick-select a category of columns."""
        # First deselect all
        for cb in self.y_checkboxes.values():
            cb.deselect()
        
        for col, cb in self.y_checkboxes.items():
            cl = col.lower()
            if category == "ph" and "ph" in cl and "phosph" not in cl:
                cb.select()
            elif category == "carb" and any(m in cl for m in
                    ['magnesite', 'siderite', 'calcite', 'dolomite', 'ankerite', 'co2']):
                cb.select()
            elif category == "diss" and "dissolved" in cl:
                cb.select()
    
    def on_show(self):
        """Called when frame is shown."""
        # Auto-load if we have simulation results
        output_file = getattr(self.controller, 'output_file', None)
        if output_file and os.path.exists(output_file):
            self._load_file(output_file)
    
    def _browse_file(self):
        """Browse for output file."""
        path = filedialog.askopenfilename(
            title="Select Output File",
            filetypes=[
                ("CSV files", "*.csv"),
                ("Excel files", "*.xlsx *.xls"),
                ("All files", "*.*")
            ]
        )
        if path:
            self._load_file(path)
    
    def _load_file(self, path: str):
        """Load output file."""
        from core.output_parser import OutputParser
        
        self.parser = OutputParser()
        if self.parser.load(path):
            self.file_label.configure(text=os.path.basename(path))
            
            # Populate X dropdown
            cols = self.parser.get_numeric_columns()
            self.x_dropdown.configure(values=cols, state="normal")
            if cols:
                # Default to Time column if exists
                time_cols = [c for c in cols if 'time' in c.lower()]
                self.x_dropdown.set(time_cols[0] if time_cols else cols[0])
            
            # Populate Y checkboxes
            for widget in self.y_frame.winfo_children():
                widget.destroy()
            self.y_checkboxes.clear()
            
            for col in cols:
                if 'time' not in col.lower():  # Skip time columns
                    var = ctk.BooleanVar(value=False)
                    display = self._format_column_name(col)
                    cb = ctk.CTkCheckBox(
                        self.y_frame, text=display,
                        variable=var, font=ctk.CTkFont(size=11)
                    )
                    cb.pack(anchor="w", pady=1)
                    self.y_checkboxes[col] = cb
        else:
            self.file_label.configure(text="Failed to load file")
    
    @staticmethod
    def _format_column_name(col: str) -> str:
        """Format raw column name into a clean display name.
        Converts: 'Magnesite_D1000m_T50C_P10bar' → 'Magnesite │ 50°C │ 10 bar'
                  'Forsterite_dissolved_D1000m_T50C_P3bar' → 'Forsterite (diss.) │ 50°C │ 3 bar'
                  'pH_D1000m_T50C_P8bar' → 'pH │ 50°C │ 8 bar'
                  'porosity_D1000m_T50C_P5bar' → 'Porosity │ 50°C │ 5 bar'
        """
        import re
        
        # Extract temperature and pressure from condition suffix
        temp_m = re.search(r'_T(\d+)C', col)
        bar_match = re.search(r'_P(\d+)bar', col)
        suffix_parts = []
        if temp_m: suffix_parts.append(f"{temp_m.group(1)}°C")
        if bar_match: suffix_parts.append(f"{bar_match.group(1)} bar")
        suffix = f" │ {' │ '.join(suffix_parts)}" if suffix_parts else ""
        
        # Remove the D###m, T###C, and P###bar suffixes
        clean = re.sub(r'_D\d+m(_T\d+C)?_P\d+bar$', '', col)
        clean = re.sub(r'_D\d+m$', '', clean)
        
        # Handle dissolved minerals
        if '_dissolved' in clean:
            mineral = clean.replace('_dissolved', '')
            return f"{mineral} (diss.){suffix}"
        
        # Handle special columns
        if clean.lower() == 'ph':
            return f"pH{suffix}"
        if clean.lower() == 'porosity':
            return f"Porosity{suffix}"
        if clean.lower().startswith('co2'):
            return f"CO₂ seq.{suffix}"
        
        # Mineral name (carbonate or clay)
        return f"{clean}{suffix}"
    
    def _get_selected_y_columns(self) -> List[str]:
        """Get selected Y columns."""
        selected = []
        for col, cb in self.y_checkboxes.items():
            if cb.get():
                selected.append(col)
        return selected
    
    # ------------------------------------------------------------------ #
    #              Matplotlib plot (white/publication theme)              #
    # ------------------------------------------------------------------ #
    def _generate_plot(self):
        """Generate plot from selected columns — clean white theme."""
        if self.parser is None:
            return
        
        x_col = self.x_dropdown.get()
        y_cols = self._get_selected_y_columns()
        
        if not y_cols:
            return
        
        # Remove placeholder
        if self.placeholder:
            self.placeholder.destroy()
            self.placeholder = None
        
        # Remove old webview if present
        if self.webview:
            self.webview.destroy()
            self.webview = None
        
        # Remove old canvas
        if self.canvas:
            self.canvas.get_tk_widget().destroy()
        
        # ---- White / publication-quality theme ----
        plt.style.use('default')
        self.figure = Figure(figsize=(10, 7), dpi=100, facecolor='white')
        ax = self.figure.add_subplot(111)
        ax.set_facecolor('white')
        
        # Get data
        plot_data = self.parser.get_plot_data(x_col, y_cols)
        x = plot_data['x']
        
        # Professional color palette (high contrast on white)
        colors = [
            '#1f77b4',  # muted blue
            '#d62728',  # brick red
            '#2ca02c',  # cooked asparagus green
            '#ff7f0e',  # safety orange
            '#9467bd',  # muted purple
            '#8c564b',  # chestnut brown
            '#e377c2',  # raspberry yogurt pink
            '#17becf',  # blue-teal
            '#bcbd22',  # curry yellow-green
            '#7f7f7f',  # middle gray
        ]
        
        for i, (col, y) in enumerate(plot_data['series'].items()):
            color = colors[i % len(colors)]
            label = self._format_column_name(col)
            ax.plot(x, y, '-', lw=2.2, color=color, label=label)
        
        ax.set_xlabel(x_col, fontsize=13, fontweight='bold', color='#333333')
        ax.set_ylabel('Value', fontsize=13, fontweight='bold', color='#333333')
        ax.set_title('RTM Simulation Results', fontsize=15, fontweight='bold',
                      color='#222222', pad=12)
        
        if self.log_x_var.get():
            ax.set_xscale('log')
        if self.log_y_var.get():
            ax.set_yscale('log')
        
        # Clean grid style
        ax.grid(True, linestyle='--', alpha=0.4, color='#cccccc')
        ax.tick_params(colors='#444444', labelsize=11)
        for spine in ax.spines.values():
            spine.set_color('#bbbbbb')
        
        ax.legend(loc='best', fontsize=9, framealpha=0.9,
                  edgecolor='#cccccc', fancybox=True)
        self.figure.tight_layout()
        
        # Embed in tkinter
        self.canvas = FigureCanvasTkAgg(self.figure, self.plot_frame)
        self.canvas.draw()
        self.canvas.get_tk_widget().pack(fill="both", expand=True, padx=10, pady=10)
    
    # ------------------------------------------------------------------ #
    #     Interactive plot with hover tooltips (matplotlib + events)      #
    # ------------------------------------------------------------------ #
    def _generate_interactive_html(self):
        """Generate an interactive matplotlib plot with hover data tooltips."""
        if self.parser is None:
            return
        
        x_col = self.x_dropdown.get()
        y_cols = self._get_selected_y_columns()
        
        if not y_cols:
            return
        
        # Remove placeholder
        if self.placeholder:
            self.placeholder.destroy()
            self.placeholder = None
        
        # Remove old webview if present
        if self.webview:
            self.webview.destroy()
            self.webview = None
        
        # Remove old canvas
        if self.canvas:
            self.canvas.get_tk_widget().destroy()
        
        # Get data
        plot_data = self.parser.get_plot_data(x_col, y_cols)
        x = plot_data['x']
        
        log_x = self.log_x_var.get()
        log_y = self.log_y_var.get()
        
        # ---- Publication-quality theme ----
        plt.style.use('default')
        self.figure = Figure(figsize=(10, 7), dpi=100, facecolor='white')
        ax = self.figure.add_subplot(111)
        ax.set_facecolor('white')
        
        colors = [
            '#1f77b4', '#d62728', '#2ca02c', '#ff7f0e', '#9467bd',
            '#8c564b', '#e377c2', '#17becf', '#bcbd22', '#7f7f7f',
        ]
        
        lines = []
        for i, (col, y) in enumerate(plot_data['series'].items()):
            color = colors[i % len(colors)]
            line, = ax.plot(x, y, '-', lw=2.2, color=color, label=col)
            lines.append((line, col, x, y))
        
        sample_name = ''
        results = getattr(self.controller, 'simulation_results', None)
        if results and 'metadata' in results:
            sample_name = results['metadata'].get('sample_name', '')
        
        ax.set_xlabel(x_col, fontsize=13, fontweight='bold', color='#333')
        ax.set_ylabel('Value', fontsize=13, fontweight='bold', color='#333')
        ax.set_title(
            f'RTM Simulation Results{" — " + sample_name if sample_name else ""}',
            fontsize=15, fontweight='bold', color='#222', pad=12
        )
        
        if log_x:
            ax.set_xscale('log')
        if log_y:
            ax.set_yscale('log')
        
        ax.grid(True, linestyle='--', alpha=0.4, color='#ccc')
        ax.tick_params(colors='#444', labelsize=11)
        for spine in ax.spines.values():
            spine.set_color('#bbb')
        
        ax.legend(loc='best', fontsize=9, framealpha=0.9,
                  edgecolor='#ccc', fancybox=True)
        self.figure.tight_layout()
        
        # Embed in tkinter
        self.canvas = FigureCanvasTkAgg(self.figure, self.plot_frame)
        self.canvas.draw()
        self.canvas.get_tk_widget().pack(fill="both", expand=True, padx=10, pady=10)
        
        # ---- Add hover tooltip annotation ----
        import numpy as np
        
        annot = ax.annotate(
            "", xy=(0, 0), xytext=(15, 15),
            textcoords="offset points",
            bbox=dict(
                boxstyle="round,pad=0.5",
                fc="white", ec="#6c5ce7",
                alpha=0.95, lw=1.5
            ),
            arrowprops=dict(arrowstyle="->", color="#6c5ce7", lw=1.5),
            fontsize=10, color="#333",
            fontfamily='Segoe UI',
            visible=False
        )
        
        # Vertical crosshair line
        vline = ax.axvline(x=0, color='#6c5ce7', alpha=0.3, lw=1, ls='--', visible=False)
        
        # Scatter dots for nearest points
        scatter_dots = []
        for i in range(len(lines)):
            dot, = ax.plot([], [], 'o', markersize=8, color=colors[i % len(colors)],
                           markeredgecolor='white', markeredgewidth=1.5, visible=False)
            scatter_dots.append(dot)
        
        def on_hover(event):
            if event.inaxes != ax:
                annot.set_visible(False)
                vline.set_visible(False)
                for dot in scatter_dots:
                    dot.set_visible(False)
                self.canvas.draw_idle()
                return
            
            mouse_x = event.xdata
            if mouse_x is None:
                return
            
            # Find nearest x index
            x_arr = np.array(x, dtype=float)
            idx = int(np.argmin(np.abs(x_arr - mouse_x)))
            
            # Build tooltip text with all series values
            x_val = x_arr[idx]
            tooltip_lines = [f"⏱ {x_col}: {x_val:.4g}"]
            
            for i, (line, col_name, lx, ly) in enumerate(lines):
                y_val = float(ly[idx])
                tooltip_lines.append(f"● {col_name}: {y_val:.4g}")
                
                # Update scatter dot
                scatter_dots[i].set_data([x_val], [y_val])
                scatter_dots[i].set_visible(True)
            
            annot_text = "\n".join(tooltip_lines)
            
            # Position annotation at the first series' point
            first_y = float(lines[0][3][idx])
            annot.xy = (x_val, first_y)
            annot.set_text(annot_text)
            annot.set_visible(True)
            
            # Update crosshair
            vline.set_xdata([x_val])
            vline.set_visible(True)
            
            self.canvas.draw_idle()
        
        self.canvas.mpl_connect('motion_notify_event', on_hover)
        
        # Also generate the Plotly HTML for "Open in Browser" use
        try:
            html_path = self._generate_plotly_html(x_col, y_cols, plot_data, log_x, log_y)
        except (ImportError, Exception):
            try:
                html_path = self._generate_chartjs_html(x_col, y_cols, plot_data, log_x, log_y)
            except Exception:
                html_path = None
        if html_path:
            self._last_html_path = html_path
    
    def _generate_svg_html(self, x_col, y_cols, plot_data, log_x, log_y):
        """Generate a publication-quality chart as base64 PNG in styled HTML."""
        import io
        import base64
        
        x = plot_data['x']
        
        # Professional color palette
        colors = [
            '#1f77b4', '#d62728', '#2ca02c', '#ff7f0e', '#9467bd',
            '#8c564b', '#e377c2', '#17becf', '#bcbd22', '#7f7f7f',
        ]
        
        # Create matplotlib figure -> PNG
        fig = Figure(figsize=(12, 7), dpi=120, facecolor='white')
        ax = fig.add_subplot(111)
        ax.set_facecolor('white')
        
        for i, (col, y) in enumerate(plot_data['series'].items()):
            color = colors[i % len(colors)]
            ax.plot(x, y, '-', lw=2.2, color=color, label=col)
        
        ax.set_xlabel(x_col, fontsize=13, fontweight='bold', color='#333')
        ax.set_ylabel('Value', fontsize=13, fontweight='bold', color='#333')
        
        sample_name = ''
        results = getattr(self.controller, 'simulation_results', None)
        if results and 'metadata' in results:
            sample_name = results['metadata'].get('sample_name', '')
        
        title = f'RTM Simulation Results{" — " + sample_name if sample_name else ""}'
        ax.set_title(title, fontsize=16, fontweight='bold', color='#222', pad=14)
        
        if log_x:
            ax.set_xscale('log')
        if log_y:
            ax.set_yscale('log')
        
        ax.grid(True, linestyle='--', alpha=0.4, color='#ccc')
        ax.tick_params(colors='#444', labelsize=11)
        for spine in ax.spines.values():
            spine.set_color('#bbb')
        
        ax.legend(loc='best', fontsize=10, framealpha=0.95,
                  edgecolor='#ccc', fancybox=True)
        fig.tight_layout()
        
        # Render to base64 PNG
        png_buf = io.BytesIO()
        fig.savefig(png_buf, format='png', bbox_inches='tight',
                    facecolor='white', dpi=120)
        png_buf.seek(0)
        png_b64 = base64.b64encode(png_buf.read()).decode('utf-8')
        plt.close(fig)
        
        chart_img = f'<img src="data:image/png;base64,{png_b64}" style="max-width:100%;height:auto;" alt="RTM Chart">'
        
        # Build data table HTML
        table_rows = ""
        # Limit table to first 50 rows to keep HTML light
        max_rows = min(50, len(x))
        for idx in range(max_rows):
            row_cells = f"<td>{x[idx]:.4g}</td>"
            for col in y_cols:
                val = plot_data['series'][col][idx]
                row_cells += f"<td>{val:.4g}</td>"
            table_rows += f"<tr>{row_cells}</tr>\n"
        
        if len(x) > max_rows:
            colspan = 1 + len(y_cols)
            table_rows += f'<tr><td colspan="{colspan}" style="text-align:center;color:#999;">... {len(x) - max_rows} more rows (open in browser for full data) ...</td></tr>\n'
        
        col_headers = f"<th>{x_col}</th>" + "".join(f"<th>{c}</th>" for c in y_cols)
        
        html = f"""<!DOCTYPE html>
<html>
<head>
<meta charset="utf-8">
<title>{title}</title>
<style>
  body {{ font-family: 'Segoe UI', Arial, sans-serif; background: #f5f6fa;
         margin: 0; padding: 20px; }}
  .card {{ background: white; border-radius: 12px; padding: 24px;
           box-shadow: 0 2px 12px rgba(0,0,0,0.06); margin-bottom: 20px; }}
  .chart-card {{ text-align: center; }}
  .chart-card img {{ max-width: 100%; height: auto; border-radius: 8px; }}
  h1 {{ color: #222; font-size: 20px; margin: 0 0 16px; }}
  h2 {{ color: #444; font-size: 16px; margin: 0 0 12px; }}
  table {{ width: 100%; border-collapse: collapse; font-size: 12px; }}
  th {{ background: #0f3460; color: white; padding: 8px 10px; text-align: left; }}
  td {{ padding: 6px 10px; border-bottom: 1px solid #eee; color: #555; }}
  tr:hover td {{ background: #f0f4ff; }}
</style>
</head>
<body>
  <div class="card chart-card">
    {chart_img}
  </div>
  <div class="card">
    <h2>Data Table</h2>
    <div style="max-height:300px; overflow-y:auto;">
      <table>
        <thead><tr>{col_headers}</tr></thead>
        <tbody>{table_rows}</tbody>
      </table>
    </div>
  </div>
</body>
</html>"""
        
        output_dir = getattr(self.controller, 'output_dir', None)
        if output_dir and os.path.exists(output_dir):
            html_path = os.path.join(output_dir, 'embedded_plot.html')
        else:
            html_path = os.path.join(tempfile.gettempdir(), 'rtm_embedded_plot.html')
        
        with open(html_path, 'w', encoding='utf-8') as f:
            f.write(html)
        
        return html_path
    
    def _embed_html(self, html_path: str):
        """Embed an HTML file inside the GUI's plot frame using tkinterweb."""
        self._last_html_path = html_path
        
        # Remove placeholder
        if self.placeholder:
            self.placeholder.destroy()
            self.placeholder = None
        
        # Remove old matplotlib canvas
        if self.canvas:
            self.canvas.get_tk_widget().destroy()
            self.canvas = None
            self.figure = None
        
        # Remove old webview
        if self.webview:
            self.webview.destroy()
            self.webview = None
        
        if HAS_TKINTERWEB:
            # Create tkinterweb HtmlFrame inside the plot frame
            self.webview = HtmlFrame(
                self.plot_frame,
                messages_enabled=False,
            )
            self.webview.pack(fill="both", expand=True, padx=5, pady=5)
            
            # Load the HTML file
            file_url = f"file:///{html_path.replace(os.sep, '/')}"
            self.webview.load_url(file_url)
        else:
            # Fallback: open in external browser
            webbrowser.open(f'file:///{html_path}')
    
    def _open_last_html_in_browser(self):
        """Open an interactive Plotly/Chart.js HTML in the default browser."""
        if self.parser is None:
            return
        
        x_col = self.x_dropdown.get()
        y_cols = self._get_selected_y_columns()
        
        if not y_cols:
            # If we have a last html, just open it
            if self._last_html_path and os.path.exists(self._last_html_path):
                webbrowser.open(f'file:///{self._last_html_path}')
            return
        
        plot_data = self.parser.get_plot_data(x_col, y_cols)
        log_x = self.log_x_var.get()
        log_y = self.log_y_var.get()
        
        # Generate full interactive Plotly/Chart.js HTML for the browser
        try:
            html_path = self._generate_plotly_html(x_col, y_cols, plot_data, log_x, log_y)
        except ImportError:
            html_path = self._generate_chartjs_html(x_col, y_cols, plot_data, log_x, log_y)
        
        if html_path:
            webbrowser.open(f'file:///{html_path}')
    
    def _generate_plotly_html(self, x_col, y_cols, plot_data, log_x, log_y):
        """Use Plotly for interactive HTML."""
        import plotly.graph_objects as go
        
        x = plot_data['x']
        
        colors = [
            '#1f77b4', '#d62728', '#2ca02c', '#ff7f0e', '#9467bd',
            '#8c564b', '#e377c2', '#17becf', '#bcbd22', '#7f7f7f',
        ]
        
        fig = go.Figure()
        
        for i, (col, y) in enumerate(plot_data['series'].items()):
            fig.add_trace(go.Scatter(
                x=x, y=y, mode='lines',
                name=col,
                line=dict(width=2.5, color=colors[i % len(colors)]),
                hovertemplate=(
                    f'<b>{col}</b><br>'
                    f'{x_col}: %{{x:.4g}}<br>'
                    f'Value: %{{y:.4g}}<extra></extra>'
                )
            ))
        
        x_type = 'log' if log_x else 'linear'
        y_type = 'log' if log_y else 'linear'
        
        sample_name = ''
        results = getattr(self.controller, 'simulation_results', None)
        if results and 'metadata' in results:
            sample_name = results['metadata'].get('sample_name', '')
        
        fig.update_layout(
            title=dict(
                text=f'RTM Simulation Results{" - " + sample_name if sample_name else ""}',
                font=dict(size=20, color='#222'),
                x=0.5,
            ),
            xaxis=dict(
                title=dict(text=x_col, font=dict(size=14, color='#333')),
                type=x_type,
                gridcolor='#e0e0e0',
                showline=True,
                linecolor='#bbb',
                mirror=True,
            ),
            yaxis=dict(
                title=dict(text='Value', font=dict(size=14, color='#333')),
                type=y_type,
                gridcolor='#e0e0e0',
                showline=True,
                linecolor='#bbb',
                mirror=True,
            ),
            plot_bgcolor='white',
            paper_bgcolor='white',
            font=dict(family='Segoe UI, Arial, sans-serif', size=12, color='#444'),
            legend=dict(
                bgcolor='rgba(255,255,255,0.9)',
                bordercolor='#ccc',
                borderwidth=1,
            ),
            hovermode='x unified',
            hoverlabel=dict(
                bgcolor='white',
                font_size=13,
                font_family='Segoe UI, Arial, sans-serif',
            ),
            margin=dict(l=60, r=30, t=60, b=60),
        )
        
        # Save HTML file
        output_dir = getattr(self.controller, 'output_dir', None)
        if output_dir and os.path.exists(output_dir):
            html_path = os.path.join(output_dir, 'interactive_plot.html')
        else:
            html_path = os.path.join(tempfile.gettempdir(), 'rtm_interactive_plot.html')
        
        fig.write_html(html_path, include_plotlyjs=True)
        self._last_html_path = html_path
        return html_path
    
    def _generate_chartjs_html(self, x_col, y_cols, plot_data, log_x, log_y):
        """
        Fallback: generate interactive HTML using Chart.js CDN 
        (no pip install needed).
        """
        import json as _json
        
        x = plot_data['x'].tolist()
        
        colors = [
            '#1f77b4', '#d62728', '#2ca02c', '#ff7f0e', '#9467bd',
            '#8c564b', '#e377c2', '#17becf', '#bcbd22', '#7f7f7f',
        ]
        
        datasets = []
        for i, (col, y) in enumerate(plot_data['series'].items()):
            datasets.append({
                'label': col,
                'data': y.tolist(),
                'borderColor': colors[i % len(colors)],
                'backgroundColor': 'transparent',
                'borderWidth': 2.5,
                'pointRadius': 0,
                'pointHoverRadius': 5,
                'tension': 0.1,
            })
        
        x_scale_type = 'logarithmic' if log_x else 'linear'
        y_scale_type = 'logarithmic' if log_y else 'linear'
        
        sample_name = ''
        results = getattr(self.controller, 'simulation_results', None)
        if results and 'metadata' in results:
            sample_name = results['metadata'].get('sample_name', '')
        
        title_text = f'RTM Simulation Results{" - " + sample_name if sample_name else ""}'
        
        html = f"""<!DOCTYPE html>
<html>
<head>
<meta charset="utf-8">
<title>{title_text}</title>
<script src="https://cdn.jsdelivr.net/npm/chart.js@4"></script>
<style>
  body {{ font-family: 'Segoe UI', Arial, sans-serif; background: #fafafa;
         display: flex; justify-content: center; align-items: center;
         min-height: 100vh; margin: 0; padding: 20px; box-sizing: border-box; }}
  .container {{ background: white; border-radius: 12px; padding: 30px;
                box-shadow: 0 4px 20px rgba(0,0,0,0.08); width: 95%; max-width: 1200px; }}
  h1 {{ color: #222; font-size: 22px; margin: 0 0 20px; text-align: center; }}
  canvas {{ width: 100% !important; }}
  #tooltip {{ position: fixed; background: white; border: 1px solid #ddd;
              border-radius: 8px; padding: 10px 14px; font-size: 13px;
              pointer-events: none; box-shadow: 0 2px 12px rgba(0,0,0,0.12);
              display: none; z-index: 1000; }}
</style>
</head>
<body>
<div class="container">
  <h1>{title_text}</h1>
  <canvas id="chart"></canvas>
</div>
<script>
const labels = {_json.dumps(x)};
const datasets = {_json.dumps(datasets)};

new Chart(document.getElementById('chart'), {{
  type: 'line',
  data: {{ labels, datasets }},
  options: {{
    responsive: true,
    interaction: {{ mode: 'index', intersect: false }},
    plugins: {{
      tooltip: {{
        enabled: true,
        backgroundColor: 'white',
        titleColor: '#333',
        bodyColor: '#555',
        borderColor: '#ddd',
        borderWidth: 1,
        cornerRadius: 8,
        padding: 12,
        titleFont: {{ weight: 'bold', size: 13 }},
        bodyFont: {{ size: 12 }},
        callbacks: {{
          title: function(items) {{
            return '{x_col}: ' + Number(items[0].label).toExponential(3);
          }},
          label: function(item) {{
            return item.dataset.label + ': ' + Number(item.raw).toExponential(4);
          }}
        }}
      }},
      legend: {{ labels: {{ font: {{ size: 13 }}, usePointStyle: true }} }}
    }},
    scales: {{
      x: {{
        type: '{x_scale_type}',
        title: {{ display: true, text: '{x_col}', font: {{ size: 14, weight: 'bold' }}, color: '#333' }},
        grid: {{ color: '#eee' }},
        ticks: {{ color: '#666' }}
      }},
      y: {{
        type: '{y_scale_type}',
        title: {{ display: true, text: 'Value', font: {{ size: 14, weight: 'bold' }}, color: '#333' }},
        grid: {{ color: '#eee' }},
        ticks: {{ color: '#666' }}
      }}
    }}
  }}
}});
</script>
</body>
</html>"""
        
        output_dir = getattr(self.controller, 'output_dir', None)
        if output_dir and os.path.exists(output_dir):
            html_path = os.path.join(output_dir, 'interactive_plot.html')
        else:
            html_path = os.path.join(tempfile.gettempdir(), 'rtm_interactive_plot.html')
        
        with open(html_path, 'w', encoding='utf-8') as f:
            f.write(html)
        
        self._last_html_path = html_path
        return html_path
    
    # ------------------------------------------------------------------ #
    #                          Export & utilities                         #
    # ------------------------------------------------------------------ #
    def _export_png(self):
        """Export current plot."""
        if self.figure is None:
            return
        
        path = filedialog.asksaveasfilename(
            title="Save Plot",
            defaultextension=".png",
            filetypes=[("PNG files", "*.png")]
        )
        if path:
            self.figure.savefig(path, dpi=300, bbox_inches='tight',
                               facecolor='white')
    
    def _export_excel(self):
        """Export selected data to Excel."""
        if self.parser is None or self.parser.df is None:
            return
        
        x_col = self.x_dropdown.get()
        y_cols = self._get_selected_y_columns()
        
        if not y_cols:
            # Export all data
            df_to_export = self.parser.df
        else:
            # Export only selected columns
            cols = [x_col] + y_cols
            cols = [c for c in cols if c in self.parser.df.columns]
            df_to_export = self.parser.df[cols]
        
        path = filedialog.asksaveasfilename(
            title="Export to Excel",
            defaultextension=".xlsx",
            filetypes=[("Excel files", "*.xlsx")]
        )
        if path:
            df_to_export.to_excel(path, index=False)
            self.file_label.configure(text=f"Exported: {os.path.basename(path)}")
    
    def _open_excel(self):
        """Open the results Excel file."""
        output_dir = getattr(self.controller, 'output_dir', None)
        if output_dir:
            excel_path = os.path.join(output_dir, 'results.xlsx')
            if os.path.exists(excel_path):
                os.startfile(excel_path)
                return
        
        # Try to find excel in output folder
        output_file = getattr(self.controller, 'output_file', None)
        if output_file:
            folder = os.path.dirname(output_file)
            excel_path = os.path.join(folder, 'results.xlsx')
            if os.path.exists(excel_path):
                os.startfile(excel_path)
                return
        
        # Browse for excel file
        path = filedialog.askopenfilename(
            title="Select Excel File",
            filetypes=[("Excel files", "*.xlsx *.xls")]
        )
        if path:
            os.startfile(path)
    
    def _open_folder(self):
        """Open output folder."""
        output_dir = getattr(self.controller, 'output_dir', None)
        if output_dir and os.path.exists(output_dir):
            os.startfile(output_dir)
