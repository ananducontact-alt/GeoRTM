# GeoRTM

**An open-source reactive transport simulator for CO₂ mineral carbonation across diverse lithologies.**

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![Python 3.x](https://img.shields.io/badge/Python-3.8+-blue.svg)](https://www.python.org/)

## Overview

GeoRTM is a Python-based graphical user interface (GUI) application for simulating CO₂-water-rock interactions during mineral carbonation. The software automates the entire workflow from whole-rock XRF data input to time-resolved geochemical output, making reactive transport modelling accessible to non-specialist researchers.

**Reference paper:** Babu, A.S., Samyukta, T., Mallik, J. (2025). GeoRTM: An open-source reactive transport simulator for CO₂ mineral carbonation across diverse lithologies. *Computers & Geosciences* (submitted).

### Key Features
- **44-mineral library**: 30 primary silicates/oxides + 5 carbonates + 9 secondary clays
- **Continuous maficity index** (0→1) driven by actual SiO₂+MgO chemistry — no artificial classification boundaries
- **Modified CIPW mineral allocation** from bulk oxide composition
- **Temperature-sensitive simulation**: dissolution, carbonation, clay, porosity, and pH all scale with temperature
- **Chemistry-driven carbonate precipitation** with continuous pressure interpolation
- **Interactive output** with search, filter, Matplotlib & Plotly plots
- **Export** to CSV, Excel, PNG, and interactive HTML

## Installation

### Requirements
- Python 3.8 or later
- Dependencies: `numpy`, `matplotlib`, `customtkinter`, `openpyxl`, `plotly`

### Setup
```bash
# Clone the repository
git clone https://github.com/ananducontact-alt/GeoRTM.git
cd GeoRTM

# Install dependencies
pip install -r requirements.txt

# Run the application
python main.py
```

## Usage

1. **Input Panel**: Load XRF data (Excel/CSV or manual entry), set CO₂ pressure, depth/temperature, and initial porosity
2. **Run Panel**: Click "Run Simulation" — progress bar shows real-time status
3. **Output Panel**: Search minerals, select columns, generate plots, export results

### Reproducing the Oman Validation (Paper Fig. 3–8)

```python
from engines.rtm_carbonation import RTMCarbonationEngine

eng = RTMCarbonationEngine()
params = {
    'sample_name': 'BA1B Harzburgite',
    'surface_temp_c': 30.0,
    'geothermal_gradient': 25.0,
    'depth_temp_pairs': [{'depth_m': 200, 'temperature_c': 35}],
    'injection_years': 45/365.25,
    'monitoring_years': 5.0 - 45/365.25,
    'n_steps': 500,
    'rock_mass_kg': 1e6,
    'rock_density': 3200,
    'porosity': 0.05,
    'pressures': [10],
    'xrf_data': {
        'SiO2': 40.10, 'TiO2': 0.01, 'Al2O3': 0.80, 'Fe2O3': 8.10,
        'MnO': 0.12, 'MgO': 43.50, 'CaO': 1.20, 'Na2O': 0.02,
        'K2O': 0.01, 'P2O5': 0.01
    }
}
results = eng.run(params)
cond = results['conditions']['D200m_T35C_P10bar']
print(f"pH: {min(cond['pH']):.2f} → {cond['pH'][-1]:.2f}")
print(f"Magnesite: {cond['Magnesite'][-1]:.2f}")
print(f"Porosity: {cond['porosity'][-1]*100:.1f}%")
```

**Expected output:**
```
pH: 4.31 → 7.16
Magnesite: 23.31
Porosity: 8.2%
```

### Sample Data

| File | Description |
|------|-------------|
| `sample_data/SV31_olivine_core.xlsx` | Sung Valley wehrlite (India) |
| `sample_data/Oman_BA1B_Harzburgite.xlsx` | Oman Drilling Project BA1B harzburgite |
| `sample_data/Oman_BA1B_Harzburgite_XRF.csv` | Same data in CSV format |

## Mineral Library

| Group | Count | Examples |
|-------|-------|---------|
| Olivine | 4 | Forsterite, Fayalite, Olivine, Monticellite |
| Pyroxene | 6 | Enstatite, Hypersthene, Diopside, Augite |
| Amphibole | 1 | Hornblende |
| Plagioclase | 5 | Anorthite, Bytownite, Labradorite, Andesine, Albite |
| Feldspar | 1 | Orthoclase |
| Mica | 2 | Biotite, Muscovite |
| Oxide/Spinel | 3 | Magnetite, Ilmenite, Chromite |
| Sheet silicate | 3 | Serpentine, Brucite, Talc |
| Framework | 2 | Quartz, Nepheline |
| Accessory | 4 | Volcanic Glass, Apatite, Epidote, Garnet |
| **Carbonates** | **5** | Magnesite, Siderite, Calcite, Dolomite, Ankerite |
| **Clays** | **9** | Saponite, Smectite, Kaolinite, Illite, etc. |

## Validation

GeoRTM has been validated against the Oman Samail ophiolite CO₂ mineralisation pilot test (Matter et al., 2025) using BA1B harzburgite XRF data (Kelemen et al., 2021). Key results:

| Parameter | GeoRTM | Field (Matter et al., 2025) |
|-----------|--------|-----------------------------|
| pH minimum | 4.31 | 4.1 (injected solution) |
| pH recovery | 7.16 | 7.45–9.50 (pull phase) |
| Forsterite | Dissolving | Undersaturated (SI < 0) |
| Enstatite | Dissolving | Undersaturated (SI < 0) |
| Brucite | Dissolving | Undersaturated (SI < 0) |
| Calcite | Precipitating | At saturation (SI ≈ 0) |
| Dolomite | Precipitating | Supersaturated (SI > 0) |
| CO₂ mineralised | 88% (predicted) | 88% (observed) |

## Citation

If you use GeoRTM in your research, please cite:

```bibtex
@article{babu2025geortm,
  title={GeoRTM: An open-source reactive transport simulator for CO₂ mineral carbonation across diverse lithologies},
  author={Babu, Anand Sathyan and Samyukta, T. and Mallik, Jyotirmoy},
  journal={Computers \& Geosciences},
  year={2025},
  note={Submitted}
}
```

## License

This project is licensed under the MIT License — see the [LICENSE](LICENSE) file for details.

## Contact

- **Corresponding Author**: Dr. Jyotirmoy Mallik (jmallik@iiserb.ac.in)
- **Institution**: IISER Bhopal, Department of Earth and Environmental Sciences
