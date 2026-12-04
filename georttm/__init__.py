"""GeoRTM 1D: IPhreeqc-coupled one-dimensional reactive-transport model for CO2
mineralisation in mafic and ultramafic rocks.

The modules use flat imports internally; this package puts its own folder on
sys.path so that `import georttm` and the scripts in paper/ share one copy of
each module.
"""
import os as _os
import sys as _sys

_HERE = _os.path.dirname(_os.path.abspath(__file__))
if _HERE not in _sys.path:
    _sys.path.insert(0, _HERE)

from rtm_1d_engine import (SimulationParams1D, run_1d, classify_rock_type, allocate_minerals,  # noqa: E402
                           plagioclase_definition, DEFAULT_PHREEQC_DB, DEFAULT_SECONDARY,
                           __version__)
from rtm_1d_transport import (Grid1D, advect_disperse, third_type_analytical,  # noqa: E402
                              third_type_decay, transport_substeps)
from presets import PRESETS  # noqa: E402

__all__ = ["SimulationParams1D", "run_1d", "classify_rock_type", "allocate_minerals",
           "plagioclase_definition", "Grid1D", "advect_disperse", "third_type_analytical",
           "third_type_decay", "transport_substeps", "PRESETS", "DEFAULT_PHREEQC_DB",
           "DEFAULT_SECONDARY", "__version__"]


def main():
    """Start the graphical interface."""
    import gui
    gui.main()
