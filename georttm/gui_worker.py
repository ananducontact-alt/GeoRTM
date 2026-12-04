"""
Background worker for the GeoRTM 1D graphical interface.

The simulation runs in a separate process so that the window never freezes,
however long the PHREEQC chemistry takes, and so that "Abort" stops it at once.
Messages are passed back to the window through a queue:
    ("progress", fraction, text)   after every time step
    ("done", results)              when the run finishes
    ("error", traceback_text)      if the run fails
"""
import os
import sys
import traceback

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))


def run_simulation(params, queue):
    try:
        from rtm_1d_engine import run_1d

        def progress(fraction, text):
            queue.put(("progress", float(fraction), str(text)))

        results = run_1d(params, progress_callback=progress)
        queue.put(("done", results))
    except Exception:
        queue.put(("error", traceback.format_exc()))
