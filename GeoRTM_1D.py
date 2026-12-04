"""Start the GeoRTM 1D graphical interface:  python GeoRTM_1D.py"""
import multiprocessing
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "georttm"))

if __name__ == "__main__":
    multiprocessing.freeze_support()
    from gui import main
    main()
