"""Input compositions used in the paper; defined once in georttm/presets.py."""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "georttm"))
from presets import DTS2B, SV31, BA1B, BHVO1, G2, OMAN_INJECTATE, OMAN_FORMATION  # noqa: F401,E402
