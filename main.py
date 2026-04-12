"""
RTM Simulation Suite v2
=======================
Universal Black Box GUI for any RTM simulation.

Usage:
    python main.py
"""

import sys
import os

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))


def main():
    """Launch the application."""
    try:
        from gui.app import RTMApp
        
        print("=" * 60)
        print("RTM Simulation Suite v2")
        print("Universal Black Box Architecture")
        print("=" * 60)
        print("\nLaunching GUI...")
        
        app = RTMApp()
        app.mainloop()
        
    except ImportError as e:
        print(f"\nMissing dependency: {e}")
        print("\nInstall with:")
        print("  pip install customtkinter matplotlib pandas openpyxl numpy")
        sys.exit(1)
    except Exception as e:
        print(f"\nError: {e}")
        import traceback
        traceback.print_exc()
        sys.exit(1)


if __name__ == "__main__":
    main()
