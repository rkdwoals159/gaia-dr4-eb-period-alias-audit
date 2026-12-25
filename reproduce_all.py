"""
End-to-end reproduction runner for:
  "Independent Audit of SB2 Period Aliases and TESS
   Verification in ESA Gaia DR4 Eclipsing Binaries, with a Deep-Dive on
   TIC 407152808"

Runs all pipeline stages sequentially from live ESA Gaia DR4 TAP,
NASA MAST static TESS archives, AAVSO VSX (vsx.aavso.org, with positive control),
ExoFOP-TESS, Kostov+2025 (VizieR J/ApJS/279/50), and Prsa+2022 TESS-EBs.
"""

import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).parent
SCRIPTS = [
    ROOT / "scripts" / "01_download_gaia_dr4_catalog.py",
    ROOT / "scripts" / "02a_fetch_and_verify_tess.py",
    ROOT / "scripts" / "02b_refine_tess_verdicts.py",
    ROOT / "scripts" / "02c_tic266140785_per_eclipse.py",
    ROOT / "scripts" / "03_tic407152808_deep_dive.py",
    ROOT / "scripts" / "04_generate_figures.py",
    ROOT / "scripts" / "05_catalog_audit.py",
    ROOT / "scripts" / "06_tic407152808_per_secondary.py",
    ROOT / "scripts" / "07_gaia_epoch_rv_check.py",
    ROOT / "scripts" / "08_spoc_dv_secondary.py",
]


def main():
    for s in SCRIPTS:
        print(f"\n{'='*70}\nRunning {s.name}...\n{'='*70}", flush=True)
        subprocess.run([sys.executable, str(s)], check=True)
    print("\nAll reproduction stages completed successfully.")


if __name__ == "__main__":
    main()
