"""
End-to-end reproduction runner for:
  "All-Sky Audit of Harmonic Period-Alias Contradictions in ESA Gaia DR4
   Eclipsing Binaries, Verified with NASA TESS"

Runs all pipeline stages sequentially using live ESA Gaia DR4 TAP and
NASA MAST static TESS archives (reusing cached CSVs/NPZs when present).
"""

import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).parent
SCRIPTS = [
    ROOT / "scripts" / "01_download_gaia_dr4_catalog.py",
    ROOT / "scripts" / "02a_fetch_and_verify_tess.py",
    ROOT / "scripts" / "02b_refine_tess_verdicts.py",
    ROOT / "scripts" / "03_tic407152808_deep_dive.py",
    ROOT / "scripts" / "04_generate_figures.py",
]


def main():
    for s in SCRIPTS:
        print(f"\n{'='*70}\nRunning {s.name}...\n{'='*70}", flush=True)
        subprocess.run([sys.executable, str(s)], check=True)
    print("\nAll reproduction stages completed successfully.")


if __name__ == "__main__":
    main()
