"""
Per-eclipse depth check of TIC 266140785 in two independent TESS sectors (S59, S86).

If P_EB (4.2475 d) is the true period, eclipse depths must alternate between
consecutive half-periods in every sector. If the Gaia DR4 SB1 period (2.1241 d)
is true, all eclipses share one depth. Each eclipse is measured against its own
flanking shoulders, so no phase folding or point-level p-value is involved.
"""

import io
import os

import numpy as np
import pandas as pd
import requests
from astropy.io import fits

AUDIT_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "outputs")
REF_CSV = os.path.join(AUDIT_DIR, "tess_alias_verification_refined.csv")
OUT_CSV = os.path.join(AUDIT_DIR, "tic266140785_per_eclipse_depths.csv")
TIC = 266140785
SECTORS = (59, 86)
URL = (
    "https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:HLSP/tess-spoc/s{s:04d}/target/"
    "0000/0002/6614/0785/hlsp_tess-spoc_tess_phot_0000000266140785-s{s:04d}_tess_v1_lc.fits"
)
MIN_POINTS = 5


def load_sector(sector: int):
    r = requests.get(URL.format(s=sector), timeout=90)
    r.raise_for_status()
    with fits.open(io.BytesIO(r.content)) as hdul:
        d = hdul[1].data
        t = np.asarray(d["TIME"], float)
        f = np.asarray(d["PDCSAP_FLUX"], float)
        ok = np.isfinite(t) & np.isfinite(f) & (np.asarray(d["QUALITY"]) == 0)
    return t[ok], f[ok]


def measure(sector: int, t0: float, half: float, dur: float) -> list:
    t, f = load_sector(sector)
    rows = []
    for n in range(int(np.ceil((t.min() - t0) / half)), int(np.floor((t.max() - t0) / half)) + 1):
        x = t - (t0 + n * half)
        core = np.abs(x) < 0.35 * dur
        pre = (x < -0.77 * dur) & (x > -1.6 * dur)
        post = (x > 0.77 * dur) & (x < 1.6 * dur)
        if min(core.sum(), pre.sum(), post.sum()) < MIN_POINTS:
            continue  # eclipse or a shoulder falls in a data gap
        base = 0.5 * (np.median(f[pre]) + np.median(f[post]))
        rows.append({
            "tic": TIC, "sector": sector, "half_cycle": n,
            "parity": "odd" if n % 2 else "even",
            "t_mid_btjd": round(t0 + n * half, 4),
            "depth_pct": round(100.0 * (1.0 - np.median(f[core]) / base), 3),
            "n_core": int(core.sum()),
        })
    return rows


def main():
    ref = pd.read_csv(REF_CSV)
    row = ref[ref["tic"] == TIC].iloc[0]
    half, t0, dur = float(row["p_s_fit"]), float(row["t0_s"]), float(row["dur_s_hr"]) / 24.0
    df = pd.DataFrame([r for s in SECTORS for r in measure(s, t0, half, dur)])
    df.to_csv(OUT_CSV, index=False)
    print(df.to_string(index=False))
    for sector, g in df.groupby("sector"):
        even = g.loc[g["parity"] == "even", "depth_pct"]
        odd = g.loc[g["parity"] == "odd", "depth_pct"]
        separated = odd.min() > even.max() or even.min() > odd.max()
        print(f"S{sector}: even {even.min():.2f}-{even.max():.2f}% (n={len(even)}), "
              f"odd {odd.min():.2f}-{odd.max():.2f}% (n={len(odd)}), ranges separated: {separated}")


if __name__ == "__main__":
    main()
