"""
Per-cycle check of the 0.269% secondary eclipse of TIC 407152808.

Each secondary eclipse is measured against its own flanking baseline, without
phase folding. The same measurement at ten control phases, where no eclipse is
expected, shows the noise level. Run 03_tic407152808_deep_dive.py first: it
writes the light curve and the ephemeris used here.
"""

import json
import os

import numpy as np
import pandas as pd

OUT_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "outputs")
OUT_CSV = os.path.join(OUT_DIR, "tic407152808_per_secondary_depths.csv")
CONTROL_PHASES = (0.15, 0.20, 0.25, 0.30, 0.35, 0.65, 0.70, 0.75, 0.80, 0.85)


def load():
    with open(os.path.join(OUT_DIR, "tic407152808_upgraded_metrics.json"), encoding="utf-8") as fh:
        m = json.load(fh)
    p, t0 = m["tess_period_d"], m["tess_t0_btjd"]
    d = np.load(os.path.join(OUT_DIR, "tic407152808_7sec_lc.npz"))
    t, f, s = d["time"], d["flux"], d["sector"]
    ph = ((t - t0 + 0.25 * p) % p) / p - 0.25
    # Same out-of-eclipse harmonic model as script 03 (ellipsoidal modulation).
    x = np.column_stack([np.ones(len(ph))] + [g(2 * np.pi * k * ph) for k in (1, 2) for g in (np.cos, np.sin)])
    ooe = (np.abs(ph) > 0.045) & (np.abs(ph - 0.5) > 0.045)
    coef = np.linalg.lstsq(x[ooe], f[ooe], rcond=None)[0]
    return (t - t0) / p, f / (x @ coef), s


def measure(cyc, f, s, centre):
    rows = []
    for sec in np.unique(s):
        m = s == sec
        need = 60 if sec >= 58 else 5  # 200 s cadence vs. 10-30 min cadence
        for n in np.unique(np.floor(cyc[m] - centre + 0.5)):
            x = cyc - n - centre
            core = m & (np.abs(x) < 0.018)
            pre = m & (x > -0.075) & (x < -0.036)
            post = m & (x > 0.036) & (x < 0.075)
            if min(core.sum(), pre.sum(), post.sum()) < need:
                continue
            base = 0.5 * (np.median(f[pre]) + np.median(f[post]))
            rows.append({"kind": "secondary" if centre == 0.5 else "control", "phase": centre,
                         "sector": int(sec), "cycle": int(n),
                         "drop_pct": round(100.0 * (1.0 - np.median(f[core]) / base), 4)})
    return rows


def main():
    cyc, f, s = load()
    df = pd.DataFrame([r for c in (0.5, *CONTROL_PHASES) for r in measure(cyc, f, s, c)])
    df.to_csv(OUT_CSV, index=False)
    for label, sub in (("all sectors", df), ("200 s sectors", df[df["sector"] >= 58])):
        for kind, g in sub.groupby("kind"):
            v = g["drop_pct"]
            print(f"{label:14s} {kind:9s} n={len(v):3d}  {v.min():+.3f} to {v.max():+.3f}%  mean {v.mean():+.3f}%")


if __name__ == "__main__":
    main()
