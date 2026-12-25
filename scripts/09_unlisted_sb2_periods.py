"""
TESS check of the SB2 aliases whose Gaia DR4 SB2 period is absent from every catalogue we compared
(outputs/sb2_112_prior_catalogs.csv: VSX, Vrancken+2026, Prsa+2022, Gaia DR3).

Every eclipse is measured on its own against its own shoulders. If the shorter period were the
orbit, all eclipses would be the same event and share one depth. A star counts as confirmed at the
longer period only if, in at least two sectors, both eclipse kinds are seen, their depth ranges do
not overlap in any such sector, and the same kind is the deeper one throughout (parity is tracked
with one linear ephemeris over all sectors).
"""

import csv
import io
import json
import os
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import requests
from astropy.io import fits

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "outputs")
INVOKE = "https://mast.stsci.edu/api/v0/invoke"
DOWNLOAD = "https://mast.stsci.edu/api/v0.1/Download/file/?uri="
MAX_SECTORS, MAX_HALF = 6, 13.0


def get(url, **kw):
    for attempt in range(3):
        try:
            r = requests.request("POST" if "data" in kw else "GET", url, timeout=60, **kw)
            r.raise_for_status()
            return r
        except requests.RequestException:
            if attempt == 2:
                raise


def light_curves(tic):
    req = {"service": "Mast.Caom.Filtered", "format": "json", "pagesize": 300, "page": 1, "params": {
        "columns": "provenance_name,sequence_number,dataURL",
        "filters": [{"paramName": "target_name", "values": [str(tic)]}, {"paramName": "dataproduct_type", "values": ["timeseries"]}]}}
    best = {}
    for x in get(INVOKE, data={"request": json.dumps(req)}).json()["data"]:
        rank, sec = {"TESS-SPOC": 0, "QLP": 1}.get(x["provenance_name"]), x["sequence_number"]
        if rank is not None and sec < 1000 and str(x["dataURL"]).endswith("lc.fits") and rank < best.get(sec, (9,))[0]:
            best[sec] = (rank, x["dataURL"])
    out = []
    for sec, (_, uri) in sorted(best.items())[-MAX_SECTORS:]:
        with fits.open(io.BytesIO(get(DOWNLOAD + uri).content)) as h:
            d = h[1].data
            col = next(c for c in ("PDCSAP_FLUX", "KSPSAP_FLUX", "DET_FLUX", "SAP_FLUX") if c in d.names)
            t, f = np.asarray(d["TIME"], float), np.asarray(d[col], float)
            ok = np.isfinite(t) & np.isfinite(f) & (np.asarray(d["QUALITY"]) == 0)
        if ok.sum() > 200:
            out.append((sec, t[ok], f[ok] / np.median(f[ok])))
    return out


def eclipses(t, f, half):
    """Centre, depth (%) and FWHM of every well-covered eclipse in one sector."""
    ph, b = ((t - t[0]) / half) % 1, np.arange(200) / 200
    m = np.array([np.median(f[k]) if (k := (ph >= a) & (ph < a + 0.005)).sum() > 1 else np.nan for a in b])
    i, base = int(np.nanargmin(m)), np.nanpercentile(m, 75)
    mid, w = base - (base - m[i]) / 2, 1
    while w < 30 and (m[(i + w) % 200] < mid or m[(i - w) % 200] < mid):
        w += 1
    dur, dt = max(2 * w * 0.005 * half, 0.08), np.median(np.diff(t))
    t0, rows = t[0] + (b[i] + 0.0025) * half, []
    for n in range(int((t[-1] - t0) / half) + 1):
        c = t0 + n * half
        for _ in range(6):
            x = t - c
            left, right, core = (x < -dur) & (x > -2 * dur), (x > dur) & (x < 2 * dur), np.abs(x) < 0.8 * dur
            # at least 70% of the expected cadences in both shoulders and in the eclipse
            if min(left.sum() / (dur / dt), right.sum() / (dur / dt), core.sum() / (1.6 * dur / dt)) < 0.7:
                break
            level = 0.5 * (np.median(f[left]) + np.median(f[right]))
            wt = np.clip(1 - f[core] / level, 0, None)
            c = np.sum(t[core] * wt) / wt.sum()
        else:
            k = np.abs(t - c) < 0.2 * dur
            if k.sum() >= 2 and abs(c - t0 - n * half) < 0.15 * half:
                rows.append((c, 100 * (1 - np.median(f[k]) / level)))
    return rows


def check(star):
    tic, half = int(star["tic"]), min(float(star["dr4_phot_period"]), float(star["dr4_sb2_period"]))
    if half > MAX_HALF:
        return tic, half, [], None
    rows = [(s, *e) for s, t, f in light_curves(tic) for e in eclipses(t, f, half)]
    if len(rows) < 4:
        return tic, half, [], None
    sec, c, d = (np.array(q) for q in zip(*rows))
    p, ref = half, c[len(c) // 2]
    for _ in range(5):  # one linear ephemeris for all sectors; circular-orbit spacing of P/2
        n = np.round((c - ref) / p)
        p, ref = np.polyfit(n, c, 1)
    # final fit lets the two eclipse kinds have their own time offset (secondary not exactly at P/2)
    x = np.column_stack([np.ones(len(n)), n, n % 2]) if len(set(n % 2)) == 2 else np.column_stack([np.ones(len(n)), n])
    fit = np.linalg.lstsq(x, c, rcond=None)[0]
    return tic, fit[1], [(int(s), int(k), a, z) for s, k, a, z in zip(sec, n, c, d)], float(np.std(c - x @ fit) * 1440)


def main():
    with open(os.path.join(OUT, "sb2_112_prior_catalogs.csv")) as fh:
        stars = [r for r in csv.DictReader(fh) if r["sb2_period_already_listed"] == "False"]
    with ThreadPoolExecutor(5) as ex:
        results = list(ex.map(check, stars))
    ecl, summary = [], []
    for star, (tic, half, rows, rms) in zip(stars, results):
        signs, bad = [], 0
        for s in sorted({r[0] for r in rows}):
            a, b = ([r[3] for r in rows if r[0] == s and r[1] % 2 == k] for k in (0, 1))
            if a and b:
                sign = 1 if min(a) > max(b) else -1 if min(b) > max(a) else 0
                signs.append(sign)
                bad += sign == 0
        ok = len(signs) >= 2 and bad == 0 and len(set(signs)) == 1
        deep = 0 if signs and sum(signs) > 0 else 1
        x, y = ([r[3] for r in rows if (r[1] % 2 == deep) == q] for q in (True, False))
        verdict = "long_period_confirmed" if ok else "not_tested" if not signs else "undecided"
        summary.append([tic, star["gmag"], round(2 * half, 6), len(rows), len(signs), bad, None if rms is None else round(rms, 1),
                        *([round(v, 2) for v in (min(x), max(x), min(y), max(y))] if x and y else [None] * 4), verdict])
        ecl += [[tic, s, n, "deep" if n % 2 == deep else "shallow", round(c, 5), round(d, 3)] for s, n, c, d in rows]
        print(*summary[-1])
    for name, head, data in (
            ("sb2_unlisted_tess_eclipses.csv", ["tic", "sector", "half_cycle", "kind", "t_mid_btjd", "depth_pct"], ecl),
            ("sb2_unlisted_tess_summary.csv", ["tic", "gmag", "long_period_d", "n_eclipses", "n_sectors_both_kinds", "n_sectors_overlap",
             "timing_rms_min", "deep_min_pct", "deep_max_pct", "shallow_min_pct", "shallow_max_pct", "verdict"], summary)):
        with open(os.path.join(OUT, name), "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(head)
            w.writerows(data)


if __name__ == "__main__":
    main()
