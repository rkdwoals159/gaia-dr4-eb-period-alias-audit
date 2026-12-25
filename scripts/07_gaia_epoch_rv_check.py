"""
Independent period check with Gaia DR4 epoch radial velocities (DataLink) and TESS eclipse times.

TIC 266140785: eclipse depths and mid-times are measured one by one in S19 (QLP), S59 and S86
(TESS-SPOC). The RVs are then fitted with the orbital phase locked to those eclipses, once at the
full period (~4.25 d) and once at half of it (~2.12 d, the Gaia DR4 SB1 period). The half-period
case is also given a full eccentric orbit so it is not rejected merely for being circular.
TIC 407152808: the RVs are folded on the TESS ephemeris at P and 2P.
"""

import csv
import io
import json
import os

import numpy as np
import requests
from astropy.io import fits

OUT = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "outputs")
GAIA = "https://gea.esac.esa.int/data-server/data"
MAST = "https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:HLSP/"
SPOC = ("tess-spoc/s{s:04d}/target/0000/0002/6614/0785/"
        "hlsp_tess-spoc_tess_phot_0000000266140785-s{s:04d}_tess_v1_lc.fits")
QLP = "qlp/s0019/0000/0002/6614/0785/hlsp_qlp_tess_ffi_s0019-0000000266140785_tess_v01_llc.fits"
LIGHTCURVES = ((19, QLP, "KSPSAP_FLUX"), (59, SPOC.format(s=59), "PDCSAP_FLUX"), (86, SPOC.format(s=86), "PDCSAP_FLUX"))
GAIA_TO_BTJD = 2455197.5 - 2457000.0
P_EB = 4.247489015  # Gaia DR4 photometric period, starting value only
DUR = 0.2849        # eclipse duration (d), S86 fit in 02b


def epoch_rv(source_id):
    r = requests.get(GAIA, timeout=90, params={
        "RETRIEVAL_TYPE": "EPOCH_PARAMETERS_RVS_SINGLE", "ID": f"Gaia DR4 {source_id}", "RELEASE": "Gaia DR4",
        "DATA_STRUCTURE": "DATAMODEL_STANDARD", "FORMAT": "csv"})
    r.raise_for_status()
    rows = [q for q in csv.DictReader(io.StringIO(r.text)) if q["rv_validity_flag"] == "true" and q["radial_velocity"]]
    t, v, e = (np.array([float(q[k]) for q in rows]) for k in ("obs_time_rv", "radial_velocity", "radial_velocity_error"))
    return t + GAIA_TO_BTJD, v, e


def eclipses():
    """Depth and flux-weighted mid-time of every fully covered eclipse."""
    rows, t0 = [], 3637.9725
    for sector, uri, col in reversed(LIGHTCURVES):
        r = requests.get(MAST + uri, timeout=90)
        r.raise_for_status()
        with fits.open(io.BytesIO(r.content)) as h:
            d = h[1].data
            t, f = np.asarray(d["TIME"], float), np.asarray(d[col], float)
            ok = np.isfinite(t) & np.isfinite(f) & (np.asarray(d["QUALITY"]) == 0)
        t, f, half = t[ok], f[ok], P_EB / 2
        for n in range(int(np.ceil((t.min() - t0) / half)), int(np.floor((t.max() - t0) / half)) + 1):
            c = t0 + n * half
            for _ in range(6):  # recentre on the observed eclipse
                x = t - c
                a, b = ((s * x > 0.77 * DUR) & (s * x < 1.6 * DUR) for s in (-1, 1))
                m = np.abs(x) < 0.6 * DUR
                if min(a.sum(), b.sum(), m.sum()) < 5:
                    break
                base = 0.5 * (np.median(f[a]) + np.median(f[b]))
                w = np.clip(1 - f[m] / base, 0, None)
                c = np.sum(t[m] * w) / w.sum()
            else:
                core = np.abs(t - c) < 0.2 * DUR
                if core.sum() >= 3:
                    rows.append([sector, n, c, 100 * (1 - np.median(f[core]) / base)])
    return sorted(rows, key=lambda q: q[2])


def chi2(v, e, *cols):
    X = np.column_stack([np.ones(len(v)), *cols]) / e[:, None]
    c = np.linalg.lstsq(X, v / e, rcond=None)[0]
    return float(np.sum((v / e - X @ c) ** 2)), c


def eccentric(t, v, e, period, t0):
    """Best Keplerian orbit whose conjunction falls on the eclipse time t0."""
    best = (np.inf, 0, 0)
    for ecc in np.arange(0, 0.81, 0.05):
        for w in np.radians(np.arange(0, 360, 10)):
            nu0 = np.pi / 2 - w
            E0 = 2 * np.arctan(np.sqrt((1 - ecc) / (1 + ecc)) * np.tan(nu0 / 2))
            M = 2 * np.pi * (t - t0) / period + E0 - ecc * np.sin(E0)
            E = M + ecc * np.sin(M)
            for _ in range(60):
                E = E - (E - ecc * np.sin(E) - M) / (1 - ecc * np.cos(E))
            nu = 2 * np.arctan2(np.sqrt(1 + ecc) * np.sin(E / 2), np.sqrt(1 - ecc) * np.cos(E / 2))
            x, _ = chi2(v, e, np.cos(nu + w) + ecc * np.cos(w))
            best = min(best, (x, float(ecc), float(np.degrees(w))))
    return best


def main():
    out = {}
    ecl = eclipses()
    with open(os.path.join(OUT, "tic266140785_eclipses_2019_2024.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["sector", "half_cycle", "parity", "t_mid_btjd", "depth_pct"])
        w.writerows([s, n, "odd" if n % 2 else "even", round(c, 5), round(d, 3)] for s, n, c, d in ecl)
    s, n, c, d = (np.array(q) for q in zip(*ecl))
    A = np.column_stack([np.ones(len(n)), n])
    k = np.linalg.lstsq(A, c, rcond=None)[0]
    odd, period = n % 2 == 1, 2 * k[1]
    t0 = k[0] + k[1] if d[odd].mean() > d[~odd].mean() else k[0]
    for q in (19, 59, 86):
        o, e_ = d[(s == q) & odd], d[(s == q) & ~odd]
        print(f"S{q}: odd {o.min():.2f}-{o.max():.2f}% (n={len(o)}), even {e_.min():.2f}-{e_.max():.2f}% (n={len(e_)}), separated: {o.min() > e_.max()}")
    print(f"P = {period:.6f} d, timing rms = {1440 * np.std(c - A @ k):.1f} min, eclipses = {len(n)}")

    rv = {266140785: epoch_rv(252099122693662208), 407152808: epoch_rv(530875416833052800)}
    with open(os.path.join(OUT, "gaia_epoch_rv.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["tic", "t_btjd", "rv_kms", "rv_error_kms"])
        w.writerows([tic, round(a, 5), round(b, 3), round(g, 3)] for tic, q in rv.items() for a, b, g in zip(*q))
    t, v, e = rv[266140785]
    r = {"n_rv": len(t), "period_d": period, "t0_deep_btjd": t0}
    for name, p in (("full", period), ("half", period / 2)):
        x = 2 * np.pi * (t - t0) / p
        r[f"chi2_{name}_locked"], co = chi2(v, e, -np.sin(x))
        r[f"k_{name}_locked_kms"] = float(co[1])
        r[f"chi2_{name}_free_phase"] = chi2(v, e, -np.sin(x), np.cos(x))[0]
    r["half_eccentric_locked_chi2_e_w"] = eccentric(t, v, e, period / 2, t0)
    r["full_eccentric_locked_chi2_e_w"] = eccentric(t, v, e, period, t0)
    out["tic266140785"] = r

    with open(os.path.join(OUT, "tic407152808_upgraded_metrics.json")) as fh:
        m = json.load(fh)
    t, v, e = rv[407152808]
    r = {"n_rv": len(t)}
    for name, p in (("p", m["tess_period_d"]), ("2p", 2 * m["tess_period_d"])):
        x = 2 * np.pi * (t - m["tess_t0_btjd"]) / p
        r[f"chi2_{name}"], co = chi2(v, e, -np.sin(x), np.cos(x))
        if name == "p":
            r["k_kms"], r["phase_offset_cycles"] = float(np.hypot(co[1], co[2])), float(np.arctan2(co[2], co[1]) / 2 / np.pi)
    out["tic407152808"] = r
    with open(os.path.join(OUT, "gaia_epoch_rv_check.json"), "w") as fh:
        json.dump(out, fh, indent=2)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
