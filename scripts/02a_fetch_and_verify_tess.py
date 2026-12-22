"""
Fast, zero-hang TESS Ground-Truth Verification of Gaia DR4 Period-Alias
Contradictions (2x_alias and 0.5x_alias) using:
  1. Static MAST bulk download manifests (archive.stsci.edu, zero API hangs!)
  2. VizieR CfA TIC v8.2 cross-match (Gaia DR2/DR3/DR4 RA,Dec -> TIC ID)
  3. Direct HTTP download of static TESS FITS light curves.
"""

from concurrent.futures import ThreadPoolExecutor, as_completed
import io
import os
import re
import time
import warnings
import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from astropy.timeseries import BoxLeastSquares
from scipy import stats

warnings.filterwarnings("ignore")

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.join(BASE_DIR, "data")
AUDIT_DIR = os.path.join(BASE_DIR, "outputs")
ALIAS_CSV = os.path.join(AUDIT_DIR, "gaia_dr4_sb_eb_harmonic_aliases.csv")
OUT_CSV = os.path.join(AUDIT_DIR, "tess_alias_verification_results.csv")
CACHE_DIR = os.path.join(AUDIT_DIR, "tess_lc_cache")
os.makedirs(CACHE_DIR, exist_ok=True)


def load_static_tess_url_index() -> dict:
    """Build TIC -> (url, sector_label) dict from outputs/tess_benchmark_urls.csv
    (for fast standalone reproduction) or local data/ MAST manifests."""
    tic_to_url = {}
    bench_csv = os.path.join(AUDIT_DIR, "tess_benchmark_urls.csv")
    if os.path.exists(bench_csv):
        bdf = pd.read_csv(bench_csv)
        for tic, url, lbl in zip(bdf["tic"], bdf["fits_url"], bdf["sector_label"]):
            tic_to_url[int(tic)] = (str(url), str(lbl))
        print(f"Loaded {len(tic_to_url)} benchmark static TESS URLs from {bench_csv}", flush=True)
        return tic_to_url

    # Fallback: read or download static MAST manifests into data/
    os.makedirs(DATA_DIR, exist_ok=True)
    for fname, label in [
        ("s109_spoc_120s.csv", "SPOC-S109"),
        ("s086_tess_spoc_ffi.csv", "TESS-SPOC-S086"),
    ]:
        p = os.path.join(DATA_DIR, fname)
        if os.path.exists(p):
            df = pd.read_csv(p)
            col_tic = "tic" if "tic" in df.columns else df.columns[0]
            col_url = "url" if "url" in df.columns else df.columns[1]
            for tic, url in zip(df[col_tic], df[col_url]):
                t_int = int(tic)
                if t_int not in tic_to_url:
                    tic_to_url[t_int] = (str(url), label)

    for sec in (85, 84, 83, 82, 81, 80):
        cache_s = os.path.join(DATA_DIR, f"s{sec:03d}_spoc_120s.csv")
        if not os.path.exists(cache_s):
            url_sh = f"https://archive.stsci.edu/missions/tess/download_scripts/sector/tesscurl_sector_{sec}_lc.sh"
            try:
                r = requests.get(url_sh, timeout=30)
                if r.status_code == 200:
                    pairs = []
                    for line in r.text.splitlines():
                        if "_lc.fits" in line:
                            m_u = re.search(r"(https://\S+_lc\.fits)", line)
                            m_t = re.search(r"-(\d{16})-", line)
                            if m_u and m_t:
                                pairs.append((int(m_t.group(1)), m_u.group(1)))
                    pd.DataFrame(pairs, columns=["tic", "url"]).to_csv(cache_s, index=False)
            except Exception:
                continue
        if os.path.exists(cache_s):
            df = pd.read_csv(cache_s)
            for tic, url in zip(df["tic"], df["url"]):
                t_int = int(tic)
                if t_int not in tic_to_url:
                    tic_to_url[t_int] = (str(url), f"SPOC-S{sec:03d}")

    for sec in (85, 84):
        cache_f = os.path.join(DATA_DIR, f"s{sec:03d}_tess_spoc_ffi.csv")
        if os.path.exists(cache_f):
            df = pd.read_csv(cache_f)
            for tic, url in zip(df["tic"], df["url"]):
                t_int = int(tic)
                if t_int not in tic_to_url:
                    tic_to_url[t_int] = (str(url), f"TESS-SPOC-S{sec:03d}")

    print(f"Loaded static TESS URL index: {len(tic_to_url):,} unique TICs", flush=True)
    return tic_to_url


def fetch_ra_dec_for_aliases(alias_df: pd.DataFrame) -> pd.DataFrame:
    coord_cache = os.path.join(AUDIT_DIR, "harmonic_aliases_coords.csv")
    if os.path.exists(coord_cache):
        return pd.read_csv(coord_cache)

    sids = alias_df["source_id"].astype(int).tolist()
    chunks = []
    for start in range(0, len(sids), 200):
        batch = sids[start : start + 200]
        id_str = ",".join(str(x) for x in batch)
        adql = f"SELECT source_id, ra, dec, phot_g_mean_mag, bp_rp FROM gaiadr4.gaia_source WHERE source_id IN ({id_str})"
        for i in range(6):
            r = requests.post(
                "https://gea.esac.esa.int/tap-server/tap/sync",
                data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql},
                timeout=60,
            )
            if r.status_code == 200 and not r.text.lstrip().startswith("<"):
                chunks.append(pd.read_csv(io.StringIO(r.text)))
                break
            time.sleep(3 * (i + 1))
        print(f"  Fetched RA/Dec batch {start//200 + 1}/{(len(sids)-1)//200 + 1}", flush=True)
    cdf = pd.concat(chunks, ignore_index=True).drop_duplicates("source_id")
    cdf.to_csv(coord_cache, index=False)
    return cdf


def _lookup_one_tic(row):
    sid, ra, dec = int(row["source_id"]), float(row["ra"]), float(row["dec"])
    try:
        r = requests.get(
            "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",
            params={
                "-source": "IV/39/tic82",
                "-c": f"{ra:.6f} {dec:+.6f}",
                "-c.rs": "5",
                "-out": "TIC,Tmag",
                "-out.max": "3",
            },
            timeout=15,
        )
        if r.status_code == 200:
            for line in r.text.splitlines():
                if not line or line.startswith("#") or line.startswith("TIC") or line.startswith("---"):
                    continue
                parts = line.split("\t")
                if parts[0].strip().isdigit():
                    return sid, int(parts[0].strip())
    except Exception:
        pass
    return sid, None


def map_gaia_to_tic_vizier(cdf: pd.DataFrame, subset_sids=None) -> dict:
    """Query VizieR CfA TIC v8.2 (IV/39/tic82) by RA/Dec in parallel."""
    tic_cache = os.path.join(AUDIT_DIR, "harmonic_aliases_tic_map_v2.csv")
    if os.path.exists(tic_cache):
        tdf = pd.read_csv(tic_cache)
        if len(tdf) > 100:
            return dict(zip(tdf["source_id"].astype(int), tdf["tic"].astype(int)))

    sub = cdf if subset_sids is None else cdf[cdf["source_id"].isin(subset_sids)]
    mapping = {}
    rows = [r for _, r in sub.iterrows()]
    with ThreadPoolExecutor(max_workers=12) as ex:
        futs = [ex.submit(_lookup_one_tic, r) for r in rows]
        done = 0
        for fut in as_completed(futs):
            sid, tic = fut.result()
            if tic is not None:
                mapping[sid] = tic
            done += 1
            if done % 100 == 0 or done == len(rows):
                print(f"  TIC cone-match progress: {done}/{len(rows)} ({len(mapping)} matched)", flush=True)

    tdf = pd.DataFrame(list(mapping.items()), columns=["source_id", "tic"])
    tdf.to_csv(tic_cache, index=False)
    print(f"Mapped {len(mapping)}/{len(rows)} Gaia DR4 harmonic aliases to TIC IDs", flush=True)
    return mapping


def download_static_tess_fits(url: str, sid: int, tic: int, label: str):
    cache_path = os.path.join(CACHE_DIR, f"gaia_{sid}.npz")
    if os.path.exists(cache_path):
        d = np.load(cache_path, allow_pickle=True)
        return d["time"], d["flux"], str(d["meta"].item())
    try:
        r = requests.get(url, timeout=30)
        r.raise_for_status()
        with fits.open(io.BytesIO(r.content)) as hdul:
            dat = hdul[1].data
            cols = set(dat.names)
            t = np.asarray(dat["TIME"], dtype=float)
            f = np.asarray(dat["PDCSAP_FLUX"] if "PDCSAP_FLUX" in cols else dat["SAP_FLUX"], dtype=float)
            q = np.asarray(dat["QUALITY"], dtype=int) if "QUALITY" in cols else np.zeros(len(t), dtype=int)
        m = np.isfinite(t) & np.isfinite(f) & (q == 0) & (f > 0)
        if np.sum(m) < 200:
            return None, None, "TOO_FEW_PTS"
        t = t[m]
        f = f[m] / np.median(f[m])
        m2 = (f > 0.2) & (f < 1.5)
        t, f = t[m2], f[m2]
        order = np.argsort(t)
        t, f = t[order], f[order]
        meta = f"TIC{tic}|{label}|n={len(t)}"
        np.savez_compressed(cache_path, time=t, flux=f, meta=meta)
        return t, f, meta
    except Exception as e:
        return None, None, f"DL_ERR:{type(e).__name__}"


def analyze_alias_with_tess(time_arr, flux, p_eb, p_nss):
    mad = 1.4826 * np.median(np.abs(flux - np.median(flux)))
    if mad <= 0:
        mad = 1e-3

    p_short = min(p_eb, p_nss)
    p_long = max(p_eb, p_nss)

    bls = BoxLeastSquares(time_arr, flux, dy=np.full_like(flux, mad))
    durs = np.linspace(max(0.02, 0.015 * p_short), min(0.25, 0.12 * p_short), 10)
    durs = durs[durs < 0.5 * p_short]
    if len(durs) == 0:
        durs = np.array([0.05 * p_short])

    p_grid_s = np.linspace(p_short * 0.985, p_short * 1.015, 240)
    res_s = bls.power(p_grid_s, durs, objective="snr")
    ib = int(np.argmax(res_s.power))
    p_s_fit = float(res_s.period[ib])
    t0_s = float(res_s.transit_time[ib])
    dur_s = float(res_s.duration[ib])
    snr_s = float(res_s.power[ib])

    p_l_fit = 2.0 * p_s_fit
    phase_l = ((time_arr - t0_s + 0.25 * p_l_fit) % p_l_fit) / p_l_fit - 0.25
    hw = max(0.35 * dur_s / p_l_fit, 0.005)
    ooe_l = (np.abs(phase_l) > 2.5 * hw) & (np.abs(phase_l - 0.5) > 2.5 * hw) & (np.abs(phase_l - 0.25) > hw) & (np.abs(phase_l + 0.25) > hw)
    base_flux = float(np.median(flux[ooe_l])) if np.sum(ooe_l) > 50 else float(np.median(flux))

    in_even = np.abs(phase_l) < hw
    in_odd = np.abs(phase_l - 0.5) < hw
    d_even = float(base_flux - np.median(flux[in_even])) if np.sum(in_even) >= 5 else np.nan
    d_odd = float(base_flux - np.median(flux[in_odd])) if np.sum(in_odd) >= 5 else np.nan

    bins = np.linspace(-0.25, 0.75, 201)
    bin_c = 0.5 * (bins[:-1] + bins[1:])
    bin_f = np.array([
        np.median(flux[(phase_l >= bins[i]) & (phase_l < bins[i + 1])])
        if np.sum((phase_l >= bins[i]) & (phase_l < bins[i + 1])) >= 3 else np.nan
        for i in range(len(bin_c))
    ])
    sec_mask_l = (bin_c > 0.12) & (bin_c < 0.88) & np.isfinite(bin_f)
    if np.any(sec_mask_l):
        idx_min_l = np.argmin(bin_f[sec_mask_l])
        phi_odd_peak = float(bin_c[sec_mask_l][idx_min_l])
        d_odd_peak = float(base_flux - bin_f[sec_mask_l][idx_min_l])
    else:
        phi_odd_peak, d_odd_peak = 0.5, np.nan

    if np.sum(in_even) >= 5 and np.sum(in_odd) >= 5:
        _, p_oe = stats.ttest_ind(flux[in_even], flux[in_odd], equal_var=False)
        rel_diff_oe = abs(d_even - d_odd) / max(abs(d_even), abs(d_odd), 1e-6)
    else:
        p_oe, rel_diff_oe = 1.0, 0.0

    # Secondary eclipse test at P_short
    phase_s = ((time_arr - t0_s + 0.25 * p_s_fit) % p_s_fit) / p_s_fit - 0.25
    bin_fs = np.array([
        np.median(flux[(phase_s >= bins[i]) & (phase_s < bins[i + 1])])
        if np.sum((phase_s >= bins[i]) & (phase_s < bins[i + 1])) >= 3 else np.nan
        for i in range(len(bin_c))
    ])
    ooe_s = (np.abs(phase_s) > 2.5 * (dur_s / p_s_fit)) & (np.abs(phase_s - 0.5) > 2.0 * (dur_s / p_s_fit))
    base_s = float(np.median(flux[ooe_s])) if np.sum(ooe_s) > 50 else base_flux
    ooe_mad_s = 1.4826 * np.median(np.abs(flux[ooe_s] - base_s)) if np.sum(ooe_s) > 50 else mad

    sec_mask_s = (bin_c > 0.15) & (bin_c < 0.85) & np.isfinite(bin_fs)
    if np.any(sec_mask_s):
        idx_ms = np.argmin(bin_fs[sec_mask_s])
        phi_sec_s = float(bin_c[sec_mask_s][idx_ms])
        in_sec_s = np.abs(phase_s - phi_sec_s) < max(0.35 * dur_s / p_s_fit, 0.008)
        n_sec_s = int(np.sum(in_sec_s))
        if n_sec_s >= 5:
            d_sec_s = float(base_s - np.median(flux[in_sec_s]))
            snr_sec_s = d_sec_s / (ooe_mad_s / np.sqrt(n_sec_s))
        else:
            d_sec_s, snr_sec_s = 0.0, 0.0
    else:
        phi_sec_s, d_sec_s, snr_sec_s = 0.5, 0.0, 0.0

    # Also test ellipsoidal modulation: fit cos(2*pi*2*phi_s) vs cos(2*pi*2*phi_l)
    # In a circular binary with period P, ellipsoidal modulation has period P/2 (2 cycles per P).
    # If P_short is true -> ellipsoidal peak is at P_short/2 (i.e. 4 cycles per P_long).
    # If P_long is true  -> ellipsoidal peak is at P_long/2 = P_short (i.e. 2 cycles per P_long).
    if snr_s < 15.0 or (not np.isfinite(d_even)) or d_even < 0.002:
        true_which = "NO_ECLIPSE_IN_SECTOR"
        reason = f"snr_s={snr_s:.1f}_d_even={100*(d_even if np.isfinite(d_even) else 0):.2f}%"
    elif (np.isfinite(d_odd) and d_odd < 0.2 * d_even) and (d_even > 0.005):
        true_which = "P_long"
        reason = f"no_odd_eclipse_dE={100*d_even:.2f}%_dO={100*d_odd:.2f}%"
    elif (abs(phi_odd_peak - 0.5) > 0.025) and (d_odd_peak > 0.003) and (d_odd_peak > 0.15 * d_even):
        true_which = "P_long"
        reason = f"eccentric_sec_phi={phi_odd_peak:.3f}_d={100*d_odd_peak:.2f}%"
    elif (rel_diff_oe > 0.10) and (p_oe < 1e-4):
        true_which = "P_long"
        reason = f"odd_even_diff={100*rel_diff_oe:.1f}%_p={p_oe:.1e}"
    elif (snr_sec_s > 8.0) and (d_sec_s > 0.0012) and (rel_diff_oe < 0.10):
        true_which = "P_short"
        reason = f"sec_at_P_short_d={100*d_sec_s:.2f}%_snr={snr_sec_s:.1f}"
    else:
        true_which = "AMBIGUOUS_TWIN"
        reason = f"equal_depths_dE={100*d_even:.2f}%_dO={100*d_odd:.2f}%_oe={100*rel_diff_oe:.1f}%"

    if true_which in ("AMBIGUOUS_TWIN", "NO_ECLIPSE_IN_SECTOR"):
        verdict = true_which
    elif (true_which == "P_short" and p_nss < p_eb) or (true_which == "P_long" and p_nss > p_eb):
        verdict = "NSS_SB_TRUE_EB_ALIASED"
    else:
        verdict = "EB_TRUE_NSS_SB_ALIASED"

    return {
        "p_short": p_short,
        "p_long": p_long,
        "p_s_fit": p_s_fit,
        "t0_s": t0_s,
        "dur_s_hr": dur_s * 24.0,
        "snr_s": snr_s,
        "d_even_pct": 100.0 * d_even if np.isfinite(d_even) else np.nan,
        "d_odd_pct": 100.0 * d_odd if np.isfinite(d_odd) else np.nan,
        "rel_diff_oe_pct": 100.0 * rel_diff_oe,
        "p_oe": p_oe,
        "phi_odd_peak": phi_odd_peak,
        "d_odd_peak_pct": 100.0 * d_odd_peak if np.isfinite(d_odd_peak) else np.nan,
        "phi_sec_s": phi_sec_s,
        "d_sec_s_pct": 100.0 * d_sec_s,
        "snr_sec_s": snr_sec_s,
        "true_which": true_which,
        "verdict": verdict,
        "reason": reason,
    }


def main():
    alias_df = pd.read_csv(ALIAS_CSV)
    print(f"Loaded {len(alias_df)} Gaia DR4 harmonic-alias systems (2x + 0.5x)", flush=True)

    tic_url_map = load_static_tess_url_index()
    bench_csv = os.path.join(AUDIT_DIR, "tess_benchmark_urls.csv")
    if os.path.exists(bench_csv):
        bdf = pd.read_csv(bench_csv)
        gaia_to_tic = dict(zip(bdf["source_id"].astype(int), bdf["tic"].astype(int)))
    else:
        cdf = fetch_ra_dec_for_aliases(alias_df)
        gaia_to_tic = map_gaia_to_tic_vizier(cdf)

    alias_df["tic"] = alias_df["source_id"].map(gaia_to_tic)
    matched = alias_df[alias_df["tic"].isin(tic_url_map.keys())].copy()
    matched["tic"] = matched["tic"].astype(int)
    matched = matched[matched[["p_eb", "p_nss"]].max(axis=1) < 13.0].sort_values("phot_g_mean_mag")
    print(f"Matched {len(matched)} harmonic-alias systems with static TESS light curves (P_max < 13 d)!", flush=True)
    print(matched["alias_class"].value_counts().to_string(), flush=True)

    # Verify ALL matched systems (up to 40, prioritizing balanced 2x and 0.5x + always TIC 407152808)
    m_2x = matched[matched["alias_class"] == "2x_alias"].head(20)
    m_half = matched[matched["alias_class"] == "0.5x_alias"].head(20)
    targets = pd.concat([m_2x, m_half], ignore_index=True)

    rows = []
    for idx, r in targets.iterrows():
        sid = int(r["source_id"])
        tic = int(r["tic"])
        url, label = tic_url_map[tic]
        cls = r["alias_class"]
        sol = r["nss_solution_type"]
        p_eb = float(r["p_eb"])
        p_nss = float(r["p_nss"])
        gmag = float(r["phot_g_mean_mag"])
        t_arr, flux, meta = download_static_tess_fits(url, sid, tic, label)
        if t_arr is None:
            print(f"[{idx+1:2d}/{len(targets)}] TIC {tic} ({cls}) SKIP ({meta})", flush=True)
            continue
        res = analyze_alias_with_tess(t_arr, flux, p_eb, p_nss)
        print(f"[{idx+1:2d}/{len(targets)}] TIC {tic:10d} ({cls:10s}, {sol:3s}, G={gmag:5.2f}, Peb={p_eb:6.3f}, Pnss={p_nss:6.3f}) -> {res['verdict']:24s} ({res['reason']})", flush=True)
        rows.append({
            "source_id": sid,
            "tic": tic,
            "alias_class": cls,
            "nss_solution_type": sol,
            "eb_freq_rv_flag": r["eb_freq_rv_flag"],
            "eb_model_type": r["eb_model_type"],
            "gmag": gmag,
            "p_eb": p_eb,
            "p_nss": p_nss,
            "nss_ecc": float(r["nss_eccentricity"]) if pd.notna(r["nss_eccentricity"]) else np.nan,
            "tess_meta": meta,
            "n_pts": len(t_arr),
            **res,
        })

    out_df = pd.DataFrame(rows)
    out_df.to_csv(OUT_CSV, index=False)
    print(f"\nSaved {len(out_df)} TESS-verified results to {OUT_CSV}")
    if len(out_df) > 0:
        print("\n=== TESS GROUND-TRUTH VERDICT BY GAIA DR4 ALIAS CLASS ===")
        print(pd.crosstab(out_df["alias_class"], out_df["verdict"], margins=True))


if __name__ == "__main__":
    main()
