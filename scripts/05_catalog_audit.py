"""
Step 5: Reproducible Multi-Catalog Audit for TIC 407152808 (Gaia DR4 530875416833052800).
Live-queries (strict: non-200 or invalid responses raise RuntimeError; never silently record 0):
  1. ESA Gaia DR3 (VizieR I/355/gaiadr3 fallback + ESA Gaia TAP for EB/NSS tables)
  2. ESA Gaia DR4 (gaia_source incl. Teff, vari_eclipsing_binary, nss_two_body_orbit)
  3. Live AAVSO VSX VOTable cone query on vsx.aavso.org (60" + Algol positive control)
  4. NASA ExoFOP-TESS JSON API (TOI / CTOI check)
  5. Kostov et al. (2025) TESS Ten Thousand Catalog via VizieR J/ApJS/279/50 (TIC 8636 positive control)
  6. Prsa et al. (2022) TESS-EBs HLSP catalog (MAST s0001-s0026 CSV, 4,584 rows)
Saves outputs/catalog_audit_tic407152808.json.
"""

import io
import json
import os
import time
import numpy as np
import pandas as pd
import requests
from astropy.io import fits

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT_DIR = os.path.join(BASE_DIR, "outputs")
os.makedirs(OUT_DIR, exist_ok=True)

TIC_ID = 407152808
GAIA_ID = 530875416833052800
RA = 6.018705
DEC = 69.760080
GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
VIZIER_ASU = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
VSX_URL = "https://vsx.aavso.org/index.php"
PRSA2022_URL = "https://archive.stsci.edu/hlsps/tess-ebs/hlsp_tess-ebs_tess_lcf-ffi_s0001-s0026_tess_v1.0_cat.csv"


def gaia_query(adql: str, attempts: int = 8):
    last_err = None
    for i in range(attempts):
        try:
            r = requests.post(
                GAIA_TAP,
                data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql},
                timeout=30,
            )
            if r.status_code == 200 and not r.text.lstrip().startswith("<"):
                return pd.read_csv(io.StringIO(r.text))
            last_err = f"HTTP {r.status_code}: {r.text[:160].strip()}"
            print(f"    Gaia TAP retry {i+1}/{attempts} (HTTP {r.status_code})", flush=True)
            time.sleep(2 * (i + 1))
        except Exception as exc:
            last_err = repr(exc)
            print(f"    Gaia TAP retry {i+1}/{attempts} ({type(exc).__name__})", flush=True)
            time.sleep(2 * (i + 1))
    raise RuntimeError(f"Gaia TAP query failed after {attempts} attempts: {last_err}")


def vizier_query(params: dict) -> pd.DataFrame:
    r = requests.get(VIZIER_ASU, params=params, timeout=30)
    if r.status_code != 200:
        raise RuntimeError(f"VizieR query failed with HTTP {r.status_code}")
    data_lines = []
    header_seen = False
    for line in r.text.splitlines():
        if not line or line.startswith("#"):
            continue
        if not header_seen:
            data_lines.append(line)
            header_seen = True
            continue
        # Skip units and dashed separator lines right after header
        if len(data_lines) == 1 and set(line.replace("\t", "").strip()).issubset(set("degarcsmK d10-3h.")):
            continue
        if set(line.replace("\t", "").replace(" ", "")).issubset({"-"}):
            continue
        data_lines.append(line)
    if len(data_lines) <= 1:
        return pd.DataFrame()
    return pd.read_csv(io.StringIO("\n".join(data_lines)), sep="\t")


def vsx_cone_hits(ra: float, dec: float, size_arcsec: int = 60) -> int:
    r = requests.get(
        VSX_URL,
        params={
            "view": "query.votable",
            "coords": f"{ra:.6f} {dec:+.6f}",
            "size": str(size_arcsec),
            "unit": "3",
        },
        timeout=30,
    )
    if r.status_code != 200:
        raise RuntimeError(f"VSX query failed with HTTP {r.status_code}")
    if "<VOTABLE" not in r.text:
        raise RuntimeError("VSX response did not contain a valid VOTABLE payload")
    return r.text.count("<TR>")


def main():
    audit = {"tic": TIC_ID, "gaia_source_id": GAIA_ID, "ra": RA, "dec": DEC}

    # 1. Gaia DR3 (source & Teff via VizieR I/355/gaiadr3; EB/NSS via ESA Gaia TAP)
    print("[1/7] Querying Gaia DR3...", flush=True)
    dr3_v = vizier_query({
        "-source": "I/355/gaiadr3",
        "Source": str(GAIA_ID),
        "-out": "Source,Teff,VarFlag,NSS",
    })
    dr3_teff = None
    if len(dr3_v) and "Teff" in dr3_v.columns and pd.notna(dr3_v["Teff"].iloc[0]):
        val = str(dr3_v["Teff"].iloc[0]).strip()
        dr3_teff = float(val) if val else None
    dr3_eb = gaia_query(f"SELECT COUNT(*) AS n FROM gaiadr3.vari_eclipsing_binary WHERE source_id={GAIA_ID}")
    dr3_nss = gaia_query(f"SELECT COUNT(*) AS n FROM gaiadr3.nss_two_body_orbit WHERE source_id={GAIA_ID}")
    audit["gaia_dr3"] = {
        "phot_variable_flag": str(dr3_v["VarFlag"].iloc[0]).strip() if len(dr3_v) else "NOT_FOUND",
        "non_single_star": int(dr3_v["NSS"].iloc[0]) if len(dr3_v) else -1,
        "teff_gspphot_k": dr3_teff,
        "vari_eclipsing_binary_hits": int(dr3_eb.iloc[0, 0]),
        "nss_two_body_orbit_hits": int(dr3_nss.iloc[0, 0]),
    }

    # 2. Gaia DR4
    print("[2/7] Querying ESA Gaia DR4...", flush=True)
    dr4_gs = gaia_query(
        f"SELECT source_id, phot_variable_flag, teff FROM gaiadr4.gaia_source WHERE source_id={GAIA_ID}"
    )
    dr4_xp = gaia_query(
        f"SELECT source_id, teff_gspphot, teff_flame_model FROM gaiadr4.ap_xp WHERE source_id={GAIA_ID}"
    )
    dr4_rvs = gaia_query(
        f"SELECT source_id, teff_gspspec, teff_gspspec_calib FROM gaiadr4.ap_rvs WHERE source_id={GAIA_ID}"
    )
    dr4_hot = gaia_query(
        f"SELECT source_id, teff_esphs FROM gaiadr4.ap_hot WHERE source_id={GAIA_ID}"
    )
    dr4_eb = gaia_query(
        f"SELECT source_id, frequency, global_ranking, classification_score, frequency_rv_consistency_flag "
        f"FROM gaiadr4.vari_eclipsing_binary WHERE source_id={GAIA_ID}"
    )
    dr4_nss = gaia_query(
        f"SELECT source_id, solution_type, period, period_error, semi_amplitude_primary, "
        f"semi_amplitude_primary_error, eccentricity, eccentricity_error "
        f"FROM gaiadr4.nss_two_body_orbit WHERE source_id={GAIA_ID}"
    )

    def _opt_float(df, col):
        if len(df) and col in df.columns and pd.notna(df[col].iloc[0]):
            return float(df[col].iloc[0])
        return None

    audit["gaia_dr4"] = {
        "phot_variable_flag": str(dr4_gs["phot_variable_flag"].iloc[0]) if len(dr4_gs) else "NOT_FOUND",
        "teff_gaia_source_k": _opt_float(dr4_gs, "teff"),
        "teff_gspphot_k": _opt_float(dr4_xp, "teff_gspphot"),
        "teff_flame_model_k": _opt_float(dr4_xp, "teff_flame_model"),
        "teff_esphs_k": _opt_float(dr4_hot, "teff_esphs"),
        "teff_gspspec_k": _opt_float(dr4_rvs, "teff_gspspec"),
        "teff_gspspec_calib_k": _opt_float(dr4_rvs, "teff_gspspec_calib"),
        "vari_eb_period_d": round(1.0 / float(dr4_eb["frequency"].iloc[0]), 6) if len(dr4_eb) else None,
        "vari_eb_freq_rv_flag": int(dr4_eb["frequency_rv_consistency_flag"].iloc[0]) if len(dr4_eb) else None,
        "nss_solution_type": str(dr4_nss["solution_type"].iloc[0]) if len(dr4_nss) else None,
        "nss_period_d": float(dr4_nss["period"].iloc[0]) if len(dr4_nss) else None,
        "nss_period_err_d": float(dr4_nss["period_error"].iloc[0]) if len(dr4_nss) else None,
        "nss_k1_kms": float(dr4_nss["semi_amplitude_primary"].iloc[0]) if len(dr4_nss) else None,
        "nss_ecc": float(dr4_nss["eccentricity"].iloc[0]) if len(dr4_nss) else None,
    }

    # 3. Live AAVSO VSX (vsx.aavso.org VOTable, 60 arcsec cone + Algol positive control)
    print("[3/7] Querying live AAVSO VSX (with Algol positive control)...", flush=True)
    ctrl_vsx = vsx_cone_hits(47.042219, 40.955647, 60)
    if ctrl_vsx < 1:
        raise RuntimeError(f"VSX positive control (Algol) returned {ctrl_vsx} hits; aborting audit.")
    vsx_hits = vsx_cone_hits(RA, DEC, 60)
    audit["aavso_vsx"] = {
        "endpoint": VSX_URL,
        "radius_arcsec": 60,
        "hits": vsx_hits,
        "positive_control_algol_hits": ctrl_vsx,
    }

    # 4. NASA ExoFOP-TESS (TOI / CTOI)
    print("[4/7] Querying NASA ExoFOP-TESS JSON API...", flush=True)
    r_exo = requests.get(f"https://exofop.ipac.caltech.edu/tess/target.php?id={TIC_ID}&json", timeout=30)
    if r_exo.status_code != 200:
        raise RuntimeError(f"ExoFOP-TESS query failed with HTTP {r_exo.status_code}")
    j_exo = r_exo.json()
    audit["exofop_tess"] = {
        "toi_hits": len(j_exo.get("tois", []) or []),
        "ctoi_hits": len(j_exo.get("ctois", []) or []),
    }

    # 5. Kostov et al. (2025) TESS Ten Thousand Catalog (VizieR J/ApJS/279/50)
    print("[5/7] Checking Kostov et al. (2025) J/ApJS/279/50 via VizieR (TIC + 120\" cone)...", flush=True)
    k_ctrl = vizier_query({"-source": "J/ApJS/279/50/table3", "TIC": "8636"})
    if len(k_ctrl) < 1:
        raise RuntimeError("Kostov+2025 VizieR positive control (TIC 8636) returned 0 hits.")
    k_t3 = vizier_query({"-source": "J/ApJS/279/50/table3", "TIC": str(TIC_ID)})
    k_t4 = vizier_query({"-source": "J/ApJS/279/50/table4", "TIC": str(TIC_ID)})
    k_t2 = vizier_query({"-source": "J/ApJS/279/50/table2", "TIC": str(TIC_ID)})
    cone_params = {"-c": f"{RA:.6f} {DEC:+.6f}", "-c.rs": "120", "-out": "TIC,_r,Tmag"}
    k_t3_cone = vizier_query({"-source": "J/ApJS/279/50/table3", **cone_params})
    k_t4_cone = vizier_query({"-source": "J/ApJS/279/50/table4", **cone_params})
    k_t2_cone = vizier_query({"-source": "J/ApJS/279/50/table2", **cone_params})

    def _cone_rows(df):
        rows = []
        if len(df):
            for _, row in df.iterrows():
                entry = {"tic": int(row["TIC"])}
                if "_r" in df.columns and pd.notna(row["_r"]):
                    entry["sep_arcsec"] = round(float(row["_r"]), 2)
                if "Tmag" in df.columns and pd.notna(row["Tmag"]):
                    entry["tmag"] = float(row["Tmag"])
                rows.append(entry)
        return rows

    audit["kostov2025_ten_thousand"] = {
        "vizier_id": "J/ApJS/279/50",
        "table3_new_eb_hits": len(k_t3),
        "table4_known_eb_hits": len(k_t4),
        "table2_unvetted_hits": len(k_t2),
        "cone_radius_arcsec": 120,
        "table3_cone_neighbors": _cone_rows(k_t3_cone),
        "table4_cone_neighbors": _cone_rows(k_t4_cone),
        "table2_cone_neighbors": _cone_rows(k_t2_cone),
        "positive_control_tic8636_hits": len(k_ctrl),
    }

    # 6. Prsa et al. (2022) TESS-EBs HLSP catalog (S1-S26, 2-min cadence, 4,584 rows)
    print("[6/7] Checking Prsa et al. (2022) TESS-EBs HLSP catalog...", flush=True)
    r_p = requests.get(PRSA2022_URL, timeout=45)
    r_p.raise_for_status()
    pdf = pd.read_csv(io.StringIO(r_p.text), usecols=["tess_id"])
    audit["prsa2022_tess_ebs"] = {
        "catalog_rows": len(pdf),
        "hits": int((pdf["tess_id"] == TIC_ID).sum()),
    }

    # 7. Verify Kostov+2025 Table 2 neighbor TIC 407152799 (60.0" away) QLP blend on TIC 407152808 ephemeris
    print("[7/7] Verifying Kostov+2025 table2 neighbor TIC 407152799 QLP light curve on target ephemeris...", flush=True)
    p_ref = 3.8419607
    t0_ref = 1791.594025
    qlp_times, qlp_fluxes, qlp_secs = [], [], []
    for sec in (52, 58, 78, 85, 86):
        qlp_url = (
            f"https://archive.stsci.edu/hlsps/qlp/s{sec:04d}/"
            f"0000/0004/0715/2799/"
            f"hlsp_qlp_tess_ffi_s{sec:04d}-0000000407152799_tess_v01_llc.fits"
        )
        rq = requests.get(qlp_url, timeout=30)
        if rq.status_code != 200:
            continue
        with fits.open(io.BytesIO(rq.content)) as hdul:
            dat = hdul[1].data
            cols = set(dat.names)
            t = np.asarray(dat["TIME"], dtype=float)
            fcol = "KSPSAP_FLUX" if "KSPSAP_FLUX" in cols else "SAP_FLUX"
            f = np.asarray(dat[fcol], dtype=float)
            q = np.asarray(dat["QUALITY"], dtype=int) if "QUALITY" in cols else np.zeros(len(t), dtype=int)
        m = np.isfinite(t) & np.isfinite(f) & (q == 0)
        if np.sum(m) > 50:
            t_s, f_s = t[m], f[m]
            f_s = f_s / np.median(f_s)
            qlp_times.append(t_s)
            qlp_fluxes.append(f_s)
            qlp_secs.append(sec)

    if not qlp_times:
        raise RuntimeError("Failed to download any QLP light curve for neighbor TIC 407152799")

    qt = np.concatenate(qlp_times)
    qf = np.concatenate(qlp_fluxes)
    qphi = ((qt - t0_ref + 0.25 * p_ref) % p_ref) / p_ref - 0.25  # [-0.25, 0.75)

    ooe_q = (np.abs(qphi) > 0.06) & (np.abs(qphi - 0.5) > 0.06)
    base_q = float(np.median(qf[ooe_q]))
    mad_q = float(1.4826 * np.median(np.abs(qf[ooe_q] - base_q)))

    def _phase_drop(phi_c, hw=0.015):
        dphi = np.abs(((qphi - phi_c + 0.5) % 1.0) - 0.5)
        m_in = dphi < hw
        n_in = int(np.sum(m_in))
        if n_in < 3:
            return None, None, n_in
        drop_pct = float((base_q - np.median(qf[m_in])) / base_q * 100.0)
        snr = float((base_q - np.median(qf[m_in])) / (mad_q / np.sqrt(n_in)))
        return round(drop_pct, 2), round(snr, 1), n_in

    prim_drop, prim_snr, prim_n = _phase_drop(0.0, hw=0.015)
    sec_drop, sec_snr, sec_n = _phase_drop(0.5, hw=0.015)
    ctrl_drops = {}
    for cp in (0.20, 0.35, 0.65, 0.80):
        cd, cs, _ = _phase_drop(cp, hw=0.015)
        ctrl_drops[f"phi_{cp:.2f}_drop_pct"] = cd

    audit["kostov2025_neighbor_tic407152799_qlp_blend"] = {
        "neighbor_tic": 407152799,
        "sep_arcsec": 59.95,
        "qlp_sectors": qlp_secs,
        "n_points": int(len(qt)),
        "target_ephem_P_d": p_ref,
        "target_ephem_T0_btjd": t0_ref,
        "primary_phase0_drop_pct": prim_drop,
        "primary_phase0_snr": prim_snr,
        "primary_phase0_n_pts": prim_n,
        "secondary_phase05_drop_pct": sec_drop,
        "secondary_phase05_snr": sec_snr,
        "control_phases": ctrl_drops,
        "confirmed_same_blended_signal": bool(prim_drop is not None and prim_drop > 20.0 and prim_snr > 20.0),
    }

    out_path = os.path.join(OUT_DIR, "catalog_audit_tic407152808.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(audit, f, indent=2)
    print("\n=== CATALOG AUDIT SUMMARY ===")
    print(json.dumps(audit, indent=2))
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
