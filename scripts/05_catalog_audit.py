"""
Step 5: Reproducible Multi-Catalog Audit for TIC 407152808 (Gaia DR4 530875416833052800).
Live-queries:
  1. ESA Gaia DR3 (gaia_source, vari_eclipsing_binary, nss_two_body_orbit)
  2. ESA Gaia DR4 (gaia_source, vari_eclipsing_binary, nss_two_body_orbit, nss_masses)
  3. Live AAVSO VSX VOTable cone query (radius 60")
  4. NASA ExoFOP-TESS JSON API (TOI / CTOI check)
  5. Kostov et al. (2025) TESS-EBs HLSP catalog (MAST static CSV)
Saves outputs/catalog_audit_tic407152808.json.
"""

import io
import json
import os
import time
import xml.etree.ElementTree as ET
import pandas as pd
import requests

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT_DIR = os.path.join(BASE_DIR, "outputs")
os.makedirs(OUT_DIR, exist_ok=True)

TIC_ID = 407152808
GAIA_ID = 530875416833052800
RA = 6.018705
DEC = 69.760080
GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"


def gaia_query(adql: str):
    for i in range(6):
        try:
            r = requests.post(
                GAIA_TAP,
                data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql},
                timeout=40,
            )
            if r.status_code == 200 and not r.text.lstrip().startswith("<"):
                return pd.read_csv(io.StringIO(r.text))
            time.sleep(3 * (i + 1))
        except Exception:
            time.sleep(3 * (i + 1))
    return None


def main():
    audit = {"tic": TIC_ID, "gaia_source_id": GAIA_ID, "ra": RA, "dec": DEC}

    # 1. Gaia DR3
    print("[1/5] Querying ESA Gaia DR3...", flush=True)
    dr3_gs = gaia_query(f"SELECT source_id, phot_variable_flag, non_single_star FROM gaiadr3.gaia_source WHERE source_id={GAIA_ID}")
    dr3_eb = gaia_query(f"SELECT COUNT(*) AS n FROM gaiadr3.vari_eclipsing_binary WHERE source_id={GAIA_ID}")
    dr3_nss = gaia_query(f"SELECT COUNT(*) AS n FROM gaiadr3.nss_two_body_orbit WHERE source_id={GAIA_ID}")
    audit["gaia_dr3"] = {
        "phot_variable_flag": str(dr3_gs["phot_variable_flag"].iloc[0]) if dr3_gs is not None and len(dr3_gs) else "ERR",
        "non_single_star": int(dr3_gs["non_single_star"].iloc[0]) if dr3_gs is not None and len(dr3_gs) else -1,
        "vari_eclipsing_binary_hits": int(dr3_eb.iloc[0, 0]) if dr3_eb is not None else -1,
        "nss_two_body_orbit_hits": int(dr3_nss.iloc[0, 0]) if dr3_nss is not None else -1,
    }

    # 2. Gaia DR4
    print("[2/5] Querying ESA Gaia DR4...", flush=True)
    dr4_gs = gaia_query(f"SELECT source_id, phot_variable_flag FROM gaiadr4.gaia_source WHERE source_id={GAIA_ID}")
    dr4_eb = gaia_query(f"SELECT source_id, frequency, global_ranking, classification_score, frequency_rv_consistency_flag FROM gaiadr4.vari_eclipsing_binary WHERE source_id={GAIA_ID}")
    dr4_nss = gaia_query(f"SELECT source_id, solution_type, period, period_error, semi_amplitude_primary, semi_amplitude_primary_error, eccentricity, eccentricity_error FROM gaiadr4.nss_two_body_orbit WHERE source_id={GAIA_ID}")
    audit["gaia_dr4"] = {
        "phot_variable_flag": str(dr4_gs["phot_variable_flag"].iloc[0]) if dr4_gs is not None and len(dr4_gs) else "ERR",
        "vari_eb_period_d": round(1.0 / float(dr4_eb["frequency"].iloc[0]), 6) if dr4_eb is not None and len(dr4_eb) else None,
        "vari_eb_freq_rv_flag": int(dr4_eb["frequency_rv_consistency_flag"].iloc[0]) if dr4_eb is not None and len(dr4_eb) else None,
        "nss_solution_type": str(dr4_nss["solution_type"].iloc[0]) if dr4_nss is not None and len(dr4_nss) else None,
        "nss_period_d": float(dr4_nss["period"].iloc[0]) if dr4_nss is not None and len(dr4_nss) else None,
        "nss_period_err_d": float(dr4_nss["period_error"].iloc[0]) if dr4_nss is not None and len(dr4_nss) else None,
        "nss_k1_kms": float(dr4_nss["semi_amplitude_primary"].iloc[0]) if dr4_nss is not None and len(dr4_nss) else None,
        "nss_ecc": float(dr4_nss["eccentricity"].iloc[0]) if dr4_nss is not None and len(dr4_nss) else None,
    }

    # 3. Live AAVSO VSX (60 arcsec cone)
    print("[3/5] Querying live AAVSO VSX (60 arcsec cone)...", flush=True)
    r_vsx = requests.get(
        "https://www.aavso.org/vsx/index.php",
        params={"view": "query.votable", "coords": f"{RA:.6f} {DEC:+.6f}", "size": "60", "unit": "3"},
        timeout=30,
    )
    vsx_hits = 0
    if r_vsx.status_code == 200 and "<TR>" in r_vsx.text:
        vsx_hits = r_vsx.text.count("<TR>")
    audit["aavso_vsx_60arcsec_hits"] = vsx_hits

    # 4. NASA ExoFOP-TESS (TOI / CTOI)
    print("[4/5] Querying NASA ExoFOP-TESS JSON API...", flush=True)
    r_exo = requests.get(f"https://exofop.ipac.caltech.edu/tess/target.php?id={TIC_ID}&json", timeout=30)
    j_exo = r_exo.json() if r_exo.status_code == 200 else {}
    audit["exofop_tess"] = {
        "toi_hits": len(j_exo.get("tois", []) or []),
        "ctoi_hits": len(j_exo.get("ctois", []) or []),
    }

    # 5. Kostov et al. (2025) TESS-EBs HLSP static catalog
    print("[5/5] Checking Kostov et al. (2025) TESS-EBs HLSP catalog...", flush=True)
    kostov_url = "https://archive.stsci.edu/hlsps/tess-ebs/hlsp_tess-ebs_tess_lcf-ffi_s0001-s0026_tess_v1.0_cat.csv"
    r_k = requests.get(kostov_url, timeout=45)
    r_k.raise_for_status()
    kdf = pd.read_csv(io.StringIO(r_k.text), usecols=["tess_id"])
    audit["kostov2025_tess_ebs_hits"] = int((kdf["tess_id"] == TIC_ID).sum())

    out_path = os.path.join(OUT_DIR, "catalog_audit_tic407152808.json")
    with open(out_path, "w", encoding="utf-8") as f:
        json.dump(audit, f, indent=2)
    print("\n=== CATALOG AUDIT SUMMARY ===")
    print(json.dumps(audit, indent=2))
    print(f"Saved {out_path}")


if __name__ == "__main__":
    main()
