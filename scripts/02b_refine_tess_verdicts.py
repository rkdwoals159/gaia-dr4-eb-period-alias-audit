"""
Refine TESS ground-truth verdicts for all 28 cached Gaia DR4 harmonic-alias systems
using LOCAL shoulder-baseline subtraction (immune to ellipsoidal modulation!)
and strict odd-even depth asymmetry + secondary-eclipse + eccentricity checks.
"""

import os
import numpy as np
import pandas as pd
from scipy import stats

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
AUDIT_DIR = os.path.join(BASE_DIR, "outputs")
IN_CSV = os.path.join(AUDIT_DIR, "tess_alias_verification_results.csv")
OUT_CSV = os.path.join(AUDIT_DIR, "tess_alias_verification_refined.csv")
CACHE_DIR = os.path.join(AUDIT_DIR, "tess_lc_cache")


def local_dip_depth(phase, flux, phi0, hw):
    """Measure dip depth relative to immediate flanking shoulders [2*hw, 4*hw]."""
    dphi = np.abs(((phase - phi0 + 0.5) % 1.0) - 0.5)
    in_dip = dphi < hw
    sh = (dphi > 2.2 * hw) & (dphi < 4.5 * hw)
    if np.sum(in_dip) < 5 or np.sum(sh) < 10:
        return np.nan, 0.0, 0
    base = float(np.median(flux[sh]))
    sh_mad = 1.4826 * np.median(np.abs(flux[sh] - base))
    if sh_mad <= 0:
        sh_mad = 1e-4
    depth = base - float(np.median(flux[in_dip]))
    snr = depth / (sh_mad / np.sqrt(np.sum(in_dip)))
    return depth, snr, int(np.sum(in_dip))


def refine_one(row):
    sid = int(row["source_id"])
    d = np.load(os.path.join(CACHE_DIR, f"gaia_{sid}.npz"), allow_pickle=True)
    t, f = d["time"], d["flux"]
    p_eb, p_nss = float(row["p_eb"]), float(row["p_nss"])
    p_s = float(row["p_s_fit"])
    t0_s = float(row["t0_s"])
    dur_s = float(row["dur_s_hr"]) / 24.0
    p_l = 2.0 * p_s

    # Phase at P_long and P_short
    phi_l = ((t - t0_s + 0.25 * p_l) % p_l) / p_l - 0.25
    phi_s = ((t - t0_s + 0.25 * p_s) % p_s) / p_s - 0.25
    hw_l = max(0.35 * dur_s / p_l, 0.005)
    hw_s = max(0.35 * dur_s / p_s, 0.008)

    # 1. Local-shoulder depths of Even (phi_l=0) and Odd (phi_l=0.5) at P_long
    d_even, snr_even, n_even = local_dip_depth(phi_l, f, 0.0, hw_l)
    d_odd, snr_odd, n_odd = local_dip_depth(phi_l, f, 0.5, hw_l)

    # Check Welch t-test on shoulder-normalized flux of even vs odd
    dphi_e = np.abs(((phi_l - 0.0 + 0.5) % 1.0) - 0.5)
    dphi_o = np.abs(((phi_l - 0.5 + 0.5) % 1.0) - 0.5)
    sh_e = (dphi_e > 2.2 * hw_l) & (dphi_e < 4.5 * hw_l)
    sh_o = (dphi_o > 2.2 * hw_l) & (dphi_o < 4.5 * hw_l)
    in_e = dphi_e < hw_l
    in_o = dphi_o < hw_l
    if np.sum(in_e) >= 5 and np.sum(in_o) >= 5 and np.sum(sh_e) >= 10 and np.sum(sh_o) >= 10:
        fe_norm = f[in_e] - np.median(f[sh_e])
        fo_norm = f[in_o] - np.median(f[sh_o])
        _, p_oe = stats.ttest_ind(fe_norm, fo_norm, equal_var=False)
        rel_oe = abs(d_even - d_odd) / max(abs(d_even), abs(d_odd), 1e-6)
    else:
        p_oe, rel_oe = 1.0, 0.0

    # 2. Local-shoulder search for a SHARP secondary eclipse in phi_s in [0.15, 0.85]
    best_sec_d, best_sec_snr, best_sec_phi = 0.0, 0.0, 0.5
    for phi_test in np.linspace(0.18, 0.82, 65):
        dd, ss, nn = local_dip_depth(phi_s, f, phi_test, hw_s)
        if np.isfinite(dd) and ss > best_sec_snr:
            best_sec_d, best_sec_snr, best_sec_phi = dd, ss, float(phi_test)

    # 3. Also check eccentric secondary at P_long in [0.12, 0.88] away from 0.5
    #    IMPORTANT:
    #    (a) Scale exclusion around phi_l=0.5 to 2.0 * eclipse duration so wide-eclipse wings
    #        (e.g. TIC 374029043) are NEVER misidentified as a displaced eccentric secondary!
    #    (b) Exclude phi_l near 0.25 and 0.75 if eclipses exist at BOTH 0.25 and 0.75
    #        (which is actually a secondary eclipse at phi_s = 0.50 of P_short).
    d_q1, snr_q1, _ = local_dip_depth(phi_l, f, 0.25, hw_l)
    d_q3, snr_q3, _ = local_dip_depth(phi_l, f, 0.75, hw_l)
    is_pshort_sec_at_quarters = (
        np.isfinite(d_q1) and np.isfinite(d_q3) and snr_q1 > 10 and snr_q3 > 10
        and abs(d_q1 - d_q3) / max(d_q1, d_q3, 1e-6) < 0.15
    )
    excl_half = max(0.035, 2.2 * dur_s / p_l)
    best_ecc_d, best_ecc_snr, best_ecc_phi = 0.0, 0.0, 0.5
    for phi_test in np.linspace(0.12, 0.88, 77):
        if abs(phi_test - 0.5) < excl_half:
            continue
        if is_pshort_sec_at_quarters and (abs(phi_test - 0.25) < excl_half or abs(phi_test - 0.75) < excl_half):
            continue
        dd, ss, nn = local_dip_depth(phi_l, f, phi_test, hw_l)
        if np.isfinite(dd) and ss > best_ecc_snr:
            best_ecc_d, best_ecc_snr, best_ecc_phi = dd, ss, float(phi_test)

    # 4. Decision logic (strictly shoulder-calibrated!)
    if (not np.isfinite(d_even)) or d_even < 0.002 or snr_even < 10:
        true_which = "WEAK_OR_NO_ECLIPSE"
        evidence = f"d_even={100*(d_even if np.isfinite(d_even) else 0):.2f}%,snr={snr_even:.1f}"
    elif (not np.isfinite(d_odd)) or (d_odd < 0.25 * d_even and d_even > 0.005):
        true_which = "P_long"
        evidence = f"missing_odd_eclipse(dE={100*d_even:.2f}%,dO={100*(d_odd if np.isfinite(d_odd) else 0):.2f}%)"
    elif best_ecc_snr > 12 and best_ecc_d > 0.005 and best_ecc_d > 0.2 * d_even:
        true_which = "P_long"
        evidence = f"eccentric_sec(phi={best_ecc_phi:.3f},d={100*best_ecc_d:.2f}%,snr={best_ecc_snr:.1f})"
    elif rel_oe > 0.05 and p_oe < 1e-6:
        true_which = "P_long"
        evidence = f"odd_even_asym(dE={100*d_even:.2f}%,dO={100*d_odd:.2f}%,diff={100*rel_oe:.1f}%,p={p_oe:.1e})"
    elif best_sec_snr > 10 and best_sec_d > 0.002 and rel_oe < 0.05:
        true_which = "P_short"
        evidence = f"sec_at_Pshort(phi={best_sec_phi:.3f},d={100*best_sec_d:.2f}%,snr={best_sec_snr:.1f})"
    else:
        true_which = "EQUAL_DEPTH_TWIN"
        evidence = f"twin(dE={100*d_even:.2f}%,dO={100*d_odd:.2f}%,diff={100*rel_oe:.1f}%,secS={100*best_sec_d:.2f}%)"

    if true_which in ("EQUAL_DEPTH_TWIN", "WEAK_OR_NO_ECLIPSE"):
        verdict = true_which
    elif (true_which == "P_short" and p_nss < p_eb) or (true_which == "P_long" and p_nss > p_eb):
        verdict = "NSS_SB_TRUE"
    else:
        verdict = "EB_PHOT_TRUE"

    return {
        "d_even_loc_pct": 100.0 * d_even if np.isfinite(d_even) else np.nan,
        "d_odd_loc_pct": 100.0 * d_odd if np.isfinite(d_odd) else np.nan,
        "rel_oe_loc_pct": 100.0 * rel_oe,
        "p_oe_loc": p_oe,
        "sec_pshort_phi": best_sec_phi,
        "sec_pshort_d_pct": 100.0 * best_sec_d,
        "sec_pshort_snr": best_sec_snr,
        "true_which_ref": true_which,
        "verdict_ref": verdict,
        "evidence_ref": evidence,
    }


def main():
    df = pd.read_csv(IN_CSV)
    alias_csv = os.path.join(AUDIT_DIR, "gaia_dr4_sb_eb_harmonic_aliases.csv")
    if os.path.exists(alias_csv):
        adf = pd.read_csv(alias_csv)
        extra_cols = [c for c in ("z_alias", "exact_3sigma", "exact_5sigma", "nss_significance") if c in adf.columns]
        if extra_cols:
            df = df.drop(columns=[c for c in extra_cols if c in df.columns], errors="ignore")
            df = df.merge(adf[["source_id"] + extra_cols], on="source_id", how="left")

    refs = [refine_one(r) for _, r in df.iterrows()]
    rdf = pd.concat([df.reset_index(drop=True), pd.DataFrame(refs)], axis=1)
    if "exact_5sigma" in rdf.columns:
        mask_nonharm = rdf["exact_5sigma"] == False
        rdf.loc[mask_nonharm, "verdict_ref"] = "NON_HARMONIC_LOW_SIG_SB1"
    rdf.to_csv(OUT_CSV, index=False)

    pd.set_option("display.max_columns", 20)
    pd.set_option("display.width", 200)
    cols = ["tic", "alias_class", "nss_solution_type", "eb_freq_rv_flag", "gmag", "p_eb", "p_nss",
            "d_even_loc_pct", "d_odd_loc_pct", "sec_pshort_d_pct", "verdict_ref", "evidence_ref"]
    print(rdf[cols].to_string(index=False))
    print("\n=== REFINED TESS GROUND-TRUTH VERDICT BY GAIA DR4 ALIAS CLASS ===")
    print(pd.crosstab(rdf["alias_class"], rdf["verdict_ref"], margins=True))
    print("\n=== BY NSS SOLUTION TYPE & ALIAS CLASS ===")
    print(pd.crosstab([rdf["alias_class"], rdf["nss_solution_type"]], rdf["verdict_ref"], margins=True))


if __name__ == "__main__":
    main()
