"""
Step 1: Download the complete Gaia DR4 (released 2026-12-02) overlap between
gaiadr4.vari_eclipsing_binary and spectroscopic (SB1/SB2) orbits in
gaiadr4.nss_two_body_orbit (N = 7,896), plus source photometry from
gaiadr4.gaia_source, and perform statistical diagnosis of 2x and 0.5x
period-alias contradictions.
"""

import io
import json
import os
import time
import numpy as np
import pandas as pd
import requests

TAP_ENDPOINTS = [
    "https://gea.esac.esa.int/tap-server/tap/sync",
]

OUT_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "outputs")
os.makedirs(OUT_DIR, exist_ok=True)


def query_tap_chunk(adql: str, label: str = "") -> pd.DataFrame:
    for i in range(6):
        try:
            r = requests.post(
                TAP_ENDPOINTS[0],
                data={
                    "REQUEST": "doQuery",
                    "LANG": "ADQL",
                    "FORMAT": "csv",
                    "MAXREC": "5000",
                    "QUERY": adql,
                },
                timeout=90,
            )
            if r.status_code == 200 and not r.text.lstrip().startswith("<"):
                df = pd.read_csv(io.StringIO(r.text))
                if len(df) >= 5000:
                    raise RuntimeError(f"Chunk {label} hit MAXREC=5000 truncation limit! Split source_id range.")
                print(f"  [{label}] OK: {len(df)} rows", flush=True)
                return df
            if r.status_code in (503, 429, 502, 504, 408, 500):
                wait = 4 * (i + 1)
                print(f"  [{label}] HTTP {r.status_code}, retrying in {wait}s...", flush=True)
                time.sleep(wait)
                continue
            raise RuntimeError(f"TAP error {r.status_code}: {r.text[:400]}")
        except requests.RequestException as e:
            wait = 4 * (i + 1)
            print(f"  [{label}] net err ({e}), retrying in {wait}s...", flush=True)
            time.sleep(wait)
    raise RuntimeError(f"TAP failed for {label} after 6 retries")


def main():
    csv_path = os.path.join(OUT_DIR, "gaia_dr4_sb_eb_overlap_full.csv")
    if os.path.exists(csv_path):
        print(f"Loading cached {csv_path}...", flush=True)
        df = pd.read_csv(csv_path)
    else:
        print("Querying ESA Gaia DR4 TAP in 10 indexed source_id chunks...", flush=True)
        edges = [0, 700000000000000000, 1400000000000000000, 2100000000000000000,
                 2800000000000000000, 3500000000000000000, 4200000000000000000,
                 4900000000000000000, 5600000000000000000, 6300000000000000000,
                 7000000000000000000]
        chunks = []
        for idx in range(len(edges) - 1):
            lo, hi = edges[idx], edges[idx + 1]
            adql = f"""
            SELECT
              eb.source_id,
              nss.ra, nss.dec, eb.g_median AS phot_g_mean_mag,
              nss.parallax, nss.parallax_error,
              eb.frequency AS eb_frequency,
              eb.frequency_error AS eb_frequency_error,
              eb.global_ranking AS eb_global_ranking,
              eb.model_type AS eb_model_type,
              eb.reference_time AS eb_ref_time,
              eb.geom_model_gaussian1_depth AS eb_depth1,
              eb.geom_model_gaussian2_depth AS eb_depth2,
              eb.geom_model_gaussian1_sigma AS eb_sigma1,
              eb.geom_model_gaussian2_sigma AS eb_sigma2,
              eb.geom_model_gaussian1_phase AS eb_phase1,
              eb.geom_model_gaussian2_phase AS eb_phase2,
              eb.geom_model_cosine_half_period_amplitude AS eb_ellip_amp,
              eb.derived_primary_ecl_depth AS eb_prim_depth,
              eb.derived_secondary_ecl_depth AS eb_sec_depth,
              eb.derived_primary_ecl_duration AS eb_prim_dur,
              eb.derived_secondary_ecl_duration AS eb_sec_dur,
              eb.g_num_obs AS eb_g_num_obs,
              eb.classification_score AS eb_class_score,
              eb.frequency_rv_consistency_flag AS eb_freq_rv_flag,
              nss.solution_type AS nss_solution_type,
              nss.period AS nss_period,
              nss.period_error AS nss_period_error,
              nss.t_periastron AS nss_t_periastron,
              nss.eccentricity AS nss_eccentricity,
              nss.eccentricity_error AS nss_eccentricity_error,
              nss.semi_amplitude_primary AS nss_k1,
              nss.semi_amplitude_primary_error AS nss_k1_error,
              nss.semi_amplitude_secondary AS nss_k2,
              nss.center_of_mass_velocity AS nss_v0,
              nss.mass_function AS nss_mass_func,
              nss.significance AS nss_significance,
              nss.gof AS nss_gof,
              nss.conf_spectro_period AS nss_conf_spectro_period,
              nss.rv_n_obs_primary AS nss_rv_n_obs,
              nss.rv_n_good_obs_primary AS nss_rv_n_good_obs
            FROM gaiadr4.vari_eclipsing_binary AS eb
            JOIN gaiadr4.nss_two_body_orbit AS nss
              ON eb.source_id = nss.source_id
            WHERE eb.source_id >= {lo} AND eb.source_id < {hi}
              AND nss.source_id >= {lo} AND nss.source_id < {hi}
              AND eb.frequency > 0 AND nss.period > 0
              AND nss.solution_type LIKE 'SB%'
            """
            chunks.append(query_tap_chunk(adql, label=f"chunk {idx+1}/10"))
            time.sleep(0.5)
        df = pd.concat(chunks, ignore_index=True).drop_duplicates(subset=["source_id", "nss_solution_type"])
        df.to_csv(csv_path, index=False)
        print(f"Saved {len(df)} rows to {csv_path}", flush=True)

    # Classify period ratios (loose 2-4% window + formal period-error z-score!)
    df["p_eb"] = 1.0 / df["eb_frequency"]
    df["p_nss"] = df["nss_period"]
    df["ratio"] = df["p_eb"] / df["p_nss"]
    rel_f = df["eb_frequency_error"] / df["eb_frequency"]
    rel_p = df["nss_period_error"] / df["nss_period"]
    df["ratio_err"] = df["ratio"] * np.sqrt(rel_f**2 + rel_p**2)
    df["z_05"] = np.abs(df["ratio"] - 0.5) / df["ratio_err"]
    df["z_20"] = np.abs(df["ratio"] - 2.0) / df["ratio_err"]

    def classify(r):
        if abs(r - 1.0) < 0.02:
            return "1x_match"
        if abs(r - 2.0) < 0.04:
            return "2x_alias"
        if abs(r - 0.5) < 0.02:
            return "0.5x_alias"
        if abs(r - 3.0) < 0.06:
            return "3x_alias"
        if abs(r - 1.0 / 3.0) < 0.02:
            return "0.33x_alias"
        return "other_mismatch"

    df["alias_class"] = df["ratio"].apply(classify)
    df["z_alias"] = np.where(df["alias_class"] == "0.5x_alias", df["z_05"],
                             np.where(df["alias_class"] == "2x_alias", df["z_20"], np.nan))
    df["exact_3sigma"] = df["z_alias"] < 3.0
    df["exact_5sigma"] = df["z_alias"] < 5.0
    df.to_csv(csv_path, index=False)

    print("\n=== SUMMARY BY ALIAS CLASS ===")
    vc = df["alias_class"].value_counts()
    for k, v in vc.items():
        print(f"  {k:16s}: {v:5d} ({100.0 * v / len(df):5.2f}%)")

    print("\n=== BY NSS SOLUTION TYPE ===")
    print(pd.crosstab(df["nss_solution_type"], df["alias_class"], margins=True))

    print("\n=== BY EB MODEL TYPE (top 8) ===")
    top_models = df["eb_model_type"].value_counts().head(8).index
    print(pd.crosstab(df.loc[df["eb_model_type"].isin(top_models), "eb_model_type"],
                      df.loc[df["eb_model_type"].isin(top_models), "alias_class"], margins=True))

    print("\n=== BY EB FREQUENCY_RV_CONSISTENCY_FLAG ===")
    print(pd.crosstab(df["eb_freq_rv_flag"].fillna("NULL"), df["alias_class"], margins=True))

    print("\n=== MEDIAN DIAGNOSTICS BY ALIAS CLASS ===")
    df["has_sec"] = df["eb_sec_depth"].notna() & (df["eb_sec_depth"] > 0)
    df["depth_ratio"] = np.where(
        df["eb_prim_depth"] > 0, df["eb_sec_depth"] / df["eb_prim_depth"], np.nan
    )
    grp = df.groupby("alias_class").agg(
        n=("source_id", "count"),
        med_gmag=("phot_g_mean_mag", "median"),
        med_p_eb=("p_eb", "median"),
        med_p_nss=("p_nss", "median"),
        med_ecc=("nss_eccentricity", "median"),
        med_rank=("eb_global_ranking", "median"),
        frac_has_sec=("has_sec", "mean"),
        med_depth_ratio=("depth_ratio", "median"),
        med_rv_n=("nss_rv_n_obs", "median"),
        med_sig=("nss_significance", "median"),
    )
    print(grp.to_string())

    # Save alias-only subset (2x and 0.5x)
    alias_df = df[df["alias_class"].isin(["2x_alias", "0.5x_alias"])].copy()
    alias_path = os.path.join(OUT_DIR, "gaia_dr4_sb_eb_harmonic_aliases.csv")
    alias_df.to_csv(alias_path, index=False)
    print(f"\nSaved {len(alias_df)} harmonic-alias systems to {alias_path}")

    # Check TIC 407152808 presence
    t407 = df[df["source_id"] == 530875416833052800]
    if len(t407) > 0:
        print("\n=== TIC 407152808 (530875416833052800) in full table ===")
        print(t407[["source_id", "phot_g_mean_mag", "p_eb", "p_nss", "ratio", "alias_class",
                     "nss_solution_type", "nss_eccentricity", "eb_model_type", "eb_global_ranking"]].to_string(index=False))

    # Save summary JSON
    summary = {
        "total_sb_eb_overlap": int(len(df)),
        "counts": {k: int(v) for k, v in vc.items()},
        "fractions_pct": {k: round(100.0 * v / len(df), 3) for k, v in vc.items()},
    }
    with open(os.path.join(OUT_DIR, "dr4_alias_summary.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)


if __name__ == "__main__":
    main()
