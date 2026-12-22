"""
Step 4: Generate 3 publication-grade (300 DPI) figures for the Gaia DR4
All-Sky Period-Alias Audit + NASA TESS Verification + TIC 407152808 Deep-Dive.
"""

import json
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

BASE_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
AUDIT_DIR = os.path.join(BASE_DIR, "outputs")
FIG_DIR = os.path.join(AUDIT_DIR, "figures")
os.makedirs(FIG_DIR, exist_ok=True)

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 8.0,
    "figure.dpi": 150,
    "savefig.dpi": 300,
    "axes.spines.top": False,
    "axes.spines.right": False,
})


def make_fig1():
    df = pd.read_csv(os.path.join(AUDIT_DIR, "gaia_dr4_sb_eb_overlap_full.csv"))
    ref = pd.read_csv(os.path.join(AUDIT_DIR, "tess_alias_verification_refined.csv"))

    fig = plt.figure(figsize=(13.5, 10.2))
    gs = GridSpec(2, 2, figure=fig, hspace=0.32, wspace=0.25)

    # --- Panel A: P_EB vs P_NSS log-log scatter ---
    axA = fig.add_subplot(gs[0, 0])
    colors = {
        "1x_match": ("#2b6cb0", 0.25, 6, "1× Match (N=4,888; 61.9%)"),
        "other_mismatch": ("#a0aec0", 0.22, 5, "Other / Non-harmonic (N=2,250; 28.5%)"),
        "0.5x_alias": ("#00a896", 0.80, 14, "0.5× Alias: P_EB ≈ 0.5 P_SB (N=428; 5.4%)"),
        "2x_alias": ("#e53e3e", 0.85, 16, "2× Alias: P_EB ≈ 2 P_SB (N=330; 4.2%)"),
    }
    for cls in ["other_mismatch", "1x_match", "0.5x_alias", "2x_alias"]:
        if cls == "other_mismatch":
            sub = df[df["alias_class"].isin(["other_mismatch", "3x_alias", "0.33x_alias"])]
        else:
            sub = df[df["alias_class"] == cls]
        c, a, s, lbl = colors[cls]
        axA.scatter(sub["p_nss"], sub["p_eb"], c=c, alpha=a, s=s, edgecolors="none", label=lbl, rasterized=True)

    # Star TIC 407152808
    axA.scatter([3.841995], [7.68397], marker="*", s=180, c="#ffd700", edgecolors="#1a202c", linewidths=0.9, zorder=10,
                label="TIC 407152808 (flagship 2× case)")

    xs = np.logspace(-0.8, 3.0, 200)
    axA.plot(xs, xs, "k--", lw=0.8, alpha=0.5)
    axA.plot(xs, 2 * xs, color="#e53e3e", ls=":", lw=1.0, alpha=0.7)
    axA.plot(xs, 0.5 * xs, color="#00a896", ls=":", lw=1.0, alpha=0.7)
    axA.set_xscale("log")
    axA.set_yscale("log")
    axA.set_xlim(0.2, 500)
    axA.set_ylim(0.2, 500)
    axA.set_xlabel(r"Gaia DR4 Spectroscopic Period $P_{\mathrm{SB}}$ (days) [$\mathtt{nss\_two\_body\_orbit}$]")
    axA.set_ylabel(r"Gaia DR4 Photometric Period $P_{\mathrm{EB}}$ (days) [$\mathtt{vari\_eclipsing\_binary}$]")
    axA.set_title("A. All-Sky Gaia DR4 SB1/SB2 × EB Period Comparison (N = 7,896)")
    axA.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=7.5)

    # --- Panel B: log2(P_EB / P_NSS) histogram + SB1 vs SB2 inset ---
    axB = fig.add_subplot(gs[0, 1])
    log2r = np.log2(df["p_eb"] / df["p_nss"])
    bins = np.linspace(-2.5, 2.5, 101)
    axB.hist(log2r, bins=bins, color="#4a5568", alpha=0.85, edgecolor="none")
    axB.axvline(0.0, color="#2b6cb0", ls="--", lw=1.1, alpha=0.8)
    axB.axvline(1.0, color="#e53e3e", ls="--", lw=1.2)
    axB.axvline(-1.0, color="#00a896", ls="--", lw=1.2)
    axB.set_yscale("log")
    axB.set_xlim(-2.5, 2.5)
    axB.set_ylim(1, 10000)
    axB.annotate("0.5× Alias\nN = 428 (5.4%)", xy=(-1.0, 460), xytext=(-2.35, 1400),
                 arrowprops=dict(arrowstyle="->", color="#00a896", lw=1.2),
                 color="#007f72", fontweight="bold", fontsize=8.3)
    axB.annotate("2× Alias\nN = 330 (4.2%)", xy=(1.0, 260), xytext=(1.35, 110),
                 arrowprops=dict(arrowstyle="->", color="#e53e3e", lw=1.2),
                 color="#c53030", fontweight="bold", fontsize=8.3)
    axB.set_xlabel(r"$\log_2(P_{\mathrm{EB}} / P_{\mathrm{SB}})$")
    axB.set_ylabel("Number of Gaia DR4 Systems (log scale)")
    axB.set_title("B. Period-Ratio Distribution & SB1 vs SB2 Alias Rate")

    # Inset bar chart: SB1 vs SB2 0.5x & 2x rates
    ins = axB.inset_axes([0.58, 0.56, 0.39, 0.39])
    sb1_n = len(df[df["nss_solution_type"] == "SB1"])
    sb2_n = len(df[df["nss_solution_type"] == "SB2"])
    r_sb1_half = 100.0 * len(df[(df["nss_solution_type"] == "SB1") & (df["alias_class"] == "0.5x_alias")]) / sb1_n
    r_sb2_half = 100.0 * len(df[(df["nss_solution_type"] == "SB2") & (df["alias_class"] == "0.5x_alias")]) / sb2_n
    r_sb1_2x = 100.0 * len(df[(df["nss_solution_type"] == "SB1") & (df["alias_class"] == "2x_alias")]) / sb1_n
    r_sb2_2x = 100.0 * len(df[(df["nss_solution_type"] == "SB2") & (df["alias_class"] == "2x_alias")]) / sb2_n
    x_pos = np.arange(2)
    w = 0.35
    ins.bar(x_pos - w / 2, [r_sb1_half, r_sb2_half], w, color="#00a896", label="0.5×")
    ins.bar(x_pos + w / 2, [r_sb1_2x, r_sb2_2x], w, color="#e53e3e", label="2×")
    ins.set_xticks(x_pos)
    ins.set_xticklabels(["SB1\n(7,161)", "SB2\n(693)"], fontsize=7.5)
    ins.set_ylabel("Alias Rate (%)", fontsize=7.5)
    ins.set_ylim(0, 19)
    ins.text(1 - w / 2, r_sb2_half + 0.6, f"{r_sb2_half:.1f}%", ha="center", fontsize=7.5, fontweight="bold", color="#007f72")
    ins.text(0 - w / 2, r_sb1_half + 0.6, f"{r_sb1_half:.1f}%", ha="center", fontsize=7.0)
    ins.text(0 + w / 2, r_sb1_2x + 0.6, f"{r_sb1_2x:.1f}%", ha="center", fontsize=7.0)
    ins.text(1 + w / 2, r_sb2_2x + 0.6, f"{r_sb2_2x:.1f}%", ha="center", fontsize=7.0)
    ins.legend(fontsize=6.8, frameon=False, loc="upper left")
    ins.set_facecolor("#f7fafc")

    # --- Panel C: Physical Mechanism (Depth Ratio by Alias Class) ---
    axC = fig.add_subplot(gs[1, 0])
    df["depth_ratio"] = np.where(df["eb_prim_depth"] > 0, df["eb_sec_depth"] / df["eb_prim_depth"], np.nan)
    dr_half = df.loc[df["alias_class"] == "0.5x_alias", "depth_ratio"].dropna().clip(0, 1.2)
    dr_1x = df.loc[df["alias_class"] == "1x_match", "depth_ratio"].dropna().clip(0, 1.2)
    dr_2x = df.loc[df["alias_class"] == "2x_alias", "depth_ratio"].dropna().clip(0, 1.2)

    b_dr = np.linspace(0, 1.15, 24)
    axC.hist(dr_half, bins=b_dr, density=True, alpha=0.55, color="#00a896", label=f"0.5× Alias (med={dr_half.median():.2f}, 1-dip fold)")
    axC.hist(dr_1x, bins=b_dr, density=True, histtype="step", lw=1.8, color="#2b6cb0", label=f"1× Match (med={dr_1x.median():.2f})")
    axC.hist(dr_2x, bins=b_dr, density=True, alpha=0.55, color="#e53e3e", label=f"2× Alias (med={dr_2x.median():.2f}, split-primary)")
    axC.set_xlabel(r"Gaia DR4 Reported Eclipse Depth Ratio ($d_{\mathrm{sec}} / d_{\mathrm{prim}}$)")
    axC.set_ylabel("Normalized Probability Density")
    axC.set_title("C. Physical Mechanism: Inverted Depth-Ratio Signatures")
    axC.legend(loc="upper center", frameon=True, framealpha=0.92, fontsize=7.8)

    # --- Panel D: Gaia DR4 Flag Coverage (Strict <5sigma exact harmonic aliases vs loose window) ---
    axD = fig.add_subplot(gs[1, 1])
    categories = ["0.5× Alias\n(Strict <5σ: 379)", "2× Alias\n(Strict <5σ: 302)"]
    df_s = df[df["exact_5sigma"] == True] if "exact_5sigma" in df.columns else df
    c_flagged = [
        len(df_s[(df_s["alias_class"] == "0.5x_alias") & (df_s["eb_freq_rv_flag"].isin([2, 3]))]),
        len(df_s[(df_s["alias_class"] == "2x_alias") & (df_s["eb_freq_rv_flag"].isin([2, 3]))]),
    ]
    c_sb2_skip = [
        len(df_s[(df_s["alias_class"] == "0.5x_alias") & (df_s["eb_freq_rv_flag"] == -2)]),
        len(df_s[(df_s["alias_class"] == "2x_alias") & (df_s["eb_freq_rv_flag"] == -2)]),
    ]
    c_missed = [
        len(df_s[(df_s["alias_class"] == "0.5x_alias") & (df_s["eb_freq_rv_flag"].isin([0, 1]))]),
        len(df_s[(df_s["alias_class"] == "2x_alias") & (df_s["eb_freq_rv_flag"].isin([0, 1]))]),
    ]
    x = np.arange(2)
    bw = 0.45
    axD.bar(x, c_flagged, bw, color="#4299e1", label=f"DR4 Already Flagged (flag=2,3; N={sum(c_flagged)})")
    axD.bar(x, c_sb2_skip, bw, bottom=c_flagged, color="#ed8936", label=f"Unflagged SB2 Blind Spot (flag=-2; N={sum(c_sb2_skip)})")
    axD.bar(x, c_missed, bw, bottom=np.array(c_flagged) + np.array(c_sb2_skip), color="#e53e3e",
            label=f"Other SB1 <5σ (flag=0,1; N={sum(c_missed)})")
    for i in range(2):
        tot = c_flagged[i] + c_sb2_skip[i] + c_missed[i]
        axD.text(i, tot + 10, f"Exact <5σ = {tot}\n(SB2 blind spot: {c_sb2_skip[i]})",
                 ha="center", va="bottom", fontsize=8.2, fontweight="bold")
    axD.set_xticks(x)
    axD.set_xticklabels(categories, fontsize=8.8)
    axD.set_ylabel("Number of Exact (<5σ) Harmonic Aliases")
    axD.set_ylim(0, 470)
    axD.set_title("D. Gaia DR4 Flag Coverage & SB2 Blind Spot (N = 681 Exact <5σ)")
    axD.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.3)

    fig.suptitle("Independent Audit of Harmonic Period Aliases & SB2 Blind Spots in ESA Gaia DR4 (2026-12-02)",
                 fontsize=12.2, fontweight="bold", y=0.98)
    out_p = os.path.join(FIG_DIR, "fig1_gaia_dr4_alias_landscape.png")
    fig.savefig(out_p, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out_p}")


def make_fig2():
    ref = pd.read_csv(os.path.join(AUDIT_DIR, "tess_alias_verification_refined.csv"))
    cache_dir = os.path.join(AUDIT_DIR, "tess_lc_cache")

    # 6 showcase targets:
    # Top row (2x_alias): TIC 252725535 (NSS_SB_TRUE), TIC 77420893 (NSS_SB_TRUE), TIC 266140785 (EB_PHOT_TRUE - SB1 aliased!)
    # Bottom row (0.5x_alias): TIC 115549556 (SB1 NSS_SB_TRUE), TIC 301872681 (SB2 unflagged NSS_SB_TRUE), TIC 229910746 (SB2 unflagged NSS_SB_TRUE)
    showcase = [
        (252725535, "NSS_SB_TRUE", "2× Alias (SB1): DR4 EB Aliased\nSec. Eclipse at P_SB=5.963 d (0.98%, SNR=192)"),
        (77420893,  "NSS_SB_TRUE", "2× Alias (SB1): DR4 EB Aliased\nSec. Eclipse at P_SB=2.150 d (1.97%, SNR=45)"),
        (266140785, "EB_PHOT_TRUE", "2× Alias (SB1, flag=3): DR4 SB1 ALIASED!\nOdd-Even Diff 23.5% at P_EB=4.247 d (p=3e-47)"),
        (115549556, "NSS_SB_TRUE", "0.5× Alias (SB1): DR4 EB Aliased\nOdd-Even Diff 49.2% at P_SB=6.582 d (p=6e-104)"),
        (301872681, "NSS_SB_TRUE", "0.5× Alias (SB2, Unflagged flag=-2)\nOdd-Even Diff 18.0% at P_SB=4.907 d (p=1e-29)"),
        (229910746, "NSS_SB_TRUE", "0.5× Alias (SB2, Unflagged flag=-2)\nOdd-Even Diff 14.9% at P_SB=2.506 d (p=9e-25)"),
    ]

    fig, axes = plt.subplots(2, 3, figsize=(14.5, 8.2))
    for ax, (tic, verdict, subtitle) in zip(axes.flat, showcase):
        row = ref[ref["tic"] == tic].iloc[0]
        sid = int(row["source_id"])
        d = np.load(os.path.join(cache_dir, f"gaia_{sid}.npz"), allow_pickle=True)
        t, f = d["time"], d["flux"]

        # Fold at the TESS-proven TRUE period!
        p_true = float(row["p_nss"]) if verdict == "NSS_SB_TRUE" else float(row["p_eb"])
        t0 = float(row["t0_s"])
        phi = ((t - t0 + 0.25 * p_true) % p_true) / p_true - 0.25

        # Bin for crisp visibility
        bins = np.linspace(-0.25, 0.75, 201)
        bc = 0.5 * (bins[:-1] + bins[1:])
        bf = np.array([np.median(f[(phi >= bins[i]) & (phi < bins[i + 1])])
                       if np.sum((phi >= bins[i]) & (phi < bins[i + 1])) >= 2 else np.nan
                       for i in range(len(bc))])

        ax.scatter(phi, f, s=1.5, c="#a0aec0", alpha=0.35, rasterized=True)
        col_line = "#c53030" if verdict == "EB_PHOT_TRUE" else "#1a365d"
        ax.plot(bc, bf, color=col_line, lw=1.4)
        ax.axvline(0.0, color="#718096", ls=":", lw=0.8, alpha=0.7)
        ax.axvline(0.5, color="#e53e3e" if verdict == "EB_PHOT_TRUE" else "#00a896", ls="--", lw=0.9, alpha=0.8)

        ax.set_xlim(-0.25, 0.75)
        ax.set_xlabel(f"Orbital Phase (folded at TRUE P = {p_true:.4f} d)")
        ax.set_ylabel("Normalized TESS Flux")
        ax.set_title(f"TIC {tic} (G={row['gmag']:.2f})\n{subtitle}", fontsize=8.8)

        # Highlight badge
        badge_bg = "#fed7d7" if verdict == "EB_PHOT_TRUE" else "#c6f6d5"
        badge_fg = "#9b2c2c" if verdict == "EB_PHOT_TRUE" else "#22543d"
        badge_txt = "DR4 SB1 Aliased (P_EB True)" if verdict == "EB_PHOT_TRUE" else "DR4 EB Aliased (P_SB True)"
        ax.text(0.03, 0.06, badge_txt, transform=ax.transAxes, fontsize=7.5, fontweight="bold",
                color=badge_fg, bbox=dict(boxstyle="round,pad=0.25", fc=badge_bg, ec="none", alpha=0.9))

    fig.suptitle("NASA TESS Independent Ground-Truth Verification of Gaia DR4 Period-Alias Contradictions (6 Representative Cases)",
                 fontsize=12.0, fontweight="bold", y=0.99)
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    out_p = os.path.join(FIG_DIR, "fig2_tess_alias_verification_gallery.png")
    fig.savefig(out_p, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out_p}")


def make_fig3():
    up_dir = AUDIT_DIR
    with open(os.path.join(up_dir, "tic407152808_upgraded_metrics.json"), "r", encoding="utf-8") as f:
        m = json.load(f)
    ecl = pd.read_csv(os.path.join(up_dir, "primary_eclipses_calibrated.csv"))
    d = np.load(os.path.join(up_dir, "tic407152808_7sec_lc.npz"), allow_pickle=True)
    time, flux, sector = d["time"], d["flux"], d["sector"]

    P = m["tess_period_d"]
    T0 = m["tess_t0_btjd"]
    phase = ((time - T0 + 0.25 * P) % P) / P - 0.25

    # Out-of-eclipse harmonic fit
    ooe = (np.abs(phase) > 0.045) & (np.abs(phase - 0.5) > 0.045)
    X_ooe = np.column_stack([np.ones(np.sum(ooe)), np.cos(2*np.pi*phase[ooe]), np.sin(2*np.pi*phase[ooe]),
                             np.cos(4*np.pi*phase[ooe]), np.sin(4*np.pi*phase[ooe])])
    coef, _, _, _ = np.linalg.lstsq(X_ooe, flux[ooe], rcond=None)
    X_all = np.column_stack([np.ones(len(phase)), np.cos(2*np.pi*phase), np.sin(2*np.pi*phase),
                             np.cos(4*np.pi*phase), np.sin(4*np.pi*phase)])
    f_det = flux / (X_all @ coef)

    fig = plt.figure(figsize=(13.8, 9.6))
    gs = GridSpec(2, 2, figure=fig, hspace=0.34, wspace=0.28)

    # --- Panel A: Full 7-sector phase curve + ellipsoidal fit ---
    axA = fig.add_subplot(gs[0, 0])
    m_hc = np.isin(sector, [58, 78, 85, 86])
    axA.scatter(phase[m_hc], flux[m_hc], s=1.0, c="#a0aec0", alpha=0.25, rasterized=True)
    bins = np.linspace(-0.25, 0.75, 251)
    bc = 0.5 * (bins[:-1] + bins[1:])
    bf = np.array([np.median(flux[m_hc][(phase[m_hc] >= bins[i]) & (phase[m_hc] < bins[i+1])])
                   if np.sum((phase[m_hc] >= bins[i]) & (phase[m_hc] < bins[i+1])) >= 3 else np.nan
                   for i in range(len(bc))])
    axA.plot(bc, bf, color="#1a365d", lw=1.3, label="Binned 200s TESS flux (S58/78/85/86)")
    ph_grid = np.linspace(-0.25, 0.75, 400)
    Xg = np.column_stack([np.ones(len(ph_grid)), np.cos(2*np.pi*ph_grid), np.sin(2*np.pi*ph_grid),
                          np.cos(4*np.pi*ph_grid), np.sin(4*np.pi*ph_grid)])
    axA.plot(ph_grid, Xg @ coef, color="#e53e3e", lw=1.2, ls="--",
             label=f"Ellipsoidal modulation ({m['ellipsoidal_p2p_pct']:.2f}% p-to-p)")
    axA.set_xlim(-0.25, 0.75)
    axA.set_ylim(0.940, 1.008)
    axA.set_xlabel(f"Orbital Phase (P = {P:.7f} d)")
    axA.set_ylabel("Normalized TESS Flux")
    axA.set_title("A. TIC 407152808: 7-Sector Phase Curve (Correcting DR4 2× Alias)")
    axA.legend(loc="lower right", frameon=True, framealpha=0.92, fontsize=7.8)

    # --- Panel B: Ellipsoidal-detrended 0.27% Secondary Occultation ---
    axB = fig.add_subplot(gs[0, 1])
    ms = np.abs(phase[m_hc] - 0.5) < 0.08
    axB.scatter(phase[m_hc][ms], f_det[m_hc][ms], s=2.0, c="#cbd5e0", alpha=0.4, rasterized=True)
    bs = np.linspace(0.42, 0.58, 65)
    bcs = 0.5 * (bs[:-1] + bs[1:])
    bfs = np.array([np.median(f_det[m_hc][ms][(phase[m_hc][ms] >= bs[i]) & (phase[m_hc][ms] < bs[i+1])])
                    if np.sum((phase[m_hc][ms] >= bs[i]) & (phase[m_hc][ms] < bs[i+1])) >= 5 else np.nan
                    for i in range(len(bcs))])
    axB.plot(bcs, bfs, color="#00a896", lw=2.0, label=f"Detrended 200s median (SNR={m['secondary_snr']:.1f})")
    axB.axvline(0.5, color="#718096", ls=":", lw=0.9)
    axB.axvline(m["secondary_phase"], color="#e53e3e", ls="--", lw=1.0,
                label=f"φ_sec = {m['secondary_phase']:.5f} (e cos ω = {m['e_cos_w']:+.4f})")
    axB.set_xlim(0.43, 0.57)
    axB.set_ylim(0.9955, 1.0018)
    axB.set_xlabel("Orbital Phase (Secondary Occultation Zoom)")
    axB.set_ylabel("Ellipsoidal-Detrended Flux")
    axB.set_title(f"B. Unreported Secondary Eclipse ({m['secondary_depth_pct']:.3f}%, T_eff,2 ≈ {m['companion_teff_tess_planck_k']:.0f}±{m['companion_teff_tess_planck_err_k']:.0f} K)")
    axB.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=7.6)

    # --- Panel C: 5.13-yr Calibrated O-C Diagram ---
    axC = fig.add_subplot(gs[1, 0])
    is_200s = ecl["sector"].isin([58, 78, 85, 86])
    axC.errorbar(ecl.loc[~is_200s, "epoch"], ecl.loc[~is_200s, "oc_min"],
                 yerr=ecl.loc[~is_200s, "t_mid_err_min"], fmt="s", ms=4.5, color="#718096",
                 capsize=2, label="1800s/600s sectors (S18, 24, 52)")
    axC.errorbar(ecl.loc[is_200s, "epoch"], ecl.loc[is_200s, "oc_min"],
                 yerr=ecl.loc[is_200s, "t_mid_err_min"], fmt="o", ms=4.8, color="#2b6cb0",
                 capsize=2, label=f"200s sectors (S58, 78, 85, 86; RMS={m['tess_oc_rms_200s_min']:.2f} min)")
    axC.axhline(0.0, color="#1a202c", ls="--", lw=0.9)
    axC.set_xlabel("Eclipse Epoch E (5.13-yr Baseline, 2019–2025)")
    axC.set_ylabel("O − C Residual (minutes)")
    axC.set_ylim(-3.5, 3.5)
    axC.set_title(f"C. 40-Eclipse O−C (χ²_red={m['tess_ephem_chi2_red']:.2f}; 141× DR4 SB1 Prec.)")
    axC.legend(loc="upper right", frameon=True, framealpha=0.92, fontsize=7.6)

    # --- Panel D: Strictly Zero-Leakage Blind Out-of-Sample Prediction ---
    axD = fig.add_subplot(gs[1, 1])
    tr = ecl[ecl["sector"].isin([18, 24, 52, 58])]
    te = ecl[ecl["sector"].isin([78, 85, 86])]
    P_tr = m["blind_p_train_d"]
    # Recompute exact training T0_tr from tr
    w = 1.0 / (tr["t_mid_err_d"].values ** 2)
    E_tr = tr["epoch"].values.astype(float)
    T_tr = tr["t_mid_btjd"].values.astype(float)
    T0_tr = np.sum(w * (T_tr - P_tr * E_tr)) / np.sum(w)
    oc_tr = (T_tr - (T0_tr + P_tr * E_tr)) * 1440.0
    oc_te = (te["t_mid_btjd"].values - (T0_tr + P_tr * te["epoch"].values)) * 1440.0

    axD.errorbar(E_tr, oc_tr, yerr=tr["t_mid_err_min"], fmt="o", ms=4.5, color="#2b6cb0",
                 capsize=2, label="Train 2019–2022 (S18–S58; N=25)")
    axD.errorbar(te["epoch"], oc_te, yerr=te["t_mid_err_min"], fmt="D", ms=5.0, color="#e53e3e",
                 capsize=2, label=f"Blind Holdout 2024–2025 (N=16; RMS={m['blind_oc_rms_min']:.2f} min)")
    axD.axvspan(310, 520, color="#fff5f5", alpha=0.65, zorder=0)
    axD.axvline(310, color="#c53030", ls=":", lw=1.1)
    axD.axhline(0.0, color="#1a202c", ls="--", lw=0.9)
    axD.set_xlabel("Eclipse Epoch E")
    axD.set_ylabel("Blind Prediction Residual O − C (minutes)")
    axD.set_ylim(-3.5, 3.5)
    axD.set_title("D. Zero-Leakage Blind Forecast (2 yr Ahead, max |O−C| = 1.14 min)")
    axD.legend(loc="lower left", frameon=True, framealpha=0.92, fontsize=7.6)

    fig.suptitle("Flagship Case Study: TIC 407152808 (Gaia DR4 530875416833052800) — Period-Alias Resolution & Secondary Occultation",
                 fontsize=12.0, fontweight="bold", y=0.98)
    out_p = os.path.join(FIG_DIR, "fig3_tic407152808_deep_dive.png")
    fig.savefig(out_p, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {out_p}")


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_fig3()
