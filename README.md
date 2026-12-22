<p align="right">
  <b>English</b> | <a href="README.ko.md">한국어 (Korean)</a>
</p>

# All-Sky Audit of Harmonic Period-Alias Contradictions in ESA Gaia DR4 Eclipsing Binaries, Verified with NASA TESS

**Jaemin Kang**  
*December 2026*

[![Data: ESA Gaia DR4](https://img.shields.io/badge/Data-ESA%20Gaia%20DR4%20(2026--12--02)-0b3d91.svg)](https://www.cosmos.esa.int/web/gaia/data-release-4)
[![Data: NASA TESS](https://img.shields.io/badge/Data-NASA%20TESS%20MAST-1a365d.svg)](https://archive.stsci.edu/missions-and-data/tess)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)

---

## Abstract

ESA Gaia Data Release 4 (DR4, released 2026 December 2) provides the largest all-sky homogeneous catalogs of photometric eclipsing binaries (`gaiadr4.vari_eclipsing_binary`) and spectroscopic two-body orbital solutions (`gaiadr4.nss_two_body_orbit`). We present a systematic all-sky audit of period consistency across the complete intersection of both tables for spectroscopic (`SB1`/`SB2`) systems ($N = 7,896$). While $4,888$ systems ($61.90\%$) agree within $2\%$ ($1\times$ match), we identify **$758$ systems ($9.60\%$)** exhibiting exact harmonic period-alias contradictions: **$428$ ($5.42\%$)** at $P_{\mathrm{EB}} \approx 0.5\,P_{\mathrm{SB}}$ and **$330$ ($4.18\%$)** at $P_{\mathrm{EB}} \approx 2\,P_{\mathrm{SB}}$, alongside $2,250$ ($28.50\%$) non-harmonic or higher-order disagreements. Two distinct photometric failure modes explain the harmonic aliases: (1) $0.5\times$ aliases occur predominantly in circular, near-equal-depth binaries—strikingly elevated by $3.5\times$ in `SB2` systems ($108/693 = 15.58\%$ vs. $4.47\%$ in `SB1`)—where Gaia folds primary and secondary eclipses together into a single dip (median reported depth ratio $d_{\mathrm{sec}}/d_{\mathrm{prim}} = 0.028$; $45.6\%$ fitted as `ONEGAUSSIAN`); (2) $2\times$ aliases occur in systems with weak or undetected secondary eclipses in Gaia $G$, where doubling the period splits identical primary eclipses into two artificial alternating minima (median $d_{\mathrm{sec}}/d_{\mathrm{prim}} = 0.816$; $73.9\%$ fitted as `TWOGAUSSIANS`). Crucially, **$214/758$ ($28.2\%$) harmonic aliases are not flagged** by Gaia DR4's internal `frequency_rv_consistency_flag`, including **all $121$ `SB2` aliases** (`flag = -2`). Independent NASA TESS ground-truth verification of $28$ bright systems ($G = 9.50\text{–}12.83$) using local-shoulder-calibrated photometry resolves $20$ cases unambiguously: $12/12$ ($100\%$) resolved $0.5\times$ systems confirm `vari_eclipsing_binary` is half-period aliased, whereas in $2\times$ systems **$6/8$ ($75\%$) confirm `vari_eclipsing_binary` is $2\times$-aliased while $2/8$ ($25\%$; `TIC 266140785` and `TIC 374029043`) reveal that Gaia DR4's `nss_two_body_orbit` `SB1` solution itself is $0.5\times$ period-aliased**. Finally, we present a 5.13-year, 7-sector TESS deep-dive of the flagship $2\times$-aliased system **`TIC 407152808` (`Gaia DR4 530875416833052800`)**, deriving $P_{\mathrm{TESS}} = 3.8419607 \pm 0.0000004\text{ d}$ ($141\times$ more precise than Gaia DR4 `SB1`, zero-leakage 2-year blind forecast RMS $= 0.68\text{ min}$) and characterizing its unreported $0.269 \pm 0.006\%$ ($\mathrm{SNR} = 48.1$) total secondary occultation ($T_{\mathrm{eff},2} \approx 3,669\text{ K}$ via TESS-bandpass Planck integration) and $0.327\%$ ellipsoidal modulation.

---

## 1. Introduction

Automated all-sky surveys such as ESA Gaia DR4 (`2026-12-02`) routinely separate photometric variability classification (`vari_eclipsing_binary`) from spectroscopic orbital fitting (`nss_two_body_orbit`). Because eclipsing binary light curves contain two minima per orbit and sparse scanning-law sampling induces strong harmonic power, automated photometric and radial-velocity pipelines are both susceptible to factor-of-2 period aliasing ($2P_{\mathrm{orb}}$ or $0.5\,P_{\mathrm{orb}}$).

Cross-matching `vari_eclipsing_binary` against `nss_two_body_orbit` across all $1,216,211$ overlapping rows yields an apparent $98.13\%$ ($1,193,409$) $1\times$ agreement—largely because photometric `EclipsingBinary` / `EclipsingSpectro` entries in `nss_two_body_orbit` inherit the photometric frequency. Restricting to independent spectroscopic (`SB1`/`SB2`) orbits ($N = 7,896$) exposes the true internal contradiction rate between Gaia DR4's photometric and spectroscopic pipelines.

---

## 2. All-Sky Gaia DR4 Period-Alias Audit ($N = 7,896$)

We queried the complete intersection of `gaiadr4.vari_eclipsing_binary` and `gaiadr4.nss_two_body_orbit` (`solution_type LIKE 'SB%'`, $f_{\mathrm{EB}} > 0$, $P_{\mathrm{SB}} > 0$) via ESA Gaia TAP in 10 indexed `source_id` partitions.

| Period-Ratio Class ($r = P_{\mathrm{EB}} / P_{\mathrm{SB}}$) | Count ($N$) | Fraction (%) | Median $G$ (mag) | Median $e_{\mathrm{SB}}$ | Reported $d_{\mathrm{sec}}/d_{\mathrm{prim}}$ | Dominant `model_type` |
| :--- | ---: | ---: | ---: | ---: | ---: | :--- |
| **$1\times$ Match** ($|r - 1| < 0.02$) | 4,888 | 61.90% | 11.94 | 0.067 | 0.391 | `TWOGAUSSIANS` (41%) |
| **$0.5\times$ Alias** ($|r - 0.5| < 0.02$) | **428** | **5.42%** | 11.87 | **0.042** | **0.028** | `ONEGAUSSIAN` (46%) |
| **$2\times$ Alias** ($|r - 2.0| < 0.04$) | **330** | **4.18%** | 11.99 | 0.080 | **0.816** | `TWOGAUSSIANS` (74%) |
| **$0.33\times$ / $3\times$ Alias** | 92 | 1.17% | 12.23 | 0.200 | 0.120 | `TWOGAUSSIANS` (62%) |
| **Other Non-Harmonic** | 2,158 | 27.33% | 12.36 | 0.214 | 0.234 | `TWOGAUSSIANS` (56%) |
| **Total Spectroscopic Overlap** | **7,896** | **100.00%** | 12.04 | 0.095 | 0.340 | — |

![All-Sky Gaia DR4 Period-Alias Landscape](outputs/figures/fig1_gaia_dr4_alias_landscape.png)
*Figure 1: All-sky audit of the 7,896 spectroscopic (`SB1`/`SB2`) eclipsing binaries in ESA Gaia DR4. (A) $P_{\mathrm{EB}}$ vs. $P_{\mathrm{SB}}$ showing the 330 $2\times$-alias (red) and 428 $0.5\times$-alias (teal) ridges, with `TIC 407152808` marked by a gold star. (B) $\log_2(P_{\mathrm{EB}}/P_{\mathrm{SB}})$ distribution and `SB1` vs. `SB2` alias rates (inset: $15.6\%$ of all `SB2` systems are $0.5\times$-aliased). (C) Inverted Gaia DR4 eclipse depth-ratio signatures separating $0.5\times$ and $2\times$ failure modes. (D) Audit of Gaia DR4's `frequency_rv_consistency_flag` showing 214/758 unflagged harmonic aliases.*

### Key Diagnostic Findings

1. **Inverted Depth-Ratio Signatures:** `0.5x_alias` systems collapse primary and secondary eclipses onto a single phase (median $d_{\mathrm{sec}}/d_{\mathrm{prim}} = 0.028$, only $50.9\%$ reporting a secondary, and $33.8\%$ of *all* `ONEGAUSSIAN` SB+EB systems are $0.5\times$-aliased). Conversely, `2x_alias` systems split identical primary eclipses across $\phi = 0$ and $\phi = 0.5$ (median $d_{\mathrm{sec}}/d_{\mathrm{prim}} = 0.816$, $96.7\%$ reporting a secondary). By contrast, `ELLIPSOIDAL` models ($N = 279$) exhibit **zero** $2\times$ or $0.5\times$ aliases because ellipsoidal variability locks the orbital frequency.
2. **`SB2` Vulnerability ($3.5\times$ Elevated Rate):** `108 / 693` ($15.58\%$) of all `SB2` eclipsing binaries are $0.5\times$-aliased (vs. $4.47\%$ for `SB1`), because near-equal-mass spectroscopic twins naturally produce near-equal-depth circular eclipses.
3. **Internal Flag Blind Spots (`214 / 758 = 28.2%` Unflagged):** While `frequency_rv_consistency_flag` marks $544$ harmonic aliases (`flag = 2` or `3`, leaving `vari_eclipsing_binary` uncorrected), it **completely skips all $121$ `SB2` harmonic aliases** (`flag = -2`) and leaves **$93$ `SB1` harmonic aliases** unflagged (`flag = 0`: 87) or erroneously marked consistent (`flag = 1`: 6).

---

## 3. Independent NASA TESS Ground-Truth Verification ($N = 28$)

An internal period contradiction between `vari_eclipsing_binary` and `nss_two_body_orbit` does not by itself identify *which* table holds the true physical orbital period. We cross-matched the $758$ harmonic-alias systems against TIC v8.2 ($756/758$ matched) and static NASA MAST TESS light curves (`SPOC` 120s and `TESS-SPOC` FFI, $P_{\max} < 13\text{ d}$), obtaining $28$ bright benchmark systems ($G = 9.50\text{–}12.83$).

To prevent ellipsoidal modulation from mimicking shallow secondary eclipses, all eclipse depths were measured relative to immediate flanking local shoulders ($[2.2\,w, 4.5\,w]$).

| Gaia DR4 Alias Class | $N_{\mathrm{TESS}}$ | `NSS_SB_TRUE` (`EB` Aliased) | `EB_PHOT_TRUE` (`SB` Aliased!) | `EQUAL_DEPTH_TWIN` | `WEAK_OR_NO_ECLIPSE` |
| :--- | ---: | ---: | ---: | ---: | ---: |
| **$0.5\times$ Alias** (`SB1`: 8, `SB2`: 12) | 20 | **12** (100% of resolved) | **0** | 7 (6 `SB2`, 1 `SB1`) | 1 |
| **$2\times$ Alias** (`SB1`: 7, `SB2`: 1) | 8 | **6** (75.0%) | **2** (25.0%) | 0 | 0 |
| **Total Verified** | **28** | **18** | **2** | **7** | **1** |

![NASA TESS Verification Gallery](outputs/figures/fig2_tess_alias_verification_gallery.png)
*Figure 2: Six representative NASA TESS phase-folded ground-truth verifications. Top-left & top-center: $2\times$-aliased systems where TESS reveals secondary eclipses at $P_{\mathrm{SB}}$. Top-right (`TIC 266140785`, red): bidirectional error discovery where TESS proves Gaia DR4's `nss_two_body_orbit` `SB1` solution is $0.5\times$-aliased ($23.5\%$ odd-even depth asymmetry at $P_{\mathrm{EB}} = 4.2475\text{ d}$, $p = 3.3 \times 10^{-47}$). Bottom row: $0.5\times$-aliased `SB1` and unflagged (`flag = -2`) `SB2` systems resolved by strong odd-even depth asymmetries ($15\%\text{–}49\%$).*

### Bidirectional Error Discovery

* In **`0.5x_alias`**, $12/12$ ($100\%$) of TESS-resolved systems confirm that `vari_eclipsing_binary` is half-period aliased (odd-even asymmetries $5.7\%\text{–}49.2\%$, $p = 1.6 \times 10^{-9}$ to $5.9 \times 10^{-104}$), including $6$ unflagged `SB2` systems (`flag = -2`). The $7$ `EQUAL_DEPTH_TWIN` systems ($6$ `SB2`) are likewise physically consistent with $P_{\mathrm{SB}}$.
* In **`2x_alias`**, while $6/8$ ($75\%$) confirm `vari_eclipsing_binary` is $2\times$-aliased, **$2/8$ ($25\%$) demonstrate that Gaia DR4's `nss_two_body_orbit` `SB1` solution itself is $0.5\times$ period-aliased**:
  * **`TIC 266140785`** (`Gaia DR4` `SB1`, `flag = 3`): $P_{\mathrm{EB}} = 4.2475\text{ d}$ vs. $P_{\mathrm{SB}} = 2.1241\text{ d}$ — TESS exhibits a $23.5\%$ alternating depth difference ($10.53\%$ vs. $13.77\%$, $p = 3.3 \times 10^{-47}$), proving $P_{\mathrm{EB}}$ is true.
  * **`TIC 374029043`** (`Gaia DR4` `SB1`, erroneously marked `flag = 1` "consistent"): $P_{\mathrm{EB}} = 4.6073\text{ d}$ vs. $P_{\mathrm{SB}} = 2.2962\text{ d}$ — TESS reveals an eccentric secondary eclipse at $\phi = 0.530$ ($d = 8.68\%$, $\mathrm{SNR} = 37.7$), proving $P_{\mathrm{EB}}$ is true.

Consequently, **neither Gaia DR4 table can be assumed universally correct in `2x_alias` contradictions without external photometric vetting.**

---

## 4. Flagship Case Study: `TIC 407152808` (`Gaia DR4 530875416833052800`)

`TIC 407152808` (`TYC 4299-01652-1`, $G = 10.34$, $T_{\mathrm{eff},1} \approx 8,315\text{ K}$ A-type primary) exemplifies a $2\times$-aliased detached eclipsing binary in Gaia DR4 (`vari_eclipsing_binary`: $P_{\mathrm{EB}} = 7.683970\text{ d}$; `nss_two_body_orbit` `SB1`: $P_{\mathrm{SB}} = 3.841995 \pm 0.000050\text{ d}$, $K_1 = 37.90 \pm 0.39\text{ km s}^{-1}$, $e = 0.018 \pm 0.011$). Cross-checks confirm zero prior entries in Gaia DR3 (`NON_VARIABLE`, 0 NSS), Kostov et al. (2025), live AAVSO VSX, and ExoFOP-TESS (0 TOI/CTOI).

Using all $7$ TESS-SPOC sectors (`S18, 24, 52, 58, 78, 85, 86`; $41,715$ points; 5.13-year baseline, 2019–2025) with trapezoid profile fitting and reduced-$\chi^2$-calibrated uncertainties:

| Parameter | This Work (NASA TESS, 7 Sectors) | ESA Gaia DR4 (`nss_two_body_orbit` / `vari_eb`) | Comparison / Note |
| :--- | :--- | :--- | :--- |
| **Orbital Period $P$** | **$3.8419607 \pm 0.0000004\text{ d}$** | $3.841995 \pm 0.000050\text{ d}$ (`SB1`) / $7.683970\text{ d}$ (`EB`) | **$0.69\sigma$ agreement; $141\times$ higher precision; corrects $2.00001\times$ `EB` alias** |
| **Reference Epoch $T_0$** | $\mathrm{BJD}\ 2458791.594025 \pm 0.000140$ | — | 40 complete primary eclipses ($\chi^2_{\mathrm{red}} = 1.10$) |
| **Timing Scatter (200 s)** | O–C RMS $= 0.38\text{ min}$ (med. err $0.29\text{ min}$) | — | Formal errors calibrated to empirical scatter |
| **Zero-Leakage Blind Test** | **RMS $= 0.68\text{ min}$, max $= 1.14\text{ min}$** | — | Train 2019–2022 (`S18–S58`, 25 ecl.) $\to$ Predict 2024–2025 (`S78–S86`, 16 ecl.) |
| **Primary Eclipse (detrended)** | $4.988 \pm 0.010\%$, $T_{14} = 5.83\text{ h}$ | Reported at $2P$ | Ellipsoidal harmonic removed prior to fit |
| **Secondary Occultation** | **$0.269 \pm 0.006\%$ ($\mathrm{SNR} = 48.1$), $T_{14} = 5.85\text{ h}$** | **Not detected in Gaia DR4** | Flat-bottomed total occultation; $T_{14,\mathrm{sec}}/T_{14,\mathrm{prim}} = 1.003$ |
| **Secondary Phase / $e\cos\omega$** | $\phi_{\mathrm{sec}} = 0.50104 \pm 0.00023$ ($e\cos\omega = +0.00163 \pm 0.00036$) | $e = 0.018 \pm 0.011$ (`SB1`) | Consistent slight eccentricity ($4.5\sigma$ in TESS) |
| **Ellipsoidal Modulation** | **$0.327\%$ peak-to-trough** | **Not detected in Gaia DR4** | Locks orbital frequency at $P/2$ |
| **Companion $T_{\mathrm{eff},2}$** | **$\approx 3,669\text{ K}$** (TESS-bandpass Planck) | $M_2 \ge 0.535\,M_\odot$ (for $M_1 = 2.17\,M_\odot$) | Early M-dwarf companion (vs. naive bolometric $T^4$: $4,005\text{ K}$) |

*Note on odd-even systematics:* On ellipsoidal-detrended 200 s data, even and odd primary eclipse medians differ by $0.020\%$ ($5.126\%$ vs. $5.106\%$, $p = 2.5 \times 10^{-11}$). At $200\text{ ppm}$ ($0.4\%$ relative), this reflects minor sector-to-sector crowding/baseline or spot systematics rather than a $2\times$ orbital period, which is independently excluded by both Gaia DR4 `SB1` and the $48.1\sigma$ secondary occultation at $\phi = 0.50104$.

![TIC 407152808 Deep-Dive](outputs/figures/fig3_tic407152808_deep_dive.png)
*Figure 3: Upgraded 7-sector TESS characterization of `TIC 407152808`. (A) Phase-folded 200 s light curve with $0.327\%$ ellipsoidal harmonic fit. (B) Ellipsoidal-detrended zoom on the unreported $0.269\%$ flat-bottomed total secondary occultation ($\mathrm{SNR} = 48.1$, $T_{14,\mathrm{sec}} = 5.85\text{ h} \approx T_{14,\mathrm{prim}}$). (C) Calibrated 40-eclipse O–C diagram ($\chi^2_{\mathrm{red}} = 1.10$, 200 s RMS $= 0.38\text{ min}$). (D) Strictly zero-leakage 2-year blind forecast (RMS $= 0.68\text{ min}$, max $|O-C| = 1.14\text{ min}$).*

---

## 5. Full End-to-End Reproducibility

Every catalog query, statistical test, TESS ground-truth verification, `TIC 407152808` deep-dive calculation, and figure is fully reproducible from live ESA Gaia DR4 and NASA MAST archives:

```bash
pip install -r requirements.txt
python reproduce_all.py
```

### Repository Structure
* `scripts/01_download_gaia_dr4_catalog.py` — Queries live ESA Gaia DR4 TAP in 10 indexed `source_id` chunks ($N = 7,896$) and exports the complete harmonic-alias catalog (`outputs/gaia_dr4_sb_eb_harmonic_aliases.csv`, $N = 758$).
* `scripts/02_verify_aliases_with_tess.py` — Cross-matches TIC v8.2 and runs local-shoulder-calibrated NASA TESS ground-truth verification (`outputs/tess_alias_verification_refined.csv`, $N = 28$).
* `scripts/03_tic407152808_deep_dive.py` — Runs the 7-sector TESS deep-dive, zero-leakage blind forecast, calibrated 40-eclipse ephemeris, and TESS-bandpass Planck $T_{\mathrm{eff},2}$ calculation (`outputs/tic407152808_upgraded_metrics.json`, `outputs/primary_eclipses_calibrated.csv`).
* `scripts/04_generate_figures.py` — Regenerates all three 300-DPI publication figures (`outputs/figures/fig1–fig3`).
* `outputs/` — Machine-readable catalogs, verified JSON metrics, and 300-DPI figures.

---

## References

* ESA Gaia Collaboration (2026), *Gaia Data Release 4 (DR4)*, released 2026 December 2, https://www.cosmos.esa.int/web/gaia/data-release-4.
* Kostov, V. B., et al. (2025), *The TESS Ten Thousand Catalog*, arXiv:2506.05631.
* Prša, A., et al. (2022), *TESS Eclipsing Binary Stars. I. Short-cadence Observations of 4584 Eclipsing Binaries in Sectors 1–26*, ApJS, 258, 16.
* Ricker, G. R., et al. (2015), *Transiting Exoplanet Survey Satellite (TESS)*, JATIS, 1, 014003.
