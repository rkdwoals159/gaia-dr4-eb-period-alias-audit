<p align="right">
  <b>English</b> | <a href="README.ko.md">한국어 (Korean)</a>
</p>

# Resolving Conflicting Gaia DR4 Eclipsing-Binary Periods with TESS: Five SB2 Systems Whose Correct Period Was Missing from Prior Catalogues

**Jaemin Kang**  
*December 2026*

[![Data: ESA Gaia DR4](https://img.shields.io/badge/Data-ESA%20Gaia%20DR4%20(2026--12--02)-0b3d91.svg)](https://www.cosmos.esa.int/web/gaia/data-release-4)
[![Data: NASA TESS](https://img.shields.io/badge/Data-NASA%20TESS%20MAST-1a365d.svg)](https://archive.stsci.edu/missions-and-data/tess)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)

---

## Abstract

**Gaia DR4** (released 2026 December 2) lists periods for the same star in a photometric table (`vari_eclipsing_binary`) and a spectroscopic orbit table (`nss_two_body_orbit`). Comparing all $7,896$ stars present in both, we find $681$ whose period ratio is exactly one half or two within $5\sigma_r$. Gaia already flags most such `SB1` cases (`flag = 2, 3`), but **$112$ `SB2` systems** fall outside the scope of that check (`flag = -2`).

Checking these $112$ against VSX, Vrancken et al. (2026, OBAF), Prša et al. (2022) and Gaia DR3 shows that **$98$ already have a listed period equal to the spectroscopic one**. We tested the other $14$ with individual TESS eclipse depths. The long period is confirmed for $6$; one of them, `TIC 49590068` (HD 219869), was already published with the correct period in 2021 and is excluded. This leaves **five stars whose correct period we could not find in any prior catalogue**: `TIC 305839017` ($6.01783\text{ d}$), `TIC 247120247` ($5.19560\text{ d}$), `TIC 399628393` ($5.97909\text{ d}$), `TIC 230566444` ($8.93290\text{ d}$) and `TIC 92007258` ($6.16118\text{ d}$). Across their $148$ measured eclipses, the deep and shallow depth ranges never overlap. The long period values themselves appear in the Gaia DR4 `SB2` table; our contribution is an independent decision on which of the two conflicting values is right.

Re-analyses of `TIC 266140785` and `TIC 407152808` are included as supporting cases. Their key facts have prior records (Sections 3 and 4), so we do not claim them as discoveries.

---

## 1. Main Result: Five `SB2` Systems Without a Correct Prior Period

**Prior-catalogue check** (`outputs/sb2_112_prior_catalogs.csv`, 1% agreement, queried 2026-12-25):

| Catalogue | Listed with a period (of 112) | Of those, equal to the spectroscopic period |
| :--- | ---: | ---: |
| AAVSO VSX | 93 | 66 |
| Vrancken et al. 2026 OBAF eclipsing binaries (Zenodo 20123193) | 52 | 28 |
| Prša et al. 2022 TESS-EBs | 29 | 25 |
| Gaia DR3 `vari_eclipsing_binary` / `nss_two_body_orbit` | 64 / 51 | 10 / 44 |
| **Any of the above** | — | **98** |

DR3 was matched by `source_id`, so stars renumbered in DR4 can be missed (`TIC 92007258` was checked separately under its DR3 id `641111215679093760`). None of the five is in the IJspeert et al. (2024) catalogue (VizieR `J/A+A/691/A242`; control `TIC 407152808` returned) or in `table3` or `table4` of Kostov et al. (2025); only `TIC 247120247` is in the unvetted `table2`.

**TESS test** (`scripts/09_unlisted_sb2_periods.py`): if the short period were the orbit, every eclipse would be the same event with the same depth. Each eclipse is measured against its own shoulders, and one linear ephemeris over all sectors tracks odd and even events. A star counts as confirmed only if at least two sectors show both kinds, the depth ranges never overlap within a sector, and the same kind is always the deeper one.

| TIC | Gaia DR4 photometric / `SB2` period (d) | VSX (d) | TESS period (d) | Eclipses (sectors) | Deep (%) | Shallow (%) |
| :--- | :--- | :--- | :--- | ---: | :--- | :--- |
| **305839017** | 3.0091 / 6.0177 | 3.0088 | **6.017833** | 39 (6) | 37.60–46.19 | 24.56–30.29 |
| **247120247** | 2.5978 / 5.1957 | not listed | **5.195596** | 38 (5) | 30.37–31.02 | 22.09–22.80 |
| **399628393** | 2.9895 / 5.9793 | 2.9893 | **5.97909** | 23 (4) | 27.95–28.85 | 23.09–24.03 |
| **230566444** | 4.4667 / 8.9327 | 2.65097 | **8.93290** | 21 (5) | 38.30–39.19 | 36.33–37.52 |
| **92007258** | 3.0806 / 6.1605 | 3.08044 | **6.16118** | 27 (4) | 11.26–11.92 | 10.01–10.49 |

* **The other nine:** `TIC 49590068` passed but was already published at $6.062036\text{ d}$ by [Hełminiak et al. (2021)](https://arxiv.org/abs/2110.05961). Six are undecided (small depth difference or too few sectors) and two have periods too long to test (`outputs/sb2_unlisted_tess_summary.csv`).
* **Neighbour contamination:** all neighbours within about 63″ together contribute about 24%, 4%, 3%, 20% and 1% of the target flux (table order), too little to produce the observed eclipse depths.
* **Earlier hints:** NASA TESS-SPOC DV reports record a significant odd–even depth difference for `TIC 92007258` (S46, S48, S72) and a $5.1968\text{ d}$ signal for `TIC 247120247` (S72), while still giving the half period as the main one. The DV reports we could open for the other three show no long period or odd–even record.
* **Limits:** `TIC 230566444` and `TIC 92007258` have small depth differences (gap about $0.8$ percentage points). Sector-to-sector changes in absolute depth, largest for `TIC 305839017`, are not explained. "Not in prior catalogues" refers only to the catalogues above and web searches by star name.

*(Flag note: according to the [ESA data model documentation](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_variability/ssec_dm_vari_eclipsing_binary.html), `frequency_rv_consistency_flag` is computed from single-line RV time series. `-2` means no series available, `-1` insufficient data, `0` inconsistent, `1` consistent, `2`/`3` a factor-of-two relation. `-2` for `SB2` therefore reflects the scope of the check, not a Gaia error. The half/double rates for `SB1` were already reported by [Damerdji et al. 2026](https://arxiv.org/abs/2612.07386).)*

---

## 2. Error-Calibrated Gaia DR4 Period-Alias Breakdown ($N = 7,896$)

We queried the complete `SB1`/`SB2` intersection of `gaiadr4.vari_eclipsing_binary` and `gaiadr4.nss_two_body_orbit` ($f_{\mathrm{EB}} > 0$, $P_{\mathrm{SB}} > 0$, `solution_type LIKE 'SB%'`) in 10 indexed `source_id` partitions with an explicit `MAXREC = 5000` truncation guard (`scripts/01_download_gaia_dr4_catalog.py`).

### 2.1 Loose Window ($2\text{–}4\%$, $N = 758$) vs. Formal Error-Calibrated Aliases ($<5\sigma_r$, $N = 681$)

Defining $\sigma_r = r \sqrt{(\sigma_f/f)^2 + (\sigma_P/P)^2}$ for $r = P_{\mathrm{EB}}/P_{\mathrm{SB}}$ and $z_{\mathrm{alias}} = |r - k|/\sigma_r$ ($k \in \{0.5, 2.0\}$):

| `frequency_rv_consistency_flag` | Loose Window ($2\text{–}4\%$) | Exact ($<5\sigma_r$) | Exact ($<3\sigma_r$) | Median $z_{\mathrm{alias}}$ (loose window) | Median SB Significance (loose window) | Empirical Interpretation |
| :---: | ---: | ---: | ---: | ---: | ---: | :--- |
| **`2`** | 256 | 248 | 236 | $0.72\sigma$ | 29.4 | Already flagged by Gaia DR4 ($0.5\times$, `SB1`, uncorrected) |
| **`3`** | 288 | 281 | 271 | $0.72\sigma$ | 24.4 | Already flagged by Gaia DR4 ($2\times$, `SB1`, uncorrected) |
| **`-2` (`SB2`)** | **121** | **112** | **106** | **$0.87\sigma$** | **104.0** | **`SB2`, outside the flag's scope** ($103$ at $0.5\times$, $9$ at $2\times$ within $5\sigma$) |
| **`0`** | 87 | 39 | 39 | $33.1\sigma$ | 13.0 | Mostly non-harmonic, low-significance `SB1` orbits (39 exact residuals: all `SB1`, median sig $= 11.31$, median $\sigma_r = 0.00010$ vs. $0.00006$ for flags 2/3) |
| **`1`** | 6 | 1 | 1 | $118.5\sigma$ | 9.8 | Mostly non-harmonic, low-significance `SB1` orbits |
| **Total** | **758** | **681** | **653** | — | — | — |

![Gaia DR4 Period-Alias Landscape and SB2 Aliases](outputs/figures/fig1_gaia_dr4_alias_landscape.png)
*Figure 1: Independent audit of the 7,896 spectroscopic (`SB1`/`SB2`) eclipsing binaries in ESA Gaia DR4. (A) $P_{\mathrm{EB}}$ vs. $P_{\mathrm{SB}}$ showing the $2\times$ and $0.5\times$ harmonic ridges (`TIC 407152808` starred). (B) $\log_2(P_{\mathrm{EB}}/P_{\mathrm{SB}})$ distribution and `SB1` vs. `SB2` alias rates (inset: $15.6\%$ of `SB2` binaries fall in the $0.5\times$ ridge—$3.5\times$ higher than `SB1`). (C) Inverted Gaia DR4 eclipse depth-ratio distributions ($d_{\mathrm{sec}}/d_{\mathrm{prim}}$ median $0.028$ for $0.5\times$ vs. $0.816$ for $2\times$). (D) Exact ($<5\sigma_r$) harmonic-alias counts ($N = 681$) broken down by Gaia DR4 flag coverage, highlighting the 112 `SB2` aliases outside the flag's scope.*

### 2.2 Photometric Failure Modes
* **$0.5\times$ aliases** occur predominantly in circular, near-equal-depth binaries (especially `SB2` twins: $108/693 = 15.58\%$ in the loose window; $103$ within $5\sigma_r$), where primary and secondary eclipses are folded onto a single dip (median $d_{\mathrm{sec}}/d_{\mathrm{prim}} = 0.028$, $45.6\%$ fitted as `ONEGAUSSIAN`).
* **$2\times$ aliases** occur in systems with shallow/undetected secondaries in Gaia $G$, where doubling $P$ splits identical primary eclipses across $\phi = 0$ and $\phi = 0.5$ (median $d_{\mathrm{sec}}/d_{\mathrm{prim}} = 0.816$, $73.9\%$ `TWOGAUSSIANS`).
* **`ELLIPSOIDAL` models** ($N = 279$) show **zero** $0.5\times$ or $2\times$ aliases because ellipsoidal variability locks the orbital frequency.

---

## 3. NASA TESS Ground-Truth Verification (Convenience Sample, $N = 28$)

**Sample selection:** We cross-matched the $758$ loose-window systems against TIC v8.2 ($756/758$ matched) and static NASA MAST TESS light-curve manifests for Sectors 80–86 and 109 (`SPOC` 120s and `TESS-SPOC` FFI, selecting bright targets with $P_{\max} < 13\text{ d}$, mostly single-sector). This is a **footprint convenience sample ($N = 28$, $G = 9.50\text{–}12.83$)** rather than a random all-sky sample; accordingly, all fractions are reported with Clopper–Pearson 95% binomial confidence intervals.

All eclipse depths were measured relative to immediate flanking local shoulders ($[2.2\,w, 4.5\,w]$) to eliminate ellipsoidal modulation bias, with eccentric-secondary exclusion windows scaled dynamically to $2.2\times$ eclipse duration (`scripts/02b_refine_tess_verdicts.py`).

| Gaia DR4 Class (Exact $<5\sigma_r$ vs. Non-Harmonic) | $N_{\mathrm{TESS}}$ | `NSS_SB_TRUE` (`EB` Aliased) | `EB_PHOT_TRUE` (`SB` Aliased) | `EQUAL_DEPTH_TWIN` | Non-Harmonic ($z \ge 5\sigma$) |
| :--- | ---: | ---: | ---: | ---: | ---: |
| **$0.5\times$ Exact ($<5\sigma_r$)** | 19 | **12** (12/12 resolved: 100%, 95% CI $[73.5\%, 100\%]$) | **0** | 7 (6 `SB2`, 1 `SB1`) | — |
| **$2\times$ Exact ($<5\sigma_r$)** | 7 | **6** (6/7: 85.7%, 95% CI $[42.1\%, 99.6\%]$) | **1** (1/7: 14.3%, 95% CI $[0.4\%, 57.9\%]$) | 0 | — |
| **Non-harmonic low-sig `SB1` ($z \ge 5\sigma$)** | 2 | — | — | — | **2** (`TIC 280190869`, `TIC 374029043`) |
| **Total Verified** | **28** | **18** | **1** | **7** | **2** |

![NASA TESS Verification Gallery](outputs/figures/fig2_tess_alias_verification_gallery.png)
*Figure 2: Six representative NASA TESS phase-folded ground-truth verifications. Top-right (`TIC 266140785`, red): Gaia DR4 `SB1` $0.5\times$ period alias (`flag = 3`), where TESS Sector 86 shows a $23.5\%$ alternating depth difference at $P_{\mathrm{EB}} = 4.2475\text{ d}$ ($p = 3.3 \times 10^{-47}$). Bottom-center & bottom-right: not covered by the flag (`flag = -2`) `SB2` $0.5\times$ aliases confirmed by TESS odd-even depth asymmetries.*

### Individual Notes on `TIC 266140785` and `TIC 374029043`
* **`TIC 266140785` (`SB1` $0.5\times$ Alias, With an Earlier Hint):** `SB1`, `flag = 3`, $P_{\mathrm{EB}} = 4.2475\text{ d}$, $P_{\mathrm{SB}} = 2.1241\text{ d}$ ($z = 1.89\sigma$). TESS Sector 86 shows alternating depths of $10.53\%$ vs. $13.77\%$ ($23.5\%$ relative difference; uncorrelated Welch $p = 3.3 \times 10^{-47}$, which overstates formal significance due to time-correlated noise). Measuring the mid-time and depth of each eclipse individually, without phase folding (`scripts/07_gaia_epoch_rv_check.py`), gives $9.61\text{–}9.84\%$ (4 eclipses) vs. $11.83\text{–}12.67\%$ (3) in S19, $9.47\text{–}9.75\%$ (4) vs. $12.61\text{–}13.19\%$ (6) in S59, and $10.29\text{–}10.36\%$ (2) vs. $13.75\text{–}14.04\%$ (3) in S86: the depths alternate with non-overlapping ranges in all three sectors ($P = 4.24751\text{ d}$; `scripts/02c`, which measures 15 eclipses in S59 and S86 at predicted times, reaches the same conclusion). This strongly supports `vari_eclipsing_binary` holding the true orbital period while Gaia DR4's `nss_two_body_orbit` `SB1` period is halved. With the phase locked to the TESS eclipses, a circular orbit fits the 28 Gaia DR4 epoch radial velocities with $\chi^2 = 43.4$ at $4.2475\text{ d}$ vs. $191.7$ at $2.1238\text{ d}$. The RVs alone are not decisive: an eccentric ($e \approx 0.6$) half-period orbit reaches $\chi^2 = 41.0$, and the RVs cover only phases $0.07\text{–}0.56$. The deciding evidence is the depth alternation. Prior records: `nss_two_body_orbit` also lists an `EclipsingBinary` solution at $4.24749\text{ d}$ and a $\sim 600\text{ d}$ astrometric orbit for this source, and the NASA S86 DV report records a significant odd–even depth difference. The sector-to-sector difference in absolute depth is not explained here, and radial velocities at the missing phases are needed for further confirmation. **Earlier hint:** VSX lists $2.12368\text{ d}$, but its source, [Poleski et al. (2010)](https://arxiv.org/abs/1006.2139), already marked different primary and secondary depths at twice that period (`P&S`). Our result confirms that 2010 hint and is not a new discovery. The star is not in the vetted Kostov et al. (2025) tables or Vrancken et al. (2026).
* **`TIC 374029043` (Low-Significance Non-Harmonic `SB1` Orbit, NOT an Exact Alias):** `SB1`, `flag = 1`, $P_{\mathrm{EB}} = 4.6073\text{ d}$, $P_{\mathrm{SB}} = 2.2962\text{ d}$. Its ratio deviates from $2.0$ by $36.6\sigma$ with a low-significance, high-eccentricity RV fit (`significance = 5.4`, $e = 0.72$). It is automatically excluded by our $<5\sigma_r$ cut. TESS confirms the true period is $4.607\text{ d}$ via alternating eclipse morphology (V-shaped vs. flat-bottomed).

---

## 4. Re-analysis Case: `TIC 407152808` (`Gaia DR4 530875416833052800`)

**Not a new discovery:** this star was already listed before DR4 under its own name, in IJspeert et al. (2024) and at $3.841984\text{ d}$ in Vrancken et al. (2026), and NASA DV reports already record its secondary eclipse. What we add is a more precise 7-sector period and an independent re-measurement.

Live multi-catalog checks (`scripts/05_catalog_audit.py`, with positive controls and strict HTTP/XML validation) confirm `TIC 407152808` (`TYC 4299-01652-1`, $G = 10.34$) is absent from the following sources: Gaia DR3 (`NOT_AVAILABLE`, `non_single_star = 0`, `teff_gspphot = null`), Kostov et al. (2025) *TESS Ten Thousand Catalog* (VizieR `J/ApJS/279/50`: 0 hits within 120″ in the validated EB catalogs `table3` [7,936 new] and `table4` [2,065 known]; positive control `TIC 8636` = 1 hit. In the unvetted candidate list `table2` [872,720 rows], there is 0 exact TIC match, though two faint neighbors lie within 120″: `TIC 407152789` at 46.1″ and `TIC 407152799` at 60.0″, both $T = 14.73$. Folding the 4-sector QLP light curve of `TIC 407152799` (`S52, 58, 85, 86`; $32,689$ points, `scripts/05_catalog_audit.py`) on `TIC 407152808`'s ephemeris confirms that it is the same blended eclipse signal: a strong apparent normalized flux drop of $81.36\%$ ($\mathrm{SNR} = 243.9$) at $\phi = 0.0$ and $6.92\%$ ($\mathrm{SNR} = 33.2$) at $\phi = 0.5$, with no dips at control phases $0.20, 0.35, 0.65, 0.80$ ($-2.05\%$ to $-0.45\%$; the inflated apparent depth reflects flux from the bright target bleeding into the faint neighbor aperture; `TIC 407152789` has no public light curve)), Prša et al. (2022) TESS-EBs (`hlsp_tess-ebs` S1–S26, 4,584 rows: 0 hits), live AAVSO VSX (`vsx.aavso.org` VOTable, 60″ cone: 0 hits; positive control Algol = 1 hit), and ExoFOP-TESS (0 TOI/CTOI). It is listed in Gaia DR4 as `VARIABLE`/`ECL` (`vari_eclipsing_binary`: $P_{\mathrm{EB}} = 7.683970\text{ d}$, `flag = 3`) and `SB1` (`nss_two_body_orbit`: $P_{\mathrm{SB}} = 3.841995 \pm 0.000050\text{ d}$, $K_1 = 37.90 \pm 0.39\text{ km s}^{-1}$, $e = 0.018 \pm 0.011$; `nss_masses`: $M_1 = 2.17\,M_\odot$, $M_2 \ge 0.535\,M_\odot$).

From all $7$ TESS-SPOC sectors (`S18, 24, 52, 58, 78, 85, 86`; $41,715$ points; 5.13-year baseline, `scripts/03_tic407152808_deep_dive.py`):

| Parameter | This Work (NASA TESS, 7 Sectors) | ESA Gaia DR4 (`SB1` / `EB`) | Notes |
| :--- | :--- | :--- | :--- |
| **Orbital Period $P$** | **$3.8419607 \pm 0.0000004\text{ d}$** | $3.841995 \pm 0.000050\text{ d}$ / $7.683970\text{ d}$ | $0.69\sigma$ agreement; $141\times$ higher precision; corrects $2.00001\times$ `EB` alias |
| **Reference Epoch $T_0$** | $\mathrm{BJD}\ 2458791.594025 \pm 0.000140$ | — | 40 complete primary eclipses ($\chi^2_{\mathrm{red}} = 1.10$) |
| **Timing Scatter (200 s)** | O–C RMS $= 0.38\text{ min}$ (med. err $0.29\text{ min}$) | — | Formal uncertainties calibrated to empirical scatter |
| **Zero-Leakage Blind Test** | **RMS $= 0.68\text{ min}$, max $= 1.14\text{ min}$** | — | Train 2019–2022 (`S18–S58`, 25 ecl.) $\to$ Predict 2024 (`S78–S86`, 16 ecl.) |
| **Primary Eclipse (200 s)** | Trapezoid fit: $4.988 \pm 0.010\%$ ($T_{14}=5.83\text{ h}$); bottom median ($\lvert\phi\rvert<0.015$): $5.11\text{–}5.13\%$ | Folded at $2P$ | Ellipsoidal harmonic removed prior to fit |
| **Secondary Occultation** | **$0.269 \pm 0.006\%$ ($\mathrm{SNR} = 48.1$), $T_{14} = 5.85\text{ h}$** | **Not detected in Gaia DR4** | Flat-bottomed total occultation; $T_{14,\mathrm{sec}}/T_{14,\mathrm{prim}} = 1.003$ |
| **Secondary Phase / $e\cos\omega$** | $\phi_{\mathrm{sec}} = 0.50104 \pm 0.00023$; $e\cos\omega = +0.00163 \pm 0.00036\text{ (stat)} \pm 0.00006\text{ (fit-variant sys)}$ [conservative floor $\pm 0.0005$ $\to \pm 0.00062$] | $e = 0.018 \pm 0.011$ (`SB1`) | $0.0005$ floor corresponds to $\Delta\phi \approx 0.00032$ ($\sim 1.8\text{ min}$, comparable to max blind O–C $1.14\text{ min}$) as a phase-zero/spot buffer ($\sim 2.6\sigma$) |
| **Ellipsoidal Modulation** | **$0.327\%$ peak-to-trough** | **Not detected in Gaia DR4** | Locks orbital frequency at $P/2$ |
| **Companion $T_{\mathrm{eff},2}$** | **$3,548 \pm 55\text{ K}$** ($T_{\mathrm{eff},1}$ $\pm 53\text{ K}$ & depth-ratio $\pm 15\text{ K}$ in quadrature; excludes blackbody/M-dwarf systematics) | $M_2 \ge 0.535\,M_\odot$ | Early M-dwarf (sensitivity to Gaia DR4 GSP-Phot $7,833\text{ K}$: $3,557\text{ K}$; Gaia DR3 GSP-Phot has no value) |

*Note on odd-even residuals:* In-eclipse bottom medians ($|\phi| < 0.015$) on 200 s data differ by $0.020\%$ ($5.126\%$ vs. $5.106\%$; uncorrelated Welch $p = 2.5 \times 10^{-11}$, which overstates significance due to time-correlated noise). At $200\text{ ppm}$ ($0.4\%$ relative), this reflects minor sector crowding/baseline or spot systematics rather than a $2\times$ period.

![TIC 407152808 Deep-Dive](outputs/figures/fig3_tic407152808_deep_dive.png)
*Figure 3: Upgraded 7-sector TESS characterization of `TIC 407152808`. (A) Phase-folded 200 s light curve with $0.327\%$ ellipsoidal harmonic fit. (B) Ellipsoidal-detrended zoom on the $0.269\%$ flat-bottomed total secondary occultation ($\mathrm{SNR} = 48.1$, $T_{\mathrm{eff},2} \approx 3,548 \pm 55\text{ K}$). (C) Calibrated 40-eclipse O–C diagram ($\chi^2_{\mathrm{red}} = 1.10$, 200 s RMS $= 0.38\text{ min}$). (D) Zero-leakage 2-year blind forecast (RMS $= 0.68\text{ min}$, max $|O-C| = 1.14\text{ min}$).*

*(Prior record and error note: NASA TESS-SPOC DV reports on MAST already list this secondary eclipse at $0.300 \pm 0.015\%$ (S58), $0.243 \pm 0.020\%$ (S78), $0.305 \pm 0.023\%$ (S85) and $0.279 \pm 0.016\%$ (S86) (`scripts/08_spoc_dv_secondary.py`), so our measurement is an independent confirmation. The $\pm 0.006\%$ is a fit error; the $0.012\%$ scatter over 60 eclipse-free phases gives a significance of about $22$. The 40 Gaia DR4 epoch radial velocities match the TESS ephemeris with $\chi^2 = 27.7$ (37 d.o.f.) and a phase offset of $0.001$ ($\chi^2 = 6740$ at $2P$), consistent with its existing listing as the eclipse host.)*

---

## 5. Standalone End-to-End Reproducibility

From a fresh clone, all scripts run standalone against live ESA Gaia DR4 TAP, static NASA MAST TESS FITS archives (re-analyzing the 28 pre-selected benchmark targets listed in `outputs/tess_benchmark_urls.csv`; the initial footprint selection from the 758 loose-window systems against MAST manifests is outside `reproduce_all.py`), live AAVSO VSX (`vsx.aavso.org`), ExoFOP-TESS, Kostov et al. (2025) (`J/ApJS/279/50`), and Prša et al. (2022) TESS-EBs:

```bash
pip install -r requirements.txt
python reproduce_all.py
```

### Repository Scripts & Outputs
* `scripts/01_download_gaia_dr4_catalog.py` — Queries ESA Gaia DR4 TAP in 10 indexed chunks (with `MAXREC = 5000` truncation guard) and computes formal period-error $z$-scores (`outputs/gaia_dr4_sb_eb_harmonic_aliases.csv`, `outputs/dr4_alias_summary.json`).
* `scripts/02a_fetch_and_verify_tess.py` — Downloads static NASA MAST TESS FITS light curves using `outputs/tess_benchmark_urls.csv` (or auto-fetches static MAST manifests) and runs initial BLS/phase analysis.
* `scripts/02b_refine_tess_verdicts.py` — Applies local-shoulder baseline calibration, duration-scaled eclipse-wing exclusion, and $<5\sigma_r$ filtering (`outputs/tess_alias_verification_refined.csv`).
* `scripts/02c_tic266140785_per_eclipse.py` — Measures individual eclipse depths of `TIC 266140785` in Sectors 59 and 86 (`outputs/tic266140785_per_eclipse_depths.csv`).
* `scripts/03_tic407152808_deep_dive.py` — Runs the 7-sector TESS deep-dive, zero-leakage blind forecast, calibrated 40-eclipse ephemeris, $e\cos\omega$ systematic error test, and TESS-bandpass Planck $T_{\mathrm{eff},2}$ (`outputs/tic407152808_upgraded_metrics.json`, `outputs/primary_eclipses_calibrated.csv`).
* `scripts/04_generate_figures.py` — Regenerates all three 300-DPI figures (`outputs/figures/fig1–fig3`).
* `scripts/05_catalog_audit.py` — Live-verifies Gaia DR3 (`I/355/gaiadr3` + TAP), Gaia DR4, AAVSO VSX (`vsx.aavso.org`, with Algol positive control), ExoFOP-TESS, Kostov et al. (2025) (`J/ApJS/279/50`, with `TIC 8636` positive control), and Prša et al. (2022) TESS-EBs (`outputs/catalog_audit_tic407152808.json`).
* `scripts/06_tic407152808_per_secondary.py` — Measures each `TIC 407152808` secondary eclipse individually (all 25 at $0.20\text{–}0.37\%$; mean of 295 control-phase measurements $0.002\%$; `outputs/tic407152808_per_secondary_depths.csv`).
* `scripts/07_gaia_epoch_rv_check.py` — Checks both stars with Gaia DR4 epoch radial velocities and 22 individual `TIC 266140785` eclipses in S19, S59 and S86 (`outputs/gaia_epoch_rv_check.json`).
* `scripts/08_spoc_dv_secondary.py` — Retrieves the prior NASA DV records of the `TIC 407152808` secondary eclipse.
* `scripts/09_unlisted_sb2_periods.py` — **Main result.** Measures and judges the 14 `SB2` systems without a matching prior period (`outputs/sb2_unlisted_tess_eclipses.csv`, `outputs/sb2_unlisted_tess_summary.csv`; about 1 minute). Its input, the prior-catalogue table `outputs/sb2_112_prior_catalogs.csv`, is a saved query result.

---

## References

* ESA Gaia Collaboration (2026), *Gaia Data Release 4 (DR4)*, released 2026 December 2, https://www.cosmos.esa.int/web/gaia/data-release-4.
* Hełminiak, K. G., et al. (2021), *Orbital and physical parameters of eclipsing binaries from the ASAS catalogue – XII*, arXiv:2110.05961.
* IJspeert, L. W., et al. (2024), *Statistical view of orbital circularisation with 14 000 characterised TESS eclipsing binaries*, A&A, 691, A242.
* Kostov, V. B., et al. (2025), *The TESS Ten Thousand Catalog*, arXiv:2506.05631.
* Paegert, M., et al. (2021), *TESS Input Catalog Version 8.2 (TIC v8.2)*, arXiv:2108.04778.
* Poleski, R., et al. (2010), arXiv:1006.2139.
* Prša, A., et al. (2022), *TESS Eclipsing Binary Stars. I.*, ApJS, 258, 16.
* Ricker, G. R., et al. (2015), *Transiting Exoplanet Survey Satellite (TESS)*, JATIS, 1, 014003.
* Vrancken, J., et al. (2026), *OBAF Eclipsing Binary Catalog*, Zenodo 20123193.
