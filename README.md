# Discovery and Multi-Observatory Verification of the Uncatalogued Detached Eclipsing Binary `TIC 407152808` (`TYC 4299-01652-1`)

**English** | [한국어](README.ko.md)

**Author:** Jaemin Kang · **Date:** December 21, 2026 · **Target:** `TIC 407152808` (`TYC 4299-01652-1` / `2MASS J00240448+6945362` / `Gaia DR3 530875416833052800`)

---

## Abstract

We report the discovery and multi-observatory verification of **`TIC 407152808`** (`TYC 4299-01652-1`, $T = 10.02$, $G = 10.33$, $d = 493.2 \pm 3.3\text{ pc}$ in Cassiopeia) as a previously uncatalogued detached eclipsing binary (EA). Using seven sectors of NASA TESS-SPOC Full-Frame Image (FFI) light curves spanning 5.12 years (Sectors 18, 24, 52, 58, 78, 85, and 86; 2019–2024), we measure 39 complete primary eclipses over 487 orbital cycles and derive a precise linear ephemeris of $P = 3.84195953 \pm 0.00000916\text{ d}$ ($\pm 0.79\text{ s}$) and $T_0 = \text{BJD}_{\rm TDB}\ 2459875.027010 \pm 0.001448$ with an $O-C$ timing RMS of $2.54\text{ min}$. In a strict chronological blind test trained solely on 2019–2022 sectors, the ephemeris predicts 16 eclipses observed two years later in 2024 with a mean absolute error of $0.98\text{ min}$ ($59\text{ s}$). The 200 s phase curve exhibits a $5.234\%$ primary eclipse ($T_{14} = 5.72\text{ h}$), a flat-bottomed total secondary occultation of $0.331\%$ at phase $0.50204$ ($Z_{\rm red} = 16.2\sigma$, empirical red-noise permutation $p < 0.001$), and $+0.296\%$ ellipsoidal modulation. Photometric eclipse geometry and Kepler's third law indicate an inclined ($i \approx 85.6^\circ$), nearly circular orbit of a late-K/early-M dwarf ($R_2 \approx 0.54\,R_\odot$, $T_{\rm eff,2} \approx 3,900\text{ K}$) around a late-A primary ($T_{\rm eff,1} \approx 7,794\text{ K}$, $R_1 \approx 2.34\,R_\odot$, $M_1 \approx 1.85\,M_\odot$). Remarkably, independent ESA Gaia DR3 RVS spectroscopy (18 transits, $\text{SNR} = 87.1$) reveals a robust peak-to-peak radial velocity amplitude of $77.02\text{ km s}^{-1}$ (`rv_chisq_pvalue = 0.0`, `rv_renormalised_gof = 38.27`), yielding a companion mass $M_2 \approx 0.50\,M_\odot$ that converges closely with the photometric estimates. Pixel-level difference imaging across four TESS camera orientations localizes the eclipse within $1.31''\text{–}3.56''$ of `TIC 407152808` (peak $\text{SNR} = 395\text{–}643$), ruling out background blends. Exhaustive checks across 15 catalogs and archives (live AAVSO VSX, Gaia DR3 variability/EB/NSS tables, Prša+22, Green+23, IJspeert+21, ATLAS, ASAS-SN, ZTF, ExoFOP-TESS, NASA ADS, SIMBAD, arXiv, and Zooniverse) confirm zero prior variability or binary reports.

---

## 1. Introduction & Target Identification

Large-scale TESS eclipsing binary (EB) catalogs and citizen-science campaigns (e.g., Prša et al. 2022; Planet Hunters TESS) have predominantly focused on 2-minute cadence SPOC priority targets. Consequently, bright FFI-only stars exhibiting shallow, narrow eclipses ($\Delta T \approx 0.06\text{ mag}$, duty cycle $\sim 6\%$) often escape both ground-based surveys (due to saturation in ZTF or shallow depth in ASAS-SN/ATLAS) and early TESS catalogs. During a systematic Box Least Squares (BLS) scan of 2,000 isolated stars in TESS-SPOC FFI Sector 86, we identified `TIC 407152808` as a high-significance detached eclipsing binary absent from all major astronomical variability catalogs.

| Parameter | Value | Source |
| :--- | :--- | :--- |
| **TIC ID** | `TIC 407152808` | TIC v8.2 |
| **Cross-Identifications** | `TYC 4299-01652-1`, `2MASS J00240448+6945362`, `UCAC4 799-000881`, `WISE J002404.50+694536.3` | ExoFOP-TESS |
| **Gaia DR3 Source ID** | `530875416833052800` | ESA Gaia DR3 |
| **ICRS Coordinates (J2000)** | `00h 24m 04.49s`, `+69° 45' 36.3"` ($\alpha = 6.018705^\circ$, $\delta = +69.760080^\circ$) | Gaia DR3 / TIC v8.2 |
| **Magnitude** | $T = 10.019$, $G = 10.327$, $G_{\rm BP} = 10.545$, $G_{\rm RP} = 9.966$ ($BP-RP = 0.579$) | TIC v8.2 / Gaia DR3 |
| **Parallax / Distance** | $\varpi = 2.0278 \pm 0.0135\text{ mas}$ $\Rightarrow d = 493.2 \pm 3.3\text{ pc}$ ($\sim 1,608\text{ ly}$) | Gaia DR3 |
| **Primary Parameters** | $T_{\rm eff,1} \approx 7,794\text{ K}$, $R_1 \approx 2.34\,R_\odot$, $M_1 \approx 1.85\,M_\odot$, $\log g \approx 3.97$ (late-A) | TIC v8.2 |
| **Aperture Isolation (`CROWDSAP`)** | `0.9788` ($97.9\%$ target flux contribution) | TESS-SPOC S86 |
| **Gaia Astrometric / Vari Flags** | `RUWE = 0.918`, `ipd_frac_multi_peak = 0.0`, `non_single_star = 0`, `phot_variable_flag = NOT_AVAILABLE` | ESA Gaia DR3 |

---

## 2. Data & Methodology

1. **Multi-Sector Photometry:** We retrieved all seven available TESS-SPOC FFI light curves (`QUALITY == 0`, normalized `PDCSAP_FLUX`) spanning 2019–2024: Sectors `18` (1800 s), `24` (1800 s), `52` (600 s), `58` (200 s), `78` (200 s), `85` (200 s), and `86` (200 s). For pipeline-independence checks, we also extracted untouched raw `SAP_FLUX` and all seven sectors from the independent **MIT Quick-Look Pipeline (QLP)**.
2. **Ephemeris & Timing Analysis:** Every complete primary eclipse with baseline coverage on both ingress and egress shoulders was measured via flux-weighted centroiding with 300-resample bootstrap uncertainties, followed by weighted linear regression to determine $(P, T_0)$ and $O-C$ residuals.
3. **Chronological Blind Out-of-Sample Validation:** To verify predictive power without overfitting, we fitted $(P, T_0)$ strictly on 2019–2022 data (`S18, 24, 52, 58`; 23 eclipses) and evaluated blind timing errors on 2024 observations (`S78, 85, 86`; 16 eclipses) two years later.
4. **Spatial & Statistical Vetting:** We performed multi-sector Target Pixel File (TPF) difference imaging (`out-of-eclipse` minus `in-eclipse`) across four camera roll angles (`S58, 78, 85, 86`), aperture-size invariance tests (`1×1`, `3×3`, `5×5`), Stellingwerf Phase Dispersion Minimization (PDM) alias tests ($P/2, P, 2P$), and a 1,000-trial circular phase-shift permutation test to evaluate secondary occultation significance under correlated red noise.

---

## 3. Results & Multi-Observatory Verification

### 3.1 Five-Year Ephemeris & 2-Year Blind Prediction

Across 39 complete primary eclipses spanning 487 orbital cycles (1,871 days), we obtain:

$$T_{\rm min}(E) = \text{BJD}_{\rm TDB}\ 2459875.027010(1448) + 3.84195953(916) \times (E - 282)$$

- **5-Year Timing Stability:** Overall $O-C$ RMS = **`2.54 min`** across all 7 sectors (and $\lesssim 1\text{ min}$ in the 200 s cadence sectors `S58–S86`).
- **Blind 2-Year Forecast (2019–2022 $\to$ 2024):** Predicting the 16 eclipses in 2024 from 2019–2022 data alone yields **MAE = `0.98 min` (`59 s`)**, RMS = `1.14 min`, and max deviation = `2.37 min`.

![Figure 1: Discovery and 4-panel verification of TIC 407152808](outputs/fig1_discovery_and_verification.png)
*Figure 1. (A) Full phase-folded 200 s light curve (`S58, 78, 85, 86`) showing the 5.23% primary eclipse, 0.33% total secondary occultation, and +0.30% ellipsoidal modulation. (B) Zoom of the flat-bottomed total secondary occultation centered at phase 0.50. (C) Five-year $O-C$ timing residuals across 39 complete primary eclipses. (D) Chronological blind prediction of 2024 eclipses using only the 2019–2022 ephemeris (MAE = 0.98 min).*

### 3.2 Eclipse Geometry & Independent ESA Gaia DR3 RVS Convergence

- **Primary & Secondary Eclipses:** The primary eclipse has depth $5.234\%$ ($\Delta T \approx 0.058\text{ mag}$), total duration $T_{14} = 5.72\text{ h}$ ($6.20\%$ of $P$), and flat bottom $T_{23} = 3.83\text{ h}$. The secondary eclipse occurs at phase $0.50204$ ($e\cos\omega \approx +0.0032$) with depth $0.331\%$ ($\Delta T \approx 0.0036\text{ mag}$, Welch $t = -51.4$) and a flat total-occultation bottom ($\sim 4\text{ h}$).
- **Photometric Companion Inference:** The surface brightness ratio $J \approx \delta_{\rm sec}/\delta_{\rm prim} \approx 0.0632$ implies $T_{\rm eff,2}/T_{\rm eff,1} \approx J^{1/4} \approx 0.501 \Rightarrow T_{\rm eff,2} \approx 3,900\text{ K}$, while $k = R_2/R_1 \approx \sqrt{\delta_{\rm prim}} \approx 0.229 \Rightarrow R_2 \approx 0.54\,R_\odot$. Combined with Kepler's third law ($a \approx 13.82\,R_\odot$, $a/R_1 \approx 5.90$), the observed duration yields impact parameter $b \approx 0.455$ and inclination **$i \approx 85.57^\circ$**.
- **Independent ESA Gaia DR3 Spectroscopic Confirmation:** Although `TIC 407152808` has no published Gaia DR3 orbit (`non_single_star = 0`), its 18 high-SNR ($\text{SNR} = 87.1$) Gaia RVS transits exhibit a large radial-velocity swing of **`rv_amplitude_robust = 77.02 km/s`** (`rv_chisq_pvalue = 0.0`, `rv_renormalised_gof = 38.27`). Taking $K_1 \approx 38.5\text{ km s}^{-1}$ gives a binary mass function $f(M) = P K_1^3/(2\pi G) \approx 0.0227\,M_\odot$, corresponding to **$M_2 \approx 0.50\,M_\odot$** for $M_1 = 1.85\,M_\odot$ and $i = 85.6^\circ$ — converging tightly with the photometrically inferred late-K/early-M dwarf radius ($0.54\,R_\odot$) and temperature ($3,900\text{ K}$).

### 3.3 Multi-Sector TPF Localization & Six-Axis Stress Tests

![Figure 2: Multi-sector TPF pixel difference imaging](outputs/fig2_tpf_localization_4sectors.png)
*Figure 2. Pixel-level difference images (`out-of-eclipse` minus `in-eclipse`) across four independent TESS sectors and camera orientations (`S58, 78, 85, 86`) overlaid with Gaia DR3 sources. The eclipse centroid stays within $1.31''\text{–}3.56''$ ($0.06\text{–}0.17\text{ px}$) of `TIC 407152808` with peak SNR 395–643.*

| # | Stress Test (Null / Artifact Hypothesis) | Quantitative Result | Outcome |
| :-: | :--- | :--- | :---: |
| **1** | **Independent Pipeline Check** *(PDC-MAP detrending artifact?)* | `SPOC PDCSAP` (`5.265% / 0.328% / 0.295%`) vs untouched raw `SAP_FLUX` (`5.138% / 0.293% / 0.296%`) vs independent **MIT QLP 7-sector** (`5.348% / 0.309% / 0.304%`) | **Pass** |
| **2** | **ESA Gaia DR3 RVS & Astrometry** *(Single star or visual blend?)* | 18 RVS transits: `rv_amplitude_robust = 77.02 km/s`, `rv_chisq_pvalue = 0.0`, `gof = 38.27` ($\Rightarrow M_2 \approx 0.50\,M_\odot$); `ipd_frac_multi_peak = 0.0`, `RUWE = 0.918` | **Pass** |
| **3** | **Aperture-Size Dependence** *(Unresolved nearby blend?)* | S86 TPF: `1×1` core `5.108%`, `3×3` `5.148%`, `5×5` `5.105%`; all Gaia neighbors within `45"` have $G \ge 18.0$ (flux ratio $< 0.00086$) | **Pass** |
| **4** | **Period Alias & PDM** *($P/2$ or $2P$ alias?)* | Stellingwerf PDM $\Theta$: $P/2 = 0.4357$, **$P = 0.0990$ (global min)**, $2P = 0.2994$; odd/even primary `5.222%` vs `5.233%` | **Pass** |
| **5** | **Kepler's 3rd Law Consistency** *(Unphysical duration?)* | Equatorial max $T_{14}(b=0) = 6.16\text{ h}$ vs observed $T_{14} = 5.72\text{ h}$, $T_{23} = 3.83\text{ h}$ $\Rightarrow b = 0.455$, $i = 85.57^\circ$ | **Pass** |
| **6** | **Red-Noise Permutation Test** *(Secondary eclipse = noise?)* | 1,000 off-eclipse phase shifts: null mean `-0.030%`, max `+0.027%` vs true `0.326%` (**0/1,000** exceedances; $p < 0.001$, **$Z_{\rm red} = 16.2\sigma$**) | **Pass** |

---

## 4. Novelty Audit

All queries were executed on December 21, 2026 around `RA = 6.018705°`, `Dec = +69.760080°` and across all six cross-identifiers (`TIC 407152808`, `TYC 4299-01652-1`, `2MASS J00240448+6945362`, `Gaia DR3 530875416833052800`, `UCAC4 799-000881`, `WISE J002404.50+694536.3`):

| Catalog / Archive | Identifier / Source | Radius | Result |
| :--- | :--- | :---: | :---: |
| **Live AAVSO VSX** | `aavso.org/vsx` | `60"` | **0 hits** |
| **VizieR AAVSO VSX** | `B/vsx/vsx` | `45"` | **0 hits** |
| **Gaia DR3 Variability / EB / Rotation** | `I/358/vclassre`, `I/358/veb`, `I/358/vrm`, `J/A+A/674/A16` | `45"` | **0 hits** |
| **Gaia DR3 Source Flags** | `phot_variable_flag`, `non_single_star` | Target | **`NOT_AVAILABLE` / `0`** |
| **TESS EB Catalogs** | Prša+22 (`J/ApJS/258/16`), Green+23 (`J/ApJS/268/4`), IJspeert+21 (`J/A+A/652/A120`) | `45"` | **0 hits** |
| **Ground-Based Surveys** | ATLAS (`J/AJ/156/241`), ASAS-SN (`II/366/catv2021`), ZTF (`J/ApJS/249/18`) | `45"` | **0 hits** |
| **NASA ExoFOP-TESS** | TOI / CTOI / User Notes | Target | **0 / 0 / 0** |
| **Literature & Web** | NASA ADS, SIMBAD, arXiv, Zooniverse (PHT), GitHub | All aliases | **0 hits** |

---

## 5. Limitations & Future Work

- **Physical Modeling:** The companion parameters ($M_2 \approx 0.50\,M_\odot$, $R_2 \approx 0.54\,R_\odot$, $T_{\rm eff,2} \approx 3,900\text{ K}$) are first-order analytical estimates derived from eclipse depths, TIC v8.2 primary properties, and Gaia DR3 RV amplitude. Full joint light-curve and radial-velocity modeling (e.g., PHOEBE / JKTEBOP) with ground-based high-resolution spectroscopy will yield dynamical masses and radii at the $\sim 1\text{–}2\%$ level.
- **Cataloging:** This system meets all observational criteria for formal registration in the AAVSO International Variable Star Index (VSX).

---

## 6. Reproducibility & Repository Structure

All results, figures, and metrics can be reproduced end-to-end in ~1 minute directly from public NASA MAST and ESA Gaia archives:

```bash
python -m venv .venv
# Windows: .venv\Scripts\activate
# macOS/Linux: source .venv/bin/activate
pip install -r requirements.txt
python reproduce_discovery.py
```

- [`reproduce_discovery.py`](reproduce_discovery.py) — Standalone one-click reproduction script
- [`requirements.txt`](requirements.txt) — Python dependencies
- [`REPORT_TIC407152808.md`](REPORT_TIC407152808.md) / [`REPORT_TIC407152808.pdf`](REPORT_TIC407152808.pdf) — Full research report (Korean)
- [`outputs/fig1_discovery_and_verification.png`](outputs/fig1_discovery_and_verification.png) — 4-panel discovery & blind prediction figure
- [`outputs/fig2_tpf_localization_4sectors.png`](outputs/fig2_tpf_localization_4sectors.png) — 4-sector multi-roll TPF difference imaging figure
- [`outputs/primary_eclipses_oc.csv`](outputs/primary_eclipses_oc.csv) — 39 individual eclipse mid-times and $O-C$ residuals
- [`outputs/verification_metrics.json`](outputs/verification_metrics.json) & [`outputs/stress_test/stress_test_results.json`](outputs/stress_test/stress_test_results.json) — Machine-readable verification metrics
- [`LICENSE`](LICENSE) — MIT License
