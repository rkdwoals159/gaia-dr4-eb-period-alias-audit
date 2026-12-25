<p align="right">
  <a href="README.md">English</a> | <b>한국어 (Korean)</b>
</p>

# ESA Gaia DR4 식쌍성의 SB2 주기 별칭 독립 점검 및 NASA TESS 검증 (`TIC 407152808` 심층 분석 포함)

**강재민 (Jaemin Kang)**  
*2026년 12월*

[![Data: ESA Gaia DR4](https://img.shields.io/badge/Data-ESA%20Gaia%20DR4%20(2026--12--02)-0b3d91.svg)](https://www.cosmos.esa.int/web/gaia/data-release-4)
[![Data: NASA TESS](https://img.shields.io/badge/Data-NASA%20TESS%20MAST-1a365d.svg)](https://archive.stsci.edu/missions-and-data/tess)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)

---

## 초록 (Abstract)

2026년 12월 2일 공개된 유럽우주국(ESA) **Gaia DR4**는 전천 측광 식쌍성 테이블(`gaiadr4.vari_eclipsing_binary`)과 독립 분광 이체 궤도 해(`gaiadr4.nss_two_body_orbit`, `SB1`/`SB2`)를 함께 제공한다. 두 테이블의 분광쌍성 교집합 전체($N = 7,896$)에서 $4,888$개($61.90\%$)는 $2\%$ 이내로 일치하며, $758$개($9.60\%$)가 $0.5\times$($428$개) 또는 $2\times$($330$개)의 $2\text{–}4\%$ 허용 구간에 놓인다. 여기에 주기 오차 기반 엄격 기준($|P_{\mathrm{EB}}/P_{\mathrm{SB}} - k| < 5\sigma_r$, $k \in \{0.5, 2.0\}$)을 적용하면 **$681$개의 통계적으로 정확한 고조파 별칭**($0.5\times$ $379$개, $2\times$ $302$개; $3\sigma_r$ 이내 $653$개)이 분리된다. Gaia DR4 내부 플래그(`frequency_rv_consistency_flag`)가 `SB1` 별칭 중 **$529$개**(`flag = 2, 3`, 느슨한 구간 $544$개)를 이미 표시(단, `vari_eclipsing_binary` 주기는 미교정)하고 있으며, `SB1`의 절반·2배 비율($4.2\%$·$4.0\%$)은 Gaia 연구진이 이미 보고하였다([Damerdji et al. 2026](https://arxiv.org/abs/2612.07386), 6.3.1절). 본 독립 점검은 이 플래그의 검사 대상이 아니었던 `SB2`를 직접 비교하여 **`SB2` 정확한 고조파 별칭 $112$개**(느슨한 구간 $121$개; $0.5\times$ $103$개, $2\times$ $9$개; SB 궤도 유의도 중앙값 $105.2$, 배수 이탈 중앙값 $0.69\sigma$)를 찾았다. 이들은 모두 `flag = -2`(비교할 시선속도 시계열 없음)이다. 반면 느슨한 구간 내 `flag = 0, 1` 천체($93$개)의 다수($53/93$)는 저유의도 비고조파 `SB1` 궤도(이탈 중앙값 $33\text{–}118\sigma$)였다. 또한 TESS 섹터 80–86 및 109에 포함된 밝은 편의 표본 $28$개($G = 9.50\text{–}12.83$, $P_{\max} < 13\text{일}$)를 국소 숄더 기준선 보정 TESS 광도곡선으로 검증한 결과, 정확한($<5\sigma_r$) 별칭 $26$개 중 $0.5\times$ 판별 가능 표본 $12/12$($100\%$, Clopper–Pearson 95% 신뢰구간 $[73.5\%, 100.0\%]$, 검사 대상 밖 `SB2` 6건 포함)은 `vari_eclipsing_binary`의 절반 주기 오류로, $2\times$ 표본 $6/7$($85.7\%$, 95% CI $[42.1\%, 99.6\%]$)은 `vari_eclipsing_binary`의 2배 오류로 확인되었다. 특히 **`TIC 266140785`(`SB1`, `flag = 3`; $1/7 = 14.3\%$, 95% CI $[0.4\%, 57.9\%]$)**에서는 $P_{\mathrm{EB}} = 4.2475\text{일}$에서 $23.5\%$의 교대 깊이 비대칭(상관 무시 Welch $p = 3.3 \times 10^{-47}$, 3장 주의 참고)이 검출되어, **Gaia DR4 `nss_two_body_orbit`의 `SB1` 궤도 자체가 $0.5\times$ 별칭 오류**임을 강하게 뒷받침한다(2019·2022·2024년 세 섹터 S19·S59·S86의 개별 식 22개에서 깊이 교대 일관, Gaia 개별 시선속도 28개와도 부합). 마지막으로 $2\times$ 별칭 대표 천체 **`TIC 407152808` (`Gaia DR4 530875416833052800`)**—이 천체의 식 신호 자체는 Gaia DR4에 올바르게 등재되기 전인 2025년 Kostov et al. (2025) 미검증 신경망 후보 목록(`table2`)에 60″ 이웃 별(`TIC 407152799`) 이름으로 먼저 포착되어 있었다—의 7개 TESS 섹터(5.13년) 정밀 분석을 통해 $P_{\mathrm{TESS}} = 3.8419607 \pm 0.0000004\text{일}$(Gaia DR4 `SB1`과 $0.69\sigma$ 일치, $141$배 정밀; 무누수 2년 블라인드 예측 RMS $= 0.68\text{분}$), NASA TESS-SPOC 자동 검증(DV) 보고서에 이미 기록된 2차 식의 독립 재측정값 $0.269 \pm 0.006\%$(피팅 오차 기준 $\mathrm{SNR} = 48.1$) 완전 2차 식(TIC v8.2 주성 온도 $T_{\mathrm{eff},1} = 7,794 \pm 220\text{ K}$ 및 깊이 비 오차 전파 TESS 대역 플랑크 적분 동반성 온도 $T_{\mathrm{eff},2} = 3,548 \pm 55\text{ K}$; 흑체/M형 왜성 모델 계통 오차 별도) 및 $0.327\%$ 타원체 변광을 규명하였다.

---

## 1. 연구 범위 및 기여

Gaia DR4(`2026-12-02`)는 이미 `gaiadr4.vari_eclipsing_binary`에 `frequency_rv_consistency_flag`를 포함하여 `SB1` 궤도에 대한 1차 주기 대조를 수행하였다. 따라서 본 연구는 "최초의 전천 감사"를 주장하지 않으며, Gaia DR4 공개 카탈로그 위에 다음 세 가지 구체적이고 검증 가능한 기여를 제시한다:

1. **Gaia 플래그의 검사 대상이 아닌 `SB2` 별칭 목록화:** 주기 오차 기반 엄격 기준($<5\sigma_r$)으로 저품질 `SB1` 잡음을 분리해, 고유의도 **`SB2` 고조파 별칭 $112$개**(느슨한 구간 $121$개, 엄격 기준 유의도 중앙값 $105$)를 찾음. 모두 `flag = -2`.
2. **TESS 독립 검증 및 `SB1` 궤도 오류 사례 1건 확인:** `SB2` 7건을 포함한 19개 정확 별칭 천체의 실제 주기를 TESS로 확정하고, `flag = 3`인 **`TIC 266140785`**에서 오히려 Gaia DR4 `SB1` 주기가 $0.5\times$ 별칭 오류임을 세 TESS 섹터의 개별 식 22개로 확인하고 Gaia 개별 시선속도로 보강.
3. **`TIC 407152808` 7섹터 정밀 특성 규명:** Gaia DR4 2배 별칭 교정, `SB1` 대비 $141$배 정밀한 궤도력, Gaia 개별 시선속도로 식의 주인 확인, 2차 식·타원체 변광 측정(2차 식은 NASA DV 보고서에 기존 기록 있음).

*(참고: [ESA 공식 데이터 모델 문서](https://gea.esac.esa.int/archive/documentation/GDR4/Gaia_archive/chap_datamodel/sec_dm_variability/ssec_dm_vari_eclipsing_binary.html)에 따르면 이 플래그는 변광 분석 과정에서 단일선 시선속도 관측만 남겨 만든 시계열로 계산한다. `-2`는 사용할 시선속도 시계열 없음, `-1`은 자료 부족으로 미계산, `0`은 불일치, `1`은 일치, `2`와 `3`은 2배 또는 절반 관계이다. 본 자료에서 `2`는 모두 $P_{\mathrm{EB}}/P_{\mathrm{SB}} \approx 0.5$, `3`은 모두 $\approx 2$에 대응한다. 따라서 `SB2`의 `-2`는 Gaia의 오류가 아니라 검사 범위 밖이라는 뜻이다.)*

---

## 2. 주기 오차 보정 Gaia DR4 별칭 분포 ($N = 7,896$)

`scripts/01_download_gaia_dr4_catalog.py`로 10개 인덱스 구간(`MAXREC = 5000` 잘림 방지 검사 포함)에서 전체 교집합 $7,896$건을 수집하고, 비율 $r = P_{\mathrm{EB}}/P_{\mathrm{SB}}$의 형식 오차 $\sigma_r = r\sqrt{(\sigma_f/f)^2 + (\sigma_P/P)^2}$ 및 $z_{\mathrm{alias}} = |r - k|/\sigma_r$를 계산하였다.

| `frequency_rv_consistency_flag` | 느슨한 구간 ($2\text{–}4\%$) | 엄격 기준 ($<5\sigma_r$) | 엄격 기준 ($<3\sigma_r$) | 이탈 중앙값 (느슨한 구간) | SB 유의도 중앙값 (느슨한 구간) | 경험적 해석 |
| :---: | ---: | ---: | ---: | ---: | ---: | :--- |
| **`2`** | 256 | 248 | 236 | $0.72\sigma$ | 29.4 | Gaia DR4 기표시 ($0.5\times$, `SB1`, 주기 미교정) |
| **`3`** | 288 | 281 | 271 | $0.72\sigma$ | 24.4 | Gaia DR4 기표시 ($2\times$, `SB1`, 주기 미교정) |
| **`-2` (`SB2`)** | **121** | **112** | **106** | **$0.87\sigma$** | **104.0** | **검사 대상 밖 `SB2`** ($5\sigma$ 이내 $0.5\times$ 103건, $2\times$ 9건) |
| **`0`** | 87 | 39 | 39 | $33.1\sigma$ | 13.0 | 다수가 저유의도 비고조파 `SB1` 궤도 (잔여 39개: 전원 `SB1`, 유의도 중앙값 $11.31$, $\sigma_r$ 중앙값 $0.00010$ 대 플래그 2/3의 $0.00006$) |
| **`1`** | 6 | 1 | 1 | $118.5\sigma$ | 9.8 | 다수가 저유의도 비고조파 `SB1` 궤도 |
| **합계** | **758** | **681** | **653** | — | — | — |

![Gaia DR4 주기 별칭 분포와 SB2 별칭](outputs/figures/fig1_gaia_dr4_alias_landscape.png)
*그림 1: ESA Gaia DR4 분광 식쌍성 7,896개 독립 점검. (A) $P_{\mathrm{EB}}$ 대 $P_{\mathrm{SB}}$ 및 `TIC 407152808`(별표). (B) $\log_2(P_{\mathrm{EB}}/P_{\mathrm{SB}})$ 분포와 SB1 대 SB2 별칭률(SB2의 15.6%가 0.5배 구간). (C) 역전된 깊이 비 분포(0.5배 0.028 대 2배 0.816). (D) 엄격 기준($<5\sigma_r$) 681건의 플래그 분포와 검사 대상 밖 SB2 112건.*

---

## 3. NASA TESS 독립 검증 (편의 표본, $N = 28$)

**표본 선택 조건:** $758$개 느슨한 구간 천체를 TIC v8.2($756/758$ 매칭) 및 TESS 섹터 80–86·109 정적 아카이브(`SPOC` 120초 및 `TESS-SPOC` FFI, $P_{\max} < 13\text{일}$, 대부분 단일 섹터)와 대조해 확보한 **밝은 편의 표본($N = 28$, $G = 9.50\text{–}12.83$)**이다. 무작위 전천 대표 표본이 아니므로 모든 비율에 Clopper–Pearson 95% 이항 신뢰구간을 병기한다.

타원체 변광 혼입을 막기 위해 국소 숄더 기준선($[2.2\,w, 4.5\,w]$)을 사용하고, 식 지속시간에 비례($2.2\times T_{14}$)해 편심 2차 식 제외 구간을 동적 설정하였다(`scripts/02b_refine_tess_verdicts.py`).

| Gaia DR4 분류 (엄격 $<5\sigma_r$ 대 비고조파) | TESS 수 | `NSS_SB_TRUE` (`EB` 오류) | `EB_PHOT_TRUE` (`SB` 오류) | `EQUAL_DEPTH_TWIN` | 비고조파 ($z \ge 5\sigma$) |
| :--- | ---: | ---: | ---: | ---: | ---: |
| **$0.5\times$ 엄격 ($<5\sigma_r$)** | 19 | **12** (판별 12/12: 100%, 95% CI $[73.5\%, 100\%]$) | **0** | 7 (`SB2` 6, `SB1` 1) | — |
| **$2\times$ 엄격 ($<5\sigma_r$)** | 7 | **6** (6/7: 85.7%, 95% CI $[42.1\%, 99.6\%]$) | **1** (1/7: 14.3%, 95% CI $[0.4\%, 57.9\%]$) | 0 | — |
| **비고조파 저유의도 `SB1` ($z \ge 5\sigma$)** | 2 | — | — | — | **2** (`TIC 280190869`, `TIC 374029043`) |
| **합계** | **28** | **18** | **1** | **7** | **2** |

![NASA TESS 독립 검증 갤러리](outputs/figures/fig2_tess_alias_verification_gallery.png)
*그림 2: NASA TESS 위상 접합 독립 검증 대표 사례 6건. 우상단 `TIC 266140785`(적색)는 `flag=3`인 Gaia DR4 `SB1` 궤도 자체가 0.5배 별칭 오류로 판단되는 사례이며(그림은 S86), 하단 중앙·우측은 검사 대상 밖(`flag=-2`) `SB2` 0.5배 별칭 검증 사례이다.*

* **`TIC 266140785` (확인된 `SB1` $0.5\times$ 별칭):** `SB1`, `flag = 3`, $P_{\mathrm{EB}} = 4.2475\text{일}$, $P_{\mathrm{SB}} = 2.1241\text{일}$($z = 1.89\sigma$). TESS에서 $10.53\%$ 대 $13.77\%$($23.5\%$ 상대 차; 시계열 상관을 무시한 Welch $p = 3.3 \times 10^{-47}$는 유의도를 과대평가하나, S86 단일 섹터 위상 접합값)의 교대 깊이 비대칭이 나타난다. 위상 접합과 점 단위 $p$값에 의존하지 않도록 개별 식의 중심 시각과 깊이를 각각 측정한 결과(`scripts/07_gaia_epoch_rv_check.py`), S19에서 $9.61\text{–}9.84\%$(4개) 대 $11.83\text{–}12.67\%$(3개), S59에서 $9.47\text{–}9.75\%$(4개) 대 $12.61\text{–}13.19\%$(6개), S86에서 $10.29\text{–}10.36\%$(2개) 대 $13.75\text{–}14.04\%$(3개)로 세 섹터 모두 깊이 범위가 겹치지 않고 번갈아 나타났다($P = 4.24751\text{일}$; 예측 시각 기준으로 잰 `scripts/02c`의 S59·S86 15개도 같은 결론). 이는 `vari_eclipsing_binary` 주기가 참이고 `SB1` 주기가 절반 별칭임을 강하게 뒷받침한다. Gaia DR4 개별 시선속도 28개를 TESS 식 시각에 위상 고정한 원 궤도로 맞추면 $\chi^2 = 43.4$($4.2475\text{일}$) 대 $191.7$($2.1238\text{일}$)이다. 단, 절반 주기도 $e \approx 0.6$의 편심 궤도로는 $\chi^2 = 41.0$까지 맞고, 시선속도가 위상 $0.07\text{–}0.56$에만 있어 시선속도 단독으로는 판별되지 않는다. 결정 근거는 깊이 교대이다. 기존 기록: Gaia DR4 `nss_two_body_orbit`에는 이 별의 `EclipsingBinary` 해($4.24749\text{일}$)와 약 $600\text{일}$ 측성 궤도도 함께 있으며, NASA S86 DV 보고서도 홀짝 깊이 차이를 유의하게 기록했다. 섹터 간 절대 깊이 차이의 원인은 규명하지 않았고, 나머지 위상의 시선속도 관측이 추가 확인에 필요하다. VSX와 Kostov+2025·IJspeert+2024 목록은 서버 장애로 대조하지 못했다.
* **`TIC 374029043` (저유의도 비고조파 `SB1`, 별칭 제외):** `flag = 1`, `significance = 5.4`, $e = 0.72$, 정확한 $2\times$에서 $36.6\sigma$ 이탈해 $<5\sigma_r$ 기준에서 자동 제외된다. TESS에서 V자형 대 평탄 바닥의 식 모양 차이로 실제 주기 $4.607\text{일}$이 지지된다.

---

## 4. 대표 심층 분석: `TIC 407152808` (`Gaia DR4 530875416833052800`)

실시간 다중 카탈로그 감사(`scripts/05_catalog_audit.py`, HTTP/XML 엄격 검증 및 양성 대조군 포함) 결과 `TIC 407152808`($G = 10.34$)은 Gaia DR3(`NOT_AVAILABLE`, `non_single_star = 0`, `teff_gspphot = null`), Kostov+2025 *TESS Ten Thousand Catalog*(VizieR `J/ApJS/279/50`: 검증·확정 목록 `table3`[7,936행]·`table4`[2,065행]는 TIC 일치 및 120″ 반경 모두 0건; 대조군 `TIC 8636` = 1건. 미검증 후보 목록 `table2`[872,720행]는 대상 별 TIC 일치 0건이나 120″ 이내에 어두운 이웃 2개—`TIC 407152789` 46.1″, `TIC 407152799` 60.0″, 모두 $T=14.73$—가 등재됨. 이 중 `TIC 407152799`의 4개 섹터 QLP 광도곡선(`S52, 58, 85, 86`; 32,689점)을 `TIC 407152808` 궤도력으로 접은 결과(`scripts/05_catalog_audit.py`), 위상 $0.0$에서 $81.36\%$($\mathrm{SNR}=243.9$), 위상 $0.5$에서 $6.92\%$($\mathrm{SNR}=33.2$)의 뚜렷한 감광이 나타나고 대조 위상 4곳($0.20, 0.35, 0.65, 0.80$)은 감광 없음($-2.05\%\text{–}-0.45\%$)으로 확인되어 **대상 별의 식 신호가 이웃 별 개구로 혼입된 동일 신호임이 확정**되었다(과장된 깊이는 어두운 이웃에 밝은 대상 별의 광량이 섞인 효과이며, `TIC 407152789`는 공개 광도곡선 없음)), Prša+2022 TESS-EBs(`hlsp_tess-ebs` S1–26, 4,584행: 0건), 실시간 AAVSO VSX(`vsx.aavso.org` VOTable 60″ 반경 0건; 대조군 Algol = 1건), ExoFOP-TESS(0건)에 미등재되어 있으며, Gaia DR4에 `vari_eclipsing_binary`($7.683970\text{일}$, `flag = 3`) 및 `nss_two_body_orbit` `SB1`($3.841995 \pm 0.000050\text{일}$, $K_1 = 37.90 \pm 0.39\text{ km/s}$, $e = 0.018 \pm 0.011$; `nss_masses`: $M_1 = 2.17\,M_\odot$, $M_2 \ge 0.535\,M_\odot$)로 등재되어 있다.

7개 TESS-SPOC 섹터(`S18, 24, 52, 58, 78, 85, 86`; 41,715점, 5.13년, `scripts/03_tic407152808_deep_dive.py`) 분석 결과:

| 항목 | 본 연구 (NASA TESS 7개 섹터) | ESA Gaia DR4 (`SB1` / `EB`) | 비고 |
| :--- | :--- | :--- | :--- |
| **공전 주기 $P$** | **$3.8419607 \pm 0.0000004\text{일}$** | $3.841995 \pm 0.000050\text{일}$ / $7.683970\text{일}$ | `SB1`과 $0.69\sigma$ 일치, $141$배 정밀; `EB` 2배 별칭 교정 |
| **기준 시각 $T_0$** | $\mathrm{BJD}\ 2458791.594025 \pm 0.000140$ | — | 완전 1차 식 40회 ($\chi^2_{\mathrm{red}} = 1.10$) |
| **식 시각 정밀도 (200초)** | O–C RMS $= 0.38\text{분}$ (오차 중앙값 $0.29\text{분}$) | — | 경험적 산포에 맞춘 오차 보정 |
| **무누수 블라인드 예측** | **RMS $= 0.68\text{분}$, 최대 $1.14\text{분}$** | — | 2019–2022(`S18–58`, 25회) 학습 $\to$ 2024(`S78–86`, 16회) 예측 |
| **1차 식 깊이 (200초)** | 사다리꼴 피팅: $4.988 \pm 0.010\%$ ($T_{14}=5.83\text{h}$); 바닥 중앙값($\lvert\phi\rvert<0.015$): $5.11\text{–}5.13\%$ | $2P$로 오접합 | 타원체 조화 성분 제거 후 산출 |
| **2차 식 (완전 엄폐)** | **$0.269 \pm 0.006\%$ ($\mathrm{SNR}=48.1$), $T_{14}=5.85\text{h}$** | **Gaia DR4 미검출** | 평탄 바닥 완전 엄폐; $T_{14,\mathrm{sec}}/T_{14,\mathrm{prim}} = 1.003$ |
| **2차 식 위상 / $e\cos\omega$** | $\phi_{\mathrm{sec}} = 0.50104 \pm 0.00023$; $e\cos\omega = +0.00163 \pm 0.00036\text{ (통계)} \pm 0.00006\text{ (피팅 변형)}$ [보수 하한 $\pm 0.0005$ 적용 시 $\pm 0.00062$] | $e = 0.018 \pm 0.011$ (`SB1`) | $0.0005$ 하한은 $\Delta\phi \approx 0.00032$($\sim 1.8\text{분}$, 최대 블라인드 O–C $1.14\text{분}$과 동급)의 위상·흑점 완충치(약 $2.6\sigma$) |
| **타원체 변광** | **$0.327\%$ (peak-to-trough)** | **Gaia DR4 미검출** | $P/2$ 조화 성분으로 공전 주파수 고정 |
| **동반성 온도 $T_{\mathrm{eff},2}$** | **$3,548 \pm 55\text{ K}$** ($T_{\mathrm{eff},1}$ 오차 $\pm 53\text{ K}$·깊이 비 오차 $\pm 15\text{ K}$ 합성; 흑체/M형 왜성 모델 계통 오차 별도) | $M_2 \ge 0.535\,M_\odot$ | 초기 M형 적색왜성 (Gaia DR4 GSP-Phot $7,833\text{ K}$ 적용 시 $3,557\text{ K}$; Gaia DR3 GSP-Phot는 결측) |

*(2차 식의 기존 기록과 오차 참고: NASA TESS-SPOC DV 보고서(MAST)는 이 2차 식을 S58 $0.300 \pm 0.015\%$, S78 $0.243 \pm 0.020\%$, S85 $0.305 \pm 0.023\%$, S86 $0.279 \pm 0.016\%$로 이미 기록했다(`scripts/08_spoc_dv_secondary.py`). 따라서 본 측정은 독립 재확인이다. $\pm 0.006\%$는 피팅 오차이며, 식이 없는 위상 60곳의 산포 $0.012\%$를 쓰면 유의도는 약 $22$이다. 또한 Gaia DR4 개별 시선속도 40개는 TESS 궤도력에 $\chi^2 = 27.7$(자유도 37), 위상 차 $0.001$로 맞아($2P$에서는 $6740$) 식의 주인이 이 별임을 확인한다.)*

*(홀짝 깊이 잔차 참고: 200초 바닥 중앙값 차이는 $0.020\%$($5.126\%$ 대 $5.106\%$)이며, 시계열 상관을 무시한 Welch $p = 2.5 \times 10^{-11}$은 유의도를 과대평가한다. $200\text{ ppm}$ 수준의 미세 차이는 섹터 간 기준선/혼잡도 또는 흑점 계통 오차로 해석된다.)*

![TIC 407152808 심층 분석](outputs/figures/fig3_tic407152808_deep_dive.png)
*그림 3: `TIC 407152808` 7개 TESS 섹터 정밀 분석. (A) 타원체 변광 포함 위상곡선. (B) 타원체 제거 후 0.269% 완전 2차 식 확대($T_{\mathrm{eff},2} \approx 3,548 \pm 55\text{ K}$). (C) 40회 1차 식 O–C 잔차도($\chi^2_{\mathrm{red}}=1.10$). (D) 무누수 2년 블라인드 예측(RMS 0.68분).*

---

## 5. 단독 완전 재현 실행 방법 (Standalone Reproducibility)

저장소를 새로 복제한 뒤 추가 파일 없이 아래 명령만으로 Gaia DR4 TAP 조회, 미리 선정된 28개 TESS 벤치마크 검증(`outputs/tess_benchmark_urls.csv` 내장; 758개 중 28개 초기 선별 과정은 제외), `TIC 407152808` 심층 분석, 그림 3종 생성, 6종 카탈로그 실시간 감사가 모두 단독 재현됩니다:

```bash
pip install -r requirements.txt
python reproduce_all.py
```

* `scripts/01_download_gaia_dr4_catalog.py` — Gaia DR4 10구간 조회(`MAXREC=5000` 검사 포함) 및 오차 기반 $z$-score 계산
* `scripts/02a_fetch_and_verify_tess.py` — `outputs/tess_benchmark_urls.csv` 기반 정적 MAST TESS FITS 다운로드 및 1차 검증
* `scripts/02b_refine_tess_verdicts.py` — 국소 숄더 보정, 지속시간 비례 날개 제외, $<5\sigma_r$ 필터링
* `scripts/02c_tic266140785_per_eclipse.py` — `TIC 266140785`의 S59·S86 개별 식 깊이 측정(`outputs/tic266140785_per_eclipse_depths.csv`)
* `scripts/03_tic407152808_deep_dive.py` — `TIC 407152808` 7섹터 정밀 분석, 무누수 블라인드 예측, TIC v8.2 플랑크 온도 및 계통 오차 평가
* `scripts/04_generate_figures.py` — 300-DPI 그림 3종 생성
* `scripts/05_catalog_audit.py` — Gaia DR3(`I/355/gaiadr3`·TAP)·DR4, AAVSO VSX(`vsx.aavso.org`, Algol 대조군), ExoFOP-TESS, Kostov+2025(`J/ApJS/279/50`, `TIC 8636` 대조군), Prša+2022 TESS-EBs 실시간 감사
* `scripts/06_tic407152808_per_secondary.py` — `TIC 407152808` 2차 식을 공전마다 따로 측정(25회 모두 $0.20\text{–}0.37\%$, 대조 위상 295회 평균 $0.002\%$; `outputs/tic407152808_per_secondary_depths.csv`)
* `scripts/07_gaia_epoch_rv_check.py` — `TIC 266140785` S19·S59·S86 개별 식 22개와 Gaia DR4 개별 시선속도로 두 별의 주기 검증(`outputs/gaia_epoch_rv_check.json`)
* `scripts/08_spoc_dv_secondary.py` — NASA DV 보고서의 `TIC 407152808` 2차 식 기존 기록 확인
