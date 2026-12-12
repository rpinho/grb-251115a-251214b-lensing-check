# An independent public-data test of the lensed-GRB claim GRB 251115A / GRB 251214B

**Status: revised after blind referee round 1 (REVISE, no fatal issues). Not released.**

**Claim credit.**
- The claim was made by Cameron Buccellato (GitHub @astronomy-AI) on Skydex: [skydex.org/grb-251115a-251214b-lensed](https://skydex.org/grb-251115a-251214b-lensed). It was discovered 2026-12-11 and posted 2026-12-12 01:03 UTC. It was shared on X by @vibecadding.
- The claim: GRB 251115A and GRB 251214B are two images of one burst, lensed by a foreground galaxy, 29.235 d apart.
- The Skydex page already carries ten follow-ups, among them:
  - Josh Bloom's GBM-vs-GBM reanalysis;
  - Joshua Wolk's dimmed-control and empirical nulls;
  - James Guillochon's literature review;
  - Varun Mathur's audit.

**What this report adds.**
- It independently reproduces those light-curve results with separate code: Bloom's scaled-copy fit, and Wolk's matched-SNR null (0/2,790 vs 251115A).
- What is new here is the joint chance rate: position × light curve × spectrum, with the trials from the GBM catalogue counted explicitly.
- Inputs are public Fermi GBM data, the GBM burst catalogue and GCN Circulars only.

## Verdict

**Under the frozen rule: SUPPORTS, weakly.**
- The gamma-ray and position data are consistent with lensing.
- An unrelated pair this good is rare: p ≈ 1.5e-4 to 2.7e-3, about 2.8σ to 3.6σ one-sided, depending on the assumptions in Section 6. Treat this as an order-of-magnitude estimate.
- This does not confirm lensing.
- The Skydex headline of 5.5σ to 6.9σ rests mostly on evidence not tested here: the Swift-XRT "Source 4" association, the UVOT "Image 1" and the VLT lens galaxy.

**Two post-data deviations matter for this verdict.**
- **D1 (spectral fits).** The fermigbrst browse table has no spectral fit for 251214B. Read literally, the frozen text would make T3 UNDETERMINED, and the verdict would be CAN'T TELL.
  - D1 instead uses the GBM catalogue pipeline's own fit files (scat). They exist for both bursts and are the source the browse table is filled from.
  - D1 was logged before any spectral value was opened.
- **D3 (GBM radii).** My first T1 run gave FAIL, because it read the GCN GBM radii as 90% radii when they are 68% radii.
  - The corrected 90% combined radius is 16.2°, against a 14.8° separation.
  - The referee checked this independently with the official GBM HEALPix maps, which include systematics. Each arcsecond position sits at the 62–65% credible level of the other burst's GBM map.

**What "supports" means here.** Within GBM, 251214B looks like a fainter, slightly shifted copy of 251115A. Pairs of unrelated bursts that match this well are rare.

**What is still weak.**
- T3 and T4 barely discriminate (sections 3 and 4).
- A free time-stretch fit prefers s ≈ 1.038. It puts s = 1, and with it Skydex's BAT-vs-GBM s = 0.9992 ± 0.0015, about 2.1σ away. A true lens requires s = 1.

## 1. Position (T1): PASS

| | value |
|---|---|
| 251115A best localisation | Fermi-LAT 330.18, −9.18, r90 = 0.36° (GCN 42696) |
| 251214B afterglow | XRT 330.21069, −9.16291 ± 2.1" (GCN 43098); UVOT 330.21053, −9.16290 (GCN 43105) |
| 251214B offset from the LAT centre | 0.035° (inside 0.36°) |
| GBM–GBM separation | 14.8° vs combined 90% radius 16.2° (1.42 × r68; D3) |
| XRT Source 4 (GCN 42733) to the 251214B afterglow | 10.4" (Source 4 r90 = 14.1") |
| Area fraction of the LAT circle | 9.87e-06 |

- No GCN identifies an afterglow of 251115A elsewhere. GCN 42733 lists six faint uncatalogued XRT sources and names none as the afterglow.
- The galaxy under the 251214B afterglow (z_phot ≈ 0.66–0.71) is read two ways:
  - GCN 43123 calls it the "likely host"; GCNs 43095 and 43103 call it a possible host.
  - Skydex reads the same system as the lens.
  - This test does not decide between them.

## 2. Light curve (T2): PASS

**Method.**
- Own code on GBM CTIME NaI data, channels 1–4 (about 12–300 keV).
- Detectors: 251115A n6+n7+n8; 251214B n3+n4.
- Model: B(t) = A(t + τ)/μ, with μ and τ free.
- One comparison function, `compare_fast`, is used throughout. The exact optimiser is kept as a cross-check.

| statistic | value |
|---|---|
| χ² at 256 ms | 65.8 / 68, p = 0.55 (exact optimiser: p = 0.55) |
| χ² at 64 ms (post-trigger bins) | p = 0.76 |
| Pearson r at 256 ms | 0.842 |
| best shift τ | +0.704 s |
| count ratio, these detectors | 4.53 (detector angles differ, so this is not a magnification) |
| free stretch (secondary, not in the verdict; `src/t2_stretch.py`) | s = 1.0375 (Δχ² = 1 range 1.0325–1.0450); Δχ²(s = 1) = 4.3 |

**Robustness (referee).** The referee checked background order 0–2, wider windows, adding n5 for B, and dropping n6 for A. Across these, p256 = 0.43–0.56, r256 = 0.842–0.849, and τ = +0.704 s in every case.

**The T2 PASS bar does not discriminate.**
- 51% of unrelated bursts dimmed to 251214B's signal-to-noise also pass it (Section 5a).
- What separates this pair from chance is matching *as well as observed* on both p and r.

**The stretch tension.**
- The stretch profile is not parabolic, so I quote its Δχ² directly.
- s = 1 is about 2σ from the best fit. Bloom's GBM-vs-GBM 1.01 ± 0.03 is consistent with it.
- Two explanations are open, and I can't tell which is right:
  - GBM-vs-GBM stretch is systematics-limited, because the bursts were seen at different detector angles and backgrounds;
  - the BAT-vs-GBM ±0.0015 is too small.

## 3. Spectrum (T3): PASS, weak

GBM catalogue Comptonized fluence fits, from the scat files (D1):

| | 251115A | 251214B |
|---|---|---|
| fit interval (s) | -1.024 to 12.288 | -1.024 to 5.12 |
| Epeak (keV) | 75.5 (−6.5/+7.3) | 282 (−124/+361) |
| α | -1.407 ± 0.022 | -1.560 ± 0.097 |
| difference | log Epeak: 1.87σ; α: 1.54σ | |

**Why this pass is weak.**
- 251214B's Epeak is barely constrained: its 1σ range is 158–643 keV.
- 12% of random catalogue bursts would pass against 251115A at that precision.
- 251214B's catalogue fit covers only the first pulse, while 251115A's covers the whole burst. Hard-to-soft evolution therefore biases the comparison.
- 251115A's own Epeak depends on the model: Comp gives 75 keV, Band gives 44 keV.

**The preliminary GCNs disagree more sharply.**
- 251115A: Band Epeak 36 ± 6 keV (GCN 42792).
- 251214B: Epeak 1280 ± 80 keV (GCN 43120).
- Skydex and Mathur both find the 1280 keV value unconstrained.

**Not done.** A fit of 251115A over the matched interval would be more informative. I did not do it.

## 4. Time delay (T4): PASS, not discriminating

- Model: a singular isothermal sphere with flux ratio 2.64, in flat ΛCDM (H0 = 70, Ωm = 0.3).
- A 29.2 d delay needs σ_v = 160–270 km/s. That is an ordinary massive galaxy.
- At zL = 0.702 the model needs σ_v ≈ 174–190 km/s. It predicts an image separation of 0.88–1.06" for zS = 1.5–3, consistent with Skydex's 1.1".
- The brighter burst (251115A) arrives first, as an SIS double requires. Here B = kA with k < 1.
- This test barely discriminates. Galaxy-scale lenses reach anything from about 3 d to 650 d, so it could only have failed for delays outside that range.

## 5. Chance coincidence (T5): the key control

**Control set.**
- 398 random GBM bursts (seed 1212), with T90 3–60 s and fluence ≥ 1e-6 erg/cm².
- Positional trials (D6) use the 917 fermigbrst bursts with error radius < 0.999°. This excludes the 202 GBM-only positions that sit at the 1.000° statistical floor, as the frozen text specifies.

| quantity | value |
|---|---|
| (a) controls dimmed to 251214B's counts, on its background, vs 251115A: as good as observed (p256 ≥ 0.55 and r256 ≥ 0.842) | 0 / 1194 (95% upper bound 0.0025); referee's own code: 0/240 |
| (b) random control pairs at native SNR, as good as observed | 48 / 20000 = 0.0024; referee's own code: 11/3160 = 0.0035 |
| (b) same, passing the T2 bar only | 0.452 |
| (c) spectral null: random catalogue pairs passing T3 | 0.091 (64261 pairs) |
| (c') light-curve and spectrum measured jointly within the null pairs | 8 / 16131 = 5.0e-04, which is 2.3× the product of the separate rates |
| (d) positional trials: expected chance overlaps among pairs localised to < 0.999°, 1–1000 d apart | N_pos = 0.683; observed overlaps: 1 (this pair only) |
| **N_exp = N_pos × f_LC_obs × f_spec (frozen)** | **1.5e-04, p ≈ 1.5e-04** |

**Checks on (d).**
- The chance that at least one overlap appears by accident is 1 − e^(−0.68) = 0.49.
- That agrees with Skydex's own p_global,LAT = 0.569.
- Position alone carries no significance.

**Shape.**
- Every as-good-as-observed control pair the referee inspected was a single smooth pulse. Ahlgren & Larsson (2020) likewise found that the most similar unrelated pairs are single-pulsed.
- The D4 peak counter calls 347 of 398 controls "multi-peak", so it does not separate shapes well. The multi-peak stratum (9/8143) and the single-peak stratum (7/213) are shown for information only.
- Wolk's ≥2-pulse split on Skydex (0.004%) is a sharper morphology cut.

**GBM-only pairs (D4 f, relabelled).**
- An earlier version of this report presented the pairs below as "other chance-position pairs". All five involve a GBM-only 1.000° localisation, so they are outside the frozen sample.
- Shown for illustration only: none matches the target pair on both light curve and spectrum.

| pair | p256 | p64 | r256 | T2 | z log Ep | z α |
|---|---|---|---|---|---|---|
| bn140108721 / bn120130938 | 0.00578 | 0.80 | 0.11 | MARGINAL | 6.8 | 6.2 |
| bn180412425 / bn200901158 | 0.0308 | 0.86 | 0.73 | PASS | 1.2 | 6.0 |
| bn190401139 / bn211129410 | 0.00371 | 0.15 | 0.69 | MARGINAL | n/a | n/a |
| bn230426853 / bn250725077 | 0.626 | 0.55 | -0.16 | PASS | n/a | n/a |
| bn251118855 / bn241223506 | 0 | 0.00 | -0.16 | FAIL | 32.6 | 61.1 |

## 6. Sensitivity (post-outcome; D5/D6)

| assumption | N_exp | p | one-sided |
|---|---|---|---|
| frozen (D6-corrected sample, 1-1000 d) | 1.5e-04 | 1.5e-04 | 3.6σ |
| no 1000 d cap | 5.2e-04 | 5.2e-04 | 3.3σ |
| no cap + spectral null at 251214B precision (s1) | 6.7e-04 | 6.7e-04 | 3.2σ |
| no cap + s1 + LC-spectrum correlation | 9.2e-04 | 9.2e-04 | 3.1σ |
| no cap + s1 + correlation + x2 Swift-only trials | 1.8e-03 | 1.8e-03 | 2.9σ |
| as above, referee's f_LC = 0.0035 | 2.7e-03 | 2.7e-03 | 2.8σ |
| empirical joint LC+spectrum rate, frozen trials | 3.4e-04 | 3.4e-04 | 3.4σ |
| empirical joint rate, no cap, x2 Swift-only trials | 2.4e-03 | 2.4e-03 | 2.8σ |

**How the rows are built.**
- "No cap" counts delays of any length. That matches the search Skydex actually ran (Δt ≥ 1 d, no upper limit).
- "×2 Swift-only" is a rough allowance for Swift bursts that are not in the GBM catalogue. Skydex searched those, and they are not counted here.
- "LC–spectrum correlation" is the factor 1.38, measured within the null pairs.

**What is still not counted.** These numbers do not include the choice of ranking statistic in the original search.

## Caveats

- **Null (a) is biased toward the claim.** The dimmed controls keep their own scaled Poisson noise, so they are slightly noisier than a true faint copy would be. That makes passes harder, so the null slightly overstates the significance. With source clipping removed, the referee's re-implementation also found 0/240.
- **Scope.** Swift BAT, XRT, UVOT, the VLT data and the lens model were not analysed.
- **Base rate.** About 1 GRB in 10^3 is expected to be strongly lensed (Mao 1992; Oguri 2019). A lensed pair in the GBM era is therefore plausible but rare. A ~3σ gamma-ray coincidence on its own is not decisive.
- **Lensed images need not be identical.** Levan et al. (2025) note that structured jets can break exact similarity between lensed GRB images.

## Pre-registration and record

- **FREEZE.txt** (commit 0e990be) was written before any data were downloaded, but after reading the claim page, which already quotes detailed light-curve statistics. Its timestamps are git's own; there is no external anchor.
- **Deviations** D1–D6 are logged in order and marked pre- or post-outcome.
- **Referee R1:**
  - report: `referee/REFEREE_REPORT_R1.md`;
  - prompt: `referee/REFEREE_PROMPT_R1.txt`;
  - the referee's own scripts: `referee/r1_audit_scripts/`.

## Reproduce

```
src/download_targets.sh; python src/get_catalog.py; python src/select_controls.py; src/download_controls.sh; src/retry_versions.sh
CSV=results/overlap_bursts.csv src/download_list.sh
python src/t2_target.py; python src/t2_stretch.py; python src/t3_spectrum.py; python src/t4_delay.py; python src/t5_position.py
python src/t5_null.py; python src/t5_sensitivity.py; python src/fig_t2.py
```
