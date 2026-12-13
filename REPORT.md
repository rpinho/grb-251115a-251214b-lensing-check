# An independent public-data test of the lensed-GRB claim GRB 251115A / GRB 251214B

**Status: four blind referee rounds (the fourth on the per-band addendum only); the last returned ACCEPT_WITH_EDITS, and those edits are applied. Not peer-reviewed.**

**Claim credit.**
- The claim was made by Cameron Buccellato (Skydex finder; GitHub @astronomy-AI), who posts as @vibecadding on X according to [Josh Wolk's post](https://x.com/joshuawolk/status/2131791970401910930). The Skydex entry is [skydex.org/grb-251115a-251214b-lensed](https://skydex.org/grb-251115a-251214b-lensed).
  - Discovered 2026-12-11; posted 2026-12-12 01:03 UTC; commit 983dbfc.
- The claim: GRB 251115A and GRB 251214B are two images of one burst, lensed by a foreground galaxy, 29.235 d apart.
- The Skydex page already carries ten follow-ups, among them:
  - Josh Bloom's GBM-vs-GBM reanalysis;
  - Joshua Wolk's dimmed-control and empirical nulls;
  - James Guillochon's literature review;
  - Varun Mathur's audit (3–5.5σ).

**What this report adds.**
- **Independent reproductions, from separate code:**
  - Bloom's scaled-copy fit;
  - Wolk's matched-SNR null (0/2,790 against 251115A).
- **New here:**
  - a spectral null from the GBM catalogue;
  - an empirical joint light-curve × spectrum false-match rate (the two are correlated, so a product would understate it);
  - a count of positional trials from GBM-catalogue localisations. It agrees with Skydex's own p_global,LAT.
- Skydex itself and Mathur already give trials-corrected joint probabilities.
- Inputs: public Fermi GBM data, the GBM burst catalogue, and GCN Circulars only.

## Verdict

**Under the frozen rule: SUPPORTS, weakly.**
- The gamma-ray and position data are consistent with lensing.
- Under the frozen calculation, an unrelated pair this good is rare: N_exp = 1.8e-04 (about 3.6σ one-sided).
- Post-outcome assumptions (Section 6) give p from 1.8e-04 to 5.8e-03, i.e. 3.6σ to 2.5σ. Treat this as an order-of-magnitude estimate.
  - The most pessimistic 3 of 9 variants are above the frozen 0.003 bar. That would make the result CAN'T TELL if one of those assumptions had been the frozen one.
- None of this confirms lensing.
- The Skydex headline of 5.5σ to 6.9σ rests mostly on evidence not tested here: the Swift-XRT "Source 4" association, the UVOT "Image 1" and the VLT lens galaxy.

**Two post-data deviations matter for this verdict.**
- **D1: spectral fits.**
  - The fermigbrst browse table has no spectral fit for 251214B. Read literally, the frozen text would make T3 UNDETERMINED, and the verdict CAN'T TELL.
  - D1 uses the GBM catalogue pipeline's own fit files (scat) instead. They exist for both bursts, and the browse table is filled from them.
  - D1 was logged before any spectral value was opened.
- **D3: the GBM error radius.**
  - My first T1 run gave FAIL, which under the frozen rule would have made the verdict DISFAVOURS. The code had read the GCN GBM radii as 90% radii, but they are 68% radii.
  - The corrected combined 90% radius is 1.42 × r68 = 16.2°, against a 14.8° separation (D3, D7).
  - The referee checked this separately with the official GBM HEALPix maps, which include systematics. Each arcsecond position sits at the 62–65% credible level of the other burst's GBM map.

**What "supports" means here.** Within GBM, 251214B looks like a fainter, slightly shifted copy of 251115A, and unrelated pairs that match this well are rare.

**What is still weak.**
- T3 and T4 barely discriminate (sections 3 and 4).
- The per-band light-curve test added on 2026-12-13 (T2b, D8) passes in all four bands, but 44 of the 48 chance pairs that match as well on the summed curve pass it too, so it adds almost nothing (section 2).
- A free time-stretch fit prefers s ≈ 1.038. Nominally, s = 1 (and with it Skydex's BAT-vs-GBM s = 0.9992 ± 0.0015) sits about 2.1σ away. A true lens requires s = 1.

## 1. Position (T1): PASS

| | value |
|---|---|
| 251115A best localisation | Fermi-LAT 330.18, −9.18, r90 = 0.36° (GCN 42696) |
| 251214B afterglow | XRT 330.21069, −9.16291 ± 2.1" (GCN 43098); UVOT 330.21053, −9.16290 (GCN 43105) |
| 251214B offset from the LAT centre | 0.035° (inside 0.36°) |
| GBM–GBM separation | 14.8° vs combined 90% radius 16.2° (1.42 × r68) |
| XRT Source 4 (GCN 42733) to the 251214B afterglow | 10.4" (Source 4 r90 = 14.1") |
| Area fraction of the LAT circle | 9.87e-06 |

- No GCN identifies an afterglow of 251115A elsewhere. GCN 42733 lists six faint uncatalogued XRT sources and names none as the afterglow.
- The z_phot ≈ 0.66–0.71 galaxy under the 251214B afterglow is called the "likely host" in GCN 43123 and a possible host in GCNs 43095 and 43103. Skydex reads the same system as the lens. This test does not decide between the two readings.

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
| free stretch (secondary, not in verdict; `src/t2_stretch.py`) | s = 1.0375 (Δχ² ≤ 1 range 1.0325–1.0450); Δχ²(s = 1) = 4.3 |

- **Robustness (referee R1):** varying the background order (0–2), widening the windows, adding n5 for B, or dropping n6 for A gives p256 = 0.43–0.56, r256 = 0.842–0.849, and τ = +0.704 s in every case.
- **The T2 PASS bar does not discriminate.** 51% of unrelated bursts dimmed to 251214B's signal-to-noise also pass it (Section 5a). What separates this pair from chance is matching *as well as observed* on both p and r.
- **Stretch.** The profile is bumpy and non-monotonic (secondary minima near s ≈ 0.998 and 1.02), likely a 256 ms bin-phase effect, so the ~2σ figure is nominal. Bloom's GBM-vs-GBM 1.01 ± 0.03 is consistent with s = 1. Either GBM-vs-GBM stretch is limited by systematics (different detector angles and backgrounds), or the BAT-vs-GBM ±0.0015 is too small. I can't tell which.

**Per-band match (T2b, FREEZE D8, added 2026-12-13 after the outcome).**
- One CTIME channel at a time, τ fixed at +0.704 s, k free per band. PASS needs every band p ≥ 0.01 and Fisher p ≥ 0.01.
- Result: **PASS**, Fisher p = 0.997.

| band | χ² / dof | p (256 ms) | k (count ratio B/A) |
|---|---|---|---|
| ch1 | 43.5 / 68 | 0.99 | 0.220 |
| ch2 | 51.5 / 68 | 0.93 | 0.236 |
| ch3 | 61.7 / 68 | 0.69 | 0.228 |
| ch4 | 54.7 / 68 | 0.88 | 0.230 |

- **It barely discriminates.** Of the 48 random pairs that match as well as the target on the summed light curve, 44 also pass T2b (3 marginal, 1 fail). Of all 9048 pairs passing the summed T2 bar, 7100 pass T2b.
- Folding the 44/48 pass fraction into f_LC gives N_exp = 1.68e-04. Per D8 this is a variant, not the headline.
- The per-band χ² values sit below their dof (summed per-band χ² 211 over 272). Part of this is known: in both bursts the pre-trigger 256 ms native bins are a quarter-bin off the analysis grid, and redistributing them correlates neighbouring bins, which lowers the expected χ² by about 5 per band (referee R4). The rest is consistent with a ~1.7σ fluctuation. So the absolute p-values are not calibrated, and the null fraction is the number that matters. The null pairs go through the same code, but their pre-trigger fractions differ, so their calibration is similar, not identical.
- dof is n − 2, although only k is fitted at fixed τ (n − 1 would be exact). This is conservative and moves p by at most 0.03.
- CTIME channel edges differ slightly by detector (e.g. ch1 is 12.9–28.6 keV in 251115A n6 and 11.5–26.6 keV in 251214B n3). This adds a small, unmodelled band-to-band difference in k.
- The four k values agree within 7%, or about 11% with an unbiased (model-weighted) background, per referee R4. The background fit weights bins by observed counts, which biases it low by about one count per bin; per band this matters more than in the summed fit. It raises χ² (conservative for PASS) and leaves the T2b verdict and null fraction unchanged, but it moves k. That fits an achromatic flux ratio, but detector-angle effects also change with energy, so D8 records k for information only.

## 3. Spectrum (T3): PASS, weak

GBM catalogue Comptonized fluence fits, from the scat files (D1):

| | 251115A | 251214B |
|---|---|---|
| fit interval (s) | -1.024 to 12.288 | -1.024 to 5.12 |
| Epeak (keV) | 75.5 (−6.5/+7.3) | 282 (−124/+361) |
| α | -1.407 ± 0.022 | -1.560 ± 0.097 |
| difference | log Epeak: 1.87σ; α: 1.54σ | |

**Why this pass is weak.**
- 251214B's Epeak is barely constrained (1σ range 158–643 keV). 12% of random catalogue bursts would pass against 251115A at that precision.
- 251214B's catalogue fit covers only the first pulse, while 251115A's covers the whole burst, so hard-to-soft evolution biases the comparison.
- 251115A's own Epeak depends on the model (Comp 75 keV, Band 44 keV).

**Other spectral evidence.**
- The preliminary GCNs disagree more sharply: 251115A Band Epeak 36 ± 6 keV (GCN 42792) against 251214B Epeak 1280 ± 80 keV (GCN 43120). Skydex and Mathur both find the 1280 keV value unconstrained.
- A matched-interval fit of 251115A would be more informative. Not done.

## 4. Time delay (T4): PASS, not discriminating

- Model: a singular isothermal sphere, flux ratio 2.64, flat ΛCDM (H0 = 70, Ωm = 0.3).
- A 29.2 d delay needs σ_v = 160–270 km/s, an ordinary massive galaxy.
- At zL = 0.702 it needs σ_v ≈ 174–190 km/s, with an image separation of 0.88–1.06" (zS = 1.5–3). That is consistent with Skydex's 1.1".
- The brighter burst (251115A) arrives first (B = kA with k < 1), as an SIS double requires.
- The test cannot discriminate much, because galaxy-scale lenses reach anything from about 3 d to 650 d.

## 5. Chance coincidence (T5): the key control

**Control set:** 398 random GBM bursts (seed 1212), with T90 3–60 s and fluence ≥ 1e-6 erg/cm².

**Positional trials sample (D6, D7).**
- Included: the 925 fermigbrst bursts with a non-GBM localisation.
- How that was decided:
  - error radius < 0.999°;
  - for the 202 bursts at the 1.000° GBM floor, the `LOC_SRC` header of each burst's GBM tcat file decides. 8 are LAT, IPN, MAXI or BAT.

| quantity | value |
|---|---|
| (a) controls dimmed to 251214B's counts on its background, vs 251115A, as good as observed (p256 ≥ 0.55 and r256 ≥ 0.842) | 0 / 1194 (95% upper bound 0.0025); referee's own code: 0/240 |
| (b) random control pairs at native SNR, as good as observed | 48 / 20000 = 0.0024; referee's own code: 11/3160 = 0.0035 |
| (b) same, passing the T2 bar only | 0.452 |
| (c) spectral null: random catalogue pairs passing T3 | 0.091 (64261 pairs) |
| (c') light curve as good as observed AND spectrum passing, measured jointly in the null pairs | 8 / 16131 = 5.0e-04, 2.3× the product of the separate rates |
| (d) positional trials: expected chance overlaps, pairs 1–1000 d apart | N_pos = 0.841; observed overlaps: 2 (this pair, and bn241223506 / bn251118855) |
| **N_exp = N_pos × f_LC_obs × f_spec (frozen)** | **1.8e-04** |
| second frozen estimate, f_a in place of f_LC_obs | 0.0e+00 (0 passes); with f_a's 95% upper bound: 1.9e-04 |

**Position alone carries no significance.**
- The chance of at least one overlap by accident is 1 − e^(−0.84) = 0.57. That agrees with Skydex's own p_global,LAT = 0.569.
- Two overlaps against 0.84 expected is unremarkable.
- The other overlapping pair fails both T2 and T3 by a wide margin.

**Shape.**
- Every as-good-as-observed control pair the referee inspected was a single smooth pulse.
- Ahlgren & Larsson (2020) likewise found that the most similar unrelated pairs are single-pulsed.
- The D4 peak counter labels 347 of 398 controls "multi-peak", so it does not separate shapes well. The strata are for information only:
  - multi-peak: 9/8143;
  - single-peak: 7/213.
- Wolk's ≥2-pulse split on Skydex (0.004%) is a sharper morphology cut.

**Pairs that overlap in position (D4 f).** One pair here is in the frozen sample. The other four involve a GBM-only 1.000° localisation and are shown for illustration only.

| pair | sample | p256 | p64 | r256 | T2 | z log Ep | z α |
|---|---|---|---|---|---|---|---|
| bn140108721 / bn120130938 | GBM-only, outside sample | 0.00578 | 0.80 | 0.11 | MARGINAL | 6.8 | 6.2 |
| bn180412425 / bn200901158 | GBM-only, outside sample | 0.0308 | 0.86 | 0.73 | PASS | 1.2 | 6.0 |
| bn190401139 / bn211129410 | GBM-only, outside sample | 0.00371 | 0.15 | 0.69 | MARGINAL | n/a | n/a |
| bn230426853 / bn250725077 | GBM-only, outside sample | 0.626 | 0.55 | -0.16 | PASS | n/a | n/a |
| bn251118855 / bn241223506 | in frozen sample (LAT position, D7) | 0 | 0.00 | -0.16 | FAIL | 32.6 | 61.1 |

## 6. Sensitivity (post-outcome; D5–D8)

| assumption | N_exp | p | one-sided |
|---|---|---|---|
| frozen (D7 sample, 1-1000 d) | 1.8e-04 | 1.8e-04 | 3.6σ |
| no 1000 d cap | 6.5e-04 | 6.5e-04 | 3.2σ |
| no cap + spectral null at 251214B precision (s1) | 8.3e-04 | 8.3e-04 | 3.1σ |
| no cap + s1 + LC-spectrum correlation | 1.8e-03 | 1.8e-03 | 2.9σ |
| no cap + s1 + correlation + x2 Swift-only trials | 3.6e-03 | 3.6e-03 | 2.7σ |
| as above, referee's f_LC = 0.0035 | 5.2e-03 | 5.2e-03 | 2.6σ |
| empirical joint LC+spectrum rate, frozen trials | 4.2e-04 | 4.2e-04 | 3.3σ |
| empirical joint rate, no cap, x2 Swift-only trials | 2.9e-03 | 2.9e-03 | 2.8σ |
| empirical joint rate 95% upper, no cap, x2 Swift-only trials | 5.8e-03 | 5.8e-03 | 2.5σ |
| frozen × T2b pass fraction 44/48 (D8; not counted in the 9 variants) | 1.7e-04 | 1.7e-04 | 3.6σ |

**How the rows are built.**
- **"No cap":** counts all delays, which matches the search Skydex actually ran (Δt ≥ 1 d, no upper limit).
- **"LC–spectrum correlation":** the factor P(spectrum passes | light curve as good as observed) / P(spectrum passes) = 2.15, measured in the null pairs. The denominator is the catalogue-pair f_spec; the spectral pass rate inside the null pairs gives 2.18 instead (under 2% difference).
- **"×2 Swift-only":** a rough allowance for trials not counted here:
  - Swift bursts absent from the GBM catalogue;
  - bursts with public LAT positions that fermigbrst records as GBM, about +17% in N_pos per referee R2.
- **Not counted anywhere:** the original search's choice of ranking statistic.

## Caveats

- **Null (a) is biased toward the claim.** The dimmed controls keep their own scaled Poisson noise. That makes them slightly noisier than a true faint copy, so passes are a little harder, and the significance is slightly overstated. The referee's re-implementation, without source clipping, also gives 0/240.
- **Scope.** Swift BAT, XRT, UVOT, the VLT data and the lens model were not analysed.
- **Base rate.** About 1 GRB in 10^3 is expected to be strongly lensed (Mao 1992; Oguri 2019). A lensed pair in the GBM era is plausible but rare, so a ~3σ gamma-ray coincidence alone is not decisive.
- **Images need not be identical.** Levan et al. (2025) note that lensed GRB images need not be strictly identical; structured jets can break the similarity.

## Pre-registration and record

- **Freeze.** FREEZE.txt (commit 0e990be) was written before any data were downloaded. It was written after reading the claim page, which already quotes detailed light-curve statistics. The timestamps are git's own, with no external anchor.
- **Deviations.** D1–D8 are logged in order and marked pre- or post-outcome. D8 (the per-band test) was frozen before any band-resolved light curve was computed, but after the summed result was known.
- **Referee.**
  - Round 1: REVISE, no fatal issues.
  - Round 2: ACCEPT_WITH_EDITS.
  - Round 3: ACCEPT_WITH_EDITS (cosmetic edits, applied).
  - Round 4 (the T2b addendum only): ACCEPT_WITH_EDITS; it reproduced the target and all 9,048 null rows exactly, and its minor edits are applied.
  - Reports, prompts and the referees' scripts are in `referee/`.

## Reproduce

```
src/download_targets.sh; python src/get_catalog.py; python src/select_controls.py; src/download_controls.sh; src/retry_versions.sh
CSV=results/overlap_bursts.csv src/download_list.sh; python src/get_locsrc.py
python src/t2_target.py; python src/t2_stretch.py; python src/t3_spectrum.py; python src/t4_delay.py; python src/t5_position.py
python src/t5_null.py; python src/t2b_bands.py; python src/refresh_nexp.py; python src/t5_sensitivity.py; python src/fig_t2.py; python src/make_report.py
```
