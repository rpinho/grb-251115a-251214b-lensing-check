# An independent public-data test of the lensed-GRB claim GRB 251115A / GRB 251214B

**Status: draft for blind referee. Not released.**

**Claim credit.** Cameron Buccellato (@vibecadding on X, @astronomy-AI on GitHub) posted the claim on Skydex on 2026-12-11 ([skydex.org/grb-251115a-251214b-lensed](https://skydex.org/grb-251115a-251214b-lensed)): GRB 251115A and GRB 251214B are two images of one burst, lensed by a foreground galaxy, with a 29.235 d delay. The Skydex page already carries ten follow-ups, among them Josh Bloom's GBM-vs-GBM reanalysis and Joshua Wolk's empirical nulls. This report is one more independent check. It uses only public Fermi GBM data, the GBM burst catalogue and GCN Circulars, and code written from scratch.

## Verdict

**Under the frozen rule: SUPPORTS, weakly.**
- Position, light curve, spectrum and delay all pass their frozen bars.
- The expected number of unrelated pairs this good across the searched set is N_exp = 0.0012, so the global chance probability is p ≈ 0.0012 (about 3σ).
- That is below the frozen 0.003 threshold. Post-outcome sensitivity checks (Section 6) put p between 0.0007 and 0.0056, roughly 2.5σ to 3.2σ. The worst cases sit above the threshold.

**What the verdict does and does not cover.**
- From gamma rays and position alone, the pair is unusual at about the 3σ level, not the 5.5σ to 6.9σ quoted on Skydex.
- Most of the Skydex significance rests on evidence this test does not cover: the Swift-XRT "Source 4" association, the UVOT "Image 1" and the VLT lens galaxy.
- Those parts have to carry the claim, and they need their own independent checks.

## 1. Position (T1): PASS

| | value |
|---|---|
| 251115A best localisation | Fermi-LAT 330.18, −9.18, r90 = 0.36° (GCN 42696) |
| 251214B afterglow | XRT 330.21069, −9.16291 ± 2.1" (GCN 43098); UVOT 330.21053, −9.16290 (GCN 43105) |
| 251214B offset from the LAT centre | 0.035° (inside 0.36°) |
| GBM–GBM separation | 14.8° vs combined 90% radius 24.5° |
| XRT Source 4 (GCN 42733) to the 251214B afterglow | 10.4" (Source 4 r90 = 14.1") |
| Area fraction of the LAT circle | 9.87e-06 |

- No GCN identifies an afterglow of 251115A elsewhere. GCN 42733 lists six faint uncatalogued XRT sources and names none as the afterglow.
- Several GCNs (43095, 43103, 43123) call the z_phot ≈ 0.66–0.71 galaxy under the 251214B afterglow its "likely host". Skydex interprets the same galaxy as the lens. This test does not decide between the two readings.
- A code bug first gave FAIL here, because 1σ GBM radii were treated as 90% radii. The fix is logged in FREEZE.txt (D3).

## 2. Light curve (T2): PASS

Method: own code, GBM CTIME NaI channels 1–4 (about 12–300 keV), 251115A n6+n7+n8 and 251214B n3+n4. The model is B(t) = A(t + τ)/μ, with μ and τ free.

| statistic | value |
|---|---|
| χ² at 256 ms | 65.7 / 68, p = 0.55 |
| χ² at 64 ms (post-trigger bins) | p = 0.76 |
| Pearson r at 256 ms | 0.842 |
| best shift τ | +0.704 s |
| count ratio, these detectors | 4.45 (detector angles differ, so this is not a magnification) |
| free stretch (secondary, not in verdict) | s = 1.035 (1σ 1.035–1.045); s = 1 is at Δχ² = 4.3 |

- Figure: `figures/t2_lightcurves.png`.
- **The T2 PASS bar is not discriminating.** 51% of unrelated bursts dimmed to 251214B's signal-to-noise also pass it (Section 5a). What separates this pair from chance is matching *as well as observed* on both p and r.
- The secondary stretch fit prefers s ≈ 1.035, about 2σ from 1. This differs from Skydex's s = 0.9992 ± 0.0015 (BAT vs GBM) and is within Bloom's 1.01 ± 0.03. I did not test it further.

## 3. Spectrum (T3): PASS, weak

GBM catalogue Comptonized fluence fits (scat files; FREEZE D1):

| | 251115A | 251214B |
|---|---|---|
| fit interval (s) | -1.024 to 12.288 | -1.024 to 5.12 |
| Epeak (keV) | 75.5 (−6.5/+7.3) | 282 (−124/+361) |
| α | -1.407 ± 0.022 | -1.560 ± 0.097 |
| difference | log Epeak: 1.87σ; α: 1.54σ | |

- This is weak because 251214B's Epeak is barely constrained, and its catalogue fit covers only the first pulse.
- The preliminary GCNs disagree more sharply: 251115A Band Epeak 36 ± 6 keV (GCN 42792) against 251214B Epeak 1280 ± 80 keV (GCN 43120). Skydex and Varun Mathur both argue the 1280 keV value is unconstrained. I did not refit it.

## 4. Time delay (T4): PASS

- Model: a singular isothermal sphere with flux ratio 2.64, flat ΛCDM (H0 = 70, Ωm = 0.3).
- Result: a 29.2 d delay needs σ_v = 160–270 km/s across zL = 0.1–1.5 and zS up to 6. That is an ordinary massive galaxy.
- At zL = 0.702, σ_v ≈ 174–190 km/s and the image separation is 0.88–1.06" (zS = 1.5–3). This is consistent with the 1.1" on Skydex.
- The brighter image (251115A) arrives first, as an SIS double requires.

## 5. Chance coincidence (T5): the key control

Control set: 398 random GBM bursts (seed 1212) with T90 3–60 s and fluence ≥ 1e-6 erg/cm².

| quantity | value |
|---|---|
| (a) controls dimmed to 251214B's counts, on its background, vs 251115A: as good as observed (p256 ≥ 0.55 and r256 ≥ 0.842) | 0 / 1194 (95% upper bound 0.0025) |
| (b) random control pairs at native SNR, as good as observed | 48 / 20000 = 0.0024 |
| (b) same, passing the T2 bar only | 0.452 |
| (e) multi-peak pairs, T90 ratio ≤ 2 (D4) | 9 / 8143 = 0.0011 |
| (e) single-peak pairs, T90 ratio ≤ 2 (D4) | 7 / 213 = 0.033 |
| (c) spectral null, random catalogue pairs passing T3 | 0.091 (64261 pairs) |
| (d) positional trials: expected chance overlaps among 170722 GBM-catalogue pairs localised to ≤ 1°, 1–1000 d apart | N_pos = 5.49 (observed overlaps: 6, including this pair) |
| N_exp = N_pos × f_LC_obs × f_spec | **0.0012, p ≈ 0.0012** |
| with f_a's upper bound instead of f_LC_obs | 0.0012 |
| with the multi-peak stratum | 0.0006 |

- Single-peak pairs match far more often than multi-peak pairs (3.3% against 0.11%). Both bursts here are multi-peaked, so the multi-peak stratum is the fair comparison.
- **The other chance-position pairs (D4 f).** Five other pairs overlap in position by chance. Two pass the T2 bar, but with r ≤ 0.73. None passes T3 where catalogue fits exist (α differs by 6σ or more). None comes close to this pair.

| pair | p256 | p64 | r256 | T2 | z log Ep | z α |
|---|---|---|---|---|---|---|
| bn140108721 / bn120130938 | 0.00578 | 0.80 | 0.11 | MARGINAL | 6.8 | 6.2 |
| bn180412425 / bn200901158 | 0.0308 | 0.86 | 0.73 | PASS | 1.2 | 6.0 |
| bn190401139 / bn211129410 | 0.00371 | 0.15 | 0.69 | MARGINAL | n/a | n/a |
| bn230426853 / bn250725077 | 0.626 | 0.55 | -0.16 | PASS | n/a | n/a |
| bn251118855 / bn241223506 | 0 | 0.00 | -0.16 | FAIL | 32.6 | 61.1 |

## 6. Sensitivity (post-outcome; FREEZE D5)

| check | N_exp | p |
|---|---|---|
| frozen | 0.0012 | 0.0012 |
| s1: spectral null at 251214B's precision (f_spec = 0.117) | 0.0015 | 0.0015 |
| s2: no 1000 d cap on the delay (N_pos = 20.1) | 0.0044 | 0.0044 |
| s3: s1 + s2 | 0.0056 | 0.0056 |
| s3 with the multi-peak stratum | 0.0026 | 0.0026 |
| s1 with the multi-peak stratum | 0.0007 | 0.0007 |

## Caveats

- **Trials are a lower bound.** The trials count only GBM-catalogue pairs. The Skydex search also covered Swift-only bursts (3,619 bursts, 6.5M pairs) and chose its ranking statistic itself, and those choices are not counted here.
- **Independence is assumed.** N_exp multiplies the light-curve and spectral factors as if they were independent.
- **Null (a) is slightly noisier than the real B image.** The dimmed controls keep their own scaled Poisson noise, so they are a little noisier than a true faint copy. That makes the null a little stricter in the claim's favour.
- **Out of scope.** Swift BAT, XRT, UVOT, the VLT data and the lens model were not analysed.
- **Base rate.** The lensing rate is about 1 in 10^3 GRBs (Mao 1992; Oguri 2019). That makes a lensed pair in the GBM era plausible but rare, so a ~3σ gamma-ray coincidence on its own is not decisive.

## Reproduce

```
src/download_targets.sh; python src/get_catalog.py; python src/select_controls.py; src/download_controls.sh; src/retry_versions.sh
CSV=results/overlap_bursts.csv src/download_list.sh
python src/t2_target.py; python src/t3_spectrum.py; python src/t4_delay.py; python src/t5_position.py
python src/t5_null.py; python src/t5_sensitivity.py; python src/fig_t2.py
```

- Target GBM files: from the HEASARC trigger directories `bn251115139` and `bn251214377`, into `raw/fermi/`.
- Pre-registration: FREEZE.txt (commit 0e990be) was written before any data were touched. Deviations D1–D5 are logged in order.
