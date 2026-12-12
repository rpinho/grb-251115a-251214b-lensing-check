# Referee report (R1): "An independent public-data test of the lensed-GRB claim GRB 251115A / GRB 251214B"

Referee: blind, independent. All checks were run in the foreground with my own scripts in `./_referee_audit/scripts/`. Downloads are in `./_referee_audit/dl/`, outputs in `./_referee_audit/out/`, and the HTTP status log in `./_referee_audit/http.log`.

**Data fetched (≈265 files, all sequential):**
- 12 GCN circulars (JSON)
- the Skydex page
- the fermigbrst catalogue via HEASARC TAP (VOTable)
- 7 target CTIME files, 4 scat fit files and 2 GBM HEALPix maps
- 235 CTIME files for 80 control bursts
- 2 arXiv API queries

**HTTP status:** everything returned 200, with two exceptions:
- 16 `_v00` control files returned 404. All 16 were then fetched as `_v01`.
- One TAP query returned an in-band error because I had requested a column name that does not exist. I re-ran it as `SELECT *`.

**My own code:** the light-curve code (`myLC.py`) is mine and does not import `src/lc.py`. I ran the bundle's `lc.py` only to cross-validate individual pairs.

**Process note:** one run of my own null script peaked at about 8 GB RSS, at or just over the brief's memory limit. I then shrank its internal k-grid. No result depends on that run's memory footprint.

---

## 1. Summary of the submission's claims

- **T1 (position): PASS.**
  - 251214B's XRT/UVOT afterglow lies 0.035° from the 251115A LAT centre, inside the LAT r90 of 0.36°.
  - The two GBM positions are consistent once the GBM radii are treated as 1σ (deviation D3).
- **T2 (GBM vs GBM light curve): PASS.**
  - χ² at 256 ms is 65.7/68 (p = 0.55); p64 = 0.76; r256 = 0.842.
  - Best shift τ = +0.704 s.
- **T3 (spectrum): PASS, weak.**
  - Uses the scat-file Comptonized fits (D1).
  - Separations: 1.87σ in log Epeak and 1.54σ in α.
- **T4 (SIS delay): PASS.** A 29.2 d delay needs σ_v = 160–270 km/s.
- **T5 (chance coincidence):** N_exp = N_pos × f_LC_obs × f_spec = 5.49 × 0.0024 × 0.091 = 0.0012.
- **Verdict:** "SUPPORTS, weakly (~3σ global)". Post-outcome sensitivity checks give 0.0007–0.0056.
- **Scope:** XRT Source 4, UVOT "Image 1", the VLT lens and the SIE model are explicitly out of scope.

## 2. What I reproduced (my numbers)

| item | submission | referee (own code / own calc) | status |
|---|---|---|---|
| T1: 251214B XRT offset from LAT centre | 0.0348° | 0.0348° (UVOT: 0.0347°) | ✔ |
| T1: GBM–GBM separation | 14.80° | 14.80° | ✔ |
| T1: XRT Source 4 – XRT afterglow | 10.43″ | 10.43″ | ✔ |
| T1: GCN inputs (42692, 42696, 42733, 43088, 43089, 43098, 43105) | as used | all values match the circulars | ✔ |
| T1: GBM HEALPix maps (include systematics) | not used | LAT position at the 62.4% credible level of the 251115A map; XRT position at the 64.6% level of the 251214B map; the 90% regions overlap | ✔ supports PASS |
| T2: χ²₂₅₆ / p256 | 65.7/68, 0.555 | 65.7/68, **0.555** | ✔ |
| T2: r256 | 0.842 | **0.842** | ✔ |
| T2: τ, μ | +0.704 s, 4.45 | +0.704 s, 4.45 | ✔ |
| T2: p64 | 0.783 (compare) / 0.764 (compare_fast) | 0.768 | ✔ |
| T2 robustness: background order 0/1/2, wider windows, adding B n5, A n7+n8 only | — | p256 = 0.43–0.56, r256 = 0.842–0.849, τ = +0.704 in every case | ✔ robust |
| T2 stretch (secondary) | s = 1.035 (1σ 1.035–1.045), Δχ²(s=1) = 4.3 | s = 1.037 (1σ 1.0325–1.045), Δχ²(s=1) = 4.4, with A properly integrated over the 256 ms bins | ✔ (see m2) |
| T3: scat Comp values | as in t3_spectrum.json | identical; error order confirmed as (value, −err, +err) | ✔ |
| T3: z values | 1.87σ / 1.54σ | 1.87σ / 1.54σ | ✔ |
| T4: Δt range, σ in [150, 350] | 2.89–649 d | 2.888–649.2 d (own distance integrals, no astropy.cosmology) | ✔ |
| T4: σ needed for 29.2 d | 160–270 (10 km/s grid) | 161.2–267.6 km/s on a continuous grid | ✔ |
| T4: zL = 0.702 cases (zS = 1.5/2/3) | 190/181/174 km/s; image separation 0.88/0.97/1.06″ | 190.1/181.1/174.0; 0.885/0.975/1.056″ | ✔ |
| T5(d): N_pos (≤ 1°, 1–1000 d) | 5.486, 6 overlaps | 5.486, 6 overlaps | ✔ arithmetic, but see M1 |
| T5(d): N_pos, no cap | 20.10 | 20.105, 24 overlaps | ✔ arithmetic, but see M1 |
| T5(a): dimmed controls vs 251115A | 0/1194 | **0/240** (80-burst random subset, no clipping of the source). Best r256 among p256 ≥ 0.55 is 0.46 | ✔ |
| T5(b): f_LC_obs | 48/20000 = 0.0024 | **11/3160 = 0.0035** (95% CI 0.0017–0.0062; theirs 0.0018–0.0032) | ✔ consistent |
| T5(b): f_LC_pass | 0.452 | 0.491 | ✔ |

**Pair spot-checks** (`_referee_audit/out/spot_pairs.png`). My code and the bundle's `lc.compare_fast` were run on the same files:

| pair | type | mine (p256 / r256) | bundle's code (p256 / r256) |
|---|---|---|---|
| bn260208634 / bn110227229 | passing | 0.730 / 0.856 | 0.685 / 0.856 |
| bn130829672 / bn201127147 | passing | 0.916 / 0.880 | 0.916 / 0.880 |
| bn200619252 / bn131127696 | passing | 0.999 / 0.877 | 0.998 / 0.877 |
| bn260302597 / bn220310122 | random failing | 0.325 / 0.018 | 0.324 / 0.025 |
| bn110120666 / bn260208634 | random failing | 0.000 / 0.251 | 0.000 / 0.251 |
| bn260421176 / bn201215266 | random failing | 0.584 / −0.189 | 0.583 / −0.190 |

- τ is identical in all six pairs.
- p64 differs in two pairs: 0.41 vs 0.15, and 0.18 vs 0.02.
- **All three passing pairs are single, smooth, FRED-like pulses.** The 11 passes in my null involve only 8 distinct templates, with 4 bursts recurring in several passing pairs. The double-pulse-plus-spike morphology of the target pair is visibly more distinctive (figures/t2_lightcurves.png).
- This matches Ahlgren & Larsson (2020), who found that "the most similar pairs are single-pulsed GRBs".

## 3. Issues

### FATAL
None. Every number the verdict rests on reproduces, and I found nothing that makes the stated result false.

### MAJOR (must fix before release)

**M1. T5(d) does not implement the frozen sample definition; N_pos is inflated about 8×.**
- FREEZE T5(d) restricts the trials to bursts with "error radius ≤ 1 deg (non-GBM-only localisation)". `src/t5_position.py` (and `t5_sensitivity.py`) apply only `error_radius <= 1.0`.
- The fermigbrst `error_radius` has a pile-up of **202 bursts at exactly 1.000°**, while the distribution is continuous above it (208 bursts in (1.0, 1.5]°). Those 202 positions are quoted to ≤ 2 decimals, like GBM-only positions. This is the GBM statistical-radius floor. These are GBM-only localisations, whose true 90% radii including systematics are several degrees.
- They contribute **88% of N_pos**:

| sample | capped (1–1000 d) | uncapped |
|---|---|---|
| as run (≤ 1°) | 5.486 | 20.105 |
| 1.000° floor excluded | **0.683** | **2.385** |

- **All five "other chance-overlap pairs" in D4(f) / REPORT §5 involve a 1.000° burst:** bn230426853, bn180412425, bn190401139, bn120130938 and bn241223506. So that table is not drawn from the frozen sample. Its message, "five other pairs overlap by chance, none comes close", has to be withdrawn or relabelled.
- The statement "observed overlaps: 6, including this pair" against N_pos = 5.49 becomes 1 observed against 0.68 expected.
- With the frozen formula and the corrected sample:
  - N_exp ≈ 0.683 × 0.0024 × 0.0908 = **1.5 × 10⁻⁴**.
  - Uncapped: 5.2 × 10⁻⁴.
  - Uncapped with the s1 spectral null: 6.7 × 10⁻⁴.
- This moves the result *in the claim's favour*. It is still a code-versus-pre-registration mismatch, and it changes the headline number, the D4(f) table and the whole §6 sensitivity table, so it has to be re-run and re-reported.
- Cross-check: with the correction, P(≥ 1 chance positional overlap) = 1 − e^(−0.683) = 0.50. That agrees with Skydex's own p_global,LAT = 0.569. The uncorrected value, 0.996, does not.

**M2. The SUPPORTS verdict rests on two post-data deviations, and the Verdict section does not say so.**
- **D3 (post-outcome; turned T1 from FAIL into PASS).** It is honestly labelled, and it is correct on the merits:
  - GCN 42692/43088 give only a "statistical uncertainty". GCN 42792 and 43120 state that each GBM position is consistent with the LAT and BAT positions respectively.
  - The official HEALPix maps, which include systematics, put each arcsecond position at the 62–65% credible level of the other burst's GBM map (§2).
- **D1 (after data were touched, before spectral values were opened).**
  - Under the literal frozen text ("If either burst lacks a catalogue fit, T3 = UNDETERMINED"), the empty browse-table `flnc_*` fields for bn251214377 make T3 UNDETERMINED. The verdict would then be **CAN'T TELL**.
  - I confirmed that the browse table has no flnc_comp fit for bn251214377. Nine of the 23 December-2025 triggers lack one, so the gap is not unique.
  - The scat file is the GBM catalogue pipeline's product, so D1 is defensible. But it is a verdict-changing choice.
- **Required:** state both facts in the Verdict section. That is: "Without D1 the frozen rule gives CAN'T TELL; the uncorrected T1 code gave FAIL; both deviations are justified because …". The pre-registration claim in the "Reproduce" section ("Deviations D1–D5 are logged in order") is true but incomplete without this.

**M3. The trials and independence accounting behind "~3σ global" needs to be stated as an estimate, with its known biases.**
- **(a) The 1000 d cap is not part of the search the claim actually made.** Skydex ranked all pairs with Δt ≥ 1 d (3,619 bursts, 6.5 M pairs) with no upper cap. The cap is a reasonable physical prior: T4 reaches 1107 d only at σ = 400 km/s. But the look-elsewhere effect belongs to the search that was run. The uncapped variant should be primary, or at least shown beside the frozen number.
- **(b) Swift-only bursts are not counted.** These are Swift bursts absent from fermigbrst, which Skydex's search included. That makes N_pos a lower bound. A rough allowance (the bursts that pair with LAT-sized circles roughly double) gives about a ×2 factor.
- **(c) f_LC and f_spec are not independent.** In my 3160-pair null, the spectral-bar pass rate is 0.129 among light-curve-bar passes and 0.094 among failures (ratio 1.37, z = 2.7). The product N_pos × f_LC × f_spec is therefore somewhat anti-conservative.
- **(d) The "multi-peak" stratum does not separate shapes.** The D4 peak counter (prominence ≥ 3σ on noisy 256 ms data) labels 347 of 398 controls (87%) "multi". The passing control pairs I inspected are visibly single smooth pulses. "Both bursts here are multi-peaked, so the multi-peak stratum is the fair comparison" overstates what that stratum is.
  - The s1-multi value of 0.0007, the low end of the quoted range, should not be presented as a peer of the frozen number.
  - A morphology-aware null would be the real fix: for example, "two separated pulses plus a sharp spike", as in Wolk's ≥ 2-pulse split on Skydex (0.004%).
- **Corrected range.** Combining M1 with (a)–(c): about 1.5 × 10⁻⁴ (frozen definition, corrected) up to about 1–3 × 10⁻³ (uncapped, s1, my f_LC = 0.0035, correlation factor 1.37, rough ×2 for Swift-only trials). That is roughly 3σ to 3.6σ (one-sided).
- **Required:** replace the §6 table with this corrected range and say plainly that the significance is an order-of-magnitude estimate.

### MINOR

**m1. D3 conversion factor.**
- The factor 2.146 (2D-Gaussian 90% radius ÷ per-axis σ) assumes every radius is a per-axis σ. GBM's "1σ" radius is a 68% containment radius, so 90% = 1.42 × r68.
- That gives a combined 90% radius of **16.3°**, or 18.3° if the 3.7° systematic is read as a per-axis σ. Both still exceed the 14.8° separation, so T1 stays PASS.
- Better: replace the hand calculation with the HEALPix containment test above.

**m2. Stretch fit.**
- `results/t2_target.json` contains `dchi2_stretch1` = 4.33, but the committed `src/t2_target.py` never computes it. The JSON is not reproducible from the repository.
- The fit point-samples A at 64 ms but uses `fAv/4` as if A had been averaged over 256 ms. The quoted 1σ interval has the best fit sitting on its edge.
- My properly integrated fit gives nearly the same answer: s = 1.037 (1σ 1.0325–1.045), Δχ² = 4.4. So the number survives.
- The REPORT should quantify, not just note, that this is formally in strong tension with Skydex's BAT-vs-GBM s = 0.9992 ± 0.0015: about 6σ if both errors are taken at face value. Either the GBM-vs-GBM stretch is systematics-limited (different detector angles and backgrounds) or one of the errors is too small. As written, "I did not test it further" leaves a potentially discriminating observable hanging.

**m3. Construction of null (a).**
- `np.clip(x.rate*f, 0)` rectifies the noise in background-only bins into a small positive offset.
- The dimmed realisations also subtract the exact background model they were drawn from, so they carry no background-fit error.
- The two effects push in opposite directions and are small. My unclipped re-implementation also gives 0/240.
- The caveat that the null is "a little stricter in the claim's favour" is confusing. A noisier null makes passes harder, so it is *anti-conservative*, i.e. biased toward the claim. Say that.

**m4. p64 is implementation-sensitive.**
- On control pairs, p64 differs between my code and yours (0.41 vs 0.15; 0.18 vs 0.02). The target's p64 (0.77) is stable.
- REPORT §2 mixes `compare` (p256 = 0.55) with `compare_fast` (p64 = 0.76, cited as "0.76"). Use one function throughout.

**m5. T3 is weakly informative.**
- The numbers are correct and the error ordering is right. I verified it from the Band β entry [−2.034, 7.966, 0.034], whose −err reaches exactly the −10 lower bound.
- 251214B's 1σ Epeak range is 158–643 keV, and 11.7% of random catalogue bursts pass against 251115A (s1).
- The fit intervals differ: 251115A covers −1.0 to 12.3 s (whole burst), while 251214B covers −1.0 to 5.1 s, only its first pulse, so hard-to-soft evolution biases the comparison.
- 251115A's own Epeak is model-dependent: Comp gives 75 keV, Band gives 44 keV.
- A matched-interval check would be cheap and much more informative: fit 251115A over [−1.0, 5.1] + τ s with the same model. Until then, "PASS, weak" is the right label.

**m6. T4 is non-discriminating, and one T4 input is hard-coded.**
- The PASS bar is reached over 2.9–649 d, so it could essentially only fail for delays outside about a day to a couple of years. Say so.
- `leading_image_brighter` is hard-coded `True`. It is correct: 251115A is brighter by fluence and by count ratio. But it should be computed or cited.

**m7. Pre-registration provenance.**
- The freeze-to-results history spans 12 minutes of self-reported git timestamps, with no external anchor such as a pushed tag or a DOI.
- FREEZE was written after reading the Skydex page, which already contains detailed light-curve and statistic values.
- Neither point is wrong, but the REPORT's "written before any data were touched" should be worded as "before any data were downloaded; after reading the claim page".

**m8. PRIOR_ART accuracy.**
- **Error to fix:** Mukherjee & Nemiroff (arXiv:2301.09436) report light-curve differences of 3.0σ (GRB 950830), 8.3σ (090717A) and **8.3σ (200716C)**. PRIOR_ART says "reject 200716C at about 3.1σ".
- **Verified correct:** arXiv:1406.3102, 2006.07095 (~2,700 GBM GRBs, no convincing candidate), 2508.21413 (six candidates: 081122A, 081126A, 090717A, 110517B, 200716C, 210812A; all rejected), 2604.06311 (17 cluster-lensed candidates), and astro-ph/9403045 (Nemiroff et al. 1994, BATSE inter-burst echo search, null).
- **Not verified by me:** Veres 2009, Davidson 2011, Goldstein 2011 (080804A / 081109A), and "three possible pairs" in Ahlgren & Larsson. Add citations that can be checked.
- **Missing:** the review by Levan et al. 2025 (arXiv:2503.19977). It covers exactly this topic and notes that GRB lensing need not be strictly achromatic.

**m9. Credit and dates.**
- REPORT says the claim was posted 2026-12-11. PRIOR_ART says 2026-12-12 01:03 UTC. The Skydex page shows "discovered Dec 11, 2026; posted Dec 12, 2026 · 01:03 UTC". Use both dates consistently.
- The handle "@vibecadding" does not appear on the Skydex page, which gives GitHub @astronomy-AI. Cite where it comes from or drop it.
- The follow-up authors (Bloom, Wolk, Guillochon, Mathur) are named, and the descriptions of Mathur ("1280 keV unconstrained") and Bloom (stretch 1.01 ± 0.03) are accurate.
- T2, T5(a) and T5(e) closely reproduce existing follow-ups:
  - Bloom's GBM-vs-GBM reanalysis.
  - Wolk's dimmed-control null (0/2,790 vs 251115A; 0.004% for ≥ 2-pulse pairs).
  - Skydex's own GBM–GBM r256 = 0.8154 and 0/282 null.
- The REPORT should say explicitly that its results independently reproduce those analyses. As written, it reads as if the matched-SNR null were new here.

**m10. Small wording points.**
- Of GCNs 43095, 43103 and 43123, only 43123 says "likely host". 43095 says "poss. host" and 43103 says "might be the host".
- D4 refers to "the 6 positional-overlap pairs", but the table has 5 plus the target. After M1 the table changes anyway.

## 4. Does the report misstate Skydex?
Not materially. The following are all accurate against the page:
- 5.5σ / 6.94σ headline significances
- p_global,LAT = 0.569
- 3,619 bursts and 6.5 M pairs
- s = 0.9992 ± 0.0015 (BAT vs GBM)
- r = 2.64
- the 0.55″ elliptical at z_phot 0.702

"Most of the Skydex significance rests on evidence this test does not cover" is fair. Skydex's "ultra-conservative" 5.50σ tier still multiplies in the XRT Source 4 factor (p = 2.7 × 10⁻⁴).

## 5. Wording and the verdict reading

- **Literal frozen rule:** T1–T4 PASS (given D1 and D3) and N_exp = 0.0012 ≤ 0.003, so the rule gives **SUPPORTS**. The sensitivity range 0.0007–0.0056 is post-outcome (D5) and does not govern. CAN'T TELL would therefore not be the correct reading of the frozen rule.
- **After correcting M1:** the straddle largely disappears.
  - All of the frozen, s1 and uncapped variants fall below 0.003 (1.5 × 10⁻⁴ to 6.7 × 10⁻⁴).
  - Only once the unquantified Swift-only trials and the LC–spectrum correlation (M3) are added does the estimate approach about 3 × 10⁻³.
  - So "SUPPORTS, weakly (~3σ)" is a defensible reading. I would give the significance as "about 3–3.5σ, order-of-magnitude".
- **Where the headline could mislead:**
  1. It does not say that the verdict depends on two post-data deviations, D1 and D3 (M2).
  2. "SUPPORTS" could be read as independent confirmation of lensing. What was actually shown is narrower: from gamma rays and position alone, the pair is consistent with a scaled, shifted copy, and an unrelated pair this good is rare (~10⁻³). T3 and T4 are close to non-discriminating, and the stretch shows unexplained ~2σ (GBM–GBM) and ~6σ (vs. Skydex BAT–GBM) tensions.
- **Suggested headline:** "Under the frozen rule: SUPPORTS, weakly. The gamma-ray and position data are consistent with lensing and unusual at roughly the 3σ level; they do not confirm it. The verdict depends on deviations D1 and D3 (see §…)."

## 6. Required for release
1. Fix T5(d) to exclude GBM-only (1.000° floor) localisations, as FREEZE specifies. Re-run N_pos, N_exp, D4(f) and the §6 sensitivity table, and report the uncapped value beside the frozen one (M1, M3a).
2. Disclose in the Verdict section what D1 and D3 do to the outcome (M2).
3. Replace the §6 range with the corrected range and its known biases: Swift-only trials, LC–spectrum correlation, and a peak classifier that does not separate shapes (M3).
4. Make the stretch result reproducible from committed code, and quantify its tension with Skydex (m2).
5. Fix the factual errors in PRIOR_ART and the credit/date inconsistencies (m8, m9).

The core measurements are sound and reproduced independently: position, light curve, spectrum values, delay physics, and the matched-SNR null. But the trials number in the headline comes from a sample that does not match the pre-registration, and the verdict's dependence on post-data deviations is not stated in the headline. Both need a revision and re-check, not just copy edits.

VERDICT: REVISE
