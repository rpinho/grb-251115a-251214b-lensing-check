# Referee report (R2): "An independent public-data test of the lensed-GRB claim GRB 251115A / GRB 251214B"

Referee: blind and independent, round 2. I ran every check myself, in the foreground.
- My scripts are in `_referee_audit/scripts/`, downloads in `_referee_audit/dl/`, outputs in `_referee_audit/out/` and the request log in `_referee_audit/http.log`.
- I ran the committed code only inside a sandbox copy (`_referee_audit/repro/`). No file in the submission was modified.
- Environment: a venv built from `requirements.txt` (numpy 2.5.5, scipy 1.18.1, astropy 8.0.3; Python 3.14). Python ran under `nice -n 15`.

**Data fetched (about 134 HTTP requests, all sequential, all returned 200):**
- fermigbrst and fermilgrb, via HEASARC TAP as VOTable;
- `glg_tcat` headers for 60 GBM triggers (each needed a directory listing plus the file);
- 5 target CTIME files;
- the Skydex page;
- GCNs 42733, 43095, 43103 and 43123;
- one arXiv API query (2503.19977).

One failure was my own fault: a shell-quoting bug sent no requests for the first CTIME attempt. Its log lines were removed and the files were fetched correctly on the second attempt.

---

## 1. Status of the R1 items

| item | status | evidence |
|---|---|---|
| **M1** T5(d) sample ≠ frozen "non-GBM-only" | **Resolved**, with a small residual (see N2) | `src/t5_position.py:7` and `src/t5_sensitivity.py:15` now use `error_radius < 0.999`. I reproduce N_pos = **0.683159** (capped; 917 bursts, 115,074 pairs, 1 overlap) and **2.385325** uncapped. Both match `results/t5_position.json` and `t5_sensitivity.json` to every printed digit. D4(f) is relabelled (REPORT l.146–156). |
| **M2** verdict depends on D1 and D3 | **Resolved** (one clause still to add) | REPORT l.27–33 states that, read literally, the frozen text without D1 gives UNDETERMINED and so CAN'T TELL. It also states that the first T1 run gave FAIL. It does not quite say "…and a T1 FAIL would have made the frozen verdict DISFAVOURS". Add that clause, so the reader sees that both outcomes the rule allows depended on a deviation. |
| **M3** trials and independence accounting | **Partly resolved** | (a) The uncapped value is shown (§6 row 2). ✔ (b) A ×2 Swift-only allowance is added and labelled as rough. ✔ (d) Multi-peak strata are demoted to "information only" (l.143). ✔ The text says "order-of-magnitude". ✔ **(c) The correlation is measured but applied with the wrong factor.** See N1. |
| m1 D3 factor | **Resolved in REPORT**; FREEZE not reconciled | The REPORT uses 1.42 × r68 = 16.2° (`t5_position.py:40`). FREEZE D3 still says 24.5° (2.146 factor), and D6 does not record the change of factor. Add one line to the D6 log (N4). |
| m2 stretch reproducibility | **Resolved** | `src/t2_stretch.py` runs from committed code on freshly downloaded `_v00` CTIME files. I ran `t2_target.py` and then `t2_stretch.py`. They reproduce s = 1.0375, a Δχ² ≤ 1 range of 1.0325–1.045, Δχ²(s = 1) = 4.3447 and a tension of 2.061σ, identical to the JSON. Details in §3. |
| m3 null (a) direction | **Resolved** | REPORT l.180 now says the null is biased toward the claim. The clip at `t5_null.py:64` remains but is disclosed. |
| m4 one LC function | **Resolved** | `compare_fast` is used throughout. From a fresh run: χ² = 65.83/68, p256 = 0.552, p64 = 0.764, r256 = 0.842, τ = 0.704 s. The exact optimiser gives p256 = 0.555, as quoted. |
| m5 T3 weak | **Resolved as disclosure** | Caveats at l.99–110. The matched-interval fit is honestly marked "Not done". |
| m6 T4 non-discriminating; hard-coded flag | **Resolved** | l.118. The flag is now computed (`t2_target.py:41`, k = 0.2207 < 1). |
| m7 pre-registration wording | **Resolved** | l.187. |
| m8 PRIOR_ART accuracy | **Mostly resolved** | Mukherjee & Nemiroff are now quoted correctly (3.0/8.3/8.3σ). Levan et al. 2025 is added, and I checked it on arXiv: six authors, and the abstract says GRB lensing "may not be achromatic". REPORT l.183 paraphrases this fairly. **Still open:** Veres 2009, Davidson 2011 and Goldstein 2011 still have no checkable reference. The file header still says "compiled … before data were touched", although it was edited after R1 (N5). |
| m9 credit and dates | **Partly resolved** | Dates are now consistent with the page: discovered 11 Dec, posted 12 Dec 01:03 UTC, commit 983dbfc. **"@vibecadding" still does not appear on the Skydex page** (I fetched it again: 0 hits). REPORT l.6 and PRIOR_ART still use it without a source. Cite the X post or drop the handle. The REPORT now says its results reproduce Bloom's and Wolk's (l.15). ✔ |
| m10 wording | **Resolved** | l.53 matches GCN 43123 ("likely host"), 43095 ("poss.host") and 43103. GCN 42733 does say six uncatalogued sources and "cannot identify which, if any, is the afterglow". ✔ |

## 2. Task 2: N_pos with the D6 sample, and whether "< 0.999" is the right cut

**Reproduced** (`_referee_audit/scripts/npos.py`, from my own TAP download of fermigbrst, 4,441 rows):

| sample | capped (1–1000 d) | uncapped | observed overlaps (capped / uncapped) |
|---|---|---|---|
| ≤ 1.0° (R0) | 5.4865 | 20.1048 | 6 / 24 |
| **< 0.999° (D6)** | **0.68316** | **2.38532** | 1 / 3 |

**Is excluding exactly 1.000° the right implementation?** It is a good proxy, but not an exact one. I checked the `LOC_SRC` keyword in the GBM `glg_tcat` headers.
- **Inside the sample:** all **36** bursts with 0.5 ≤ r < 0.999°, the complete set, are non-GBM: 19 LAT, 16 IPN and 1 MAXI. Together they carry 0.378 of the 0.683. Bursts below 0.5° carry the rest and lie far below any GBM statistical radius. **I found no GBM-only position left inside the sample.**
- **At the 1.000° pile-up:** 19 of the 20 bursts I sampled are `LOC_SRC = Fermi, GBM`. Fifteen were drawn at random, and the five D4(f) bursts were added.
- **The exception is bn241223506: `LOC_SRC = Fermi, LAT`, r = 1.0°.** This is a genuine non-GBM-only localisation that the D6 cut wrongly drops. It pairs with bn251118855, a Swift position with r = 0.0006°, 330 d apart and overlapping. So that pair **belongs in the frozen sample**:
  - "observed overlaps: 1 (this pair only)" (REPORT l.133) should read **2**, against 0.70 expected (P(≥ 2) = 0.16, unremarkable);
  - "All five involve a GBM-only 1.000° localisation" (l.147; FREEZE D6) is false for that pair, which fails T2 and T3 badly (p256 = 0, z = 33/61);
  - N_pos becomes 0.702 (capped) and 2.458 (uncapped).
- **Bursts with a public LAT position that fermigbrst records as GBM.** Seventeen 1.000° bursts match a fermilgrb entry (2008–2022) with r_LAT ≤ 1°. I checked four of them, and their tcat files say GBM. The frozen definition ("fermigbrst bursts … non-GBM-only localisation") arguably excludes them. Skydex's search over LAT and Swift positions would have included them.
  - Substituting the LAT positions gives N_pos = 0.797 capped and 2.80 uncapped, i.e. +17%.
  - This is a trials undercount of the same kind as the Swift-only one. The rough ×2 allowance in §6 should be described as covering it too.

**Effect on the headline:** N_exp(frozen) = 1.5 × 10⁻⁴ → 1.53 × 10⁻⁴ (bn241223506 added) or 1.74 × 10⁻⁴ (LAT-catalogue positions). The verdict is unchanged. The better implementation is to select on `LOC_SRC` rather than on radius.

## 3. Task 4: stretch

- **Reproducibility:** `src/t2_stretch.py` reproduces every stretch field in `results/t2_target.json` exactly. It must be run after `t2_target.py`, which rewrites the JSON; the Reproduce block has the right order.
- **Independent check:** a brute-force grid with analytic μ, τ on a 4 ms grid over ±0.6 s, and s in steps of 0.0025 (`scripts/stretch_grid.py`) gives the same profile:

| s | Δχ² |
|---|---|
| 0.9975 | 4.04 |
| 0.9992 | 4.25 |
| 1.000 | 4.34 |
| 1.010 | 6.58 |
| 1.020 | 3.54 |
| 1.035 | 0.01 |
| 1.0375 (best) | 0 |

  The Δχ² ≤ 1 range is 1.0325–1.045, and the Δχ² ≤ 4 range is 1.02–1.0575.
- **Is "about 2σ" fair?** Yes. Δχ² = 4.25 at Skydex's s gives 2.06σ for one parameter. Skydex's ±0.0015 is negligible against the GBM–GBM width.
  - The R1 figure of "~6σ" came from local curvature, and I withdraw it. The profile is bumpy: secondary minima at s ≈ 0.9975 and 1.02, and a ridge at 1.01. That is typical of a 256 ms bin-phase effect on a 70-bin χ². A quadratic extrapolation is therefore not meaningful.
  - The REPORT's own sentence ("about 2σ … not parabolic, so I quote Δχ² directly") is accurate. It should add that the profile is non-monotonic, so the 2σ is nominal.
  - Bloom's 1.01 ± 0.03 is quoted correctly from the page.

## 4. Task 3: the empirical joint LC+spectrum rate (`src/t5_null.py:104–124`)

**The code is correct.** I rebuilt the control-index mapping from the saved `fb` array. The two dropped controls are bn210602865 and bn150618674, identified from the stored T90 ratios. I then recomputed independently (`scripts/corr.py`):

| quantity | value |
|---|---|
| pairs with spectra on both members | 16,131 |
| as-good-as-observed light-curve passes among them | 41 |
| of those, also passing the spectral bar | **8** |
| joint rate | 8/16,131 = **4.96 × 10⁻⁴** (Clopper–Pearson 95%: 2.1–9.8 × 10⁻⁴) |
| P(spec \| LC-bar pass) / P(spec \| LC-bar fail) | 0.1060 / 0.0766 = 1.384 |

All of these match `t5_null.json` exactly.
- The 8 joint passes involve 14 distinct bursts. The 48 light-curve passes involve 61 distinct bursts. So no single template dominates.
- Three controls have zero quoted spectral error (bn200702892, bn150227702, bn160125368). Their effect is negligible.

**But the sensitivity table applies the wrong correlation factor (N1).** See §5.

## 5. New issues

### FATAL
None.

### MAJOR
None. Everything the verdict rests on reproduces from public data and committed code. Every issue below moves the stated numbers by less than a factor of about 2, and none changes what the frozen rule returns.

### MINOR (edits required before release)

**N1. The LC–spectrum correlation factor in §6 rows 4–6 is the wrong conditional, so the quoted upper end of the range is too optimistic.**
- The factor 1.38 is P(spec | *T2-bar* pass) / P(spec | T2-bar fail). But N_exp multiplies f_spec by the *as-good-as-observed* rate f_LC_obs. The relevant enhancement is therefore P(spec | LC_obs pass) / P(spec), which is 0.195 / 0.0894 = **2.18**. That is consistent with the 2.27× joint/product ratio that the REPORT itself quotes at l.132.
- With 2.18:

| row | N_exp | one-sided |
|---|---|---|
| no cap + s1 + correlation | 1.46 × 10⁻³ | 2.98σ |
| … + ×2 Swift-only | 2.91 × 10⁻³ | 2.76σ |
| … + the R1 referee's f_LC = 0.0035 | **4.2 × 10⁻³** | **2.63σ** |

- The empirical joint rate at its 95% upper bound, uncapped and ×2, gives 4.7 × 10⁻³ (2.60σ). With the LAT-catalogue N_pos it gives 5.5 × 10⁻³ (2.55σ).
- So the honest post-outcome range is about **1.5 × 10⁻⁴ to 5 × 10⁻³ (≈ 3.6σ to 2.6σ)**, not "1.5e-4 to 2.7e-3 (3.6σ to 2.8σ)".
- The upper end now crosses the 0.003 SUPPORTS bar. This is post-outcome and does not change the frozen reading, but the Verdict section (l.23) should say so.
- Fix: use 2.18 in rows 4–6, or drop those rows in favour of the two empirical-joint rows, and quote the joint-rate CI.

**N2. The D6 cut drops one genuine LAT localisation, and the text about it is wrong** (§2).
- bn241223506 is `LOC_SRC = Fermi, LAT` at r = 1.000°.
- Correct REPORT l.133 to "2 observed (this pair and bn241223506/bn251118855)", and correct l.147 and FREEZE D6 ("all five … GBM-only") to "four of five".
- Better: select the sample on tcat `LOC_SRC`.
- Mention that bursts with LAT positions that fermigbrst records as GBM (+17% in N_pos) are a further trials undercount, folded into the rough ×2.
- The R1 report made the same over-generalisation ("these are GBM-only localisations"), so this correction is partly against R1.

**N3. "What is new here is the joint chance rate" (l.16) overstates novelty.**
- Skydex already gives a trials-corrected joint probability (p_global,LAT × waveform × …), and Mathur's audit gives 3–5.5σ.
- What is new here is narrower:
  - the catalogue-based spectral null;
  - the empirical joint light-curve × spectrum rate;
  - a positional trials count from fermigbrst radii that agrees with Skydex's p_global,LAT (0.50 vs 0.569).
- Say that.

**N4. The D3 numbers are inconsistent across documents.**
- FREEZE D3 logs a 24.5° combined radius (2.146 factor). REPORT and code use 16.2° (1.42 factor, after R1 m1).
- Both give PASS. But the change of factor after R1 should be recorded in D6, or in a D7 entry.

**N5. Provenance and credit leftovers.**
- PRIOR_ART says "compiled 2026-12-12, before data were touched", but it was edited after R1. Add "revised after R1".
- Give arXiv or ADS identifiers for Veres 2009, Davidson 2011 and Goldstein 2011, or drop them.
- Cite the source for "@vibecadding" (REPORT l.6; PRIOR_ART l.4), or remove the handle.

**N6. (Wording) Verdict, D3 bullet.** Add the clause "…which under the frozen rule would have made the verdict DISFAVOURS" (M2 remainder).

## 6. Task 5: does the REPORT overstate the evidence or misstate anyone?

I compared every Skydex or follow-up statement in the REPORT against the page I fetched again.

**Accurate:**
- 3,619 bursts and 6.5 M pairs, Δt ≥ 1 d;
- p_global,LAT = 0.569;
- the 5.50σ / 6.94σ headlines, and that 5.50σ is "gamma-ray + XRT alone";
- s = 0.9992 ± 0.0015;
- Wolk's 0/2,790 and 0.004% for ≥ 2-pulse pairs;
- Bloom's 1.01 ± 0.03;
- Mathur's "1280 keV … unconstrained";
- ten follow-ups;
- the dates and commit 983dbfc.

**Overstatements:** only N3 (novelty) and N1 (the upper end of the range). "SUPPORTS, weakly … does not confirm lensing … rests mostly on evidence not tested here" is a fair summary.

**D1 and D3:** the Verdict section is honest about both. Apart from the one missing clause (N6), it says what each deviation did to the outcome and why it is justified.

## 7. Bottom line

- All R1 MAJOR items are resolved, M3(c) only partly.
- The reproduced numbers stand: N_pos = 0.683 / 2.385, the stretch fields, and the joint rate of 8/16,131.
- What remains is minor:
  - one correlation factor misapplied, which widens the post-outcome range to about 2.6–3.6σ;
  - one LAT burst mislabelled, which makes 2 observed overlaps, not 1;
  - wording, provenance and credit edits.
- None of it changes the frozen verdict. Under the frozen rule the result reads SUPPORTS, weakly (N_exp ≈ 1.5 × 10⁻⁴). On the post-outcome assumptions the significance is about 2.6σ to 3.6σ, order of magnitude.

VERDICT: ACCEPT_WITH_EDITS
