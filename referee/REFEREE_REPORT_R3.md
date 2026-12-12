# Referee report (R3, confirmation round): "An independent public-data test of the lensed-GRB claim GRB 251115A / GRB 251214B"

Referee: blind and independent, round 3. I did every check myself, in the foreground, with no subagents.
- **Where things are:** scripts in `_referee_audit/scripts/`, downloads in `_referee_audit/dl/`, outputs in `_referee_audit/out/`, request log in `_referee_audit/http.log`.
- **Environment:** a venv built from `requirements.txt` (numpy 2.5.5, scipy 1.18.1, astropy 8.0.3; Python 3.14). Every command ran under `nice -n 15`.
- **No submission files were modified.** I regenerated REPORT.md only in a sandbox copy (`_referee_audit/repro/pkg`, from `git archive HEAD`).
- **Data fetched:** 16 HTTP requests, all sequential, all returned 200.
  - One HEASARC TAP query of fermigbrst (4,441 rows).
  - Seven GBM trigger directory listings plus seven `glg_tcat` files.
  - One copy of the Skydex page.
- **Commit audited:** 519c1f0 ("R2 edits").

---

## 1. Status of the R2 items

| item | status | evidence |
|---|---|---|
| **N1** wrong correlation conditional | **Resolved** | `src/t5_sensitivity.py:26` now uses P(spec \| LC as good as observed) / P(spec) = 0.19512 / 0.09085 = **2.148**. The denominator is the catalogue-pair f_spec (64,261 pairs). R2's 2.18 used the spectral pass rate inside the 16,131 null pairs, 0.08939. Both estimate the same quantity, so the 1.6% difference is immaterial: rows 4–6 move by at most 1.6% and no σ value changes at 2 d.p. (§2). The 95% upper-bound row on the joint rate is added. The Verdict section (l.32–33) now states that 3 of the 9 post-outcome variants exceed the frozen 0.003 bar. |
| **N2** LAT burst at the 1° floor wrongly dropped | **Resolved** (better than asked) | `src/get_locsrc.py` reads `LOC_SRC` for all 202 floor bursts. My recount gives 194 GBM (in four spellings, including "GBM FSW") and 8 non-GBM: 3 LAT, 3 IPN, 1 MAXI, 1 BAT. My spot-check of 7 tcat headers (4 non-GBM, 3 random GBM) matches `results/locsrc_floor.json` 7/7. REPORT l.133 now reads "2 observed overlaps", and the D4(f) table labels bn241223506/bn251118855 as in-sample. Each of the other four pairs contains a burst whose floor `LOC_SRC` is GBM; I checked all four. The extra trials from LAT positions recorded as GBM are folded into the ×2 (l.178). |
| **N3** novelty overstated | **Resolved** | REPORT l.16–24 now separates reproductions (Bloom, Wolk) from what is new (catalogue spectral null, empirical joint rate, catalogue-based trials count). It also says that Skydex and Mathur already give trials-corrected joint probabilities. |
| **N4** D3 factor inconsistent between FREEZE and REPORT | **Resolved** | FREEZE D7 records the change of factor from 2.146σ (24.5°) to 1.42 × r68 (16.2°), and notes that T1 is PASS either way. `t5_position.json` carries both values. |
| **N5** provenance and credit | **Partly resolved** | PRIOR_ART header now says "revised after referee R1". ✔ Veres, Davidson and Goldstein are dropped, with an explicit "cited in Ahlgren & Larsson 2020; I did not check them directly". ✔ **Still open:** "@vibecadding" is now worded as "shared on X by" (REPORT l.8; PRIOR_ART l.4), which no longer confuses the handle with the author. But it still has no source. I fetched the page again and "vibecadding" appears 0 times. See m1. |
| **N6** D3 counterfactual clause | **Resolved** | REPORT l.43: "My first T1 run gave FAIL, which under the frozen rule would have made the verdict DISFAVOURS." |

## 2. My numbers

### Positional trials, D7 sample (`scripts/npos_d7.py`, my own TAP download)

The sample is radius < 0.999°, plus the floor bursts whose `LOC_SRC` does not contain "GBM".

| sample | N bursts | pairs (capped) | N_pos capped (1–1000 d) | overlaps capped | N_pos uncapped | overlaps uncapped |
|---|---|---|---|---|---|---|
| D6 (< 0.999°) | 917 | 115,074 | 0.683158 | 1 | 2.385322 | 3 |
| D6 + bn241223506 only (R2 estimate) | 918 | 115,316 | 0.701962 | 2 | 2.457760 | 4 |
| **D7 (submitted)** | **925** | **117,073** | **0.841405** | **2** | **2.968937** | **4** |
| `results/t5_position.json` / `t5_sensitivity.json` | 925 | 117,073 | 0.8414058 | 2 | 2.9689407 | — |

- **Agreement.** The capped value agrees to every digit. The uncapped value agrees to 6 significant figures; the remaining difference is at the 1e-6 level, from the precision of the MJD column (VOTable vs CSV).
- **The two capped overlaps** are this pair and bn241223506/bn251118855. P(≥ 2 | 0.84) = 0.21. Uncapped, the extra overlaps are bn150403913/bn200803149 and bn091031500/bn161001045.
- **The 8 restored bursts add 0.159 to N_pos**, about 0.02 each, which is plausible. They enter at their catalogue radius of 1.000°. For the LAT, BAT and MAXI positions this overstates the true area, so N_pos is slightly high, and that bias works *against* the claim.
- **1 − e^(−0.841) = 0.569**, matching Skydex's p_global,LAT = 0.569 (confirmed on the page).

### Correlation and joint rate

I re-ran the R2 mapping script on the committed `t5_null_arrays.npz`. Every value matches `t5_null.json`:
- n_with_spec = 16,131;
- LC_obs passes with spectra on both members = 41;
- joint passes = 8;
- joint rate = 4.959e-4, Clopper–Pearson 95% interval 2.14–9.77 × 10⁻⁴.
- f_spec = 0.0908483 (359 bursts, 64,261 pairs), reproduced with my own pair loop (`scripts/fspec.py`).
- f_spec_target = 43/369 = 0.11653.

### Sensitivity table (`scripts/sens.py`, rebuilt from the primitive inputs)

| row | mine (corr 2.148) | package | mine (corr 2.183, R2 denominator) |
|---|---|---|---|
| frozen | 1.835e-4 (3.56σ) | 1.835e-4 (3.56σ) | same |
| no cap | 6.473e-4 (3.22σ) | same | same |
| + s1 | 8.303e-4 (3.15σ) | same | same |
| + correlation | 1.783e-3 (2.91σ) | same | 1.812e-3 (2.91σ) |
| + ×2 | 3.567e-3 (2.69σ) | same | 3.625e-3 (2.69σ) |
| + f_LC = 0.0035 | 5.202e-3 (2.56σ) | same | 5.286e-3 (2.56σ) |
| joint, frozen trials | 4.173e-4 (3.34σ) | same | same |
| joint, no cap, ×2 | 2.945e-3 (2.75σ) | same | same |
| joint 95% UB, no cap, ×2 | 5.801e-3 (2.53σ) | same | same |

- **Headline:** frozen N_exp = 1.8 × 10⁻⁴ (3.6σ), so SUPPORTS under the frozen rule. The post-outcome range is 1.8 × 10⁻⁴ to 5.8 × 10⁻³ (3.6σ to 2.5σ). Three of the nine variants exceed 0.003.
- **REPORT.md is generated, not hand-edited.** Running `src/make_report.py` on the committed results gives a byte-identical file.

## 3. Reading REPORT.md in full

**Consistent with FREEZE and results/\*.json:**
- the T1 numbers (0.035° vs 0.36°; 14.8° vs 16.2°; 10.4" vs 14.1"; area 9.87e-6);
- the T2 numbers (p256 = 0.55, p64 = 0.76, r = 0.842, τ = 0.704 s; f_a,bar = 0.51; f_LC,pass = 0.452);
- the stretch fields;
- the T5 table (0/1194, UB 0.0025; 48/20000; 0.091; 8/16131, 2.3× the product; N_pos 0.841, 2 overlaps);
- the strata (9/8143, 7/213);
- every row of §6;
- the "3 of 9" statement;
- the 0.57 vs 0.569 comparison.

**Skydex and the follow-up authors.** I re-checked the page: p_global,LAT = 0.569, the 5.50σ and 6.94σ headlines, s = 0.9992, commit 983dbfc, Wolk's 2,790, Guillochon, and Mathur's "I can support about 3–5.5σ". All are present and quoted fairly. I found no misstatement.

**Overstatement.** None. The Verdict section:
- leads with "SUPPORTS, weakly";
- says "none of this confirms lensing";
- states that both D1 and D3 decided the outcome;
- says that 3 of 9 post-outcome variants would give CAN'T TELL.

That is an appropriately hedged reading.

## 4. Issues

### FATAL
None.

### MAJOR
None. Every number the verdict rests on reproduces from public data and committed code. The D7 sample definition now implements the frozen "non-GBM-only localisation" wording directly.

### MINOR (trivial edits; no further round needed)

- **m1. "@vibecadding" is still unsourced** (REPORT l.8, PRIOR_ART l.4). This is the third request. Add the URL of the X post, or delete the line. FREEZE l.4 cannot be edited, so a short note in D7 should say that the handle belongs to the X sharer and not the Skydex author (GitHub @astronomy-AI).
- **m2. Stale wording about the D4(f) pairs.** Both of these now contradict REPORT l.149–157 for bn241223506/bn251118855:
  - `results/t5_null.json` `overlap_pairs_note` still says all five pairs are "GBM-only 1.000 deg pairs, outside the frozen T5(d) sample (D6)";
  - FREEZE D6 (l.133) says "Its five pairs are GBM-only". D6 is a historical log, so add one line to D7 ("D6's statement that all five D4(f) pairs are GBM-only is superseded: one is in-sample") and update the JSON note.
- **m3. Table label.** The first row of §6 (and of `t5_sensitivity.json`) reads "frozen (D6-corrected sample…)". It is the D7 sample.
- **m4. (Nit) Second frozen estimate.** FREEZE T5 asks for N_exp with f_a "as a second estimate". `t5_null.json` has it (N_exp_a = 0; 95% UB 1.9 × 10⁻⁴), but REPORT shows only f_a. One clause in §5 would complete the frozen output.
- **m5. (Nit) Correlation denominator.** The factor uses the catalogue-pair f_spec (2.148), not the spectral pass rate inside the null pairs (2.183). Either is defensible, and the effect is under 2% with no change at the quoted precision. Optionally say which one was used in l.175.

## 5. Bottom line

- N1, N2, N3, N4 and N6 are resolved. N5 is resolved except for the unsourced X handle.
- I independently reproduce:
  - N_pos = 0.841405 capped and 2.96894 uncapped, with 2 and 4 overlaps;
  - the full nine-row sensitivity table, including the corrected correlation factor of 2.148;
  - the joint rate of 8/16,131.
- REPORT.md is generated byte-for-byte from the committed results and is consistent with FREEZE, apart from the stale D6/JSON wording in m2.
- The result stands as stated: under the frozen rule, SUPPORTS, weakly (N_exp = 1.8 × 10⁻⁴, ≈ 3.6σ). Under post-outcome assumptions, about 2.5σ to 3.6σ, with the pessimistic end across the SUPPORTS bar. The tested scope excludes the XRT, UVOT and VLT evidence on which the Skydex headline mostly rests.
- The remaining edits are cosmetic or provenance-only and need no further review.

VERDICT: ACCEPT_WITH_EDITS
