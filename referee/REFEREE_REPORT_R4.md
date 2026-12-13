# Referee report, round 4 (focused: T2b per-band light-curve addendum, FREEZE D8)

Referee: blind, independent (high-energy astrophysics; GRBs and strong lensing). Scope: commits 43a0e27 (D8) and 8869919 (T2b run, REPORT/PRIOR_ART edits) only. Earlier rounds are taken as settled.
Environment: Python 3.14 venv from requirements.txt (astropy 8.0.3, numpy 2.5.5, scipy 1.18.1), `nice -n 15`, peak RSS < 0.3 GB. Audit scripts and logs are in `_referee_audit/`. Nothing in `results/`, `src/` or `raw/` was modified.

## Summary

The addendum is clean. D8 was committed before the band-resolved results. The code implements D8 as written. The target result and the full null reproduce exactly. An independent re-implementation of the target (separate binning, background fit and k fit) gives the same verdict, PASS. The report's reading, that T2b passes but barely discriminates, is fair and if anything conservative.

I found no FATAL or MAJOR issue. There are minor issues:
- The stated reason for χ² < dof is only partly right.
- `lc.background` has a Neyman-χ² weighting bias. It is pre-existing, but it is amplified per band, and it makes the "k within 7%" figure depend on the background model.
- D8 asks for the 44/48 variant as a "row", but the report gives it as a bullet.
- A few small wording and bookkeeping points.

## Task table

| # | Task | Result |
|---|---|---|
| 1 | D8 committed before band results; code implements D8 | **Confirmed**, minor notes (m3, m5, m6) |
| 2 | Independent re-implementation of the target | **Confirmed**: PASS in all bands; χ² agrees to ±2.5 in 3 bands (ch4 depends on the background, see m2) |
| 3 | Null: 48 observed-level pairs and the bar-level counts | **Exact reproduction**: 44/3/1 and 7100/1099/849, all 9048 rows identical. Independent pipeline on the 48: 46/0/2 (or 47/0/1 with an unbiased background) |
| 4 | Calibration caveat and interpretation; consistency | **Fair, not overstated.** The explanation for χ² < dof needs rewording (m1); "k within 7%" depends on the background model (m2); the variant should be a table row (m4) |
| 5 | PRIOR_ART re-check section | **Accurate** (3/3 arXiv IDs verified; the GCN/web spot check agrees) |
| 6 | New FATAL/MAJOR | **None** |

## 1. Pre-registration order and D8 implementation

**Git history.**
- 43a0e27 (2026-12-13 06:30:30 −0500) touches only FREEZE.txt (+16 lines, D8).
- 8869919 (06:34:15) adds `src/t2b_bands.py`, both T2b JSONs, and the REPORT and PRIOR_ART edits.
- No earlier commit holds band-resolved code or output. I searched the full `git log -p` for `lc.CH` reassignment, per-channel series, "per-band" and hardness computations. `lc.CH` is only ever `slice(1,5)`. The R1 audit script printed the channel energy range only.
- Timing is plausible. The whole T2b run (target plus 9048-pair null) took about 1.5 min on this machine at nice 15, which is less than the 3 m 45 s gap between the commits.
- Caveat, as the report already says: git timestamps are self-reported, and uncommitted exploration cannot be excluded by any audit.

**D8 against the code (`src/t2b_bands.py`).**

| D8 element | Code | OK? |
|---|---|---|
| Same detectors, background, window, binning as T2; one CTIME channel | `band_series` sets `lc.CH=slice(ch,ch+1)` and reuses `lc.load/background/net_series`; same `pick3` detectors (n6,n7,n8 / n3,n4) and window | yes |
| Bands ch1–ch4 with the quoted EBOUNDS | ch1..4. The quoted bounds match bn251214377 n3 exactly (11.5/26.6/50.4/102.4/295.7 keV); see m6 | yes |
| τ fixed at the summed-T2 best fit (+0.704 s) | `shifted(B, round(τ/0.064))` then `compare_fast(..., maxlag=0)`. I checked the shift sign against `compare_fast`'s convention (B index = i − s) | yes |
| k free per band | iterated weighted LS per band | yes |
| χ² p at 256 ms per band; Fisher | `p256`, `scipy.stats.combine_pvalues(method="fisher")` | yes (dof, see m3) |
| PASS / FAIL / MARGINAL bars | as written | yes |
| Null: T5(b) seed-1212 pairs passing the summed T2 bar; separately the 48 with p256 ≥ 0.552 and r256 ≥ 0.842 | bar = p256 ≥ 0.01 and p64 ≥ 0.01 (the frozen T2 bar); obs = p256 ≥ p_obs and r256 ≥ r_obs, from `t5_null_arrays.npz`. Each pair's τ is re-derived from its summed `compare_fast`, as in T5(b); brighter burst = template | yes |
| One-sided effect: FAIL → DISFAVOURS; PASS → headline unchanged, 44/48 variant reported | headline unchanged (N_exp 1.8e-4); variant reported as 1.68e-4 | yes (format, see m4) |

## 2. Independent re-implementation of the target

`_referee_audit/indep.py` imports nothing from `src/`. It reads the native CTIME bins and redistributes counts and exposure directly onto a 256 ms grid (no intermediate 64 ms grid). The background is an order-2 polynomial fitted per detector on native bins and integrated over each bin. k comes from an exact bounded minimisation of χ²(k) with variance v_B + k² v_A. τ = 0.704 s; 70 bins.

First, the authors' code reproduces `results/t2b_bands.json` bit for bit (`_referee_audit/repro_target.py`).

| band | authors χ² (dof 68) / p / k | mine, count-weighted background: χ² / p / k | mine, model-weighted (unbiased) background: χ² / p / k |
|---|---|---|---|
| ch1 | 43.46 / 0.991 / 0.220 | 43.95 / 0.990 / 0.244 | 43.91 / 0.990 / 0.208 |
| ch2 | 51.46 / 0.933 / 0.236 | 51.25 / 0.935 / 0.266 | 53.44 / 0.902 / 0.225 |
| ch3 | 61.67 / 0.693 / 0.228 | 64.22 / 0.608 / 0.274 | 62.09 / 0.679 / 0.221 |
| ch4 | 54.65 / 0.879 / 0.230 | 63.70 / 0.625 / 0.308 | 44.38 / 0.988 / 0.202 |
| Σχ² / Fisher p / verdict | 211.2 / 0.997 / PASS | 223.1 / 0.978 / PASS | 203.8 / 0.998 / PASS |

The verdict is robust. Every variant passes every band with p > 0.6.

The k values and the ch4 χ² move with the background treatment. The cause is a weighting bias (m2), not a coding error. The "k flat within 7%" statement is therefore model-dependent:
- with the unbiased background, k spans 0.202–0.225, which is 11%, still flat;
- with the per-detector count-weighted fit, the bias is larger and k rises by 26% with energy, which is an artefact.

## 3. Null re-run

`_referee_audit/null_check.py` runs the authors' functions on the full T5(b) set.

| set | n | PASS | MARGINAL | FAIL |
|---|---|---|---|---|
| results/t2b_bands.json, null_bar | 9048 | 7100 | 1099 | 849 |
| my re-run (authors' functions) | 9048 | 7100 | 1099 | 849 |
| results/t2b_bands.json, null_obs | 48 | 44 | 3 | 1 |
| my re-run (authors' functions) | 48 | 44 | 3 | 1 |
| independent pipeline, count-weighted background | 48 | 46 | 0 | 2 |
| independent pipeline, unbiased background | 48 | 47 | 0 | 1 |

- All 9048 rows match `results/t2b_null_pairs.json` in row index, verdict and Fisher p (|Δ| < 1e-9). The obs set is a subset of the bar set; n_bar_pairs = 9048 and n_obs_pairs = 48 match `t5_null.json`.
- Between the independent and authors' pipelines, 44/48 verdicts agree.
- The 4 that differ sit near the band-p thresholds: rows 1787, 3314, 11355 are MARGINAL for the authors and PASS for me. Row 11291 is a pair at a flux ratio of 0.10 that flips with the background treatment.
- The one robust FAIL (bn160101030 / bn260831173, min p ≈ 3e-4) is common to every pipeline.
- Conclusion: the pass fraction among the 48 is 0.92–0.98 under every reasonable implementation. "Barely discriminates" is robust.
- The variant arithmetic is right: 1.8346e-4 × 44/48 = 1.682e-4. The 95% CI on 44/48 is 0.80–0.98.

Information only, post hoc, and not to be promoted: if the bar is "as good as the target on T2b" (Fisher ≥ 0.997 and min band p ≥ 0.693), 2/48 observed-level pairs and 179/9048 bar-level pairs qualify. So the report's "adds almost nothing" is conservative with respect to lensing. That is the right side to err on, because this statistic is post hoc and depends on χ² calibration (m1).

## 4. Calibration caveat and interpretation

**Empirical calibration check** (`_referee_audit/calib.py`). I computed ⟨(x − x̄)²/var⟩ for 256 ms bins of burst-free data with the authors' per-band pipeline, at all four 64 ms grid phases.
- Post-trigger, where native bins are 64 ms: 0.86–1.14 in every band, for both bursts. The variance is correctly calibrated there.
- Pre-trigger, where native bins are 256 ms: 1.0 when the grid aligns with the native bins, but 0.55–0.69 at a quarter-bin offset and 0.45–0.57 at a half-bin offset. Proportional redistribution correlates neighbouring 256 ms bins, and the code's variance ignores this.
- The native 256 ms bins end at −0.064 s (A) and 0.000 s (B). Both windows' pre-trigger parts are therefore a quarter-bin off the analysis grid: about 12 bins for A and about 15 for B. That cuts the expected χ² by about 5 per band, to roughly 63 instead of 68.

**Reading.**
- The redistribution mechanism the report names is real, but it explains only about 20 of the about 61-unit deficit (211 vs 272).
- After that correction, and allowing for the 3 extra k parameters relative to one summed fit, the per-band sum is about 1.7σ low. That is consistent with a fluctuation.
- "Faint single channels are close to the Gaussian limit" is not a valid reason. Background counts are tens to hundreds per 256 ms bin per channel, and the Gaussian limit would not push χ² below dof anyway.
- The conclusion drawn, "absolute p-values not calibrated; the null fraction is what matters", is correct. The null pairs run through the same code. Their pre-trigger fractions and phases differ from the target's, so the calibration is comparable but not identical, which is worth a clause.
- The same deflation is present in the summed T2 statistic (pre-existing; it does not affect any earlier verdict).

**Interpretation statements.**
- "Barely discriminates": fair and robust (§3).
- "Variant N_exp 1.68e-4, not the headline": fair; this is what D8 prescribes.
- "k flat within 7%, information only": fair in intent. The number itself depends on the background weighting (7% to 11% with an unbiased background). The report rightly declines to read it as an achromaticity test.
- The new "What is still weak" bullet does not overstate the result.

**Consistency.**
- REPORT §2 numbers equal `results/t2b_bands.json`: χ², dof, p, k, Fisher 0.997, 44/3/1, 7100/9048, Σχ² 211/272, 7%. They are generated by `make_report.py` from the JSONs.
- FREEZE D8's thresholds and null definitions match the code.
- REPORT's record section correctly says D1–D8 and adds R3.
- Inconsistencies are listed under m4 and m7.

## 5. PRIOR_ART.md re-check section

- arXiv:2107.10796 is Wang et al., "GRB 200716C: Evidence for a Short Burst Being Lensed". Correct.
- arXiv:2110.06065 is Veres, Bhat, Fraija & Lesage, "Fermi-GBM Observations of GRB 210812A: Signatures of a Million Solar Mass Gravitational Lens". Correct.
- arXiv:2111.05552 is Chen et al., "Searching for gravitationally lensed gamma-ray bursts with their afterglows". It is a method paper applied to one candidate (GRB 130831A); "an afterglow-based lensed-GRB search" is an acceptable description.
- My spot check (one web search plus the GCN event pages for both bursts) also found no circular or paper linking GRB 251115A and GRB 251214B or discussing lensing of either.
- The stated search limits ("not proof that nothing exists") are appropriately honest.

## Issues

**FATAL:** none.

**MAJOR:** none.

**MINOR**
- **m1. Explanation of χ² < dof.**
  - Drop "close to the Gaussian limit".
  - Say instead: pre-trigger 256 ms native bins are quarter-bin misaligned with the analysis grid in both bursts. Redistribution correlates neighbouring bins, which lowers the expected χ² by about 5 per band. The rest of the deficit is consistent with a ~1.7σ fluctuation.
  - Add that the null pairs share the method but not exactly the same calibration.
- **m2. Background weighting bias (pre-existing in `lc.background`, amplified per band).**
  - The weights E²/max(C,1) use observed counts (Neyman χ²), which biases the background low by about 1 count per fit bin.
  - Measured in A ch4: −4 c/s pre-trigger and −16 c/s post-trigger, against data means of 366.6 and 361.9 c/s.
  - Per band, this bias is roughly 4× larger relative to the signal than in the summed T2.
  - It pushes χ² up, so it is conservative for PASS, and the T2b verdict and null fraction are unchanged with model weights. It does change k: 7% vs 11% spread.
  - Suggest a one-line note, or a model-weighted refit, and quote the k spread as "≈7–11% depending on background weighting".
  - The same bias slightly affects the summed net counts (μ = 4.53) and the T5 dimming normalisation. That is information only and not verdict-relevant.
- **m3. dof.** With τ fixed, only k is fitted, so dof = n − 1 (69), not n − 2 (68). The choice is conservative and changes p by ≤ 0.03; D8 is silent. One clause would cover it.
- **m4. "Variant row".** D8 says the 44/48 N_exp is "reported as one more variant row", but REPORT gives it only as a bullet in §2. Add it to the §6 sensitivity table, or reword. The Verdict text's "3 of 9 variants" then needs to say whether the T2b variant is counted. It sits below 0.003, so the count of variants above the bar is unchanged.
- **m5.** D8 does not say what a MARGINAL T2b would have done. This is moot given PASS; one sentence would close the gap for the record.
- **m6.** CTIME channel edges differ by detector. D8 quotes only bn251214377 n3; bn251115139 n6 ch1 is 12.9–28.6 keV, against 11.5–26.6 for n3. This is inherent to channel-space analysis and is a small, unmodelled contribution to band-to-band k variation. Worth a parenthesis.
- **m7. Bookkeeping.** The README/REPORT status line ("three blind referee rounds…") and the referee list should be updated for R4. The Reproduce line puts `t2b_bands.py` before `t5_null.py` with a parenthetical "(after t5_null.py)"; move it after `t5_null.py` instead.

## Recommendation

Make the edits m1–m7. All are wording or bookkeeping; no recomputation is required, though the optional model-weighted background (m2) would be welcome. The addendum is correctly pre-registered, correctly implemented and reproducible, and its interpretation is fair and not overstated.

VERDICT: ACCEPT_WITH_EDITS
