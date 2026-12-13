# Prior art: lensed gamma-ray bursts (compiled 2026-12-12 before data were touched; revised after referee R1)

## The claim under test
- **Source:** Skydex entry `grb-251115a-251214b-lensed`, by Cameron Buccellato (Skydex finder; GitHub @astronomy-AI). Cameron Buccellato posts as @vibecadding on X, according to Josh Wolk's post (https://x.com/joshuawolk/status/2131791970401910930).
  - Dates: discovered 2026-12-11; posted 2026-12-12 01:03 UTC, commit 983dbfc.
  - Ten follow-ups on the page so far: Josh Bloom (GBM-vs-GBM reanalysis), Joshua Wolk (several audits), James Guillochon (literature review) and Varun Mathur (audit).
- **Claim:** GRB 251115A (bn251115139) and GRB 251214B (bn251214377, Swift BAT trigger 1423875) are two images of one burst.
  - Delay: 29.235 d.
  - Magnification ratio: 2.64.
  - Proposed lens: a z_phot = 0.70 elliptical 0.55" from the 251214B afterglow.
- **Statistics on the page:**
  - The page's own "global trials-corrected" probability for the sky/time coincidence of the selected pair is **p_global,LAT = 0.569**.
  - The headline 5.5σ and 6.94σ figures come from multiplying that by the XRT, waveform, delay and UVOT factors.

## Earlier searches for macrolensed GRB pairs (separate bursts, days to years apart)
All of these were null:
- Nemiroff et al. 1994 (BATSE), Li & Li 2014 (BATSE 5B, arXiv:1406.3102).
- Earlier GBM pair searches are cited in Ahlgren & Larsson 2020. I did not check them directly.
- Ahlgren & Larsson 2020 (arXiv:2006.07095): 2,700 GBM GRBs over 11 yr, staged cuts on position, time-averaged spectrum and duration, then light curve, then time-resolved spectra.
  - No convincing candidate.
  - Ahlgren & Larsson 2020 also note one previously mentioned pair, GRB 080804A / 081109A, which fails their spectral cut.
- Swift/XRT × galaxy-cluster cross-match (arXiv:2604.06311, 2026): 17 cluster-lensed (singly imaged, magnified) candidates, but no multiply imaged pair.
- Expected rate of galaxy-scale strong lensing: about 1 in 10^3 GRBs (Mao 1992; Oguri 2019). Over the GBM era that is about 1–3 pairs, if both images were detected.

## Millilensing "echo" claims within one burst (seconds apart): none survived re-testing
- The candidates: GRB 950830 (Paynter et al. 2021), GRB 200716C (Wang et al. 2021; Yang et al. 2021), GRB 210812A, 090717A, 081122A, 081126A and 110517B.
- The re-tests:
  - Mukherjee & Nemiroff (arXiv:2301.09436) find light-curve differences at 3.0σ (GRB 950830), 8.3σ (090717A) and 8.3σ (200716C).
    The hardness test also fails for 950830 and 090717A.
  - arXiv:2508.21413 re-tests six candidates. Each fails at least one χ² light-curve or count-hardness test.
- **Lesson for false positives:** two GRB pulses or bursts often look alike at the precision of a correlation coefficient. χ² tests at matched SNR, and time-resolved hardness, are what rejected earlier claims. A faint copy passes χ² easily because of Poisson noise, so the null must be built at matched SNR.

## Re-check, 2026-12-13
- arXiv (lensed GRB, both burst names) and GCN Circulars for GRB 251115A and GRB 251214B: no paper or circular connects the two bursts or discusses lensing. Search limits: web search and the GCN event pages only; I did not find it, which is not proof that nothing exists.
- Primary sources for the millilensing candidates named above: GRB 200716C (arXiv:2107.10796), GRB 210812A (arXiv:2110.06065). An afterglow-based lensed-GRB search: arXiv:2111.05552.

## Review
- Levan, Gompertz & Smith 2025 (arXiv:2503.19977) review lensing searches in GRBs.
  - They note that structured jets can vary on small enough scales that lensed GRB images need not be identical.

## Consequences for this test (fixed before data)
1. **Look-elsewhere effect.** The candidate was picked as the best of about 6.5M pairs. A per-pair p-value has to be multiplied by the number of pairs that were searched with comparable positional constraints.
2. **Matched-SNR null.** The light-curve false-match rate must come from unrelated bursts dimmed to the SNR of the fainter image.
3. **Time-resolved and spectral checks.** These are where earlier candidates failed.
