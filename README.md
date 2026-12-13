# Are GRB 251115A and GRB 251214B the same burst? An independent gamma-ray check

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25134301.svg)](https://doi.org/10.5281/zenodo.25134301)
[![License: CC BY 4.0](https://img.shields.io/badge/License-CC%20BY%204.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)

An independent test, using public data only, of the Skydex claim that two gamma-ray bursts 29 days apart are images of one burst lensed by a foreground galaxy.

## The claim

- **Who and where.** The claim was posted on Skydex: [skydex.org/grb-251115a-251214b-lensed](https://skydex.org/grb-251115a-251214b-lensed).
  - The finder is Cameron Buccellato (GitHub @astronomy-AI), who posts as @vibecadding on X according to [Josh Wolk's post](https://x.com/joshuawolk/status/2131791970401910930).
  - The Skydex page also carries follow-ups by Josh Bloom, Joshua Wolk, James Guillochon and Varun Mathur.
- **What it says.** GRB 251115A and GRB 251214B are two images of one burst. The delay is 29.2 days, and the lens is a galaxy at z ≈ 0.7.
- **How strong it says it is.** Skydex gives 5.5σ to 6.9σ. Most of that comes from Swift X-ray and UV data and VLT imaging.

## What I tested

I used only the gamma rays and the positions:
- Fermi GBM data;
- the GBM burst catalogue;
- GCN Circulars.

The tests and their pass/fail bars were frozen in [FREEZE.txt](FREEZE.txt) before any data were downloaded (commit `0e990be`).

![light curves](figures/t2_lightcurves.png)

## Results

| test | result |
|---|---|
| Position | PASS. 251214B's afterglow is 0.035° from the centre of 251115A's Fermi-LAT circle (radius 0.36°). |
| Light curve, GBM vs GBM, my own code | PASS. A scaled copy fits: χ² p = 0.55 at 256 ms and 0.76 at 64 ms; r = 0.84; shift 0.70 s. |
| Spectrum, catalogue fits | PASS, weak. 251214B's peak energy is barely constrained, and its fit covers only the first pulse. |
| Time delay | PASS, not discriminating. 29 days needs an ordinary galaxy (σ_v 160–270 km/s). |

**Chance coincidence.** The key control asks how often unrelated bursts look this alike.
- Bursts dimmed to 251214B's signal-to-noise and compared with 251115A: 0 of 1,194 match as well.
- Random pairs: 8 of 16,131 match as well on light curve and spectrum together.
- Combined with the positional trials from the GBM catalogue, the expected number of unrelated pairs this good is 1.8 × 10⁻⁴ (about 3.6σ) under the frozen rule.
- Other reasonable assumptions give 2.5σ to 3.6σ, and the most pessimistic of them cross the frozen bar. Details are in [REPORT.md](REPORT.md).

## What this is and isn't

- **Verdict: supports, weakly.** The frozen rule reads SUPPORTS. The gamma-ray data are consistent with lensing and unusual at about the 3σ level. That does not confirm lensing.
- **It does not reach Skydex's 5.5σ to 6.9σ.** That figure rests on the X-ray, UV and VLT evidence, which I did not test.
- **Two choices made after looking at the data change the outcome.** Both are explained in REPORT.md and logged in FREEZE.txt.
  - The spectral fits come from the GBM team's own fit files, because the catalogue table has none for 251214B.
  - The first position check used the wrong GBM error radius and gave FAIL.
- **Some of this reproduces work already on the Skydex page.**
  - The light-curve fit reproduces Bloom's.
  - The dimmed-burst null reproduces Wolk's.
  - What is new: the catalogue spectral null, the joint light-curve and spectrum rate, and the count of positional trials.
- **A free time-stretch fit prefers s ≈ 1.04.** A real lens needs s = 1, and this is nominally about 2σ away. I don't know if that is real or a systematic.
- **Per-band light curves (added 2026-12-13).** The match holds in each of the four GBM energy bands on its own. But 44 of the 48 chance pairs that match as well on the summed curve also pass, so this test adds almost nothing. It was frozen before I computed it (FREEZE D8).
- **Review.** It is not peer-reviewed. Four blind clean-room referee rounds reproduced the numbers with their own code: REVISE, then ACCEPT_WITH_EDITS three times (the fourth on the per-band test only), with every edit applied. The reports are in [`referee/`](referee/).

## Reproduce

The commands are at the end of [REPORT.md](REPORT.md). Raw data are not in the repository. The scripts in `src/` download them from HEASARC.

## Credits

- **The claim:** Cameron Buccellato (Skydex). Follow-ups: Josh Bloom, Joshua Wolk, James Guillochon and Varun Mathur.
- **Data:** NASA Fermi GBM and LAT teams (HEASARC); the Neil Gehrels Swift Observatory; GCN Circulars and their authors.
- **How it was made:** the analysis was done by AI agents (Claude) under my direction.

License: CC BY 4.0.
