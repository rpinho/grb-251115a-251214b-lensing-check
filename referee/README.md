# Referee record

Blind clean-room referees (Claude Opus, empty identity, working only from the repository files and public data). Four rounds; the fourth covers only the per-band addendum.

| round | verdict | report | prompt | scripts |
|---|---|---|---|---|
| R1 | REVISE, no fatal issues | REFEREE_REPORT_R1.md | REFEREE_PROMPT_R1.txt | r1_audit_scripts/ |
| R2 | ACCEPT_WITH_EDITS | REFEREE_REPORT_R2.md | REFEREE_PROMPT_R2.txt | r2_audit_scripts/ |
| R3 | ACCEPT_WITH_EDITS | REFEREE_REPORT_R3.md | REFEREE_PROMPT_R3.txt | r3_audit_scripts/ |
| R4 | ACCEPT_WITH_EDITS (T2b only) | REFEREE_REPORT_R4.md | REFEREE_PROMPT_R4.txt | r4_audit_scripts/ |

## What changed after each round

FREEZE.txt records every change as a deviation (D6 to D9).

**After R1**
- The positional-trials sample was fixed: GBM-only positions at the 1.000° floor are now excluded.
- One light-curve comparison function is used throughout.
- The stretch fit is in committed code.
- The joint light-curve × spectrum rate is measured, not assumed.
- Prior-art corrections.

**After R2**
- Non-GBM localisations at the 1.000° floor are restored, decided by each burst's tcat LOC_SRC header.
- The correlation factor is corrected.
- Novelty, credit and provenance wording revised.

**After R3**
- Stale notes and labels fixed.
- The second frozen estimate (f_a) is now reported.

**After release prep:** the "@vibecadding" credit is sourced to Josh Wolk's post (https://x.com/joshuawolk/status/2131791970401910930).

**After R4**
- The explanation of per-band χ² below dof is corrected, and the background-weighting effect on k is noted (7% to 11%).
- The 44/48 variant is a row in the sensitivity table.
- D9 records the dof choice, the MARGINAL case and the detector channel edges.
