# Nine-profile refit (reference: no recorded underlying conditions, all seven SINAN fields absent)

Candidate main analysis for this run; the eight-profile results in `../primary_models_H2_H0_final/` are unchanged and remain the comparator.

- Report: `REF7_NINE_PROFILE_REPORT.md`
- Run: `Rscript 02_Script/run_ref7_9profiles.R` from the R project directory
- Main comparison CSV: `comparison/comparison_eight_vs_nine_profiles.csv`
- Verification CSV: `validation/final_verification_checks.csv`
- `models/*.rds` contain the individual-level model frame: git-ignored, do not share.

| Outcome | Profile | N | Events | Standardised risk, % (95% CI) | RR vs none7 (95% CI) |
|---|---|---|---|---|---|
| Hospitalisation (H2) | No recorded underlying conditions (reference) | 659,839 | 19,511 | 2.91 (2.87 to 2.95) | 1 (reference) |
| Hospitalisation (H2) | Other conditions only | 8,267 | 623 | 7.32 (6.83 to 7.94) | 2.52 (2.34 to 2.73) |
| Hospitalisation (H2) | DM | 12,791 | 598 | 5.26 (4.75 to 5.91) | 1.81 (1.63 to 2.03) |
| Hospitalisation (H2) | HTN | 67,094 | 2,756 | 4.39 (4.05 to 4.80) | 1.51 (1.39 to 1.65) |
| Hospitalisation (H2) | CKD | 1,379 | 124 | 8.49 (7.23 to 10.15) | 2.92 (2.48 to 3.49) |
| Hospitalisation (H2) | DM + HTN | 24,338 | 1,447 | 6.02 (5.19 to 7.16) | 2.07 (1.78 to 2.46) |
| Hospitalisation (H2) | DM + CKD | 262 | 27 | 9.63 (6.22 to 15.16) | 3.31 (2.13 to 5.20) |
| Hospitalisation (H2) | HTN + CKD | 828 | 131 | 10.92 (8.49 to 14.47) | 3.76 (2.92 to 4.97) |
| Hospitalisation (H2) | DM + HTN + CKD | 1,270 | 146 | 8.52 (7.21 to 10.35) | 2.93 (2.47 to 3.55) |
| Chikungunya-attributed death (H0) | No recorded underlying conditions (reference) | 846,427 | 492 | 0.065 (0.060 to 0.072) | 1 (reference) |
| Chikungunya-attributed death (H0) | Other conditions only | 9,911 | 30 | 0.338 (0.238 to 0.490) | 5.22 (3.57 to 7.50) |
| Chikungunya-attributed death (H0) | DM | 15,302 | 53 | 0.262 (0.204 to 0.349) | 4.05 (3.07 to 5.38) |
| Chikungunya-attributed death (H0) | HTN | 79,512 | 228 | 0.172 (0.151 to 0.201) | 2.65 (2.23 to 3.15) |
| Chikungunya-attributed death (H0) | CKD | 1,640 | 12 | 0.543 (0.315 to 0.973) | 8.39 (4.77 to 14.77) |
| Chikungunya-attributed death (H0) | DM + HTN | 28,379 | 181 | 0.343 (0.299 to 0.409) | 5.31 (4.39 to 6.42) |
| Chikungunya-attributed death (H0) | DM + CKD | 313 | 4 | 0.673 (0.258 to 1.771) | 10.40 (3.84 to 27.44) |
| Chikungunya-attributed death (H0) | HTN + CKD | 924 | 22 | 0.857 (0.563 to 1.298) | 13.24 (8.48 to 20.02) |
| Chikungunya-attributed death (H0) | DM + HTN + CKD | 1,535 | 28 | 1.089 (0.767 to 1.602) | 16.83 (11.39 to 24.82) |
