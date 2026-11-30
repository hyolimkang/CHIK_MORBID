# Reconstruction provenance

- Run: 2026-11-30 17:05
- R: R version 4.5.1 (2025-06-13) | mgcv 1.9.3 | MASS 7.3.65
- Data md5: b19d870043db6214b5841c1a10e6d5dd
- Validated originals: R 4.3.3 (Windows), mgcv 1.9-1 (script 62, 2026-10-26).
- Sign-flipped columns: hospitalisation_H2: 16; mortality_H0: 0
- Reconstructed model objects: 03_Output/cache/primary_models_reconstructed/ (git-ignored).
- Use: draws_aligned <- sweep(original_draws, 2, fit$basis_sign_alignment, `*`).
