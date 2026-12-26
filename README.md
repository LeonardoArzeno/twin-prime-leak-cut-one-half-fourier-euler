# Expanding the Twin-Prime Leak Cut to the Sharp L^1 Ceiling c < 1/2 via Exact Fourier Decoupling and Sifted Fourier?Laplace Euler Products, with an Extended Smooth-Variable Type I Range down to V > X^{139/303}

**Author:** Leonardo Arzeno ([ORCID 0009-0006-0536-4673](https://orcid.org/0009-0006-0536-4673))  
**Date:** December 26, 2026 (`v1.0.0`)  
**MSC 2020:** `Primary 11N36; Secondary 11N05, 11N37, 11L05`  
**Repository:** https://github.com/LeonardoArzeno/twin-prime-leak-cut-one-half-fourier-euler  
**Zenodo DOI:** [10.5281/zenodo.25671208](https://doi.org/10.5281/zenodo.25671208) [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25671208.svg)](https://doi.org/10.5281/zenodo.25671208)

## Overview

Expands the twin-prime leak cut from c < 1/4 to c < 1/3 (using only the untwisted Lean-4-formalized Lichtman bilinear estimate H1 of doi:10.5281/zenodo.25238439) and all the way to the sharp L^1 exceptional-set ceiling c < 1/2 (c < beta) via exact Fourier decoupling of g_{h_N}(aq), a prime-twisted bilinear estimate H1^twist proved by diagonal unitary conjugation inside Lichtman's framework (arXiv:2611.28392v1), and a shifted-contour finite Fourier?Laplace Euler product for Q_prime^{(V)}(Y) with exact p | g local factor. Also proves a generalized beta < 1/2 trace-power barrier proposition for non-uniform auxiliary multiplicities (J_1, ..., J_k) and extends the smooth-variable Type I range of S_Y below V = X^{1/2} down to V > X^{16/33} (via Bettin?Chandee 2018) and V > X^{139/303} (via the double spectral large sieve 164/303).

## Scope and Dependencies

Twin-prime deduction remains conditional on EHL(c) at level x exp(-(log x)^c / 2). Theorem 1.1 (0 < c < 1/3) uses only untwisted Lean-formalized H1 and H2 (doi:10.5281/zenodo.25238439); Theorem 1.2 (0 < c < 1/2) uses Lemma 2.2 (H1^twist) proved on paper from Lichtman's unrefereed v1 preprint arXiv:2611.28392; Theorem 1.4(1) uses published Bettin?Chandee (2018) while Theorem 1.4(2) relies on our companion double spectral large sieve preprint.

## Repository Contents & MD5 Checksums

| File | Size (bytes) | MD5 |
|---|---:|---|
| `paper/ArtigoA_Twin_Prime_Leak_Cut_One_Half_and_TypeI_Beta_Break.pdf` | 610,011 | `7EF6264673782B4C13C5C45E9802FFA4` |
| `paper/ArtigoA_Twin_Prime_Leak_Cut_One_Half_and_TypeI_Beta_Break.tex` | 55,546 | `B64AB39D09DE753D065D845DB5041D6A` |
| `scripts/verify_frente2_c_1_3_breakthrough.py` | 6,610 | `987FFA25018C51FDC90AB1D860347928` |
| `scripts/test_c_to_1_2_fourier_sieve.py` | 8,439 | `A027D86B1A8E4834CC4064E966CE5BBE` |
| `scripts/verify_c_1_2_breakthrough.py` | 11,832 | `7073242D30364122D1EB02480EAEE9A1` |
| `scripts/test_beta_break_B_Y.py` | 5,676 | `1F7C5711479A40C1042E7AB595BC244F` |

## Reproducing Verification & PDF

```bash
python scripts/verify_frente2_c_1_3_breakthrough.py
python scripts/test_c_to_1_2_fourier_sieve.py
python scripts/verify_c_1_2_breakthrough.py
python scripts/test_beta_break_B_Y.py
pdflatex -interaction=nonstopmode paper/ArtigoA_Twin_Prime_Leak_Cut_One_Half_and_TypeI_Beta_Break.tex
pdflatex -interaction=nonstopmode paper/ArtigoA_Twin_Prime_Leak_Cut_One_Half_and_TypeI_Beta_Break.tex
```

## License

Preprint and accompanying documentation are released under **CC BY 4.0**; verification scripts and Lean 4 sources are released under **MIT**.
