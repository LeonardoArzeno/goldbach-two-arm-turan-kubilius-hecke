# The Two-Arm Goldbach Turán–Kubilius Spectrum: Exact R_N-Involution Doubling, Destruction of the Antithetic Well, Operator Convergence for All Even N up to 17/33, and Hecke-Separated Mixing up to 377/704

**Author:** Leonardo Arzeno ([ORCID 0009-0006-0536-4673](https://orcid.org/0009-0006-0536-4673))  
**Date:** December 26, 2026 (`v1.0.2`)  
**MSC 2020:** `Primary 11N37, 11P32; Secondary 11L05, 11F72, 11K65, 15B52`    
**Repository:** https://github.com/LeonardoArzeno/goldbach-two-arm-turan-kubilius-hecke  
**Zenodo DOI:** [10.5281/zenodo.25700454](https://doi.org/10.5281/zenodo.25700454) [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25700454.svg)](https://doi.org/10.5281/zenodo.25700454)

## Overview

Develops the two-arm Turán–Kubilius spectral theory for the Goldbach additive-complement pair n(N - n) and uncovers sharp geometric and analytic contrasts with twin primes n(n + h): (1) Reflection R_N: n |-> N - n is an exact orthogonal involution block-diagonalizing the 2M x 2M Gram matrix identically into R_N-even and R_N-odd sectors (linking directly to Paper 14, doi:10.5281/zenodo.24810736), destroying the antithetic well (V_Gold(t) = 2(1 - 1/t) on t > 1, mean 0.59986 vs. 0.14275 for twins), and doubling Frobenius norm and precision-matrix trace divergence to pi(z)^2/N on both R_N-sectors. (2) Overcoming the large-vartheta obstruction (vartheta = N), Bettin–Chandee proves ||Delta_cruz^Gold||_2 -> 0, doubled precision divergence, dual Turán–Kubilius, and y-rough mixing up to theta < 17/33 for ALL even integers N. (3) For P^+(N) = N^{1-o(1)} (including all semiprime targets N = 2 p_0), Mellin phase separation + our Hecke-separated double spectral large sieve (doi:10.5281/zenodo.25540632) breaks past 17/33 to theta < 377/704 unconditionally (6/11 under Ramanujan–Petersson) for bounded Expander Mixing, Frobenius, F_1^Gold, and rough mixing. (4) Proves commuting negative-ratio homotheties T_{s,b}^Gold centered at N/s (s = a+b even), binary Goldbach slice s = 2 sub-Wigner decay, and fourth-moment F_3-elimination up to theta <= 2/3.

## Scope and Dependencies

Theorems 1.1, 1.2 (all even N up to 17/33), 1.4, and 1.5 are 100% self-contained on published results (Bettin–Chandee 2018, Vaaler 1985, Kubilius–Hildebrand–Lee). Theorem 1.3 (377/704 for P^+(N) = N^{1-o(1)}) builds on our companion Hecke-separated double spectral large sieve preprint doi:10.5281/zenodo.25540632.

## Repository Contents & MD5 Checksums (`v1.0.2`)

| File | Size (bytes) | MD5 |
|---|---:|---|
| `paper/Artigo6_Goldbach_TwoArm_TuranKubilius_Hecke_Spectrum.pdf` | 572,730 | `B3165AB03B91959EF4B8F8C32A25EB5A` |
| `paper/Artigo6_Goldbach_TwoArm_TuranKubilius_Hecke_Spectrum.tex` | 47,610 | `D8AF444AFF17499090B106139190C1EC` |
| `scripts/verify_goldbach_two_arm.py` | 16,574 | `8EB75BEAB9BEB141199625896977245F` |

## Reproducing Verification & PDF

```bash
python scripts/verify_goldbach_two_arm.py
pdflatex -interaction=nonstopmode paper/Artigo6_Goldbach_TwoArm_TuranKubilius_Hecke_Spectrum.tex
pdflatex -interaction=nonstopmode paper/Artigo6_Goldbach_TwoArm_TuranKubilius_Hecke_Spectrum.tex
```

## Changelog (`v1.0.2`)

- Corrected manuscript, PDF metadata, and Zenodo title wording from `Beyond 377/704` to `up to 377/704` to match the proved unconditional range $\theta < 377/704$ (Theorem 1.3), and updated the companion Artigo 2 citation title.

## License

Preprint and accompanying documentation are released under **CC BY 4.0**; verification scripts are released under **MIT**.
