# A Chebyshev Sum over Odd Prime Powers: The Sharp Constant Σ_p log p/pˢ and the Linear Independence of 1/log p

**Roger Cooperman** (ORCID https://orcid.org/0009-0009-5011-2135) · **A.E. Petrunina V.V.** (ORCID https://orcid.org/0009-0002-4595-736X) — XISOSIS Institutional Research Paper, Vienna, 26 December 2026

- GitHub: https://github.com/teknoquants/-log-p
- DOI: https://doi.org/10.5281/zenodo.25682803
- alphaXiv: https://www.alphaxiv.org/abs/2612.chebyshev-prime-powers-sharp-constant

## The object

For s > 1, Ḡ_s(x) = Σ_{p^m ≤ x} log p · (1 − 2p^{−s}·[m odd]) is Chebyshev's function with every odd prime power damped by a center-vortex weight p^{−s}. For s = 4 it is the ensemble-averaged SU(2) Wilson-loop observable of the prime-indexed lattice model (Rule 1 kept as a modelling hypothesis).

## Main results

| | Statement | Status |
|---|---|---|
| **Theorem A** | ψ − Ḡ_s = P(s) log x + R_s(x), with R_s(x) = Σ_p 2p^{−s} log p · g(log x / log p) for a single explicit sawtooth g; \|R_s\| < −P′(s) everywhere; logarithmic mean square of R_s = P″(2s)/3 | Unconditional |
| **Theorem B** | R_s(e^u) has a symmetric limiting distribution of variance P″(2s)/3; if {1/log p} is ℚ-linearly independent, it is the law of Σ_p p^{−s} log p · W_p (W_p i.i.d. uniform on [−1,1]), and limsup R_s = −P′(s) | (i), (ii) unconditional; (iii) conditional |
| **Theorem C** | The Mellin transform of ψ − Ḡ_s is 2 Σ_p log p · p^{−s−z}/(1 − p^{−2z}); Re z = 0 is its natural boundary; its radial residues equal iω × the Bohr–Fourier coefficients of R_s | Unconditional |

## Files

- `vortex_chebyshev.pdf`: the paper
- `vortex_chebyshev.tex`: LaTeX source (compile with XeLaTeX)
- `lean/Core.lean`: odd-exponent counting lemmas, checked with Lean 4.14.0 (core library)
- `lean/VortexChebyshev.lean`: Mathlib lemmas (sawtooth bound and periodicity, finite form of Theorem A(i), period integrals, distinct prime-power frequencies). Not yet compiled.
- `validate_vortex_chebyshev.py`: numerical checks of Theorems A and B (numpy; matplotlib optional). Run `python3 validate_vortex_chebyshev.py` (a few minutes) or `--quick` (seconds)
- `CITATION.cff`: citation metadata

## Origins

This paper consolidates and corrects earlier working manuscripts on the Wilson-loop prime-counting programme. Section 7 of the paper lists each earlier claim and what became of it.

## Citation

Cooperman, Roger and Petrunina V.V., A.E. (2026). *A Chebyshev Sum over Odd Prime Powers: The Sharp Constant Σ_p log p/pˢ and the Linear Independence of 1/log p.* XISOSIS. https://doi.org/10.5281/zenodo.25682803 · https://www.alphaxiv.org/abs/2612.chebyshev-prime-powers-sharp-constant

## License

MIT. See `LICENSE`.
