# Black holes of quadratic gravity at every horizon radius but one, and the absence of particle-like vacuum solutions

**Arhan Canli** (Quantavane). Preprint, version 2.2, 24 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

Quadratic gravity adds the squares of the curvature to the action of general relativity: γR − αC² + βR², with C the Weyl tensor. The theory has a massive spin-2 field of mass m, m² = γ/(2α). The paper is about static, spherically symmetric solutions without matter and without cosmological constant, for α, γ > 0 and β ≥ 0 (no tachyons), and about growing linear modes of the black holes among them.

## Results
**Theorem 1.** An asymptotically flat solution with a regular centre is Minkowski space. So gravity alone makes no particle-like object in this class.

**Theorem 2.** (i) There is exactly one number p\* > 0 such that the Schwarzschild black hole with m·r_h = p\* has a static, spherical linear perturbation that changes the Ricci tensor but not R, is regular at the horizon and decays at infinity. It satisfies 0.8748 < p\* < 0.8785.
(ii) For every horizon radius r_h with m·r_h ≠ p\* there is an asymptotically flat black hole that is not Schwarzschild. It has R = 0, so it solves the theory for every β.
(iii) It can be chosen lighter than the Schwarzschild black hole of the same radius if m·r_h > p\*, and heavier if m·r_h < p\*. In the first case it has exactly one light ring, inside 3r_h/2; in the second case all its light rings are outside 3r_h/2.

A regular centre means that the metric is C² there. Asymptotically flat means that the area radius goes to infinity, the length of its gradient tends to 1, and g_tt tends to a non-zero constant. No rates are assumed.

**Theorem 11 (computer-assisted, new in version 1.1).** The theory has a static, spherical vacuum wormhole: a solution without horizon, symmetric under reflection, with two asymptotically flat ends of the same positive mass M. Its throat radius r₀ satisfies 0.5625 < m·r₀ < 0.5636, and M > r₀/3. It has R = 0, so it solves the theory for every β.

### New in version 2.2: exactly one second black hole
**Theorem 25 (computer-assisted).** For every horizon radius with m·r_h ≥ 0.3 and m·r_h ≠ p\* there is exactly one static, spherical, asymptotically flat black hole other than Schwarzschild. For m·r_h = p\* there is none.

Here a black hole has a regular horizon with non-zero surface gravity and one asymptotically flat end; nothing is assumed about its mass, its curvature or the rate of decay. That there is at least one is Theorem 2, which needs no computer. That there is not more than one is reduced by hand to a finite list of inequalities (Lemma 35), and two programs check the list with rigorous error bounds. They were written by the same author and use the same method, with separate code. So for m·r_h ≥ 0.3 the properties in Theorem 2 (iii) hold for every black hole other than Schwarzschild. For m·r_h < 0.3 the number of black holes is open. The certificate also gives bounds for r_h f′(r_h), for example 1.359 < r_h f′(r_h) < 1.367 for m·r_h = 1.

### Added in version 2.1: a lower bound at the horizon
**Theorem 24.** Every asymptotically flat, static, spherical black hole with R = 0 other than Schwarzschild satisfies r_h f′(r_h) > m²·r_h²/2, where f = |∇r|², for every horizon radius r_h. In particular, for m·r_h ≥ √2 there is none with r_h f′(r_h) ≤ 1. (Schwarzschild has r_h f′(r_h) = 1.) The proof needs no computer.

Version 2.0 had a weaker statement under this number: for m²·r_h² ≥ 2 + √3 (m·r_h ≥ 1.932) there is no such black hole with 0 < r_h f′(r_h) < 1 and 4f < m²r² everywhere, for example with f ≤ 1. The hypothesis on f is not needed any more, and 1.932 becomes √2 ≈ 1.414. The bound does not say how many black holes there are for a given radius; for m·r_h ≥ 0.3 Theorem 25 does.

### Added in version 2.0: growing modes
A growing mode is a solution e^(λt) × (functions of r) × (a spherical harmonic of degree ℓ), Re λ > 0, of the linearised equations that is smooth at the future horizon, tends to 0 at infinity and is not a change of coordinates.

**Theorem 13.** Schwarzschild has a growing mode if and only if m·r_h < p\*, the number of Theorem 2. Then there is exactly one, it is spherically symmetric, and λ is real. There is none with ℓ ≥ 1 for any m. In the same way the black string of five-dimensional general relativity has a growing mode with wave number k if and only if 0 < |k|·r_h < p\*. The proof needs no computer.

**Theorem 21 (computer-assisted).** Near p\* the second family is an analytic curve through Schwarzschild. Its black holes have exactly one growing *spherical* mode for m·r_h < p\* and none for m·r_h > p\*. **This says nothing about their non-spherical modes.** Q. Lai, Y.-S. Piao and J. Zhang ([arXiv:2612.10236](https://arxiv.org/abs/2612.10236)) find numerically that they have growing quadrupole modes in an interval of m·r_h that begins near 1.005, and also in a range below p\*. So the second family should not be called stable above p\*.

Theorems 13 and 21 are statements about modes, not bounds for general solutions of the linearised equations, and nothing is proved about the non-linear evolution. The certified value is 0.876160402033 < p\* < 0.876160402034.

The proofs of Theorems 1 and 2 need no computer calculation. Theorems 11, 21 and 25 need one. For Theorem 11 two programs check a finite list of inequalities with interval arithmetic, and the rest of its proof is by hand. With a longer calculation in rational arithmetic (a program) one gets 0.876154 < p\* < 0.876163.

## The idea
The Ricci tensor of such a solution is given by two functions B and Q. Once they have the same sign outside the light ring, the solution runs away in one of two opposite ways. If neither happens, the massive field has to decay, and the solution is asymptotically flat. Both ways of running away are open conditions. So between a parameter at the horizon that leads to one of them and a parameter that leads to the other there is one that leads to neither. The linear problem on Schwarzschild tells which way comes first, and this changes at p\*. The lower bound of Theorem 24 comes from a combination of the metric functions that is zero on Schwarzschild and tends to zero at infinity. If the bound were violated, this combination would move away from zero as long as B and Q have opposite signs; so B and Q would have to get the same sign, and the solution would run away. (For small r_h f′(r_h) the proof uses a direct estimate instead.) For Theorem 25 most values of the parameter at the horizon are excluded because the solution runs away early. In the narrow strip that is left, two solutions are compared at the same radius: the logarithm of −Q/B has a derivative that increases with this logarithm, so the difference of two solutions grows for ever. But at an asymptotically flat end −Q/B behaves like 3mr for every solution, so there cannot be two. For the wormhole the parameter is a number at the throat, and interval arithmetic shows that its two end values run away in the two opposite ways.

## What was known
- H. Lü, A. Perkins, C. N. Pope and K. S. Stelle found these black holes **numerically** in 2015 ([arXiv:1502.01028](https://arxiv.org/abs/1502.01028), [arXiv:1508.00010](https://arxiv.org/abs/1508.00010)), above 0.876. The branch below is in Perkins' thesis (Imperial College London, 2016), in Goldstein and Mashiyane ([arXiv:1703.02803](https://arxiv.org/abs/1703.02803)) and in [arXiv:1704.05493](https://arxiv.org/abs/1704.05493).
- K. Goldstein and V. Jejjala gave a computer-assisted **proof of existence** for m·r_h = 1 and nearby radii in September 2026 ([arXiv:2609.21797](https://arxiv.org/abs/2609.21797)), with error bounds that are much sharper than ours.
- The static mode was noted by B. Whitt in 1985, as described in Perkins' thesis, which also proves that there is no mode for m·r_h > 0.894. According to [arXiv:1704.05493](https://arxiv.org/abs/1704.05493) and to B. Kol ([arXiv:hep-th/0608001](https://arxiv.org/abs/hep-th/0608001)) it is the negative mode of Gross, Perry and Yaffe (1982), and there is only one. We do not claim that part (i) is new.
- R. Gannouji, Y. Rodríguez Baez and M. Rozas-Rojas ([arXiv:2612.13401](https://arxiv.org/abs/2612.13401), December 2026) find **numerically** that Schwarzschild has a growing spherical mode for m·r_h < 0.876, which they call the known threshold. This number is our p\*. They do not treat the existence of other black holes.
- **Growing modes.** B. Whitt concluded in 1985 that Schwarzschild is stable; Y. S. Myung ([arXiv:1306.3725](https://arxiv.org/abs/1306.3725)) and R. Brito, V. Cardoso and P. Pani ([arXiv:1304.6725](https://arxiv.org/abs/1304.6725)) showed numerically that it is not for small radius, by the instability of R. Gregory and R. Laflamme (1993). S. Collingbourne ([arXiv:2007.08441](https://arxiv.org/abs/2007.08441)) **proved** that the growing mode exists for k·r_h between 0.3 and 0.8; instability for small radius also follows from S. Hollands and R. Wald ([arXiv:1201.0463](https://arxiv.org/abs/1201.0463)) with K. Prabhu and R. Wald ([arXiv:1501.02522](https://arxiv.org/abs/1501.02522)), from whose work it also follows that λ is real, and from O. Biquard and T. Ozuch, T. Ozuch ([arXiv:2608.31008](https://arxiv.org/abs/2608.31008)) and E. Delay ([arXiv:2610.13507](https://arxiv.org/abs/2610.13507)). H. Kudoh ([arXiv:hep-th/0602001](https://arxiv.org/abs/hep-th/0602001)) proved that there are no growing axial modes and came to the conclusion of Theorem 13 for polar modes in part numerically.
- **Second family.** A. Held and J. Zhang ([arXiv:2209.01867](https://arxiv.org/abs/2209.01867)) found the spherical modes numerically, with the same threshold. W. East and N. Siemonsen ([arXiv:2309.05096](https://arxiv.org/abs/2309.05096)) computed unstable modes on rotating black holes and non-linear evolutions in Einstein–Weyl gravity.
- S. Bhattacharyya ([arXiv:2610.24625](https://arxiv.org/abs/2610.24625), October 2026) computes **numerically** the response of both kinds of black holes to a tide, for the second kind between m·r_h ≈ 0.88 and 1.14.
- That R = 0 follows from the trace of the field equations (W. Nelson, [arXiv:1010.3986](https://arxiv.org/abs/1010.3986), and Lü et al.).
- For a regular centre and β = 0, H.-J. Schmidt **proved** in 1985 that there is no other solution near Minkowski space ([arXiv:gr-qc/0105107](https://arxiv.org/abs/gr-qc/0105107)), and left open whether one exists further away. Theorem 1 answers this question. Counting parameters and numerical work also suggested the result ([arXiv:1508.00010](https://arxiv.org/abs/1508.00010), [arXiv:2210.13877](https://arxiv.org/abs/2210.13877)).
- Lü et al. also found the wormhole **numerically** ([arXiv:1508.00010](https://arxiv.org/abs/1508.00010), Section 9.2), and Silveravalle and Zuccotti give its mass, about 0.61 in units with m = 1 ([arXiv:2210.13877](https://arxiv.org/abs/2210.13877)). The first text gives the mass a negative sign; Theorem 11 gives a positive one. Perkins' thesis (p. 88) quotes r₀ ≈ 0.577198 for m = 1, which is outside our interval, and we do not know the reason for the difference.
- The form of the equations is due to Podolský, Švarc, Pravda and Pravdová ([arXiv:1806.08209](https://arxiv.org/abs/1806.08209)).

We have not found an earlier proof of Theorem 1 beyond a neighbourhood of Minkowski space, or of Theorem 2 (ii) beyond a neighbourhood of m·r_h = 1, or of Theorem 11, or of the threshold in Theorem 13 and the absence of other growing modes, or of Theorems 21, 24 and 25. The search for Theorem 25 was smaller than the others: titles of the citing papers in INSPIRE, of the arXiv list gr-qc of December 2026 and of recent records in DataCite (which include the arXiv and Zenodo), and one web search. Goldstein and Jejjala say that their proof does not give uniqueness. Sections 1.3 and 8 of the paper list where we searched and what we did not open. For the growing modes we could not read S. Collingbourne's review of April 2026 (Int. J. Mod. Phys. A) and the papers of Gross, Perry and Yaffe (1982) and Allen (1984), and of S. Collingbourne's thesis (Cambridge, 2022) we read only the abstract.

## Limits
- Open: the number of black holes for m·r_h < 0.3 (there Theorem 24 is only a bound), uniqueness of the wormhole, continuity in the radius away from p\*, growing modes of the second family away from p\* and its non-spherical modes (so this work does not show for any radius that the second black hole is stable; just below p\* it is not, by Theorem 21), bounds for general solutions of the linearised equations, and the sign of the mass for large radius (negative in numerical work).
- Static and spherical solutions only, no cosmological constant, no matter. Theorem 11 is about one wormhole; it says nothing about others. It is a statement about the classical equations, not a prediction that wormholes exist.
- The massive spin-2 field is a ghost: its kinetic term has the wrong sign. These are results about the classical field equations. Without a further idea the theory is not an acceptable quantum theory.

## Programs
Theorems 1, 2, 13 and 24 do not depend on them; the sharper bounds for p\* and Theorems 11, 21 and 25 do. The first four need Python 3.9 or newer without other packages, about one second or less each. Every program outside the folder `uniqueness` ends with the line `RESULT ALL CHECKS PASSED` or with an error. For Theorem 25 the line that counts is `RESULT certificate (C) PASSED` at the end of the workflow [`uniqueness.yml`](.github/workflows/uniqueness.yml), which runs all 326 cells with both programs. Details are in `programs/README.txt`.

| Program | What it does |
|---|---|
| `threshold.py` | the bounds for p\* from three trial tensors, exact rational arithmetic |
| `threshold_second.py` | the same bounds with a separately built operator and quadrature |
| `identities.py` | the equations of the paper on random solutions, exact rational arithmetic |
| `shooting.py` | numerical solutions: the table of the paper, the sides of p\*, comparison with the published value at m·r_h = 1 |
| `wormhole/first.py` | the inequalities for Theorem 11 (Lemma 12), ball arithmetic; needs `python-flint` (tested with 0.9.0), about one second |
| `wormhole/second.py` | the same inequalities with other unknowns and its own interval arithmetic, standard library only, about 12 seconds |
| `modes/static_positivity.py` | the algebra of Proposition 14, exact rational functions; needs `sympy`, about ten seconds |
| `modes/cubic_first.py` | Lemma 23: the bracket for p\* and two integrals, ball arithmetic; needs `python-flint`, about one second |
| `modes/cubic_second.py` | the same with its own interval arithmetic, standard library only, about ten seconds |
| `horizon/horizon_identities.py` | the formulas in the proof of Theorem 24, exact rational arithmetic, standard library only, under one second |
| `uniqueness/first.cpp` | Lemma 35 for Theorem 25: 326 cells that cover all m·r_h ≥ 0.3, power series in two parameters with rigorous remainders; C++17, no libraries, about 45 minutes on one core |
| `uniqueness/second.py` | the same cells again with other unknowns and separate code; needs `numpy`, about 100 minutes on one core |
| `uniqueness/identities.py` | the identities of Section 13, exact rational arithmetic, standard library only |

## Versions
- 2.2 (24 December 2026): Theorem 25, exactly one second black hole for m·r_h ≥ 0.3 (Section 13), with three programs and a workflow. Theorems 1 to 24 are unchanged. The sentences that called this question open are corrected.
- 2.1 (24 December 2026): Theorem 24 in a stronger form with a new proof (Section 12), one new program. Lemma 25 of version 2.0 (a convexity lemma) is no longer needed and is left out. Everything else is unchanged and keeps its number.
- 2.0 (24 December 2026): growing modes (Theorems 13, 21 and 24, Sections 9 to 12), three programs, new references. The theorem and lemma numbers of version 1.2 are unchanged.
- 1.2 (24 December 2026): the two references arXiv:2612.13401 and arXiv:2610.24625 are added. The theorems, the proofs and the programs are unchanged.
- 1.1 (24 December 2026): the wormhole, Theorem 11.
- 1.0: Theorems 1 and 2.

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
