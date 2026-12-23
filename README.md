# The quantum energy flux at the Cauchy horizon of a Reissner-Nordström-de Sitter black hole

**Arhan Canli** (Quantavane). Preprint, version 1.0, December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed, and not checked by anybody outside the project. The proofs are not formalized in a proof assistant.

For a free scalar field on a Reissner-Nordström-de Sitter black hole, S. Hollands, R. M. Wald and J. Zahn ([arXiv:1912.06047](https://arxiv.org/abs/1912.06047)) found that the expected stress tensor behaves like C V⁻² at the Cauchy horizon, where V = 0, and that C does not depend on the state. C is given by a sum over angular momenta l. They assumed an interchange of limits, and supported the convergence of the sum and C ≠ 0 by numerical work.

## Results
C = K/κ₋², where K is the sum with the normalisation of S. Hollands, C. Klein and J. Zahn ([arXiv:2006.10991](https://arxiv.org/abs/2006.10991), eq. (14a) and footnote 1); it is larger by the factor 4π² than the one that follows from the factors printed in arXiv:1912.06047. The stress tensor is the minimal one, T_VV = (∂_VΦ)². m = μ² + 4ξΛ is the total mass term of the field equation.

1. **Theorem 1.** An exact identity for each term of the sum. It contains the flux of the exterior mode, continued through the complex r-plane beyond the Cauchy horizon.
2. **Theorem 2.** K > 0 for all holes close enough to extremality, for every m ≥ 0. In the limit K is at least the power per area that the extremal hole absorbs from the thermal radiation of the cosmological horizon. How close is close enough depends on the hole and on m; the size of the region is not given.
3. **Theorem 3.** The sum converges exponentially in l. K is continuous, and real-analytic in m on [0, ∞).
4. **Theorem 4.** K ≠ 0 for almost all values of mass, charge, cosmological constant and field mass. More exactly: for every hole outside a closed null set Z, given by three conditions, and for every hole close enough to extremality, the zeros of K as a function of m are discrete. Z is not empty; nothing is claimed for the other holes in Z.
5. **Theorem 5.** For m > 0 the interchange of limits is justified: K/κ₋² is the coefficient of V⁻² in the Unruh state, and by a theorem of P. Hintz and C. Klein ([arXiv:2310.19655](https://arxiv.org/abs/2310.19655)) in every state that is Hadamard initially. For a massive field the decay estimate used there is stated by Hintz and Klein as a remark, not as a theorem.

## The idea
Near extremality the black hole is colder than the cosmological horizon, so it absorbs, and the ingoing flux at the Cauchy horizon is close to the ingoing flux at the event horizon. The identity separates this flux from a remainder that is exponentially small in l. For Theorem 4 the sum is continued to negative m. At the first threshold of l = 1 it has a pole with a positive coefficient, unless the hole belongs to the null set Z. So for holes outside Z the sum cannot vanish identically in m.

## What it does not say
- Every statement on the sign is for the minimal stress tensor. For ξ ≠ 0 the improved tensor shifts the coefficient at the same order and can reverse the sign; Section 9 of the paper has an example.
- For m = 0 the theorems are about the number K. Nothing here links it to the stress tensor of the massless field.
- There is no explicit hole for which K ≠ 0 is certified, and no statement about a single fixed relation such as conformal coupling, except near extremality. Analyticity in the parameters of the hole is not proved.
- The background is fixed and spherically symmetric. Back-reaction and rotation are not treated. We do not claim that strong cosmic censorship is proved or restored. Its classical violation in this range (V. Cardoso et al., [arXiv:1711.10502](https://arxiv.org/abs/1711.10502)) is a numerical finding.
- For zero cosmological constant the sign near extremality is the opposite one for the massless uncharged field: N. Zilberman and A. Ori ([arXiv:2105.06521](https://arxiv.org/abs/2105.06521)), M. Alberti and J. Zahn ([arXiv:2501.05549](https://arxiv.org/abs/2501.05549)). There the hole radiates into empty space.

## Earlier work
The method of Theorem 4, zero sets of real-analytic functions of the parameters, was used by C. Kehle and Y. Shlapentokh-Rothman ([arXiv:1804.05438](https://arxiv.org/abs/1804.05438), Theorems 6 and 7) for classical waves in the interior. M. Casals, L. Pisani and P. Taylor ([arXiv:2609.10755](https://arxiv.org/abs/2609.10755)) studied massive fields for zero cosmological constant numerically. We have not found an earlier proof of Theorems 1 to 4 for positive cosmological constant. Section 11 of the paper lists the places that were searched and those that were not. If you know other earlier work, please open an issue and it will be credited.

## What a reader should check
Lemmas 9 to 11 and the count of doublings in Lemma 11(II); Steps 3 to 8 in Section 6 (complex mass, small l, m → 0); the continuation of the l = 0 term and the set Z in Section 7; Steps 2 to 5 and the remark on m = 0 in Section 8.

## Programs
Floating point, no error bounds. No theorem uses them. Python 3.12, `pip install numpy scipy`.

| Program | What it does |
|---|---|
| `radial.py` | transmission and reflection coefficients from Taylor steps in the complex r-plane; n_l from the published formula and from the identity of Theorem 1 |
| `control.py` | comparison with published figures; control: a wrong sign must be detected |
| `examples.py` | the two examples of the paper: curvature coupling, elementary bound |
| `static_limit.py` | the limit m → 0 for l = 0 (Section 6, last formula) against its closed form |
| `scan.py LAM` | K for M = 1 at 45 points and the change of sign, LAM = 0.02, 0.06, 0.14; Table 1 is LAM = 0.14; about five minutes each; both formulas for n_l are used and compared |
| `second.py LAM` | K at nine points of each scan with scipy, no common code |
| `collect.py 0.02 0.06 0.14` | reads the output files of `control.py`, `scan.py` and `second.py` and compares them |

`run_and_check.sh` runs a program and requires the expected line. The workflow `Checks` runs everything and fails if a comparison fails.

## Use of AI
Artificial intelligence was used for assistance: in finding and writing the proofs, in the programs, in the literature search, in the internal checks and in the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
