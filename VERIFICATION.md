# Verification of Minimum output Rényi entropies of fermionic product channels

Version 1.0, 27 December 2026

The proofs are analytic. The finite matrix tests check the identities, examples and sharpness constructions in the paper. No proof-assistant certificate is claimed.

## Reproduction

Run these commands in the directory containing the source and checks.

```text
xelatex -no-shell-escape -halt-on-error paper.tex
xelatex -no-shell-escape -halt-on-error paper.tex
python checks.py
```

The PDF was built with XeLaTeX, Times New Roman and TeX Gyre Termes Math. The source is self-contained apart from these fonts and the listed TeX packages. The checks were run with Python 3.12.14 and NumPy 2.3.5. They use a fixed random seed and require no data files. The recorded output is in `checks.txt`. The last digits may vary with the platform. The absolute tolerance is 2 × 10⁻¹⁰ for matrix and entropy tests. A central-difference check of a scalar derivative uses a tolerance of 2 × 10⁻⁶.

## Primary sources and scope

Where arXiv versions are linked, page references use those versions as consulted on 27 December 2026.

- S. Bravyi, [Classical capacity of fermionic product channels](https://arxiv.org/pdf/quant-ph/0507282v1), 29 July 2005. See pp. 1–3 for the attenuation model and Theorem 1. Sections III.C–D, pp. 5–6, equations (19)–(20) and (23)–(24), give the auxiliary mode and the intertwining relation. Section IV.A, pp. 6–7, equations (31)–(33), gives the even Gaussian optimizer. See Section IV.B, pp. 7–8, equations (34) and (36), for the Gaussian optimizer allowing nonzero first moments. Proposition 1 and equations (37)–(39), pp. 8–9, give spectral majorization for Gaussian inputs. The conjecture about arbitrary inputs at order one appears on pp. 2 and 11–12.
- F. Salek, A.-R. Negari, G. Smith, J. Eisert and D. Leung, [Nonadditivity in fermionic quantum Shannon theory](https://arxiv.org/pdf/2610.06758v1), 5 October 2026. See Section IV.A, p. 12, equations (IV.6)–(IV.9), for the channel with attenuation list (1, 0) and its fermionic composition. The last paragraph of Section IV.A, p. 13, gives the two-mode example contrasting the CAR and ordinary tensor compositions. Theorem IV.2, p. 13, and Remark IV.4, p. 14, give the minimum output entropy of this channel at every blocklength and every positive Rényi order.
- S. Bravyi, B. Leemhuis and B. M. Terhal, [Majorana fermion codes](https://arxiv.org/pdf/1004.3791v2), 27 April 2010, [New Journal of Physics 12 (2010), 083039](https://doi.org/10.1088/1367-2630/12/8/083039). Section 4, pp. 6–8, gives the Majorana stabilizer convention and the commutation rule (4).
- A. Wyner and J. Ziv, [A theorem on the entropy of certain binary sequences and applications—I](https://doi.org/10.1109/TIT.1973.1055107), IEEE Transactions on Information Theory 19 (1973), 769–772. The proof of Lemma 5.2 derives the binary entropy convexity it uses, as well as the concavity and monotone tangent weights needed for unequal bit biases.

Theorem 1.1 here treats arbitrary attenuation lists and all physical inputs at integer orders at least two and at infinity. It gives exact rates, attainment at every even blocklength and the equality criterion at the lower bound. A single-use value with odd multiplicities can lie strictly above that bound. Section 4 proves the reverse spectral correspondence for the auxiliary mode and compares the limiting and infimal rates for unrestricted inputs. At order one Theorem 5.1 covers convex mixtures of pure stabilizers, with and without a parity constraint. Lemma 5.2 gives a binary entropy bound for two independent product distributions and an arbitrary invertible binary matrix, with a full equality criterion. The general order-one optimization and the noisy entanglement-of-formation problem fall outside these claims.

## Scope of the checks

- The program constructs the Majorana generators by the Jordan–Wigner representation and applies each channel by independent sign flips. For the example in Section 1, the order-two entropies are one bit for the CAR composition and two bits for the ordinary tensor product of qubit channels.
- For Sections 2 and 3, the program checks 45 local rotations for orders 2 through 10, including both endpoint attenuations. It checks conjugation on 270 generators and compares the first row with the closed expression. For 33 examples with up to four modes and up to seven copies it builds the full matrices on the tensor copies, including the parity strings, and compares the trace with a direct output moment.
- Across Sections 1–4 there are 1,920 entropy lower-bound checks with physical and unrestricted inputs. The program also checks the square-root channel identity on 320 states, equality for the cross-use pairing in 108 cases, the class product with a non-Gaussian ideal factor in six cases and the unrestricted lower bound in 18 cases. The entropy checks use orders 2, 3, 4, 5, 8 and infinity.
- For Section 4, in 24 examples the program compares both channels under the embedding and checks the doubled, rescaled output spectrum. It recovers a density matrix from an arbitrary physical state on the enlarged space by the monomial coefficients and checks that both give the same enlarged output.
- For Section 5, the program checks the monotonicity of the tangent weights on a grid of 1,000 biases and compares twice each weight with a central difference of the scalar function in the proof. It enumerates all 168 invertible three-dimensional binary matrices and all ordered pairs of three-bit bias lists drawn from 0, 0.23, 0.67 and 1. This yields 688,128 tests of the inequality and the equality criterion, of which 24,576 use orthogonal matrices. A separate enumeration of all 20,160 invertible four-dimensional binary matrices at all 35 equal, sorted bias lists drawn from 0, 0.25, 0.75 and 1 checks the criterion in 705,600 cases, including 51,168 equalities. A further 36 tests use orthogonal blocks in dimensions 4, 6 and 8. In the four-mode example the program checks all 28 off-diagonal covariance entries and compares 24 quantum output spectra and entropies with the independently computed syndrome laws.

The all-order inequalities, classification of equality, block limits and comparison of rates follow from the proofs in the paper.
