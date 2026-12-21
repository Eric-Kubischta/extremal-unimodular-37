# Extremal unimodular lattices of rank 37

![Language: Magma](https://img.shields.io/badge/language-Magma-47627a.svg)

Magma files for Eric Kubischta's [rank-37 paper](https://arxiv.org/abs/2611.07138). The two lattices are the Cayley lattice $\Lambda_C$ and its $13$-neighbor $\Lambda_N$. The section numbers below refer to the expanded manuscript.

The full verification passed with **Magma V2.30-1**. The [original Cayley files and instructions](https://github.com/Eric-Kubischta/extremal-unimodular-37/tree/329378f1d7c75929975bb3d81648576b7c694c1b) remain available for readers of [arXiv v1](https://arxiv.org/abs/2611.07138v1).

## Run the checks

Keep the files together. Start a fresh Magma session in this directory and enter

```magma
load "Verify.m";
```

[Verify.m](Verify.m) enables assertions and sets Magma to quit on the first error. Run it in a fresh session so that an error cannot interrupt other work. It appends the output to `Rank37-full.txt` in the current directory. Check the latest run, starting at `BEGIN RANK-37 CHECKS`. A complete run ends with `ALL RANK-37 CHECKS PASSED`. The full automorphism group calculation and the order-13 enumeration may take some time.

To check just the two Gram matrices, use

```magma
load "Cayley_Quick_Verification.m";
load "Neighbor_Quick_Verification.m";
```

Each quick check reads the corresponding matrix and verifies rank 37, integrality, oddness, determinant 1, minimum squared norm 4 and kissing number 35,594. Each matrix file assigns the name `G`.

## Constructions

| Section | File | What it provides |
| --- | --- | --- |
| 2 | [gram_matrix_Cayley.m](gram_matrix_Cayley.m) | The Gram matrix of $\Lambda_C$ in the basis of the original Magma V2.30-1 construction. |
| 2 | [Cayley_Quick_Verification.m](Cayley_Quick_Verification.m) | Checks the stored Cayley matrix. |
| 2 and Appendix A | [Cayley_Construction_Full_Certification.m](Cayley_Construction_Full_Certification.m) | Constructs $\Lambda_C$ from the 169 cells. Checks the intermediate lattices, shadow, frame, self-dual code and automorphism group. |
| 3 | [gram_matrix_N.m](gram_matrix_N.m) | The Gram matrix of $\Lambda_N$ and the corresponding basis in $\mathbb Q^{40}$, given by `B52/52`. |
| 3 | [Neighbor_Quick_Verification.m](Neighbor_Quick_Verification.m) | Checks the stored neighbor matrix. |
| 3 | [Neighbor.m](Neighbor.m) | Constructs the index-13 intersection and the other completion. Checks the block minima, the 91 vectors, the shadow and the graph used to bound the stabilizer. |

Both lattices have shadow minimum $13/4$. The group orders are 936 and 78, respectively. The Cayley frame gives a Type I self-dual code of length 37 over $\mathbb Z/4\mathbb Z$ with minimum Euclidean weight 16.

Magma may choose a different basis in another version. If the two Cayley matrices differ, the full driver tests isometry. For the neighbor, the supplied basis identifies the stored matrix directly with the construction.

## Order thirteen

To reproduce the mass calculation in Section 4 separately, run

```magma
load "Arithmetic.m";
load "order13_mass.m";
```

[Arithmetic.m](Arithmetic.m) computes the Dirichlet factors in the mass formula and checks the arithmetic of the table. [order13_mass.m](order13_mass.m) recomputes the contributions from the lattices. It loads three supporting files.

- [order13_parent_data.m](order13_parent_data.m) contains the two rank-24 Gram matrices, the actions of order 13, a normalizing isometry and centralizer generators for each.
- [order13_orbits.m](order13_orbits.m) constructs the six root records and 76 norm-three records. It checks the orbit models, indices and evaluation kernels.
- [order13_roots.m](order13_roots.m) counts moving roots in 170 cases on each side, including the unchanged parent. The expected counts are 156 roots in 326 cases and 468 roots in 14 cases.

To rerun only the last step of the full verification, enter the following in a fresh Magma session in this directory.

```magma
SetAssertions(1);
load "order13_mass.m";
```

Both counts use `ShortVectors` and include both signs of each representative. The root calculation goes through norm 2 in the modified form. For the remaining indices the driver constructs each neighbor and enumerates through norm 3. Each `CASE` line gives the index, orbit number within the family, orbit size and numbers of vectors of norms 1, 2 and 3. The order of representatives can vary.

| Index | Leech orbits | Leech survivors | $A_{12}^2$ orbits | $A_{12}^2$ survivors | Combined mass of minimum three |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 27 | 4 | 3 | 3 | 1 | 11/78 |
| 53 | 10 | 9 | 7 | 4 | 44/65 |
| 79 | 21 | 20 | 13 | 9 | 441/520 |
| 131 | 56 | 55 | 31 | 25 | 187/104 |
| 521 | 871 | 869 | 421 | 400 | 1904/65 |
| Total | 962 | 956 | 475 | 439 | 2555/78 |

Of 1,437 representatives, 1,395 have minimum three. Subtracting their mass and the root contribution from the genus mass leaves

$$
\frac{1157841}{35152}-\frac{529}{35152}-\frac{2555}{78}
=\frac16=\frac{12}{936}+\frac{12}{78}.
$$

The mass driver ends with `ORDER-13 MASS ASSERTIONS PASSED`.

## Other prime orders

[Arithmetic.m](Arithmetic.m) also handles Section 5.3. It enumerates the 592 vectors of norm three in the 149-neighbor and compares inner products with translates. The first vector leaves exponents 1 and 36. The pair leaves only exponent 1.

For Section 5.5, run

```magma
load "SmallPrimes.m";
```

[SmallPrimes.m](SmallPrimes.m) builds the five systems over the rationals, searches for the eliminations and prints the full relations before nonnegative terms are dropped. The column $N_j$ counts all vectors of norm $j$ in the scaled dual of the fixed lattice, including the $H_j$ characteristic vectors. The script uses the equivalent harmonic quadratics $28\lVert\pi_B x\rVert^2-\dim(B)\lVert x\rVert^2$ for each nonempty auxiliary block $B$.

| Prime | Fixed rank | Triples | Rank of system | First elimination |
| ---: | ---: | ---: | ---: | --- |
| 7 | 7 | 33 | 24 | All $H_j$ |
| 7 | 13 | 18 | 18 | $H_3$ |
| 7 | 19 | 8 | 12 | $H_{11}$ |
| 11 | 7 | 33 | 35 | All $H_j$ |
| 11 | 17 | 10 | 20 | $H_7$ |

For $(p,f)=(7,19)$ the lines alone give rank 5. Allowing $B_7$ gives rank 12. The certificate uses $H_3\le N_3$. The script ends with `ALL FIVE FIXED LATTICES EXCLUDED`.
