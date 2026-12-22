# Quaternionic tight simplices from Fano planes

**28 points in HP³ from four Fano planes.** Put the 7 equiangular vectors of C³ belonging to the Fano plane on each of the
four faces of a tetrahedron, that is, on the coordinate triples of H⁴. With ζ = e^{2πi/7} and up to the factor 1/√3:

    (0, ζ^t, ζ^2t, ζ^4t)   (ζ^t, 0, ζ^2t, ζ^-4t j)   (ζ^t, ζ^-2t j, 0, ζ^4t)   (ζ^t, ζ^2t, ζ^-4t j, 0)     t = 0,…,6

These 28 points have |⟨x,y⟩|² = 2/9 for x ≠ y, so they form a maximal tight simplex. All 12 nonzero coefficients may be
multiplied by arbitrary complex phases, which gives a 4-parameter family.

**Proof.** Two vectors on the same face: the sum over the difference set {1, 2, 4} has squared absolute value 2. Two vectors
on different faces share two coordinates; of the two products x̄_c y_c, one lies in C and the other in Cj, and these are
orthogonal, so the square is 1 + 1 = 2. Divide by 9. ∎

- **Theorem 1.** The same gluing works for tight simplices exactly in three cases: 28 points in HP³, 21 points in HP⁵
  (three blocks) and 49 points in HP⁶ (seven blocks, the complements of the lines of a Fano plane).
- **Proposition 4.** The first published example of 28 points, by itstorque
  ([blog post](https://github.com/itstorque/itstorque.github.io/tree/main/_blog_posts/2026_12_21_hp3_tight_simplex), December 2026),
  which disproved a conjecture of Cohn, Kumar and Minton (arXiv:1308.3188), belongs to this family. That post also announces
  further families, one of them 4-dimensional, to be described elsewhere; it may be the same family.
- **Theorem 5.** Let X be a tight simplex in HP^{d−1} of d(2d−1) points, or of 2d² − 2d + 1 points (d ≥ 3). Every symmetry of
  order 2 lifts to an element of Sp(d) with square −1. So the Sylow 2-subgroups of Aut(X) are cyclic or dihedral.
- **Corollary 7.** For a tight simplex of 25 points in HP³ (existence open), |Aut(X)| divides 48 or 80. Before: 96 or 240
  ([tight-simplex-hp3-25-symmetries](https://github.com/yudaikobayashi/tight-simplex-hp3-25-symmetries)).
- **Theorem 8.** An equiangular tight frame of d² − d + 1 vectors in C^d has no unitary symmetry of order 2 if d − 1 is not a
  square; its group of unitary symmetries is then solvable. This is similar to Baer's theorem on involutions of projective planes.
  It contains the classical fact that the numerical multipliers of a planar abelian difference set of non-square order form a
  group of odd order (Remark 9).

All proofs are by hand and do not use a computer. We did not find Theorems 1, 5 and 8 in the literature, after a short search.
We do not claim that the existence of simplices of 21 and 49 points is new.

> Most derivations and programs were made by AI (Claude, Anthropic) under the author's direction. Not peer reviewed.

## Contents

- `paper/main.pdf`, `paper/main.tex` — the note.
- `code/check-exact.py` — Theorem 1 in all three cases and Proposition 4, in exact arithmetic in Z[ζ_28] (Python 3, no packages).
- `code/check-numeric.py` — random phases, dimension of the family, signature arithmetic for Theorem 5 (NumPy).
- `code/*.out` — their outputs.

## License

Text and paper: CC BY 4.0. Code: MIT (`code/LICENSE`). See `LICENSE`.
