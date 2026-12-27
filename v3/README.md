# Fixed charges of arbitrary sign: verification code

Exact checks for the paper *Fixed charges of arbitrary sign: optimal solutions at vertices of cells*
(Tien-Duy Nguyen).
Numbering of theorems, propositions and examples follows the preprint version (Theorem 1.1, Lemma 3.1, ...).

Python 3.8 or later, standard library only. All arithmetic is exact (`int` and `fractions.Fraction`); every
optimum is found by enumerating the box `0 <= x <= u`, independently of the constructions being checked.

    python3 run_all.py          # about 35 seconds; exit status 0 if every check passes

| file | what it checks (numbering of the paper) |
|---|---|
| `fc.py` | the problem (1.1), feasible points, the cell of a support, the vertex test (rank of the tight constraints), exact linear algebra, an exact phase-I simplex, a basis of the lattice `ker A2 ∩ Z^n` |
| `corner.py` | the corner lemma (Lemma 3.1) and the search for sigma-corners (definition in Section 1.1) |
| `check_examples.py` | every number in the examples: the one-variable example and the cell `[1, 3/2]` (Section 1), the kernel lattices of `[2 2]` and `[1 2]` (Section 2), Example 3.6 and Figure 1, the column condition of Remark 3.4, Example 3.7, Examples 5.1, 5.2 and 5.4 (Section 5) |
| `check_theorem_B.py` | part (B) of Theorem 1.1 on 155 matrices with at most three columns and all sign vectors: every sigma-corner gives, by the construction of the proof, an instance with the prescribed signs of unit costs and charges whose unique optimum is not a vertex of its cell; the same with charges `s = rho c` and the shift of Proposition 4.3; without a sigma-corner, no fractional vertex of a cell minimises a linear function with signs sigma (exact LP; the same search finds such a vertex for 440 of 456 pairs that have a corner); Corollary 3.5 |
| `check_theorem_A.py` | part (A) of Theorem 1.1 on 158 systems with at most three variables: for systems with a bad maximal minor of `G = [A1 N; N]` (inequalities, equations, mixed), the construction of Proposition 4.1 with `s = rho c` for five vectors `rho`, and for `rho = 0` without shift. Systems in the class are tested with random instances, whose power is measured on the systems outside the class |
| `check_P3.py` | Proposition 5.3 on 4000 random lot-sizing instances with period-dependent capacities and inventory bounds; control: the classical property (P3) fails on 163 of them |

Output of `run_all.py` (2026-11-02):

    check_examples.py      PASS   22 checks
    check_theorem_B.py     PASS   constructions: 1428/1428; proportional charges: 932/932, largest shift 16,
                                  210 needed a shift; no-corner pairs: 554, 0 fractional optimal vertices
    check_theorem_A.py     PASS   constructions verified: 495/495; largest shift t: 8 (rho = 5)
    check_P3.py            PASS   4000 instances, 0 failures; classical property fails on 163

The random choices use fixed seeds, so the output is reproducible.

## License

Apache License 2.0 (see `LICENSE`).
