# Fixed charges of either sign and total unimodularity: checks

Exact checks for the paper *Fixed charges of either sign and total unimodularity* (Tien-Duy Nguyen). The numbering is that
of the paper. Python 3.8 or later, standard library only. All arithmetic is exact, and every optimum is found by
enumerating the feasible points.

    python3 run_all.py          # about half a minute; exit status 0 if every check passes

| file | what it checks |
|---|---|
| `core.py` | determinants, ranks, linear systems, feasible points and optimal solutions |
| `check_sections_2_3.py` | Lemma 2.1, Theorem 2.2 and the shift (2.2), Remark 2.3, Lemma 3.1 with its construction, Theorem 1.3, Proposition 3.3, Examples 1.2 and 3.2 |
| `check_sections_4_7.py` | Theorem 4.1, Corollaries 4.2 and 4.3, Example 4.4, Theorem 5.1 with its construction, Example 5.2, Proposition 5.3 and the example after it, Figure 4, Propositions 6.2 and 6.4, Examples 6.3 and 6.5, Proposition 7.1 |
| `expected_examples.txt` | the output for the examples, whose numbers are those printed in the paper |

The instances are small (mostly at most three activities and three constraints) and random with fixed seeds, so the output
is reproducible. The checks support the proofs in the paper and do not replace them. Lines named "control" or "classical
statement" apply a condition that is known to be too weak; they must report failures.

The code was written by Claude (Anthropic) at the author's instruction.

## Earlier version

The folder `v3` holds the code for version 3 of the paper, *Fixed charges of arbitrary sign: optimal solutions at vertices
of cells* (SSRN, doi:10.2139/ssrn.7695658), unchanged. Its numbering is that of version 3.
