"""The corner lemma of Section 3 and the search for sigma-corners (definition in Section 1.1)."""
from fractions import Fraction
from itertools import combinations, product

from fc import det, solve, nullspace, rank, dot, is_integral, integerize


def corner_set(B, lam):
    """The corner lemma for an integral d x d matrix B with |det B| = D >= 2 and integral lam > 0.
    Returns (beta, M*) where beta is integral, beta not in B Z^d, and M* is the set of maximisers of
    lam^T B w over the integral points of {w : B w <= beta}."""
    d = len(B)
    D = abs(det(B))
    assert D >= 2 and D.denominator == 1
    D = int(D)
    beta = next(e for e in ([int(i == k) for i in range(d)] for k in range(d)) if not is_integral(solve(B, e)))
    best, Mstar = None, []
    for y in product(range(D), repeat=d):          # minimisers of lam.y lie in {0,...,D-1}^d
        w = solve(B, [b - yi for b, yi in zip(beta, y)])
        if not is_integral(w):
            continue
        v = dot(lam, y)
        if best is None or v < best:
            best, Mstar = v, [tuple(int(x) for x in w)]
        elif v == best:
            Mstar.append(tuple(int(x) for x in w))
    return beta, Mstar


def cone_has_positive_point(M):
    """Is there lam > 0 with M lam <= 0 (M square)? Returns an integral such lam or None.
    The cone {lam >= 0, M lam <= 0} is pointed; it contains a positive vector iff the supports of its extreme
    rays cover all coordinates, and then the sum of the extreme rays is one."""
    d = len(M)
    cons = [[-int(i == k) for i in range(d)] for k in range(d)] + [list(r) for r in M]
    rays = []
    if d == 1:
        cand = [[Fraction(1)], [Fraction(-1)]]
    else:
        cand = []
        for sub in combinations(cons, d - 1):
            if rank(list(sub), d) == d - 1:
                v = nullspace(list(sub), d)[0]
                cand += [v, [-x for x in v]]
    for v in cand:
        if any(x != 0 for x in v) and all(dot(c, v) <= 0 for c in cons):
            rays.append(v)
    if not rays:
        return None
    tot = [sum(r[i] / max(abs(x) for x in r) for r in rays) for i in range(d)]
    if all(x > 0 for x in tot):
        return integerize(tot)
    return None


def bases(A, S):
    """Nonintegral bases of S: nonsingular |S| x |S| matrices of |S| rows of [A_S; I_S] with |det| >= 2.
    Each row is labelled ('A', i) or ('U', j)."""
    rows = [(('A', i), [A[i][j] for j in S]) for i in range(len(A))]
    rows += [(('U', j), [int(j == k) for k in S]) for j in S]
    out = []
    for sub in combinations(rows, len(S)):
        B = [r for _, r in sub]
        if abs(det(B)) >= 2:
            out.append(([lab for lab, _ in sub], B))
    return out


def find_corner(A, sigma):
    """A sigma-corner (S, row labels, B, lam) of A, or None."""
    n = len(A[0])
    for k in range(1, n + 1):
        for S in combinations(range(n), k):
            for labels, B in bases(A, S):
                M = [[sigma[S[j]] * B[i][j] for i in range(k)] for j in range(k)]   # diag(sigma) B^T
                lam = cone_has_positive_point(M)
                if lam is not None:
                    return list(S), labels, B, lam
    return None
