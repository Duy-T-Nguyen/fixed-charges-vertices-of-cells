"""Part (B) of the main theorem: inequality systems, prescribed signs sigma of the unit costs and tau of the charges.

(ii) => (iii): if A has a sigma-corner, the instance built as in the proof (Section 3) has a unique optimal solution
               that is not a vertex of its cell, unit costs of signs sigma and charges of signs tau.
Proportional charges (Proposition cornerB, Section 4): with s = rho c and the corner shifted by t, the same holds once
               t is large enough; the smallest t that works is reported.
(iii) => (i):  the proof shows that if A has no sigma-corner, then for all integral b and u no fractional vertex of a
               cell minimises a linear function with signs sigma over that cell. This is checked for random b, u by
               exact linear programming (the search finds such vertices whenever A has a sigma-corner, which
               measures its power).
Corollary on signs: TU <=> no sigma-corner for all sigma; A >= 0 has no 1-corner, and a (-1)-corner iff not TU;
A <= 0 has a 1-corner iff not TU.
"""
import random
import sys
from fractions import Fraction
from itertools import product

from itertools import combinations

from fc import Instance, dot, is_tu, sign, solve, det, is_integral, lp_feasible
from corner import corner_set, find_corner


def build(A, sigma, corner, tau=None, rho=None, t=0):
    """The instance of the proof of (ii) => (iii), with charges of signs tau, or, if rho is given, the instance of
    Proposition cornerB, with charges s = rho c and the corner shifted by t; returns (instance, expected optimum)."""
    S, labels, B, lam = corner
    m, n, d = len(A), len(A[0]), len(S)
    beta, Mstar = corner_set(B, lam)
    pos = {j: k for k, j in enumerate(S)}
    if rho is None:
        J = [j for j in range(n) if j not in pos and sigma[j] == -1]
    else:
        J = [j for j in range(n) if j not in pos and sigma[j] * (1 + rho[j]) < 0]
    z0 = [2 - min(w[k] for w in Mstar) + t for k in range(d)]
    b = []
    for i in range(m):
        extra = sum(A[i][j] for j in J)
        rowS = [A[i][j] for j in S]
        if ('A', i) in labels:
            b.append(beta[labels.index(('A', i))] + dot(rowS, z0) + extra)
        else:
            b.append(max(dot(rowS, [z + wk for z, wk in zip(z0, w)]) for w in Mstar) + 1 + extra)
    u = [1] * n
    for j in S:
        k = pos[j]
        u[j] = beta[labels.index(('U', j))] + z0[k] if ('U', j) in labels else max(z0[k] + w[k] for w in Mstar) + 1
    # F: the points with x_j = 1 on J and x_j = 0 elsewhere off S, in the coordinates w = x_S - z0
    F = []
    for xS in product(*(range(u[j] + 1) for j in S)):
        x = [0] * n
        for j in J:
            x[j] = 1
        for k, j in enumerate(S):
            x[j] = xS[k]
        if all(dot(A[i], x) <= b[i] for i in range(m)):
            F.append(tuple(xS[k] - z0[k] for k in range(d)))
    assert all(w in F for w in Mstar)
    spread = max(w[k] - v[k] for w in Mstar for v in Mstar for k in range(d))
    W = max(2, spread + 1)
    r = [-sigma[S[k]] * W ** (d - 1 - k) for k in range(d)]
    q = max(Mstar, key=lambda w: dot(r, w))
    L = max(max(abs(dot(r, [a - bq for a, bq in zip(w, q)])) for w in F), sum(map(abs, r)) if rho else 0) + 1
    h = [sum(lam[i] * B[i][k] for i in range(d)) for k in range(d)]
    hp = [L * h[k] + r[k] for k in range(d)]
    delta = Fraction(1, 2 * d + 1)
    s, c = [Fraction(0)] * n, [Fraction(0)] * n
    for k, j in enumerate(S):
        c[j] = Fraction(-hp[k])
        s[j] = delta * tau[j] if rho is None else Fraction(rho[j]) * c[j]
    V = sum(abs(s[j]) + abs(c[j]) * u[j] for j in S)
    off = [j for j in range(n) if j not in pos]
    G = 2 * V + 2 if rho is None else (2 * V + 1) / min([abs(1 + Fraction(rho[j])) for j in off] or [1]) + 1
    for j in off:
        c[j] = sigma[j] * G
        s[j] = Fraction(tau[j]) if rho is None else Fraction(rho[j]) * c[j]
    xhat = [0] * n
    for j in J:
        xhat[j] = 1
    for k, j in enumerate(S):
        xhat[j] = z0[k] + q[k]
    # the corner lemma: beta - B w in {0..D-1}^d \ {0}, fewer than d tight rows of B
    for w in Mstar:
        y = [bt - dot(row, w) for bt, row in zip(beta, B)]
        assert all(yi >= 0 for yi in y) and any(yi > 0 for yi in y)
    return Instance(A, b, [], [], u, s, c), tuple(xhat)


def check_violation(A, sigma, corner, tau=None, rho=None, t=0):
    inst, xhat = build(A, sigma, corner, tau, rho, t)
    _, opt, _ = inst.optima()
    if rho is None:
        charges = all(sign(sj) == tj for sj, tj in zip(inst.s, tau))
    else:
        charges = all(sj == Fraction(rj) * cj for sj, rj, cj in zip(inst.s, rho, inst.c))
    return (opt == [xhat] and not inst.is_cell_vertex(xhat)
            and all(sg * cj > 0 for sg, cj in zip(sigma, inst.c)) and charges)


def certified_fractional_vertex(A, sigma, b, u):
    """A fractional vertex of some cell P(S) that minimises over P(S) a linear function with signs sigma, or None.
    Vertices are enumerated from the constraints A_S x_S <= b, x_j <= u_j, -x_j <= -1 (j in S); a vertex is
    optimal for some c with sigma_j c_j > 0 iff -c lies in the cone of its tight rows, that is, iff some mu >= 0
    has sigma_j (mu^T T)_j <= -1 for all j (after scaling)."""
    n = len(A[0])
    for k in range(1, n + 1):
        for S in combinations(range(n), k):
            cons = [([A[i][j] for j in S], b[i]) for i in range(len(A))]
            cons += [([int(j == t) for t in S], u[j]) for j in S]
            cons += [([-int(j == t) for t in S], -1) for j in S]
            seen = set()
            for sub in combinations(cons, k):
                Bm = [r for r, _ in sub]
                if det(Bm) == 0:
                    continue
                x = tuple(solve(Bm, [g for _, g in sub]))
                if x in seen or is_integral(x) or any(dot(r, x) > g for r, g in cons):
                    continue
                seen.add(x)
                tight = [r for r, g in cons if dot(r, x) == g]
                M = [[sigma[S[j]] * row[j] for row in tight] for j in range(k)]
                if lp_feasible(M, [-1] * k):
                    return S, x
    return None


def random_bu(A, rng):
    n = len(A[0])
    u = [rng.randint(1, 4) for _ in range(n)]
    b = [rng.randint(-2, sum(abs(a) * uj for a, uj in zip(row, u))) for row in A]
    return b, u


def main():
    rng = random.Random(20261102)
    named = {
        'two-by-two [[1,1],[1,-1]]': [[1, 1], [1, -1]],
        'odd cycle (packing)': [[1, 1, 0], [0, 1, 1], [1, 0, 1]],
        'odd cycle (covering)': [[-1, -1, 0], [0, -1, -1], [-1, 0, -1]],
        '[2]': [[2]],
        'interval matrix (TU)': [[1, 1, 0], [0, 1, 1]],
    }
    mats = list(named.items())
    for t in range(150):
        m, n = rng.choice([(2, 2), (2, 3), (1, 3)])
        mats.append((f'random {t}', [[rng.choice([-1, 0, 1, 2]) for _ in range(n)] for _ in range(m)]))
    fails = 0
    built = violated = 0
    prop_built = prop_ok = max_shift = shifted = 0
    rhos = [0, 5, -3, Fraction(-1, 2), 2, Fraction(1, 3), -7]
    power_pairs = power_hits = lp_pairs = lp_found = 0
    for name, A in mats:
        n = len(A[0])
        tu = is_tu(A)
        has = {}
        for sigma in product([-1, 1], repeat=n):
            corner = find_corner(A, sigma)
            has[sigma] = corner is not None
            if corner is not None:
                taus = list(product([-1, 0, 1], repeat=n))
                if not name in named:
                    taus = rng.sample(taus, 3)
                for tau in taus:
                    built += 1
                    if check_violation(A, sigma, corner, tau=tau):
                        violated += 1
                    else:
                        fails += 1
                        print('FAIL construction', name, A, sigma, tau)
                for _ in range(6 if name in named else 2):
                    rho = [rng.choice(rhos) for _ in range(n)]
                    prop_built += 1
                    shift = next((t for t in (0, 1, 2, 4, 8, 16, 32) if check_violation(A, sigma, corner, rho=rho, t=t)), None)
                    if shift is None:
                        fails += 1
                        print('FAIL proportional charges', name, A, sigma, rho)
                    else:
                        prop_ok += 1
                        max_shift = max(max_shift, shift)
                        shifted += shift > 0
            samples = 60 if name in named else 25
            found = sum(certified_fractional_vertex(A, sigma, *random_bu(A, rng)) is not None for _ in range(samples))
            if corner is not None:
                power_pairs += 1
                power_hits += found > 0
            else:
                lp_pairs += 1
                lp_found += found
                if found:
                    fails += 1
                    print('FAIL no corner, but a fractional vertex is optimal for signs sigma', name, A, sigma)
        # corollary on signs
        allpos = all(v >= 0 for row in A for v in row)
        allneg = all(v <= 0 for row in A for v in row)
        one, mone = tuple([1] * n), tuple([-1] * n)
        cor = [(not any(has.values())) == tu]
        if allpos:
            cor += [not has[one], has[mone] == (not tu)]
        if allneg:
            cor += [has[one] == (not tu)]
        if not all(cor):
            fails += 1
            print('FAIL corollary on signs', name, A, has, tu)
        if name in named:
            print(f'{name:28s} TU={tu!s:5s} sigma with a corner: {[s for s in has if has[s]]}')
    print(f'constructions: {violated}/{built} violate the property as the proof says')
    print(f'proportional charges (Proposition cornerB): {prop_ok}/{prop_built} violate it; largest shift t: {max_shift}; '
          f'{shifted} needed t > 0')
    print(f'no-corner pairs (A, sigma): {lp_pairs}, fractional vertices optimal for signs sigma found: {lp_found}')
    print(f'power: the same search finds one for {power_hits}/{power_pairs} pairs that have a corner')
    # negative control: the property test must be able to fail (odd cycle example of Section 3)
    ex = Instance([[1, 1, 0], [0, 1, 1], [1, 0, 1]], [6, 7, 6], [], [], [5, 5, 5], [Fraction(-1, 10)] * 3, [-3, -2, -2])
    control = not ex.has_cell_vertex_property()
    print('negative control (odd cycle example detected as a violation):', control)
    fails += not control
    print('FAILURES:', fails)
    return 1 if fails else 0


if __name__ == '__main__':
    sys.exit(main())
