"""Part (A) of the main theorem: systems A1 x <= b1, A2 x = b2.

If some d x d minor of G = [A1 N; N] has absolute value >= 2 (N a basis of the lattice ker A2 cap Z^n), the
instance built as in the proof of the proposition of Section 4, with s = rho * c and a shift t, has a unique
optimal solution xhat >= 2 that is not a vertex of its cell. For rho = 0 the proof says t = 0 suffices.
If every d x d minor lies in {0, 1, -1}, random instances with costs of any sign never violate the property
(a sanity check of the classifier; the sufficiency direction itself is proved in Section 2). Its power is measured
by running the same random instances on the systems outside the class.
Also checked: condition (iii) agrees with total unimodularity when m2 = 0.
"""
import random
import sys
from fractions import Fraction
from itertools import combinations, product

from fc import (Instance, det, dot, is_integral, is_tu, kernel_lattice_basis, matmul, nullspace, rank, solve,
                transpose)
from corner import corner_set


def lattice_data(A1, A2, n):
    N = kernel_lattice_basis(A2, n)
    d = len(N[0]) if N and N[0] else 0
    rows = [(('A1', i), [dot(A1[i], [N[j][k] for j in range(n)]) for k in range(d)]) for i in range(len(A1))]
    rows += [(('N', j), N[j]) for j in range(n)]
    return N, d, rows


def bad_minor(rows, d):
    for sub in combinations(rows, d):
        B = [r for _, r in sub]
        if abs(det(B)) >= 2:
            return [lab for lab, _ in sub], B
    return None


def build(A1, A2, N, d, labels, B, rho, T):
    n = len(N)
    beta, Mstar = corner_set(B, [1] * d)
    Nw = lambda w: [dot(N[j], w) for j in range(n)]
    # rows J of N with N_J nonsingular, to solve N w = v
    J = next(J for J in combinations(range(n), d) if det([N[j] for j in J]) != 0)
    NJ = [N[j] for j in J]
    a = {}
    for j in range(n):
        e = [int(i == j) for i in range(n)]
        aj = solve(NJ, [e[i] for i in J])
        if Nw(aj) == e:
            assert is_integral(aj)
            a[j] = [int(x) for x in aj]
    spread = max(w[k] - v[k] for w in Mstar for v in Mstar for k in range(d))
    W = max([2, spread + 1] + [abs(x) + 1 for aj in a.values() for x in aj])
    r = [W ** (d - 1 - k) for k in range(d)]
    q = max(Mstar, key=lambda w: dot(r, w))
    z0 = [2 - min(Nw(w)[j] for w in Mstar) for j in range(n)]
    z = [zj + T for zj in z0]
    b2 = [dot(row, z) for row in A2]
    b1 = []
    for i, row in enumerate(A1):
        if ('A1', i) in labels:
            b1.append(beta[labels.index(('A1', i))] + dot(row, z))
        else:
            b1.append(max(dot(row, [zj + v for zj, v in zip(z, Nw(w))]) for w in Mstar) + 1)
    u = []
    for j in range(n):
        if ('N', j) in labels:
            u.append(beta[labels.index(('N', j))] + z[j])
        else:
            u.append(max(z[j] + Nw(w)[j] for w in Mstar) + 1)
    probe = Instance(A1, b1, A2, b2, u, [0] * n, [0] * n)
    pts = probe.points()
    F = [tuple(int(x) for x in solve(NJ, [pt[j] - z[j] for j in J])) for pt in pts]
    ell = max(abs(dot(r, [wk - qk for wk, qk in zip(w, q)])) for w in F)
    h = [sum(B[i][k] for i in range(d)) for k in range(d)]
    # c(Lambda) = -N^+ (Lambda h + r) + k0 with N^T N^+ = I and k0 in ker N^T
    Nt = transpose(N)
    NtN = matmul(Nt, N)
    R = [[sum(N[j][l] * Fraction(x) for l, x in enumerate(col)) for col in transpose(inv(NtN))] for j in range(n)]
    Rh = [dot(R[j], h) for j in range(n)]
    Rr = [dot(R[j], r) for j in range(n)]
    K = nullspace(Nt, n)
    for coeffs in product(range(1, 6), repeat=len(K)):
        k0 = [sum(cf * v[j] for cf, v in zip(coeffs, K)) for j in range(n)]
        if all(Rh[j] != 0 or k0[j] != Rr[j] for j in range(n)):
            break
    else:
        raise RuntimeError('no k0 found')
    cL = lambda L: [-(L * Rh[j] + Rr[j]) + k0[j] for j in range(n)]
    L = int(max(ell, sum(abs(x) for x in r), sum(abs(x) for x in k0), 1)) + 1
    while any(x == 0 for x in cL(L)):
        L += 1
    c = cL(L)
    hp = [L * h[k] + r[k] for k in range(d)]
    assert [dot(Nt[k], c) for k in range(d)] == [-x for x in hp]
    s = [Fraction(rho[j]) * c[j] for j in range(n)]
    xhat = tuple(zj + v for zj, v in zip(z, Nw(q)))
    return Instance(A1, b1, A2, b2, u, s, c), xhat


def inv(M):
    n = len(M)
    cols = [solve(M, [int(i == j) for i in range(n)]) for j in range(n)]
    return transpose(cols)


def verify(inst, xhat):
    _, opt, _ = inst.optima()
    return (opt == [xhat] and min(xhat) >= 2 and not inst.is_cell_vertex(xhat)
            and all(cj != 0 for cj in inst.c))


def random_instance(A1, A2, n, rng):
    while True:
        z = [rng.randint(0, 3) for _ in range(n)]
        u = [max(1, zj + rng.randint(0, 2)) for zj in z]
        b1 = [dot(row, z) + rng.randint(0, 2) for row in A1]
        b2 = [dot(row, z) for row in A2]
        s = [Fraction(rng.randint(-8, 8), rng.randint(1, 3)) for _ in range(n)]
        c = [Fraction(rng.choice([-1, 1]) * rng.randint(1, 8), rng.randint(1, 3)) for _ in range(n)]
        return Instance(A1, b1, A2, b2, u, s, c)


def main():
    rng = random.Random(20261102)
    systems = [
        ('[2] (inequality)', [[2]], []),
        ('[[1,1],[1,-1]] (inequality)', [[1, 1], [1, -1]], []),
        ('odd cycle (inequality)', [[1, 1, 0], [0, 1, 1], [1, 0, 1]], []),
        ('[1 2] (equation)', [], [[1, 2]]),
        ('[2 2] (equation, regular)', [], [[2, 2]]),
        ('[1 1 2] (equation)', [], [[1, 1, 2]]),
        ('[1 -1 0; 0 1 -1] (equation, regular)', [], [[1, -1, 0], [0, 1, -1]]),
        ('[1 2 3] (equation)', [], [[1, 2, 3]]),
    ]
    for t in range(150):
        kind = rng.choice(['ineq', 'eq', 'mixed'])
        n = rng.choice([2, 3])
        rowv = lambda: [rng.choice([-1, 0, 1, 2]) for _ in range(n)]
        if kind == 'ineq':
            A1, A2 = [rowv(), rowv()], []
        elif kind == 'eq':
            A1, A2 = [], [rowv()]
        else:
            A1, A2 = [rowv()], [rowv()]
        if A2 and not any(A2[0]):
            continue
        systems.append((f'random {kind} {t}', A1, A2))
    rhos = [[0], [1], [5], [-3], [2, -1, Fraction(1, 2)]]
    shifts = [0, 1, 2, 4, 8, 16, 32]
    fails = good = bad = done = verified = power = 0
    maxT = {}
    for name, A1, A2 in systems:
        n = len((A1 or A2)[0])
        N, d, rows = lattice_data(A1, A2, n)
        if d == 0:
            continue
        found = bad_minor(rows, d)
        if not A2 and (found is None) != is_tu(A1):
            fails += 1
            print('FAIL condition (iii) differs from TU', name, A1)
        viol = 0
        for _ in range(30):
            inst = random_instance(A1, A2, n, rng)
            if inst.points() and not inst.has_cell_vertex_property():
                viol += 1
        if found is None:
            good += 1
            if viol:
                fails += 1
                print('FAIL class member violates the property', name, A1, A2)
            continue
        bad += 1
        power += viol > 0
        labels, B = found
        for rho in rhos:
            rho_n = (rho * n)[:n]
            ok_T = None
            for T in shifts:
                inst, xhat = build(A1, A2, N, d, labels, B, rho_n, T)
                if verify(inst, xhat):
                    ok_T = T
                    break
            done += 1
            if ok_T is None:
                fails += 1
                print('FAIL no shift t <= 32 works', name, A1, A2, rho_n)
            else:
                verified += 1
                maxT[str(rho)] = max(maxT.get(str(rho), 0), ok_T)
                if all(x == 0 for x in rho_n) and ok_T != 0:
                    fails += 1
                    print('FAIL rho = 0 needed a shift', name)
        if not name.startswith('random'):
            print(f'{name:40s} d={d} bad minor: {labels}')
    for name, A1, A2 in systems[:8]:
        n = len((A1 or A2)[0])
        N, d, rows = lattice_data(A1, A2, n)
        if bad_minor(rows, d) is None:
            print(f'{name:40s} d={d} no bad minor (in the class)')
    print(f'systems outside the class: {bad}; constructions verified: {verified}/{done} (rho in {rhos})')
    print(f'largest shift t needed, by rho: {maxT}')
    print(f'systems in the class: {good}, 30 random instances each (costs of any sign): no violation expected')
    print(f'power of that random check: it finds a violation for {power}/{bad} systems outside the class')
    print('FAILURES:', fails)
    return 1 if fails else 0


if __name__ == '__main__':
    sys.exit(main())
