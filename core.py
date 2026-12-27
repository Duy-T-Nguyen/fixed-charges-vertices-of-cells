"""Exact linear algebra and the integer fixed-charge problem (1.1), integers and Fractions only."""

from fractions import Fraction as F
from itertools import product, combinations
import random
import math


# ---------- linear algebra ----------
def det(M):
    n = len(M)
    if n == 0:
        return 1
    M = [list(r) for r in M]
    sign = 1
    prev = 1
    for k in range(n - 1):
        if M[k][k] == 0:
            for i in range(k + 1, n):
                if M[i][k] != 0:
                    M[k], M[i] = M[i], M[k]
                    sign = -sign
                    break
            else:
                return 0
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                M[i][j] = (M[i][j] * M[k][k] - M[i][k] * M[k][j]) // prev
        prev = M[k][k]
    return sign * M[-1][-1]


def rank(rows):
    rows = [[F(v) for v in r] for r in rows]
    r = 0
    if not rows:
        return 0
    for c in range(len(rows[0])):
        p = next((i for i in range(r, len(rows)) if rows[i][c] != 0), None)
        if p is None:
            continue
        rows[r], rows[p] = rows[p], rows[r]
        for i in range(r + 1, len(rows)):
            if rows[i][c] != 0:
                f = rows[i][c] / rows[r][c]
                rows[i] = [a - f * b for a, b in zip(rows[i], rows[r])]
        r += 1
        if r == len(rows):
            break
    return r


def solve(M, rhs):
    """unique solution of the square system M x = rhs, or None"""
    n = len(M)
    A = [[F(v) for v in M[i]] + [F(rhs[i])] for i in range(n)]
    for c in range(n):
        p = next((i for i in range(c, n) if A[i][c] != 0), None)
        if p is None:
            return None
        A[c], A[p] = A[p], A[c]
        d = A[c][c]
        A[c] = [v / d for v in A[c]]
        for i in range(n):
            if i != c and A[i][c] != 0:
                f = A[i][c]
                A[i] = [a - f * b for a, b in zip(A[i], A[c])]
    return [A[i][n] for i in range(n)]


def sub(A, R, T):
    return [[A[i][j] for j in T] for i in R]


def square_submatrices(A):
    m, n = len(A), len(A[0])
    for k in range(1, min(m, n) + 1):
        for R in combinations(range(m), k):
            for T in combinations(range(n), k):
                yield R, T


def is_TU(A):
    return all(det(sub(A, R, T)) in (-1, 0, 1) for R, T in square_submatrices(A))


def Delta(A):
    return max([1] + [abs(det(sub(A, R, T))) for R, T in square_submatrices(A)])


def multipliers(A, R, T, c):
    """mu with mu^T A[R,T] = -c_T, or None if singular"""
    B = sub(A, R, T)
    Bt = [list(r) for r in zip(*B)]
    return solve(Bt, [-c[j] for j in T])


# ---------- the problem (FC): Ax<=b, A2x=b2, 0<=x<=u ----------
def feasible(A, b, u, A2=(), b2=(), lo=None):
    n = len(u)
    out = []
    for x in product(*(range(u[j] + 1) for j in range(n))):
        if all(sum(r[j] * x[j] for j in range(n)) <= bi for r, bi in zip(A, b)) and all(
            sum(r[j] * x[j] for j in range(n)) == bi for r, bi in zip(A2, b2)
        ):
            out.append(x)
    return out


def Phi(x, s, c):
    return sum(s[j] + c[j] * x[j] for j in range(len(x)) if x[j] >= 1)


def optima(X, s, c):
    v = [Phi(x, s, c) for x in X]
    m = min(v)
    return [x for x, w in zip(X, v) if w == m]


def basic(x, A, b, u, A2=(), levels01=True):
    """definition: x is the only solution of equations (Ax)_i=b_i, A2x=b2, x_j=0, x_j=1, x_j=u_j that it satisfies"""
    n = len(x)
    eq = [r for r, bi in zip(A, b) if sum(p * q for p, q in zip(r, x)) == bi] + [r for r in A2]
    for j in range(n):
        if x[j] == 0 or x[j] == u[j] or (levels01 and x[j] == 1):
            eq.append([int(i == j) for i in range(n)])
    return rank(eq) == n if eq else n == 0


def vertices_of_P(S, A, b, u, A2=(), b2=()):
    """independent route: all vertices of P(S), by solving n x n subsystems and testing feasibility"""
    n = len(u)
    I = [[int(i == j) for i in range(n)] for j in range(n)]
    cons = (
        [(r, bi) for r, bi in zip(A, b)]
        + [(I[j], u[j]) for j in range(n) if j in S]
        + [([-v for v in I[j]], -1) for j in range(n) if j in S]
    )
    eqs = [(r, bi) for r, bi in zip(A2, b2)] + [(I[j], 0) for j in range(n) if j not in S]
    # keep independent equations
    E = []
    for r, bi in eqs:
        if rank([e[0] for e in E] + [r]) > len(E):
            E.append((r, bi))
    V = set()
    for pick in combinations(cons, n - len(E)):
        sysm = E + list(pick)
        x = solve([r for r, _ in sysm], [q for _, q in sysm])
        if x is None:
            continue
        if all(sum(p * q for p, q in zip(r, x)) <= bi for r, bi in cons) and all(
            sum(p * q for p, q in zip(r, x)) == bi for r, bi in eqs
        ):
            V.add(tuple(x))
    return V


def supp(x):
    return frozenset(j for j, v in enumerate(x) if v)
