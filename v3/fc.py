"""Exact tools for the integer fixed-charge problem (FC) of the paper.

    min sum_j phi_j(x_j),  phi_j(0) = 0,  phi_j(x) = s_j + c_j x  (x >= 1),
    x integral,  A1 x <= b1,  A2 x = b2,  0 <= x <= u.

Everything uses Python integers and fractions.Fraction; there is no floating point. Instances are small, and every
optimum is found by enumerating the box 0 <= x <= u.
"""
from fractions import Fraction
from itertools import combinations, product
from math import gcd


# ---------------------------------------------------------------- linear algebra over Q

def det(M):
    """Determinant of a square matrix (list of rows), exact."""
    n = len(M)
    if n == 0:
        return Fraction(1)
    a = [[Fraction(v) for v in row] for row in M]
    d = Fraction(1)
    for i in range(n):
        p = next((r for r in range(i, n) if a[r][i] != 0), None)
        if p is None:
            return Fraction(0)
        if p != i:
            a[i], a[p] = a[p], a[i]
            d = -d
        d *= a[i][i]
        for r in range(i + 1, n):
            f = a[r][i] / a[i][i]
            if f:
                a[r] = [x - f * y for x, y in zip(a[r], a[i])]
    return d


def rank(rows, ncols):
    a = [[Fraction(v) for v in row] for row in rows]
    rk, col = 0, 0
    while rk < len(a) and col < ncols:
        p = next((r for r in range(rk, len(a)) if a[r][col] != 0), None)
        if p is None:
            col += 1
            continue
        a[rk], a[p] = a[p], a[rk]
        for r in range(len(a)):
            if r != rk and a[r][col] != 0:
                f = a[r][col] / a[rk][col]
                a[r] = [x - f * y for x, y in zip(a[r], a[rk])]
        rk += 1
        col += 1
    return rk


def solve(M, v):
    """Solve M x = v for square nonsingular M, exact."""
    n = len(M)
    a = [[Fraction(x) for x in row] + [Fraction(v[i])] for i, row in enumerate(M)]
    for i in range(n):
        p = next(r for r in range(i, n) if a[r][i] != 0)
        a[i], a[p] = a[p], a[i]
        a[i] = [x / a[i][i] for x in a[i]]
        for r in range(n):
            if r != i and a[r][i] != 0:
                f = a[r][i]
                a[r] = [x - f * y for x, y in zip(a[r], a[i])]
    return [a[i][n] for i in range(n)]


def nullspace(rows, ncols):
    """A basis (list of vectors) of {x : rows x = 0} over Q."""
    a = [[Fraction(v) for v in row] for row in rows]
    piv, rk = [], 0
    for col in range(ncols):
        p = next((r for r in range(rk, len(a)) if a[r][col] != 0), None)
        if p is None:
            continue
        a[rk], a[p] = a[p], a[rk]
        a[rk] = [x / a[rk][col] for x in a[rk]]
        for r in range(len(a)):
            if r != rk and a[r][col] != 0:
                f = a[r][col]
                a[r] = [x - f * y for x, y in zip(a[r], a[rk])]
        piv.append(col)
        rk += 1
    basis = []
    for free in (c for c in range(ncols) if c not in piv):
        v = [Fraction(0)] * ncols
        v[free] = Fraction(1)
        for i, pc in enumerate(piv):
            v[pc] = -a[i][free]
        basis.append(v)
    return basis


def matmul(A, B):
    return [[sum(A[i][k] * B[k][j] for k in range(len(B))) for j in range(len(B[0]))] for i in range(len(A))]


def transpose(A):
    return [list(r) for r in zip(*A)]


def dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def is_integral(v):
    return all(Fraction(x).denominator == 1 for x in v)


def integerize(v):
    """Smallest positive multiple of a rational vector that is integral."""
    l = 1
    for x in v:
        q = Fraction(x).denominator
        l = l * q // gcd(l, q)
    return [int(Fraction(x) * l) for x in v]


def is_tu(A):
    """Total unimodularity by checking every square submatrix (small matrices only)."""
    m, n = len(A), len(A[0])
    for k in range(1, min(m, n) + 1):
        for R in combinations(range(m), k):
            for C in combinations(range(n), k):
                if abs(det([[A[i][j] for j in C] for i in R])) > 1:
                    return False
    return True


def lp_feasible(M, g):
    """Is there mu >= 0 with M mu <= g?  Phase I of the simplex method with Bland's rule, exact."""
    m, k = len(M), len(M[0])
    # rows with g_i < 0 are multiplied by -1 so that the right-hand side is nonnegative; slack sign follows
    T, basis = [], []
    ncol = k + m + m                     # mu, slacks, artificials
    for i in range(m):
        sg = 1 if g[i] >= 0 else -1
        row = [Fraction(sg * M[i][j]) for j in range(k)] + [Fraction(sg * int(i == t)) for t in range(m)]
        row += [Fraction(int(i == t)) for t in range(m)] + [Fraction(sg * g[i])]
        T.append(row)
        basis.append(k + m + i)
    obj = [Fraction(0)] * (ncol + 1)     # minimise the sum of the artificials, in reduced form
    for i in range(m):
        obj = [o - t for o, t in zip(obj, T[i])]
    for j in range(k + m, k + 2 * m):
        obj[j] = Fraction(0)
    while True:
        e = next((j for j in range(ncol) if obj[j] < 0), None)
        if e is None:
            break
        ratios = [(T[i][-1] / T[i][e], basis[i], i) for i in range(m) if T[i][e] > 0]
        if not ratios:
            return True                  # cannot happen in phase I (bounded below by 0)
        _, _, p = min(ratios)
        piv = T[p][e]
        T[p] = [x / piv for x in T[p]]
        for i in range(m):
            if i != p and T[i][e] != 0:
                f = T[i][e]
                T[i] = [x - f * y for x, y in zip(T[i], T[p])]
        f = obj[e]
        obj = [x - f * y for x, y in zip(obj, T[p])]
        basis[p] = e
    return -obj[-1] == 0


# ---------------------------------------------------------------- the lattice ker A2 cap Z^n

def kernel_lattice_basis(A2, n):
    """Columns of an integral matrix N (returned as n x d list of rows) whose columns form a basis of
    {x in Z^n : A2 x = 0}. Unimodular column operations bring A2 to echelon form A2 U = [H 0]; the columns of U
    that meet the zero block form a basis of the kernel lattice."""
    if not A2:
        return [[int(i == j) for j in range(n)] for i in range(n)]
    M = [list(r) for r in A2]
    U = [[int(i == j) for j in range(n)] for i in range(n)]

    def colop(dst, src, q):          # col_dst -= q * col_src
        for X in (M, U):
            for row in X:
                row[dst] -= q * row[src]

    def colswap(a, b):
        for X in (M, U):
            for row in X:
                row[a], row[b] = row[b], row[a]

    piv = 0
    for i in range(len(M)):
        if piv == n:
            break
        for k in range(piv + 1, n):
            while M[i][k] != 0:
                q = M[i][piv] // M[i][k]
                colop(piv, k, q)
                colswap(piv, k)
        if M[i][piv] != 0:
            piv += 1
    return [row[piv:] for row in U]


# ---------------------------------------------------------------- instances

class Instance:
    def __init__(self, A1, b1, A2, b2, u, s, c):
        self.n = len(u)
        self.A1, self.b1 = [list(r) for r in A1], list(b1)
        self.A2, self.b2 = [list(r) for r in A2], list(b2)
        self.u = list(u)
        self.s = [Fraction(x) for x in s]
        self.c = [Fraction(x) for x in c]

    def feasible(self, x):
        return (all(dot(r, x) <= bi for r, bi in zip(self.A1, self.b1))
                and all(dot(r, x) == bi for r, bi in zip(self.A2, self.b2)))

    def points(self):
        return [x for x in product(*(range(uj + 1) for uj in self.u)) if self.feasible(x)]

    def value(self, x):
        return sum(self.s[j] + self.c[j] * x[j] for j in range(self.n) if x[j] > 0)

    def optima(self):
        """(optimal value, list of optimal points, sorted list of (value, point) for all feasible points)."""
        pts = sorted((self.value(x), x) for x in self.points())
        if not pts:
            return None, [], []
        best = pts[0][0]
        return best, [x for v, x in pts if v == best], pts

    def is_cell_vertex(self, x):
        """Is x a vertex of the cell of its support? Count the constraints of the cell tight at x."""
        S = {j for j in range(self.n) if x[j] != 0}
        tight = [r for r in self.A2]
        tight += [r for r, bi in zip(self.A1, self.b1) if dot(r, x) == bi]
        for j in range(self.n):
            if j not in S or x[j] == 1 or x[j] == self.u[j]:
                tight.append([int(i == j) for i in range(self.n)])
        return rank(tight, self.n) == self.n

    def has_cell_vertex_property(self):
        _, opt, _ = self.optima()
        return any(self.is_cell_vertex(x) for x in opt)


def sign(x):
    return (x > 0) - (x < 0)
