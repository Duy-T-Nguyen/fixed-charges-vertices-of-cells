"""Checks of Section 1 and Sections 4 to 7 on small random instances; every optimum is found by enumeration.

Usage: check_sections_4_7.py PART ROUNDS SEED. The output is determined by these arguments."""

from core import *
import collections
import sys

part, ROUNDS, SEED = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
random.seed(SEED)
st = collections.Counter()
rounds = iter(range(ROUNDS))
on = lambda: next(rounds, None) is not None  # one more round
unit = lambda j, n: [int(i == j) for i in range(n)]
dot = lambda a, b: sum(p * q for p, q in zip(a, b))


def pts(A, b, u, A2=(), b2=(), cap=30000):
    """integral points of Ax<=b, A2x=b2, 0<=x<=u"""
    if math.prod(v + 1 for v in u) > cap:
        return None
    return [
        x
        for x in product(*[range(v + 1) for v in u])
        if all(dot(r, x) <= q for r, q in zip(A, b)) and all(dot(r, x) == q for r, q in zip(A2, b2))
    ]


def is_basic(x, A, b, u, s, A2=(), all1=False):
    """Definition 1.1 (with equations): the equations that hold at x determine x"""
    n = len(x)
    eq = (
        [r for r, q in zip(A, b) if dot(r, x) == q]
        + [r for r in A2]
        + [unit(j, n) for j in range(n) if x[j] == 0 or x[j] == u[j] or (x[j] == 1 and (all1 or s[j] < 0))]
    )
    return (rank(eq) if eq else 0) == n


def cone_coeff(B, cT):
    """mu with mu B = -c_T"""
    return solve([list(r) for r in zip(*B)], [-v for v in cT])


def in_cone(A, R, T, c):
    return all(v >= 0 for v in cone_coeff(sub(A, R, T), [c[j] for j in T]))


def bad(A):
    return [(R, T) for R, T in square_submatrices(A) if abs(det(sub(A, R, T))) >= 2]


def mat(m, n, h=2, p=0.8):
    return [
        [random.randint(-1, 1) if random.random() < p else random.randint(-h, h) for _ in range(n)]
        for _ in range(m)
    ]


def rs(n):
    return [random.choice([0, random.randint(-9, 9), F(random.randint(-40, 40), 7), -60]) for _ in range(n)]


def corner(A, R, T, lam, s, c):
    """the instance of Lemma 3.1 (text of Section 3): returns b, u"""
    B = sub(A, R, T)
    k = len(T)
    i = next(i for i in range(k) if any(q.denominator != 1 for q in solve(B, unit(i, k))))
    Bi = [solve(B, unit(l, k)) for l in range(k)]
    S = sum(map(abs, s))
    W = []

    def rec(l, y, val, cap):
        if l == k:
            w = [sum(Bi[q][a] * (int(q == i) - y[q]) for q in range(k)) for a in range(k)]
            if all(v.denominator == 1 for v in w):
                W.append((val, [int(v) for v in w]))
            return
        v = 0
        while val + lam[l] * v <= cap:
            rec(l + 1, y + [v], val + lam[l] * v, cap)
            v += 1

    rec(0, [], F(0), lam[i])
    g = min(v for v, _ in W)
    W.clear()
    rec(0, [], F(0), g + S)
    M = [w for v, w in W if v == g]
    t = [2 - min(w[a] for _, w in W) for a in range(k)]
    P = [[w[a] + t[a] for a in range(k)] for w in M]
    u = [0] * len(A[0])
    b = []
    for a, j in enumerate(T):
        u[j] = max(p[a] for p in P) + 1
    for l in range(len(A)):
        b.append(
            int(R.index(l) == i) + sum(A[l][j] * t[a] for a, j in enumerate(T))
            if l in R
            else max(sum(A[l][j] * p[a] for a, j in enumerate(T)) for p in P) + 1
        )
    return b, u


if (
    part == "thm41"
):  # Omega = the set of all c with prescribed signs, and Omega = a small ball around a random c (tested through the interior of the cones)
    while on():
        n = random.randint(1, 3)
        m = random.randint(1, 3)
        A = mat(m, n)
        c = [F(random.randint(-30, 30), 7) for _ in range(n)]
        s = rs(n)
        B0 = bad(A)
        good = not any(in_cone(A, R, T, c) for R, T in B0)
        st["c outside every cone(B) with |det B|>=2" if good else "c in some such cone"] += 1
        if good:  # (i) => (ii): every feasible instance has a basic optimal solution
            for _ in range(6):
                u = [random.randint(0, 4) for _ in range(n)]
                x0 = [random.randint(0, v) for v in u]
                b = [dot(r, x0) + random.choice([0, 0, 1, 2]) for r in A]
                X = pts(A, b, u)
                O = optima(X, s, c)
                st["(i)=>(ii): instances"] += 1
                st["(i)=>(ii): violations"] += not any(is_basic(x, A, b, u, s) for x in O)
        else:  # (iii) => (i): c' in cone(B), perturbed as in the proof, any s
            R, T = random.choice([p for p in B0 if in_cone(A, *p, c)])
            B = sub(A, R, T)
            mu = cone_coeff(B, [c[j] for j in T])
            eps = F(1, 50)
            lam = [v + eps for v in mu]
            c1 = list(c)
            for a, j in enumerate(T):
                c1[j] = -sum(lam[l] * B[l][a] for l in range(len(T)))
            if min(lam) < F(1, 50) or sum(map(abs, s)) / min(lam) > 60:
                s = [0] * n
            if max(lam) / min(lam) > 400:
                continue
            b, u = corner(A, R, T, lam, s, c1)
            X = pts(A, b, u)
            if X is None:
                continue
            O = optima(X, s, c1)
            st["(iii)=>(i): constructions"] += 1
            st["(iii)=>(i): some optimum basic (also with level 1 for all)"] += any(
                is_basic(x, A, b, u, s, all1=True) for x in O
            )
            st["(iii)=>(i): c moved by more than 1/2"] += max(abs(a - d) for a, d in zip(c, c1)) > F(1, 2)
elif part == "cors":

    def z_exists(B, sg):
        """is there z != 0 with Bz<=0 and sg_j z_j<=0? exact: extreme rays of the cone {y>=0: B D y>=0} (y = -Dz) of dimension k <= 3"""
        k = len(B)
        H = [[B[l][j] * sg[j] for j in range(k)] for l in range(k)] + [
            unit(j, k) for j in range(k)
        ]  # H y >= 0
        if k == 1:
            return H[0][0] >= 0
        for pick in combinations(H, k - 1):
            if rank(pick) < k - 1:
                continue
            ray = [(-1) ** j * det([[r[q] for q in range(k) if q != j] for r in pick]) for j in range(k)]
            for e in (1, -1):
                if any(ray) and all(e * dot(r, ray) >= 0 for r in H):
                    return True
        return False

    def cone_meets(B, sg):
        """does cone(B) meet {sg_j c_j>0}? there is mu>=0 with -(mu B)_j sg_j>0: exact, by Fourier-Motzkin on mu (k<=3), normalised to -(mu B)_j sg_j>=1"""
        k = len(B)
        C = [([-B[l][j] * sg[j] for l in range(k)], F(1)) for j in range(k)] + [
            (unit(l, k), F(0)) for l in range(k)
        ]  # a.mu >= q
        for v in range(k):
            P = [c for c in C if c[0][v] > 0]
            N = [c for c in C if c[0][v] < 0]
            Z = [c for c in C if c[0][v] == 0]
            C = Z + [
                (
                    [F(p[0][i], p[0][v]) - F(q[0][i], q[0][v]) for i in range(k)],
                    F(p[1]) / p[0][v] - F(q[1]) / q[0][v],
                )
                for p in P
                for q in N
            ]
        return all(q <= 0 for _, q in C)

    while on():
        k = random.randint(1, 3)
        B = [[random.randint(-2, 2) for _ in range(k)] for _ in range(k)]
        if det(B) != 0:
            sg = [random.choice([-1, 1]) for _ in range(k)]
            a, b = z_exists(B, sg), cone_meets(B, sg)
            st["Cor 4.3: matrices with a sign vector"] += 1
            st["Cor 4.3: cone meets the orthant"] += b
            st["Cor 4.3: mismatches (z exists and the cone meets the orthant, or neither)"] += a == b
        n, m = random.randint(1, 3), random.randint(1, 3)
        A = [
            [
                random.choice([0, 1, 1, 0, 2]) if random.random() < 0.3 else random.randint(0, 1)
                for _ in range(n)
            ]
            for _ in range(m)
        ]
        BB = [p for p in square_submatrices(A) if det(sub(A, *p)) != 0]
        for sgn, lab in ((1, "packing, c<0"), (-1, "covering, c>0")):
            A1 = [[sgn * v for v in r] for r in A]
            st["Cor 4.2: submatrices, " + lab] += len(BB)
            st["Cor 4.2: cone does not meet the orthant, " + lab] += sum(
                not cone_meets(sub(A1, R, T), [-sgn] * len(T)) for R, T in BB
            )
            c = [sgn * random.randint(1, 5) for _ in range(n)]
            u = [random.randint(0, 4) for _ in range(n)]
            x0 = [random.randint(0, v) for v in u]
            b = [dot(r, x0) + random.choice([0, 1, 2]) for r in A1]
            s = rs(n)
            O = optima(pts(A1, b, u), s, c)  # opposite signs
            st["Cor 4.2: opposite signs, instances"] += 1
            st["Cor 4.2: opposite signs, violations"] += not any(is_basic(x, A1, b, u, s) for x in O)
elif part == "ex44":  # Example 4.4 and Remark 4.5
    A = [[1, 1], [1, -1]]
    D = [(b, u, pts(A, b, u)) for b in product(range(-4, 7), repeat=2) for u in product(range(5), repeat=2)]
    D = [(b, u, X, [x for x in X if is_basic(x, A, b, u, (0, 0))]) for b, u, X in D if X]
    for c1 in range(-4, 5):
        for c2 in range(-4, 5):
            ok = all(
                V and min(dot((c1, c2), x) for x in V) == min(dot((c1, c2), x) for x in X) for b, u, X, V in D
            )
            st["cost vectors"] += 1
            st["property != (c1 >= -|c2|)"] += ok != (c1 >= -abs(c2))
            st["in cone(A) != (c1 <= -|c2|)"] += in_cone(A, (0, 1), (0, 1), (c1, c2)) != (c1 <= -abs(c2))
    X = pts(A, (5, 0), (4, 4))
    print(
        "c=(-2,1): optima",
        optima(X, (0, 0), (-2, 1)),
        "basic",
        [is_basic(x, A, (5, 0), (4, 4), (0, 0)) for x in optima(X, (0, 0), (-2, 1))],
    )
    X = pts([[2], [-2]], (5, -3), (4,))
    print(
        "2x<=5, -2x<=-3, u=4: points", X, "basic", [is_basic(x, [[2], [-2]], (5, -3), (4,), (0,)) for x in X]
    )
    X = pts([[2]], (1,), (5,))
    print("2x<=1, x<=5: points", X, "basic", [is_basic(x, [[2]], (1,), (5,), (0,)) for x in X])
elif part in ("thm51", "thm51nec"):
    while on():
        n = random.randint(1, 3 if part == "thm51" else 4)
        m1 = random.randint(0, 2)
        m2 = random.randint(0 if m1 else 1, min(2, n))
        A1, A2 = mat(m1, n), mat(m2, n)
        r = m1 + m2
        N = n + m1
        if m2 and rank(A2) < m2:
            continue
        M = [A1[i] + unit(i, m1) for i in range(m1)] + [A2[i] + [0] * m1 for i in range(m2)]
        MT = lambda T: [[row[j] for j in T] for row in M]
        bases = [T for T in combinations(range(N), r) if det(MT(T)) != 0]
        equi = len({abs(det(MT(T))) for T in bases}) == 1
        col = lambda j: [row[j] for row in M]
        frac = [
            (T, k)
            for T in bases
            for k in range(N)
            if k not in T and any(q.denominator != 1 for q in solve(MT(T), col(k)))
        ]
        st["Heller's theorem: mismatches"] += equi != (not frac)
        if part == "thm51":
            if not equi:
                continue
            u = [random.randint(0, 4) for _ in range(n)]
            x0 = [random.randint(0, v) for v in u]
            b1 = [dot(q, x0) + random.choice([0, 0, 1, 2]) for q in A1]
            b2 = [dot(q, x0) for q in A2]
            s = rs(n)
            c = [random.randint(-5, 5) for _ in range(n)]
            O = optima(pts(A1, b1, u, A2, b2), s, c)
            st["(i)=>(ii): instances"] += 1
            st["(i)=>(ii): of these A not TU"] += not is_TU(A1 + A2)
            st["(i)=>(ii): violations"] += not any(is_basic(x, A1, b1, u, s, A2) for x in O)
            continue
        if equi:
            continue
        T, k = random.choice(frac)
        J = [j for j in range(N) if j not in T]
        s = [random.choice([0, random.randint(-2, 2)]) for _ in range(n)]
        S = sum(map(abs, s))
        eps = {j: -1 if j < n else 1 for j in range(N)}
        Ti = [solve(MT(T), unit(i, r)) for i in range(r)]
        inv = lambda v: [sum(Ti[i][a] * v[i] for i in range(r)) for a in range(r)]
        q = lambda d: inv(
            [eps[k] * M[i][k] - sum(eps[j] * d[a] * M[i][j] for a, j in enumerate(J)) for i in range(r)]
        )
        c = [-int(j in J) - sum(A1[i][j] for i in range(m1) if n + i in J) for j in range(n)]
        cap = 1 + S
        W1 = [
            d
            for d in product(range(cap + 1), repeat=len(J))
            if sum(d) <= cap and all(v.denominator == 1 for v in q(d))
        ]
        st["min of sum d over W is not 1"] += (
            min(map(sum, W1)) != 1 or tuple(int(j == k) for j in J) not in W1
        )
        u = [0] * n
        for j in J:
            if j < n:
                u[j] = 2 + max(d[J.index(j)] for d in W1)
        t = [2 - min(int(q(d)[a]) for d in W1) for a in range(r)]
        E = [d for d in W1 if sum(d) == 1]
        for a, j in enumerate(T):
            if j < n:
                u[j] = max(t[a] + int(q(d)[a]) for d in E) + 1
        beta = [
            sum(u[j] * M[i][j] for j in J if j < n)
            + eps[k] * M[i][k]
            + sum(M[i][j] * t[a] for a, j in enumerate(T))
            for i in range(r)
        ]
        X = pts(A1, beta[:m1], u, A2, beta[m1:])
        if X is None:
            st["skipped (too many points)"] += 1
            continue
        O = optima(X, s, c)
        st["(iii)=>(i): constructions"] += 1
        st["(iii)=>(i): with equations and inequalities"] += m1 > 0 and m2 > 0
        st["(iii)=>(i): some optimum basic (also with level 1 for all)"] += any(
            is_basic(x, A1, beta[:m1], u, s, A2, all1=True) for x in O
        )
        want = set()
        for d in E:
            z = {j: (u[j] - d[a] if j < n else d[a]) for a, j in enumerate(J)}
            qd = q(d)
            z.update({j: t[a] + int(qd[a]) for a, j in enumerate(T)})
            want.add(tuple(z[j] for j in range(n)))
        st["(iii)=>(i): optimal set is not {points of the unit vectors in W}"] += set(O) != want
elif part == "prop52":
    while on():
        n = random.randint(2, 4)
        m = random.randint(1, 2)
        A = mat(m, n)
        xi = 40
        if m < n and rank(A) == m:  # (a)
            MT = lambda T: [[row[j] for j in T] for row in A]
            bases = [T for T in combinations(range(n), m) if det(MT(T)) != 0]
            fr = [
                (T, k)
                for T in bases
                for k in range(n)
                if k not in T and any(q.denominator != 1 for q in solve(MT(T), [row[k] for row in A]))
            ]
            if fr:
                T, k = random.choice(fr)
                D = abs(det(MT(T)))
                xh = [xi if j in T else 1 if j == k else D for j in range(n)]
                u = [2 * v for v in xh]
                b2 = [dot(r, xh) for r in A]
                J = [j for j in range(n) if j not in T]
                V = 0
                fracs = 0
                for ch in product(
                    *[(0, u[j]) for j in J]
                ):  # vertices: x_J at bounds; T must stay strictly inside its bounds
                    x = [F(0)] * n
                    for j, v in zip(J, ch):
                        x[j] = F(v)
                    y = solve(MT(T), [b2[i] - dot(A[i], x) for i in range(m)])
                    for j, v in zip(T, y):
                        x[j] = v
                    V += 1
                    fracs += any(v.denominator != 1 for v in x)
                    st["(a) a bound of T is attained at a corner of the box"] += not all(
                        0 < x[j] < u[j] for j in T
                    )
                st["(a) instances"] += 1
                st["(a) an integral vertex exists"] += fracs != V
        B0 = bad(A)
        if B0:  # (b)
            R, T = random.choice(B0)
            B = sub(A, R, T)
            k = len(T)
            D = abs(det(B))
            i = next(i for i in range(k) if any(q.denominator != 1 for q in solve(B, unit(i, k))))
            xi = 14 if k == 2 else 30
            xh = [xi if j in T else 0 for j in range(n)]
            u = [2 * v for v in xh]
            up, lo = [], []
            for l in range(m):
                w = (1 if R.index(l) == i else D) if l in R else 10**6
                up.append(dot(A[l], xh) + w)
                lo.append(dot(A[l], xh) - w)
            A2s = A + [[-v for v in r] for r in A]
            bb = up + [-v for v in lo]
            X = [x for x in pts(A2s, bb, u, cap=10**6)]
            st["(b) instances"] += 1
            st["(b) no integral solution"] += not X
            st["(b) a feasible point is basic (level 1 for all)"] += any(
                is_basic(x, A2s, bb, u, [0] * n, all1=True) for x in X
            )
elif part == "examples":
    A2 = [[1, 0, 1], [0, 1, 2]]
    X = pts([], [], (4, 4, 4), A2, (3, 3))
    c = (1, 1, 0)
    s = (0, 0, 0)
    print(
        "Ex 5.2: minors",
        [det([[r[j] for j in T] for r in A2]) for T in combinations(range(3), 2)],
        "points",
        [(x, dot(c, x)) for x in X],
        "basic",
        [is_basic(x, [], [], (4, 4, 4), s, A2) for x in X],
    )
    V = {
        tuple(map(str, x))
        for x in [(F(3), F(3), F(0)), (F(3, 2), F(0), F(3, 2))]
        if all(dot(r, x) == 3 for r in A2)
    }
    print("   ends of the segment on the line, x3 = 0 and x2 = 0:", sorted(V))
    for lab, cc in (("c3<c1+2c2", (1, 1, 2)), ("c3>c1+2c2", (1, 1, 4))):  # Figure 4
        tiles = {}
        for T in combinations(range(3), 2):
            k = ({0, 1, 2} - set(T)).pop()
            y = solve([[A2[i][j] for i in range(2)] for j in T], [cc[j] for j in T])
            red = cc[k] - sum(y[i] * A2[i][k] for i in range(2))
            sh = [A2[i][k] if red < 0 else 0 for i in range(2)]
            tiles[tuple(j + 1 for j in T)] = (sh, abs(det([[A2[i][j] for j in T] for i in range(2)])))
        print("Fig 4", lab, "tile: (corner, area)", tiles, "sum of areas", sum(v[1] for v in tiles.values()))
    for rhs, sh in (((1, 1), (0, 0)), ((1, 2), (0, 1))):
        print(
            "   circled",
            rhs,
            "in the grey tile with coordinates",
            [str(v) for v in solve([[1, 1], [0, 2]], [rhs[0] - sh[0], rhs[1] - sh[1]])],
        )
    A2 = [[1, 1, 0, 0], [0, 0, 1, 1], [1, 0, 1, 0], [0, 1, 0, 1]]
    X = pts([], [], (2,) * 4, A2, (2,) * 4)
    s = c = (-1,) * 4
    print("Ex 6.3:", sorted((Phi(x, s, c), x) for x in X))
    A = [[1, 0, 0], [1, 1, 0], [-1, 0, 0], [-1, -1, 0]]
    b = (2 + 3, 2 + 3, -2, -2)
    X = pts(A, b, (4, 4, 4), [[1, 1, 1]], (4,))
    s, c = (-2,) * 3, (-1,) * 3
    val = sorted((Phi(x, s, c), x) for x in X)

    def classical(x):
        I = [x[0] - 2, x[0] + x[1] - 2, 0]
        return all(
            any(I[t] in (0, 3) for t in range(a, b))
            for a, b in combinations([t for t in range(3) if 0 < x[t] < 4], 2)
        )

    print(
        "Ex 6.5:",
        val,
        "best classical",
        min(v for v, x in val if classical(x)),
        "unique optimum classical",
        classical(val[0][1]),
    )
    print("Intro: x in 0..5, s=-3, c=1:", [(x, 0 if x == 0 else x - 3) for x in range(6)])
    # Section 5, after Proposition 5.3: x1+2x2=b2 with c=(100,0), for prescribed charges and without charges
    for s in ([-10, -10], [0, 0]):
        none, count = [], 0
        for u in product(range(9), repeat=2):
            for q in range(25):
                X = pts([], [], u, [[1, 2]], [q])
                if X:
                    count += 1
                    if not any(is_basic(x, [], [], u, s, [[1, 2]]) for x in optima(X, s, [100, 0])):
                        none.append((u, q))
        print("Sec 5, x1+2x2=b2: charges", s, "instances", count, "without a basic optimal solution", len(none),
              "u=(2,2), b2=3 among them", ((2, 2), 3) in none)
elif part == "structure":
    while on():
        S, K = random.randint(2, 3), 2
        E = [(i, k) for i in range(S) for k in range(K)]
        u = [random.randint(0, 3) for _ in E]
        x0 = [random.randint(0, v) for v in u]
        A2 = [[int(e[0] == i) for e in E] for i in range(S)] + [[int(e[1] == k) for e in E] for k in range(K)]
        b2 = [dot(r, x0) for r in A2]
        s = rs(len(E))
        c = [random.randint(-4, 4) for _ in E]
        X = pts([], [], u, A2, b2)

        def forest(Q):
            p = {}

            def f(v):
                while p.get(v, v) != v:
                    v = p[v]
                return v

            for i, k in Q:
                a, b = f(("s", i)), f(("t", k))
                if a == b:
                    return False
                p[a] = b
            return True

        rest = lambda x, j, lev1=True: x[j] in (0, u[j]) or (lev1 and x[j] == 1 and s[j] < 0)
        O = optima(X, s, c)
        st["Prop 6.2: instances"] += 1
        st["Prop 6.2: violations"] += not any(
            forest([E[j] for j in range(len(E)) if not rest(x, j)]) for x in O
        )
        st["Prop 6.2: classical statement (without level 1) violated"] += not any(
            forest([E[j] for j in range(len(E)) if not rest(x, j, False)]) for x in O
        )
        T = random.randint(2, 5)
        C = [random.randint(1, 4) for _ in range(T)]
        H = [random.randint(0, 4) for _ in range(T)]
        dl = [random.randint(0, 3) for _ in range(T)]
        X = []
        for x in product(*[range(v + 1) for v in C]):
            I = 0
            Is = []
            for t in range(T):
                I += x[t] - dl[t]
                Is.append(I)
            if Is[-1] == 0 and all(0 <= Is[t] <= H[t] for t in range(T - 1)):
                X.append((x, Is))
        if X:
            s = rs(T)
            c = [random.randint(-4, 4) for _ in range(T)]
            v = [Phi(x, s, c) for x, _ in X]
            O = [p for p, w in zip(X, v) if w == min(v)]

            def ok(x, Is, lev1=True):
                Q = [t for t in range(T) if not (x[t] in (0, C[t]) or (lev1 and x[t] == 1 and s[t] < 0))]
                return all(any(Is[t] in (0, H[t]) for t in range(a, b)) for a, b in combinations(Q, 2))

            st["Prop 6.4: instances"] += 1
            st["Prop 6.4: violations"] += not any(ok(*p) for p in O)
            st["Prop 6.4: classical statement (without level 1) violated"] += not any(
                ok(*p, False) for p in O
            )
elif (
    part == "lp"
):  # Proposition 7.1: the 2^k programs, each solved over its integral points (the matrix [A A] with bounds is TU, checked), and Remark 7.2
    while on():
        n = random.randint(1, 3)
        m = random.randint(1, 3)
        A = mat(m, n, 1)
        if not is_TU(A):
            continue
        u = [random.randint(1, 3) for _ in range(n)]
        x0 = [random.randint(0, v) for v in u]
        b = [dot(r, x0) + random.choice([0, 0, 1]) for r in A]
        s = [random.randint(-6, 6) for _ in range(n)]
        c = [random.randint(-5, 5) for _ in range(n)]
        best = min(Phi(x, s, c) for x in pts(A, b, u))
        pos = [j for j in range(n) if s[j] > 0]
        vals = []
        st["[A A] not TU"] += not is_TU([r + r for r in A])
        for U in (set(q) for k in range(len(pos) + 1) for q in combinations(pos, k)):
            ran = []  # pairs (level, cost) of activity j in the program for U, all integral (y_j,z_j)
            for j in range(n):
                ran.append(
                    [(x, s[j] + c[j] * x) for x in range(1, u[j] + 1)]
                    if j in U
                    else (
                        [(0, 0)]
                        if s[j] > 0
                        else [(y + z, (s[j] + c[j]) * y + c[j] * z) for y in (0, 1) for z in range(u[j])]
                    )
                )
            v = [
                sum(p[1] for p in w)
                for w in product(*ran)
                if all(dot(r, [p[0] for p in w]) <= q for r, q in zip(A, b))
            ]
            if v:
                vals.append(min(v))
        st["instances"] += 1
        st["programs"] += 2 ** len(pos)
        st["best value differs from the optimum"] += min(vals) != best
        j = random.randrange(n)
        d = [s[j] + c[j]] + [c[j]] * (u[j] - 1)
        st["Rem 7.2: convex/concave wrong"] += (s[j] <= 0 and d != sorted(d)) or (
            s[j] >= 0 and d != sorted(d, reverse=True)
        )
print(part)
for k in sorted(st):
    print(f"  {k}: {st[k]}")
