"""Checks of Sections 2 and 3 on small random instances; every optimum is found by enumeration.

Usage: check_sections_2_3.py PART ROUNDS SEED. The output is determined by these arguments."""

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


def basic_def(x, A, b, u, s, all1=False, lo=None):
    """Definition 1.1: only solution of the equations (Ax)_i=b_i, x_j=0, x_j=u_j, x_j=1 (s_j<0) that hold at x. lo: Remark 2.3, level l_j instead of 1."""
    n = len(x)
    eq = [r for r, bi in zip(A, b) if dot(r, x) == bi]
    for j in range(n):
        l = 1 if lo is None else lo[j]
        if x[j] == 0 or x[j] == u[j] or (x[j] == l and (all1 or s[j] < 0 or l >= 2)):
            eq.append(unit(j, n))
    return (rank(eq) if eq else 0) == n


def pk_vertices(K, A, b, u, s, S=None):
    """all vertices of P_K (or of the face F, if S is given), from its inequality description"""
    n = len(u)
    fixed = [j for j in range(n) if (s[j] < 0 and j not in K) or (S is not None and j not in S)]
    free = [j for j in range(n) if j not in fixed]
    cons = (
        [([r[j] for j in free], bi) for r, bi in zip(A, b)]
        + [(unit(i, len(free)), u[j]) for i, j in enumerate(free)]
        + [([-v for v in unit(i, len(free))], -1 if j in K else 0) for i, j in enumerate(free)]
    )
    if not free:
        return {tuple([F(0)] * n)} if all(bi >= 0 for bi in b) else set()
    V = set()
    for pick in combinations(cons, len(free)):
        z = solve([r for r, _ in pick], [q for _, q in pick])
        if z is not None and all(dot(r, z) <= q for r, q in cons):
            x = [F(0)] * n
            for i, j in enumerate(free):
                x[j] = z[i]
            V.add(tuple(x))
    return V


def ext_phi(x, s, c):
    return sum(s[j] + c[j] * x[j] for j in range(len(x)) if x[j] > 0)


def data(nmax=3, h=2, umax=4):
    n = random.randint(1, nmax)
    m = random.randint(1, 3)
    A = [[random.randint(-h, h) for _ in range(n)] for _ in range(m)]
    u = [random.randint(0, umax) for _ in range(n)]
    x0 = [random.randint(0, v) for v in u]
    return n, m, A, [dot(r, x0) + random.choice([0, 0, 1, 2]) for r in A], u


rs = lambda n: [
    random.choice([0, random.randint(-9, 9), F(random.randint(-40, 40), 7), -60]) for _ in range(n)
]
if part == "lemma21":
    while on():
        n, m, A, b, u = data()
        s = rs(n)
        c = [random.randint(-5, 5) for _ in range(n)]
        for x in feasible(A, b, u):
            K = {j for j in range(n) if s[j] < 0 and x[j] >= 1}
            V = pk_vertices(K, A, b, u, s)
            st["(a) points"] += 1
            st["(a) mismatches"] += basic_def(x, A, b, u, s) != (tuple(map(F, x)) in V)
        V = list(V)
        for _ in range(6):  # (b) concavity along random chords of P_K, P_K described by its vertices
            wt = lambda: (lambda q: [F(v, sum(q)) for v in q])(
                [random.randint(0, 3) if random.random() < 0.7 else 0 for _ in V[:-1]]
                + [random.randint(1, 3)]
            )
            p, q = ([sum(w * v[j] for w, v in zip(W, V)) for j in range(n)] for W in (wt(), wt()))
            th = F(random.randint(1, 9), 10)
            mid = [th * a + (1 - th) * d for a, d in zip(p, q)]
            st["(b) chords"] += 1
            st["(b) concavity violated"] += ext_phi(mid, s, c) < th * ext_phi(p, s, c) + (1 - th) * ext_phi(
                q, s, c
            )
        # control for (b): on the whole polytope Pi, without fixing the activities with negative charges
        W0 = list(pk_vertices(set(), A, b, u, [0] * n))
        p, q = random.choice(W0), random.choice(W0)
        mid = [(a + d) / 2 for a, d in zip(p, q)]
        st["(b) control on Pi: violated"] += ext_phi(mid, s, c) < (ext_phi(p, s, c) + ext_phi(q, s, c)) / 2
elif part == "lemma32":
    while on():
        n = random.randint(1, 3)
        m = random.randint(1, 3)
        h = random.choice([1, 1, 2])
        A = [[random.randint(-h, h) for _ in range(n)] for _ in range(m)]
        bad = [(R, T) for R, T in square_submatrices(A) if abs(det(sub(A, R, T))) >= 2]
        if not bad:
            continue
        R, T = random.choice(bad)
        B = sub(A, R, T)
        k = len(T)
        lam = [F(random.randint(1, 12), random.choice([1, 2, 3, 5])) for _ in R]
        s = [random.choice([0, random.randint(-5, 5), F(random.randint(-20, 20), 7)]) for _ in range(n)]
        c = [F(random.randint(-30, 30), 4) for _ in range(n)]
        for a, j in enumerate(T):
            c[j] = -sum(lam[l] * B[l][a] for l in range(k))
        i = next(i for i in range(k) if any(q.denominator != 1 for q in solve(B, unit(i, k))))
        Bi = [solve(B, unit(l, k)) for l in range(k)]
        back = lambda y: [
            sum(Bi[l][a] * (int(l == i) - y[l]) for l in range(k)) for a in range(k)
        ]  # w = B^{-1}(e_i - y)

        def W0(cap):  # all w in W_0 with lambda.y(w) <= cap, as pairs (w, lambda.y)
            out = []

            def rec(l, y, val):
                if l == k:
                    w = back(y)
                    if all(q.denominator == 1 for q in w):
                        out.append(([int(q) for q in w], val))
                    return
                v = 0
                while val + lam[l] * v <= cap:
                    rec(l + 1, y + [v], val + lam[l] * v)
                    v += 1

            rec(0, [], F(0))
            return out

        start = W0(lam[i])
        st["w=0 in W_0 with lambda.y = lambda_i"] += ([0] * k, lam[i]) in [(w, v) for w, v in start]
        g = min(v for _, v in start)
        cap = g + sum(map(abs, s))
        if cap / min(lam) > 60:
            continue
        W = W0(cap)
        M = [w for w, v in W if v == g]
        for shift in (2, 0):
            t = [shift - min(w[a] for w, _ in (W if shift else [(w, 0) for w in M])) for a in range(k)]
            pts = [[w[a] + t[a] for a in range(k)] for w in M]
            u = [0] * n
            b = [0] * m
            for a, j in enumerate(T):
                u[j] = max(p[a] for p in pts) + 1
            for l in range(m):
                b[l] = (
                    (int(R.index(l) == i) + sum(A[l][j] * t[a] for a, j in enumerate(T)))
                    if l in R
                    else max(sum(A[l][j] * p[a] for a, j in enumerate(T)) for p in pts) + 1
                )
            if math.prod(v + 1 for v in u) > 20000:
                st["skipped (box too large)"] += 1
                break
            O = sorted(optima(feasible(A, b, u), s, c))
            pred = sorted(tuple(p[T.index(j)] if j in T else 0 for j in range(n)) for p in pts)
            if shift:
                st[f"instances with |T|={k}"] += 1
                st["optimal set is not {x(w): w in M}"] += O != pred
                st["some optimal solution basic, level 1 for all"] += any(
                    basic_def(x, A, b, u, s, all1=True) for x in O
                )
            else:
                st["control, t chosen from M with w+t>=0: conclusion fails"] += any(
                    basic_def(x, A, b, u, s, all1=True) for x in O
                )
elif part == "theorems":
    while on():
        n, m, A, b, u = data(3, random.choice([1, 1, 2]), 5)
        s = rs(n)
        c = [random.choice([0, random.randint(-6, 6), F(random.randint(-50, 50), 11)]) for _ in range(n)]
        X = feasible(A, b, u)
        O = optima(X, s, c)
        ok = any(basic_def(x, A, b, u, s) for x in O)
        st["Thm 1.2 (i)=>(ii): TU instances"] += (tu := is_TU(A))
        st["Thm 1.2 (i)=>(ii): violations"] += tu and not ok
        xs = O[0]
        S = {j for j in range(n) if xs[j]}
        K = {j for j in S if s[j] < 0}
        one = [int(j in K) for j in range(n)]
        b1 = [q - dot(r, one) for q, r in zip(b, A)]
        u1 = [u[j] - 1 if j in K else (u[j] if j in S else 0) for j in range(n)]
        st["F = 1_K + Pi(b-A1_K,u'): instances"] += 1
        F0 = {
            x
            for x in X
            if all((x[j] >= 1) if j in K else (j in S or x[j] == 0) for j in range(n))
            and all(x[j] == 0 for j in range(n) if s[j] < 0 and j not in K)
        }
        st["F = 1_K + Pi(b-A1_K,u'): mismatches"] += F0 != {
            tuple(p + q for p, q in zip(z, one)) for z in feasible(A, b1, u1)
        }
        Z = feasible(A, b1, u1)
        v = [dot(c, z) for z in Z]
        Vz = [z for z, w in zip(Z, v) if w == min(v) and basic_def(z, A, b1, u1, [0] * n)]
        if (
            Vz
        ):  # hypothesis of Theorem 2.2 for these data: then the translated vertex must be optimal and basic
            st["Thm 2.2: instances whose shifted program has an optimal vertex"] += 1
            w = tuple(p + q for p, q in zip(Vz[0], one))
            st["Thm 2.2: translated vertex not optimal or not basic"] += w not in O or not basic_def(
                w, A, b, u, s
            )
        elif not ok:
            st["Thm 2.2: no basic optimum, and the shifted program has no optimal vertex"] += 1
        D = Delta(A)
        sm = []
        for (
            x
        ) in (
            O
        ):  # Proposition 3.4: rows of the equations of Definition 1.1 whose sides differ by at most Delta-1
            eq = [r for r, bi in zip(A, b) if bi - dot(r, x) <= D - 1]
            for j in range(n):
                if x[j] <= D - 1 or u[j] - x[j] <= D - 1 or (s[j] < 0 and abs(x[j] - 1) <= D - 1):
                    eq.append(unit(j, n))
            sm.append((rank(eq) if eq else 0) == n and sum(D < x[j] < u[j] - D + 1 for j in range(n)) <= m)
        st["Prop 3.4: instances"] += 1
        st["Prop 3.4: violations (both claims at one optimal solution)"] += not any(sm)
elif part == "remark":
    while on():  # Remark 2.3: levels {0} u {l_j,...,u_j}
        n, m, A, _, u = data(3, random.choice([1, 1, 2]), 6)
        lo = [random.randint(1, 3) for _ in range(n)]
        u = [0 if u[j] < lo[j] else u[j] for j in range(n)]
        dom = [[0] + list(range(lo[j], u[j] + 1)) if u[j] else [0] for j in range(n)]
        x0 = [random.choice(d) for d in dom]
        b = [dot(r, x0) + random.choice([0, 0, 1, 2]) for r in A]
        s = rs(n)
        c = [random.randint(-6, 6) for _ in range(n)]
        X = [x for x in product(*dom) if all(dot(r, x) <= q for r, q in zip(A, b))]
        O = optima(X, s, c)
        if is_TU(A):
            st["TU: instances"] += 1
            st["TU: violations with levels 0, l_j, u_j"] += not any(
                basic_def(x, A, b, u, s, lo=lo) for x in O
            )
            st["TU: l_j needed also for s_j>=0 (control: level 1 rule of Def 1.1 instead)"] += not any(
                basic_def(x, A, b, u, s) for x in O
            )
        xs = O[0]
        S = {j for j in range(n) if xs[j]}
        K = {j for j in S if s[j] < 0 or lo[j] >= 2}
        tr = [lo[j] if j in K else 0 for j in range(n)]
        b1 = [q - dot(r, tr) for q, r in zip(b, A)]
        u1 = [u[j] - lo[j] if j in K else (u[j] if j in S else 0) for j in range(n)]
        Z = feasible(A, b1, u1)
        v = [dot(c, z) for z in Z]
        Vz = [z for z, w in zip(Z, v) if w == min(v) and basic_def(z, A, b1, u1, [0] * n)]
        if Vz:
            w = tuple(p + q for p, q in zip(Vz[0], tr))
            st["transfer: instances"] += 1
            st["transfer: translated vertex not optimal or not basic"] += w not in O or not basic_def(
                w, A, b, u, s, lo=lo
            )
elif part == "necessity":
    while (
        on()
    ):  # Remark 2.3, (iii) => (i) with lower bounds l_j: Lemma 3.2 with w+t >= max l_j + 1 on W; feasible levels {0} u {l_j,...,u_j}
        n = random.randint(1, 3)
        m = random.randint(1, 3)
        A = [
            [random.randint(-1, 1) if random.random() < 0.8 else random.randint(-2, 2) for _ in range(n)]
            for _ in range(m)
        ]
        bad = [(R, T) for R, T in square_submatrices(A) if abs(det(sub(A, R, T))) >= 2]
        if not bad:
            continue
        R, T = random.choice(bad)
        B = sub(A, R, T)
        k = len(T)
        lo = [random.randint(1, 3) for _ in range(n)]
        s = [random.randint(-3, 3) for _ in range(n)]
        c = [0] * n
        for a, j in enumerate(T):
            c[j] = -sum(B[l][a] for l in range(k))
        i = next(i for i in range(k) if any(q.denominator != 1 for q in solve(B, unit(i, k))))
        cap0 = 1 + sum(map(abs, s))
        W = []
        for y in product(range(cap0 + 1), repeat=k):
            w = solve(B, [int(l == i) - y[l] for l in range(k)]) if sum(y) <= cap0 else [F(1, 2)]
            if all(q.denominator == 1 for q in w):
                W.append((sum(y), [int(q) for q in w]))
        g = min(W)[0]
        Wc = [w for v, w in W if v <= g + sum(map(abs, s))]
        M = [w for v, w in W if v == g]
        top = max(lo) + 1
        t = [top - min(w[a] for w in Wc) for a in range(k)]
        pts = [[w[a] + t[a] for a in range(k)] for w in M]
        u = [0] * n
        for a, j in enumerate(T):
            u[j] = max(p[a] for p in pts) + 1
        b = [
            (
                (int(R.index(l) == i) + sum(A[l][j] * t[a] for a, j in enumerate(T)))
                if l in R
                else max(sum(A[l][j] * p[a] for a, j in enumerate(T)) for p in pts) + 1
            )
            for l in range(m)
        ]
        if math.prod(v + 1 for v in u) > 20000:
            continue
        X = [
            x
            for x in product(*[[0] + list(range(lo[j], u[j] + 1)) if u[j] else [0] for j in range(n)])
            if all(dot(r, x) <= q for r, q in zip(A, b))
        ]
        O = optima(X, s, c)
        st["instances"] += 1
        st["some optimal solution basic with levels 0, l_j, u_j"] += any(
            basic_def(x, A, b, u, s, all1=True, lo=lo) for x in O
        )
elif part == "examples":
    E = [[1, 1], [1, -1]]
    X = feasible(E, [5, 0], [4, 4])
    O = optima(X, [0, 0], [-2, 0])
    print(
        "Ex 3.1: det",
        det(E),
        "points",
        len(X),
        "optima",
        O,
        "value",
        Phi(O[0], [0, 0], [-2, 0]),
        "corner",
        [str(q) for q in solve(E, [5, 0])],
        "tight rows",
        [[dot(r, x) == q for r, q in zip(E, [5, 0])] for x in O],
        "basic",
        [basic_def(x, E, [5, 0], [4, 4], [0, 0], all1=True) for x in O],
    )
    print(
        "   vertices of Pi", sorted(tuple(map(str, v)) for v in pk_vertices(set(), E, [5, 0], [4, 4], [0, 0]))
    )
    C = [[1, 1, 0], [0, 1, 1], [1, 0, 1]]
    X = feasible(C, [6, 7, 6], [5] * 3)
    v = sorted({Phi(x, [0] * 3, [-3, -2, -2]) for x in X})
    print(
        "Ex 3.3: det",
        det(C),
        "optima",
        optima(X, [0] * 3, [-3, -2, -2]),
        "two best values",
        v[:2],
        "corner",
        [str(q) for q in solve(C, [6, 7, 6])],
        "-lambda A",
        [str(-sum(l * r[j] for l, r in zip((F(3, 2), F(1, 2), F(3, 2)), C))) for j in range(3)],
        "slacks at (3,3,3)",
        [q - dot(r, (3, 3, 3)) for r, q in zip(C, [6, 7, 6])],
    )
    bad = sum(
        optima(X, s, [-3, -2, -2]) != [(3, 3, 3)]
        for s in product([F(k, 100) for k in (-99, -66, -33, 0, 33, 66, 99)], repeat=3)
        if sum(map(abs, s)) < 1
    )
    print("   charges with |s1|+|s2|+|s3|<1 that change the optimum:", bad)
    for D in range(1, 9):
        O = optima([(x,) for x in range(2 * D + 3) if D * x <= D * D + 2 * D - 1], [0], [-1])
        x = O[0][0]
        assert x == D + 1 and D * D + 2 * D - 1 - D * x == D - 1 and min(x, abs(x - 1), 2 * D + 2 - x) >= D
    print("Prop 3.4, last paragraph: checked for Delta = 1..8")
    print(
        "A=(2), c>=0, every s:",
        all(
            any(basic_def(x, [[2]], [b], [u], [s]) for x in optima(feasible([[2]], [b], [u]), [s], [c]))
            for b in range(12)
            for u in range(8)
            for c in range(4)
            for s in range(-9, 10)
        ),
    )
print(part)
[print(f"  {k}: {v}") for k, v in sorted(st.items())]
