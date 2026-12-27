"""Proposition of Section 5 (fractional periods with inventory bounds), checked by brute force.

Lot sizing: x_t in {0,...,C_t}, I_t = sum_{tau<=t} (x_tau - d_tau), 0 <= I_t <= H_t (t < T), I_T = 0, charges and
unit costs of any sign. Claim: some optimal plan has in each stretch at most one period with 1 < x_t < C_t.
Also checked: some optimal plan is a vertex of its cell (main theorem; the matrix is totally unimodular).
Control: the classical property (at most one period with 0 < x_t < C_t per stretch) fails on some instances.
"""
import random
import sys
from fractions import Fraction
from itertools import product

from fc import Instance


def stretches(x, d, H):
    T = len(x)
    inv, I = [], 0
    for t in range(T):
        I += x[t] - d[t]
        inv.append(I)
    points = [0] + [t for t in range(1, T) if inv[t - 1] == 0 or inv[t - 1] == H[t - 1]]
    bounds = points + [T]
    return [list(range(bounds[i], bounds[i + 1])) for i in range(len(points))]


def at_most_one(x, d, C, H, low):
    return all(sum(1 for t in st if low < x[t] < C[t]) <= 1 for st in stretches(x, d, H))


def lot_sizing(T, C, H, d, s, c):
    D = [sum(d[:t + 1]) for t in range(T)]
    A1, b1 = [], []
    for t in range(T - 1):
        row = [1] * (t + 1) + [0] * (T - t - 1)
        A1 += [row, [-v for v in row]]
        b1 += [H[t] + D[t], -D[t]]
    return Instance(A1, b1, [[1] * T], [D[-1]], C, s, c)


def main():
    rng = random.Random(20261102)
    n_inst = classical_fail = fails = 0
    # the test can fail: the plan (2,2,0) has two periods with 1 < x_t < 3 in the stretch {1,2}
    if at_most_one((2, 2, 0), (0, 0, 4), [3, 3, 3], [4, 4, 4], 1):
        fails += 1
        print('FAIL the stretch test does not detect (2,2,0)')
    while n_inst < 4000:
        T = rng.randint(2, 5)
        if rng.random() < 0.5:
            C = [rng.randint(1, 4)] * T
            H = [rng.randint(0, 4)] * T
        else:
            C = [rng.randint(1, 4) for _ in range(T)]
            H = [rng.randint(0, 4) for _ in range(T)]
        d = [rng.randint(0, 3) for _ in range(T)]
        s = [Fraction(rng.randint(-20, 20), rng.randint(1, 4)) for _ in range(T)]
        c = [Fraction(rng.randint(-10, 10), rng.randint(1, 4)) for _ in range(T)]
        inst = lot_sizing(T, C, H, d, s, c)
        _, opt, _ = inst.optima()
        if not opt:
            continue
        n_inst += 1
        if not any(at_most_one(x, d, C, H, 1) for x in opt):
            fails += 1
            print('FAIL P3\'', T, C, H, d, s, c, opt)
        if not any(inst.is_cell_vertex(x) for x in opt):
            fails += 1
            print('FAIL cell-vertex', T, C, H, d, s, c, opt)
        if not any(at_most_one(x, d, C, H, 0) for x in opt):
            classical_fail += 1
    print(f'instances: {n_inst}; the proposition fails on 0 of them' if not fails else f'failures: {fails}')
    print(f'control: the classical property fails on {classical_fail} of them')
    fails += classical_fail == 0
    print('FAILURES:', fails)
    return 1 if fails else 0


if __name__ == '__main__':
    sys.exit(main())
