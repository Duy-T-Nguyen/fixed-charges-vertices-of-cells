"""Every number stated in the examples of the paper, recomputed exactly."""
import sys
from fractions import Fraction

from fc import Instance, det, dot, rank, kernel_lattice_basis, solve
from corner import corner_set, find_corner
from check_P3 import lot_sizing, stretches, at_most_one

fails = 0


def check(name, cond):
    global fails
    print(('ok    ' if cond else 'FAIL  ') + name)
    fails += not cond


def is_vertex_of_box_polyhedron(inst, x):
    """Vertex of {A1 x <= b1, A2 x = b2, 0 <= x <= u}."""
    tight = list(inst.A2) + [r for r, b in zip(inst.A1, inst.b1) if dot(r, x) == b]
    tight += [[int(i == j) for i in range(inst.n)] for j in range(inst.n) if x[j] in (0, inst.u[j])]
    return rank(tight, inst.n) == inst.n


# Introduction: one variable, s = -3, c = 1, u = 5
one = Instance([], [], [], [], [5], [-3], [1])
best, opt, pts = one.optima()
check('one variable: values phi(0), phi(1), phi(5) = 0, -2, 2',
      [one.value((v,)) for v in (0, 1, 5)] == [0, -2, 2])
check('one variable: unique minimiser x = 1, a vertex of [1,5] and not of [0,5]',
      opt == [(1,)] and one.is_cell_vertex((1,)) and not is_vertex_of_box_polyhedron(one, (1,)))

# Section 3: the two-by-two example and the figure
A = [[1, 1], [1, -1]]
check('two-by-two: no sigma-corner when sigma_1 = +1',
      find_corner(A, (1, 1)) is None and find_corner(A, (1, -1)) is None)
check('two-by-two: a sigma-corner when sigma_1 = -1',
      find_corner(A, (-1, 1)) is not None and find_corner(A, (-1, -1)) is not None)
beta, Mstar = corner_set(A, [1, 1])
check('figure: beta = e_1, vertex (1/2, 1/2), h = (2, 0), M* = {(0,0), (0,1)}',
      beta == [1, 0] and solve(A, beta) == [Fraction(1, 2)] * 2 and sorted(Mstar) == [(0, 0), (0, 1)])
check('figure: each point of M* has exactly one tight row',
      all(sum(dot(r, w) == b for r, b in zip(A, beta)) == 1 for w in Mstar))
box = [(a, b) for a in range(-8, 9) for b in range(-8, 9) if all(dot(r, (a, b)) <= bt for r, bt in zip(A, beta))]
check('figure: every integral point of K has w_1 <= 0', all(w[0] <= 0 for w in box))

# Section 3: the column condition of Remark motzkin is not necessary
A3 = [[0, -1, 2], [2, 2, -1]]
B3 = [[-1, 2], [2, -1]]
check('column condition: [[0,-1,2],[2,2,-1]] has no 1-corner; B = [[-1,2],[2,-1]] has det -3, no nonnegative column,'
      ' and B(-1,-1) = (-1,-1)',
      find_corner(A3, (1, 1, 1)) is None and det(B3) == -3
      and not any(all(row[k] >= 0 for row in B3) for k in range(2)) and [dot(r, (-1, -1)) for r in B3] == [-1, -1])

# Introduction: a nonintegral cell whose only integral point is a vertex
ce = Instance([[2]], [3], [], [], [5], [0], [1])
check('cell [1, 3/2] of 2x <= 3, u = 5: only integral point 1, a vertex of the cell',
      [x for x in ce.points() if x != (0,)] == [(1,)] and ce.is_cell_vertex((1,)))

# Section 3: the odd cycle
oc = Instance([[1, 1, 0], [0, 1, 1], [1, 0, 1]], [6, 7, 6], [], [], [5, 5, 5], [Fraction(-1, 10)] * 3, [-3, -2, -2])
best, opt, pts = oc.optima()
check('odd cycle: determinant 2', abs(det(oc.A1)) == 2)
check('odd cycle: 113 feasible points', len(pts) == 113)
check('odd cycle: unique optimum (3,3,3) with value -21.3', opt == [(3, 3, 3)] and best == Fraction(-213, 10))
check('odd cycle: next best (2,3,4), (2,4,3) and (4,2,2) with value -20.3',
      sorted(x for v, x in pts[1:4]) == [(2, 3, 4), (2, 4, 3), (4, 2, 2)]
      and pts[1][0] == pts[3][0] == Fraction(-203, 10) and pts[4][0] > pts[3][0])
xh = (3, 3, 3)
cell = lambda x: all(dot(r, x) <= b for r, b in zip(oc.A1, oc.b1)) and all(1 <= v <= 5 for v in x)
plus = tuple(a + Fraction(z, 2) for a, z in zip(xh, (1, -1, -1)))
minus = tuple(a - Fraction(z, 2) for a, z in zip(xh, (1, -1, -1)))
check('odd cycle: (3,3,3) -+ (1,-1,-1)/2 lie in the cell; not a vertex',
      cell(plus) and cell(minus) and not oc.is_cell_vertex(xh))

# Section 5: transportation
tr = Instance([], [], [[1, 1, 0, 0], [0, 0, 1, 1], [1, 0, 1, 0], [0, 1, 0, 1]], [2, 2, 2, 2], [2] * 4, [-1] * 4, [-1] * 4)
best, opt, pts = tr.optima()
check('transportation: feasible points (1,1,1,1) at -8 and (2,0,0,2), (0,2,2,0) at -6',
      sorted(pts) == sorted([(-8, (1, 1, 1, 1)), (-6, (2, 0, 0, 2)), (-6, (0, 2, 2, 0))]))
check('transportation: the two other points are vertices of Pi, (1,1,1,1) is not, and it is a cell vertex',
      is_vertex_of_box_polyhedron(tr, (2, 0, 0, 2)) and is_vertex_of_box_polyhedron(tr, (0, 2, 2, 0))
      and not is_vertex_of_box_polyhedron(tr, (1, 1, 1, 1)) and tr.is_cell_vertex((1, 1, 1, 1)))

# Section 5: fractional periods
d, C, H = [0, 0, 2], [3, 3, 3], [2, 2, 2]
ls = lot_sizing(3, C, H, d, [-1, -1, 1], [-1, -1, 1])
best, opt, pts = ls.optima()
check('fractional periods: unique optimum (1,1,0) at -4; next (2,0,0), (0,2,0) at -3',
      opt == [(1, 1, 0)] and best == -4 and sorted(x for v, x in pts[1:3]) == [(0, 2, 0), (2, 0, 0)]
      and pts[1][0] == pts[2][0] == -3 and pts[3][0] > -3)
check('fractional periods: stretches {1,2}, {3}; classical property fails, new one holds',
      stretches((1, 1, 0), d, H) == [[0, 1], [2]] and not at_most_one((1, 1, 0), d, C, H, 0)
      and at_most_one((1, 1, 0), d, C, H, 1))

# Section 5: the state space of the O(T^4) algorithm
d, C, H = [0, 0, 0, 4], [5] * 4, [4] * 4
apr = lot_sizing(4, C, H, d, [-1] * 4, [-1] * 4)
best, opt, pts = apr.optima()
check('APR example: unique optimum (1,1,1,1) at -8', opt == [(1, 1, 1, 1)] and best == -8)
cls = [(v, x) for v, x in pts if at_most_one(x, d, C, H, 0)]
check('APR example: plans with at most one period strictly between 0 and C per subplan have value -5',
      cls and all(v == -5 for v, x in cls))

# Section 2: equation examples
N22 = kernel_lattice_basis([[2, 2]], 2)
N12 = kernel_lattice_basis([[1, 2]], 2)
check('[2 2]: lattice basis +-(1,-1), minors in {0,1,-1}', sorted(abs(r[0]) for r in N22) == [1, 1])
check('[1 2]: lattice basis +-(2,-1), a minor equal to +-2', sorted(abs(r[0]) for r in N12) == [1, 2])

print('FAILURES:', fails)
sys.exit(1 if fails else 0)
