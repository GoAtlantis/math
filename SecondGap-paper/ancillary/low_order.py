"""Cross-check the three pointwise divergences in the paper (Section 3 and Appendix B).

The ordinary proof is given in the note. This optional file supplies their
tensor expressions to the primary algebra routines, without using the JSON
table. It computes no eigenvalues and assumes no relation on the cubic trace.
"""
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit('Run without -O.')
sys.path.insert(0, str(Path(__file__).resolve().parent))
import verify as v

t, u, c = v.t, v.u, v.c
new = v.fresh


def chain(k, a, b):
    if k == 0:
        return (v.metric(a, b),)
    path = [a]+[new() for _ in range(k-1)]+[b]
    return tuple(zip(path, path[1:]))


def tr(k):
    i = new()
    return chain(k, i, i)


def phi(k, out):
    i, j = new(), new()
    return ((out, i, j),)+chain(k, i, j)


def form(r, s, out):
    i = new()
    return chain(r, out, i)+phi(s, i)


def Y(out):
    yield 12, phi(3, out)
    yield 3, form(1, 2, out)
    yield -21, tr(3)+phi(2, out)


def YR(out):
    yield Q(12, 5), phi(3, out)
    yield Q(9, 5), form(1, 2, out)
    yield Q(-9, 2), tr(3)+phi(2, out)


def X(out):
    yield 26, form(1, 4, out)
    yield 11, form(2, 3, out)
    yield -11, form(3, 2, out)
    yield 20, phi(5, out)


def R(x):
    for i in range(3):
        p = new()
        yield 1, ((x[i], p), x[:i]+(p,)+x[i+1:])
    yield Q(-3, 2), (x,)+tr(3)


def K(x):
    i, j = x
    yield 1, chain(2, i, j)
    yield -1, (x,)+tr(3)
    yield -(1+t)*u, (v.metric(i, j),)


def Z(x):
    i, j = x
    p = new()
    yield from v.times(K((i, p)), 1, (p, j))


def V(x):
    yield 1, (x,)
    for s in combinations(x, 2):
        yield from v.times(K(s), Q(-1, 2), tuple(e for e in x if e not in s))


def h(x):
    yield 3, phi(2, x[0])


def norm(rank, gen, mult=1):
    slots = tuple(new() for _ in range(rank))
    for p, f in gen(slots):
        yield from v.times(gen(slots), p*mult, *f)


def weight(powers):
    # sum x_i^l x_j^m x_k^n T_{ijk}^2 in a diagonal frame
    I = tuple(new() for _ in range(3))
    J = tuple(new() for _ in range(3))
    return (I, J)+sum((chain(k, i, j) for i, j, k in zip(I, J, powers)), ())


def T4():
    # (7/6) p^2 (p^2 + 3 sum x_i^2)
    from itertools import product
    for w in product(range(3), repeat=4):
        yield Q(7, 6), weight([w.count(j) for j in range(3)])
    for w in product(range(3), repeat=3):
        yield Q(7, 2), weight([w.count(j)+(j == w[-1]) for j in range(3)])


def first():
    d = 1-2*t
    yield d*(t-6*u), ()
    yield 6*d, tr(4)
    yield -6*d, tr(3)+tr(3)
    yield from norm(4, V)
    yield from norm(3, R, 4)
    yield from norm(2, Z, -6)
    yield from norm(1, h, -7)


def second():
    yield from norm(3, R)
    yield Q(-9, 5)*c, ()
    yield Q(3, 5)*(3-4*t), tr(4)
    yield Q(-3, 5)*(3-4*t+Q(1, 4)*t), tr(3)+tr(3)
    yield from norm(1, h, Q(-3, 2))


def third():
    yield 26-20*t, tr(6)
    yield -15, tr(3)+tr(5)
    yield -11, tr(4)+tr(4)
    yield -15*c, tr(4)
    yield -11*c, tr(3)+tr(3)
    yield from norm(1, h, Q(-11, 9))
    yield from T4()


def check(field, formula):
    m = new()
    def residual():
        yield from formula()
        yield from v.times(v.derive(field(m), m), -1)
    a = v.expand(residual())
    final = v.reduce_sum(a)
    if final:
        raise ArithmeticError((field.__name__, final))
    print('PASS', field.__name__, '| contraction types before substitution:', len(a))


if __name__ == '__main__':
    for pair in [(Y, first), (YR, second), (X, third)]:
        check(*pair)

