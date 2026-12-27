"""Exact verification of the second-gap divergence identity. Standard library only.

Run with Python 3.10+ and no -O. The JSON input is read next to this
script. No numerical solver, floating point test or precomputed moment table
is used. Indices in a tensor slot are covariant in an orthonormal frame.
"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from functools import cache
from itertools import combinations, count, permutations, product
from math import comb
from pathlib import Path
import json

if not __debug__:
    raise SystemExit("Please run without -O so all checks are enabled.")


# Sparse Laurent polynomials in t and u. Only u can have negative exponents.
class Poly(dict):
    def __add__(self, other):
        if not isinstance(other, Poly):
            other = const(other)
        out = self.copy()
        for k, v in other.items():
            a = out.get(k, 0) + v
            if a:
                out[k] = a
            else:
                out.pop(k, None)
        return Poly(out)

    __radd__ = __add__

    def __mul__(self, other):
        if not isinstance(other, Poly):
            return Poly({k: x*other for k, x in self.items()}) if other else Poly()
        d = defaultdict(int)
        for (i, j), x in self.items():
            for (a, b), y in other.items():
                d[i+a, j+b] += x*y
        return Poly({k: x for k, x in d.items() if x})

    __rmul__ = __mul__

    def __neg__(self):
        return self * (-1)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)


def const(x):
    return Poly({(0, 0): x}) if x else Poly()


def poly(entries):
    assert all(len(z) == 3 and all(type(x) is int for x in z) for z in entries)
    assert all(a >= 0 and b >= 0 for a, b, x in entries)
    out = Poly({(a, b): x for a, b, x in entries if x})
    assert len(out) == len(entries)
    return out


t = Poly({(1, 0): 1})
u = Poly({(0, 1): 1})
c = (1-t)*u
half = F(1, 2)


# A term is (coefficient, tuple of tensor factors). A factor of length
# 2,3,4,5 means a,T,U,W respectively. ('d',i,j) is the metric.
# Each internal index occurs exactly twice in a complete contraction.
# Fresh dummy indices for local replacement are disjoint from the input.
fresh = count(-100, -1).__next__


def metric(i, j):
    return ('d', i, j)


def term(coef, *factors):
    return coef, factors


def times(expr, coef, *extra):
    for z, factors in expr:
        yield term(z*coef, *factors, *extra)


def curvature(v, b, m):
    """The commutator [nabla_m,nabla_b] on a symmetric tensor v."""
    for s, i in enumerate(v):
        r = v[:s] + v[s+1:]
        p = fresh()
        yield term(c, metric(i, m), r+(b,))
        yield term(-c, metric(i, b), r+(m,))
        yield term(1, (i, m), (b, p), r+(p,))
        yield term(-1, (i, b), (m, p), r+(p,))


def D(v, m):
    """nabla_m T_v - U_vm, obtained by symmetrizing the commutator."""
    for j in range(3):
        b, r = v[j], v[:j]+v[j+1:]
        yield from times(curvature(r, b, m), F(1, 4))


def E(v, m):
    """nabla_m U_v - W_vm."""
    for j in range(4):
        b, r = v[j], v[:j]+v[j+1:]
        yield from times(curvature(r, b, m), F(1, 5))
        yield from times(derive(D(r, m), b), F(1, 5))
        yield from times(derive(D(r, b), m), F(-1, 5))


def deriv_factor(v, m):
    if v[0] == 'd':
        return
    assert 2 <= len(v) <= 4
    yield term(1, v+(m,))
    if len(v) == 3:
        yield from D(v, m)
    if len(v) == 4:
        yield from E(v, m)


def derive(expr, m):
    for coef, factors in expr:
        for j, v in enumerate(factors):
            rest = factors[:j]+factors[j+1:]
            yield from times(deriv_factor(v, m), coef, *rest)


def trace_U(i, j):
    yield term(-half*t, (i, j))


def product_U(q, free):
    """Contraction of U with one of a,T,U, leaving indices free."""
    i, j, k, l, p, r = (fresh() for _ in range(6))
    if q == 2:
        a, b = free
        yield term(-1, (a, i, j), (b, i, j))
        yield term(half, (a, i), (i, b))
        yield term(-half, (a, b), (i, j), (j, k), (k, i))
        yield term(-half*c, metric(a, b))
    elif q == 3:
        a, = free
        yield term(F(-3, 2), (a, i), (j, k), (k, l), (l, j, i))
    else:
        assert q == 4 and not free
        yield term(t*(2*t-1-3*c))
        yield term(3, (i, p), (p, r), (i, j, k), (r, j, k))
        yield term(-6, (i, p), (j, r), (i, j, k), (p, r, k))
        yield term(F(3, 2)*(1+t)*c)
        yield term(F(-3, 2), (i, j), (j, k), (k, l), (l, i))
        yield term(F(3, 2), (i, j), (j, k), (k, i), (l, p), (p, r), (r, l))


def trace_rule(q, free):
    if q == 4:
        yield from trace_U(*free)
    elif q == 5:
        i, j, m = free
        a = fresh()
        yield from derive(trace_U(i, j), m)
        yield from times(E((i, j, a, a), m), -1)
    else:
        assert q in (2, 3)  # traceless


def product_rule(q, r, free):
    """All q slots of one tensor contracted into r slots of the other."""
    assert q <= r and len(free) == r-q
    if r == 2:
        yield term(1)
    elif r == 3:
        if q == 3:
            yield term(t)
        else:
            assert q == 2  # a:T = 0
    elif r == 4:
        yield from product_U(q, free)
    else:
        assert r == 5 and q in (2, 3)
        # Differentiate the previous U contraction and subtract E.
        m, tail = free[0], free[1:]
        slots = tuple(fresh() for _ in range(q))
        d = slots+tail
        yield from derive(product_U(q, tail), m)
        yield from times(E(d, m), -1, slots)
        yield from times(deriv_factor(slots, m), -1, d)


# Tensor contraction graphs. All vertices are symmetric. Labels on internal
# edges can be renamed, and factors and slots can be permuted. The routine
# below keeps the full multigraph including loops. It uses no hash digest
# to decide equality.
def eliminate_metrics(factors):
    labels = Counter(x for v in factors for x in v if x != 'd')
    assert all(n == 2 for n in labels.values())
    v = []
    d = []
    for a in factors:
        if a[0] == 'd':
            d.append(a[1:])
        else:
            v.append(a)
    loops = 0
    while d:
        a, b = d.pop()
        if a == b:
            loops += 1
        else:
            v = [tuple(b if x == a else x for x in y) for y in v]
            d = [tuple(b if x == a else x for x in y) for y in d]
    return loops, tuple(v)


@cache
def vertex_order(g):
    # g is the adjacency matrix, with loops counted on the diagonal.
    # Resolve ties by branching. A returned order is always a permutation.
    n = len(g)
    degrees = [sum(g[i])+g[i][i] for i in range(n)]

    def visit(prefix, left):
        if not left:
            return (), prefix
        def signature(i):
            return tuple(-g[i][j] for j in prefix)+(degrees[i], g[i][i])
        keys = {i: signature(i) for i in left}
        first = min(keys.values())
        tail, order = min(visit(prefix+(i,), left-{i}) for i in left if keys[i] == first)
        return (first,)+tail, order

    return visit((), set(range(n)))[1]


@cache
def canonical(factors):
    n = len(factors)
    incidence = defaultdict(list)
    for i, v in enumerate(factors):
        assert len(v) in (2, 3, 4, 5)
        for x in v:
            incidence[x].append(i)
    a = [[0]*n for _ in range(n)]
    for e in incidence.values():
        i, j = e  # must be exactly two incidences
        a[i][j] += 1
        if j != i:
            a[j][i] += 1
    parts = []
    unseen = set(range(n))
    while unseen:
        sub = [unseen.pop()]
        for i in sub:
            for j in range(n):
                if a[i][j] and j in unseen:
                    sub.append(j)
                    unseen.remove(j)
        g = tuple(tuple(a[i][j] for j in sub) for i in sub)
        order = vertex_order(g)
        assert sorted(order) == list(range(len(sub)))
        parts.append(tuple(tuple(g[i][j] for j in order) for i in order))
    label = 0
    out = []
    for g in sorted(parts):
        rows = [[] for _ in g]
        for i in range(len(g)):
            for j in range(i+1):
                for _ in range(g[i][j]):
                    rows[i].append(label)
                    rows[j].append(label)
                    label += 1
        out.extend(map(tuple, rows))
    assert label == len(incidence)
    return tuple(out)


def graph(factors):
    # First rename edges in order of occurrence for more cache hits.
    ren = {}
    return canonical(tuple(tuple(ren.setdefault(x, len(ren)) for x in v) for v in factors))


def expand(expr):
    out = defaultdict(Poly)
    for z, v in expr:
        loops, w = eliminate_metrics(v)
        d = graph(w)
        out[d] += Poly({(0, -loops): 1})*z if loops else z
    return {d: z for d, z in out.items() if z}


def replace(d):
    for i, v in enumerate(d):
        if len(set(v)) != len(v):
            j = next(j for j in v if v.count(j) == 2)
            f = tuple(k for k in v if k != j)
            return times(trace_rule(len(v), f), 1, *d[:i], *d[i+1:])
    for i, j in combinations(range(len(d)), 2):
        a, b = sorted((d[i], d[j]), key=len)
        if set(a) <= set(b):
            f = tuple(x for x in b if x not in a)
            return times(product_rule(len(a), len(b), f), 1,
                         *d[:i], *d[i+1:j], *d[j+1:])
    return None


@cache
def normal(d):
    steps = replace(d)
    if steps is None:
        return {d: const(1)}
    return reduce_sum(expand(steps))


def reduce_sum(expr):
    result = defaultdict(Poly)
    for d, z in expr.items():
        if z:
            for a, y in normal(d).items():
                result[a] += z*y
    return {d: z for d, z in result.items() if z}


# Young operator, without normalization. Slots are numbered 0,...,r-1
# here and -(slot+1) in the files. We form Y^*Y directly by counting.
@cache
def young_pairs(shape):
    r = sum(shape)
    positions = iter(range(r))
    rows = [tuple(next(positions) for _ in range(n)) for n in shape]
    cols = [
        tuple(row[j] for row in rows if j < len(row)) for j in range(max(shape, default=0))
    ]

    def group(sets):
        for s in permutations(range(r)):
            if all(set(g) == {s[v] for v in g} for g in sets):
                yield s

    def sign(s):
        return (-1)**sum(x > y for i, x in enumerate(s) for y in s[i+1:])

    young = [(tuple(b[i] for i in a), sign(b)) for a in group(rows) for b in group(cols)]
    counts = Counter()
    for (p, s), (q, z) in product(young, repeat=2):
        counts[tuple(p.index(j) for j in q)] += s*z
    return [(p, z) for p, z in counts.items() if z]


def valid(factors, r):
    counts = Counter()
    for v in factors:
        if v[0] == 'd':
            assert len(v) == 3
            v = v[1:]
        else:
            assert 2 <= len(v) <= 4
        assert all(type(z) is int for z in v)
        counts.update(v)
    assert sorted(z for z in counts if z < 0) == list(range(-r, 0))
    assert all(k == (1 if z < 0 else 2) for z, k in counts.items())


def inner(A, B, shape):
    # Assign distinct dummy labels to A and B, gluing only their free slots.
    table = {x: fresh() for v in B for x in v if x != 'd' and x >= 0}
    result = Counter()
    for p, coef in young_pairs(shape):
        table.update({-1-i: -1-j for i, j in enumerate(p)})
        table['d'] = 'd'
        glued = A + tuple(tuple(table[x] for x in v) for v in B)
        loops, f = eliminate_metrics(glued)
        result[graph(f), loops] += coef
    return [(d, Poly({(0, -h): z})) for (d, h), z in result.items() if z]


def positive(A):
    # Symmetric fraction-free elimination. The successive leading minors
    # are the pivots. No division by an unverified zero pivot is possible.
    n = len(A)
    assert all(len(row) == n for row in A)
    prev = 1
    for k in range(n):
        piv = A[k][k]
        assert piv > 0
        for i in range(k+1, n):
            for j in range(k+1, i+1):
                val, rem = divmod(A[i][j]*piv-A[i][k]*A[j][k], prev)
                assert not rem
                A[i][j] = val
        prev = piv


def read_matrix(n, entries, lower_bound=None):
    # The three coefficients are in the Bernstein basis of degree 2 in 2u.
    assert len(entries) == n*(n+1)//2 and n > 0
    A = [[[0]*n for _ in range(n)] for _ in range(3)]
    it = iter(entries)
    for i in range(n):
        for j in range(i+1):
            z = next(it)
            assert len(z) == 3 and all(type(x) is int for x in z)
            for H, x in zip(A, z):
                H[i][j] = H[j][i] = x
    for H in A:
        positive([row[:] for row in H])
        if lower_bound is not None:
            j, amount = lower_bound
            Btest = [row[:] for row in H]
            Btest[j][j] -= amount
            positive(Btest)
    B = ((1-2*u)*(1-2*u), 4*u*(1-2*u), 4*u*u)
    return [[sum(H[i][j]*b for H, b in zip(A, B)) for j in range(n)] for i in range(n)]


def gram_terms(spec, total):
    side = spec['side']
    assert type(side) is int and side in (0, 1)
    weight = 1-2*t if side == 0 else 2*t
    shape = tuple(spec['shape'])
    assert all(type(x) is int and x > 0 for x in shape)
    assert sum(shape) <= 5 and list(shape) == sorted(shape, reverse=True)
    base = [tuple(map(tuple, v)) for v in spec['tensors']]
    for v in base:
        valid(v, sum(shape))
    assert len({sum(v[0] != 'd' for v in term) % 2 for term in base}) == 1
    Q = []
    for row in spec['rows']:
        assert all(0 <= i < len(base) and all(type(x) is int for x in (i, a, b))
                   for i, a, b in row)
        Q.append([(i, a+b*u) for i, a, b in row])
    M = read_matrix(len(Q), spec['matrices'])
    # Sum over ordered pairs. After contraction the two arguments of the
    # inner product can be interchanged. No off-diagonal factor is omitted.
    coeff = defaultdict(Poly)
    for i, h in enumerate(Q):
        for j, g in enumerate(Q):
            for a, x in h:
                for b, y in g:
                    coeff[min(a, b), max(a, b)] += M[i][j]*x*y
    for (a, b), h in coeff.items():
        if h:
            for d, z in inner(base[a], base[b], shape):
                total[d] += weight*h*z


def vector_terms(v, h, total):
    valid(v, 1)
    assert all(w[0] != 'd' for w in v) and len(v) % 2 == 0
    assert sum(len(w) == 4 for w in v) <= 1
    # The unique free index is -1. Differentiating in that slot contracts it.
    div = expand(derive([term(1, *map(tuple, v))], -1))
    for d, z in div.items():
        total[d] -= h*z


def bernstein(x, degree, i):
    h = const(comb(degree, i))
    for j in range(degree):
        h = h*(x if j < i else 1-x)
    return h


def positive_poly(table):
    assert len(table) == 3 and all(len(row) == 6 for row in table)
    assert all(type(x) is int and x > 0 for row in table for x in row)
    return sum(x*bernstein(2*t, 2, i)*bernstein(2*u, 5, j)
               for i, row in enumerate(table) for j, x in enumerate(row))


def check_four_rows(blocks):
    # Matrix data stay unchanged when expanding the exact identity.
    # For the lower bound we additionally check a rank-one subtraction
    # in each of four blocks. Block and row numbers start at zero.
    k = 10**74
    test = [
        (23, 0, [], k, [([], 0, -3), ([[1, 2], [3, 0], [0, 1], [2, 3]], 2, 0)]),
        (24, 0, [], k, [([[2, 0], [0, 1], [1, 2]], 1, 0)]),
        (25, 0, [1], 9*k, [([[2, 0], [0, 1], [1, 2, -1]], 1, 0)]),
        (28, 1, [2], k//4, [([[-1, -2]], 0, -3),
                              ([[1, -1], [-2, 0], [0, 1]], 2, 0)])]
    for number, row, shape, amount, expected in test:
        B = blocks[number]
        assert B['side'] == 1 and B['shape'] == shape
        assert [(B['tensors'][i], a, b) for i, a, b in B['rows'][row]] == expected
        read_matrix(len(B['rows']), B['matrices'], (row, amount))


def distinct_keys(pairs):
    result = dict(pairs)
    if len(result) != len(pairs):
        raise ValueError('Duplicate JSON key')
    return result


def verify(cert):
    assert set(cert) == {'blocks', 'fields', 'positive'}
    assert [b['side'] for b in cert['blocks']] == [0]*23+[1]*23
    assert len(cert['fields']) == 259
    check_four_rows(cert['blocks'])
    assert min(map(min, cert['positive'])) > 2*10**74
    print('Four selected tensor rows and 12 shifted matrices checked.', flush=True)
    p = positive_poly(cert['positive'])
    print('All 18 scalar Bernstein coefficients exceed 2*10^74.', flush=True)
    total = defaultdict(Poly)
    total[()] = t*(1-2*t)*p
    for side in (0, 1):
        blocks = [s for s in cert['blocks'] if s['side'] == side]
        print('Side', side, 'block sizes', [len(s['rows']) for s in blocks], flush=True)
    assert sum(len(b['tensors']) for b in cert['blocks']) == 550
    assert sum(3*len(b['matrices']) for b in cert['blocks']) == 13068
    assert sum(len(h) for v,h in cert['fields']) == 1910
    groups = Counter((sum(len(w)-1 for w in v), sum(len(w)==4 for w in v))
                     for v,h in cert['fields'])
    assert groups == {(5,0):2,(7,0):8,(7,1):2,(9,0):32,(9,1):12,(11,0):137,(11,1):66}
    for spec in cert['blocks']:
        gram_terms(spec, total)
    print('Positive definite control matrices:', 3*len(cert['blocks']), flush=True)
    for v, h in cert['fields']:
        vector_terms(v, poly(h), total)
    print('Expanded vector fields:', len(cert['fields']), flush=True)
    total = {d: v for d, v in total.items() if v}
    print('Contractions before using trace and product rules:', len(total), flush=True)
    # Classify before any trace or contraction substitutions.
    by_order = Counter((sum(len(v) == 4 for v in d), sum(len(v) == 5 for v in d))
                       for d in total)
    print('Counts by (number of U, number of W):', sorted(by_order.items()), flush=True)
    print('Laurent monomials before substitutions:', sum(map(len, total.values())), flush=True)
    result = reduce_sum(total)
    if result:
        raise ArithmeticError('Nonzero formal residual: '+str(next(iter(result.items()))))
    print('PASS: every Laurent coefficient of every contraction is zero.')


if __name__ == '__main__':
    with Path(__file__).with_name('certificate.json').open(encoding='utf-8') as stream:
        verify(json.load(stream, object_pairs_hook=distinct_keys))
