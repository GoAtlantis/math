"""Verify the algebra between the Gauss commutator and integer_check.py.

This is an exact, dimension-free cross-check for the open-index formulas.
It uses the geometric implications spelled out in CHECKS.md. It does not
attempt to formalize covariant differentiation on manifolds.
"""
from collections import Counter
from fractions import Fraction as Q
from itertools import permutations, product
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit('Assertions are required.')
sys.path.insert(0, str(Path(__file__).resolve().parent))
import integer_check as ic

one = ((0, 0, 1),)
t = ((1, 0, 1),)
curv = ((0, 1, 1), (1, 1, -1))
n = ((0, -1, 1),)


def mul(p, q):
    if isinstance(p, (int, Q)):
        p = [(0, 0, p)]
    if isinstance(q, (int, Q)):
        q = [(0, 0, q)]
    return [(i+k, j+l, a*b) for i, j, a in p for k, l, b in q]


def attach(expr, p=1, *fs):
    for q, gs in expr:
        yield mul(p, q), fs+gs


def commuting(v, b, m):
    # [nabla_m,nabla_b] on each individual covariant slot.
    for s, i in enumerate(v):
        j = ic.new()
        g = v[:s]+(j,)+v[s+1:]
        yield curv, (('d', m, i), ('d', b, j), g)
        yield mul(-1, curv), (('d', b, i), ('d', m, j), g)
        yield 1, ((m, i), (b, j), g)
        yield -1, ((b, i), (m, j), g)


def j_from_gauss(v, m):
    assert len(v) == 3
    for s, b in enumerate(v):
        yield from attach(commuting(v[:s]+v[s+1:], b, m), Q(1, 2))


def nabla(terms, m):
    # Ordinary nabla, not 10*nabla. Only a and T are differentiated.
    for p, fs in terms:
        for s, v in enumerate(fs):
            if v[0] == 'd':
                continue
            rest = fs[:s]+fs[s+1:]
            if len(v) == 2:
                yield p, rest+(v+(m,),)
            else:
                assert len(v) == 3
                h = mul(p, Q(1, 2))
                yield h, rest+(v+(m,),)
                yield from attach(j_from_gauss(v, m), h, *rest)


def k_from_gauss(v, m):
    assert len(v) == 4
    for s, b in enumerate(v):
        tail = v[:s]+v[s+1:]
        yield from attach(commuting(tail, b, m), 4)
        yield from attach(nabla(j_from_gauss(tail, m), b), 2)
        yield from attach(nabla(j_from_gauss(tail, b), m), -2)


def lap_a(i, j):
    k = ic.new()
    yield from commuting((i, k), j, k)


def lap_T(i, j, k):
    l = ic.new()
    yield mul(-1, t), ((i, j, k),)
    yield from commuting((i, j, l), k, l)
    yield from nabla(commuting((i, j), k, l), l)


def h_product(short, x):
    # tr_{12} H = 0, H:a = -L, H:T = 0.
    assert short in (0, 2, 3)
    if short == 2:
        i, j = x
        p, q = ic.new(), ic.new()
        yield -1, ((i, p, q), (j, p, q))


def parts(short, x):
    if short:
        link = tuple(ic.new() for _ in range(short))
        return link+x, (link,)
    e = ic.new()
    return (e, e)+x, ()


def b_from_gauss(short, x):
    if short == 4:
        # |B|^2=4|H|^2-|J|^2=-4<Delta T,T>-|J|^2
        v = tuple(ic.new() for _ in range(3))
        m = ic.new()
        yield from attach(lap_T(*v), -4, v)
        for p, fs in j_from_gauss(v, m):
            yield from attach(j_from_gauss(v, m), mul(p, -1), *fs)
    else:
        v, link = parts(short, x)
        yield from attach(h_product(short, x), 2)
        yield from attach(j_from_gauss(v[:3], v[3]), -1, *link)


def c_from_gauss(short, x):
    # C = 20 nabla H - 10 nabla J - K. Start from the original
    # contractions with H, not the simplified contractions with B.
    m, tail = x[-1], x[:-1]
    v, link = parts(short, tail)
    yield from attach(nabla(h_product(short, tail), m), 20)
    for p, g in nabla([(1, link)], m):
        z = mul(-10, p)
        yield z, g+(v,)
        yield from attach(j_from_gauss(v[:3], v[3]), z, *g)
    yield from attach(nabla(j_from_gauss(v[:3], v[3]), m), -10, *link)
    yield from attach(k_from_gauss(v, m), -1, *link)


# Open tensor: negative slots are fixed and distinct. All other labels
# occur exactly twice. The following code is independent of both scalar
# diagram algorithms. Free metric pairs are kept, never identified with a.
def diagram(fs):
    metric = tuple(sorted(tuple(sorted(v[1:])) for v in fs if v[0] == 'd'))
    vertices = [v for v in fs if v[0] != 'd']
    color = [(len(v), tuple(sorted(i for i in v if i < 0))) for v in vertices]
    colors = tuple(sorted(color))
    classes = [[i for i, a in enumerate(color) if a == c] for c in sorted(set(colors))]
    # Self-loops were reduced first. All internal labels occur twice.
    sets = [set(v) for v in vertices]
    a = [[len(w & y) for w in sets] for y in sets]
    def record(perm):
        return tuple(a[i][j] for s, i in enumerate(perm) for j in perm[:s])
    key = min(record([i for b in r for i in b])
              for r in product(*(permutations(c) for c in classes)))
    return metric, colors, key


def reduce_open(p, fs, allow_B, out):
    for i, v in enumerate(fs):
        if v[0] != 'd' or max(v[1:]) < 0:
            continue
        a, b = sorted(v[1:])
        rest = fs[:i]+fs[i+1:]
        if a == b:
            return reduce_open(mul(p, n), rest, allow_B, out)
        g = tuple(tuple(a if k == b else k for k in f) for f in rest)
        return reduce_open(p, g, allow_B, out)

    for i, v in enumerate(fs):
        if v[0] != 'd' and len(set(v)) < len(v):
            if len(v) < 4:
                return
            assert len(v) == 4 and allow_B
            k = next(k for k in v if v.count(k) == 2)
            tail = tuple(s for s in v if s != k)
            for z, g in ic.rule(0, 4, tail):
                reduce_open(mul(p, z), fs[:i]+fs[i+1:]+g, allow_B, out)
            return
    for i, v in enumerate(fs):
        if v[0] == 'd':
            continue
        for j, w in enumerate(fs):
            if i == j or w[0] == 'd' or not set(v) <= set(w):
                continue
            g = tuple(h for k, h in enumerate(fs) if k not in (i, j))
            if len(w) <= 3:
                if len(v) == len(w):
                    reduce_open(mul(p, 1 if len(v) == 2 else t), g, allow_B, out)
                return
            assert allow_B and len(w) == 4
            tail = tuple(s for s in w if s not in v)
            for z, h in ic.rule(len(v), 4, tail):
                reduce_open(mul(p, z), g+h, allow_B, out)
            return
    key = diagram(fs)
    for i, j, h in p:
        out[key, i, j] += h


def check(title, rank, lhs, rhs, allow_B=False):
    out = Counter()
    count = 0
    for expr, sign in [(lhs, 1), (rhs, -1)]:
        for p, fs in expr:
            labels = Counter(k for v in fs for k in v if k != 'd')
            for i in range(1, rank+1):
                assert labels.pop(-i) == 1
            assert all(x >= 0 and y == 2 for x, y in labels.items())
            reduce_open(mul(p, sign), fs, allow_B, out)
            count += 1
    diffs = [(k, v) for k, v in out.items() if v]
    if diffs:
        raise ArithmeticError((title, len(diffs), diffs[:3]))
    print('PASS', title, '| free slots', rank, '| terms', count)


def main():
    i, j, k, l, m = range(-1, -6, -1)
    check('Simons equation', 2, lap_a(i, j), [(mul(-1, t), ((i, j),))])
    check('J=2D', 4, j_from_gauss((i, j, k), l), ic.J((i, j, k), l))
    check('K=20E', 5, k_from_gauss((i, j, k, l), m), ic.K((i, j, k, l), m))
    for s, name in [(0, 'trace'), (2, 'a'), (3, 'T'), (4, 'B')]:
        r = 4-(s or 2)
        f = tuple(range(-1, -r-1, -1))
        check('B with '+name, r, b_from_gauss(s, f), ic.rule(s, 4, f))
    for s, name in [(0, 'trace'), (2, 'a'), (3, 'T')]:
        r = 5-(s or 2)
        f = tuple(range(-1, -r-1, -1))
        check('C with '+name, r, c_from_gauss(s, f), ic.rule(s, 5, f), True)
    print('PASS: all open-index checks over Q[t,u,u^(-1)] are exact.')


if __name__ == '__main__':
    main()

