"""An additional, self-contained, integer-only check of the full certificate.

Conventions here: B=2U, C=20W, J=2D, K=20E, d=10*nabla.
We expand 20 times the identity. The two inputs are this program and the
original JSON data. No code or intermediate output of verify.py is used.
"""
import json
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import combinations, count, permutations, product
from math import comb, gcd
from pathlib import Path

if not __debug__:
    raise SystemExit("Assertions are required (do not use -O).")


# A polynomial is an integer, or a tuple of (t-exponent,u-exponent,integer).
def terms(x):
    return ((0, 0, x),) if isinstance(x, int) else x


def collect(table):
    return tuple((i, j, a) for (i, j), a in sorted(table.items()) if a)


def times(*factors):
    value = ((0, 0, 1),)
    for f in factors:
        if isinstance(f, int):
            value = tuple((i, j, a*f) for i, j, a in value) if f else ()
        else:
            sums = Counter()
            for i, j, a in value:
                for k, l, b in f:
                    sums[i+k, j+l] += a*b
            value = collect(sums)
    return value


def add_into(target, value):
    for i, j, a in terms(value):
        target[i, j] += a


def bern(values, axis):
    # B_{d,i}(2x) expansion by the Newton forward difference formula.
    s = list(values)
    out = []
    for k in range(len(s)):
        a = s[0]*comb(len(values)-1, k)*2**k
        if a:
            out.append((k, 0, a) if axis == 't' else (0, k, a))
        s = [v-w for w, v in zip(s, s[1:])]
    return tuple(out)


t = ((1, 0, 1),)
c = ((0, 1, 1), (1, 1, -1))
left, right = ((0, 0, 1), (1, 0, -2)), ((1, 0, 2),)
new = count(100).__next__  # external and canonical labels are less than 100


# Einstein notation. Each word is one symmetric tensor. An initial star
# denotes a metric. A letter outside 'slots' is a fresh summation index.
def ein(coeff, slots, args, words):
    assert len(slots) == len(args) and len(set(slots)) == len(slots)
    index = defaultdict(new, zip(slots, args))
    index['*'] = 'd'
    return coeff, tuple(tuple(index[ch] for ch in word) for word in words.split())


def J(v, m):
    for s in range(3):
        args = v[s:]+v[:s]+(m,)
        yield ein(c, 'ijkm', args, '*im jk')
        yield ein(times(-1, c), 'ijkm', args, '*jk im')
        yield ein(1, 'ijkm', args, 'im jp pk')
        yield ein(-1, 'ijkm', args, 'jk ip pm')


def K(v, m):
    # Group 24 Sym_{ijkl} by the distinguished singleton / unordered pair.
    for s in range(4):
        a = v[s:]+v[:s]
        yield ein(times(18, c), 'ijklm', a+(m,), '*im jkl')
        yield ein(-6, 'ijklm', a+(m,), 'ip pm jkl')
        for h in range(1, 4):
            w = (a[0],)+a[h:]+a[1:h]+(m,)
            yield ein(8, 'ijklm', w, 'im jp pkl')
    for pair in combinations(range(4), 2):
        w = tuple(v[h] for h in pair)+tuple(v[h] for h in range(4) if h not in pair)+(m,)
        yield ein(times(-12, c), 'ijklm', w, '*ij mkl')
        yield ein(-12, 'ijklm', w, 'ij mp pkl')
        yield ein(4, 'ijklm', w, 'ip pj mkl')
        yield ein(-2, 'ijklm', w, 'ij kp pml')
        yield ein(-2, 'ijklm', w, 'ij lp pmk')


def differential(fs, m):
    for j, v in enumerate(fs):
        rest = fs[j+1:]+fs[:j]
        if v[0] == 'd':
            continue
        if len(v) == 2:
            yield 10, rest+(v+(m,),)
        elif len(v) == 3:
            yield 5, rest+(v+(m,),)
            for p, f in J(v, m):
                yield times(5, p), rest+f
        else:
            assert len(v) == 4
            yield 1, rest+(v+(m,),)
            for p, f in K(v, m):
                yield p, rest+f


# Shorter factor consumed by the longer one. A virtual factor of rank 0
# denotes a trace, consuming two slots instead.
def rule(short, long, x):
    if long == 5:
        assert short in (0, 2, 3)
        m = x[-1]
        if short:
            link = (tuple(new() for _ in range(short)),)
            v = x[:-1]+link[0]
        else:
            a = new()
            link, v = (), x[:-1]+(a, a)
        for p, fs in rule(short, 4, x[:-1]):
            for q, g in differential(fs, m):
                yield times(p, q), g
        for q, g in differential(link, m):
            yield times(-1, q), g+(v,)
        for q, g in K(v, m):
            yield times(-1, q), g+link
    elif long == 4:
        if short == 0:
            yield ein(times(-1, t), 'ij', x, 'ij')
        if short == 2:
            yield ein(-2, 'ij', x, 'ipq jpq')
            yield ein(1, 'ij', x, 'ik kj')
            yield ein(-1, 'ij', x, 'ij kl lp pk')
            yield ein(times(-1, c), 'ij', x, '*ij')
        if short == 3:
            yield ein(-3, 'i', x, 'ij jkl kp pl')
        if short == 4:
            yield times(-4, t, left), ()
            yield times(6, c, ((0, 0, 1), (1, 0, -1))), ()
            yield ein(12, '', x, 'ijk ljk ip pl')
            yield ein(-24, '', x, 'ijk plk ip jl')
            yield ein(-6, '', x, 'ij jk kl li')
            yield ein(6, '', x, 'ij jk ki pq qr rp')
    elif short == long:
        assert long in (2, 3)
        yield (1 if long == 2 else t), ()
    else:
        assert short == 0 or (short, long) == (2, 3)  # zero


# A contraction is determined by cycles of a and paths of a connecting
# vertices T,B,C. A metric has path length 0, a has length 1. A pure
# metric cycle contributes u^{-1}. Retain the full edge multiset.
@lru_cache(None)
def sort_core(degrees, edges):
    assert len(degrees) <= 6
    classes = defaultdict(list)
    for i, r in enumerate(degrees):
        lengths = tuple(sorted(d for a, b, d in edges if a == i or b == i))
        classes[r, lengths].append(i)
    parts = [classes[k] for k in sorted(classes)]
    forms = []
    for blocks in product(*(permutations(part) for part in parts)):
        p = {v: i for i, v in enumerate(k for block in blocks for k in block)}
        forms.append(tuple(sorted((min(p[a], p[b]), max(p[a], p[b]), w) for a, b, w in edges)))
    return min(forms)


def graph(fs):
    parent = {}
    entries = []
    cores = []
    used = Counter()

    def root(i):
        while parent[i] != i:
            i = parent[i]
        return i

    for v in fs:
        labels = v[1:] if v[0] == 'd' else v
        used.update(labels)
        for i in labels:
            parent.setdefault(i, i)
        if len(labels) == 2:
            a, b = labels
            parent[root(b)] = root(a)
            entries.append((a, 'length', int(v[0] != 'd')))
        else:
            assert v[0] != 'd' and len(v) in (3, 4, 5)
            for i in v:
                entries.append((i, 'end', len(cores)))
            cores.append(len(v))
    assert all(h == 2 for h in used.values())
    lengths, ends = Counter(), defaultdict(list)
    for i, kind, val in entries:
        if kind == 'length':
            lengths[root(i)] += val
        else:
            ends[root(i)].append(val)
    loops, cycles, edges = 0, [], []
    for i in parent:
        if i != parent[i]:
            continue
        if ends[i]:
            a, b = sorted(ends[i])
            edges.append((a, b, lengths[i]))
        elif lengths[i]:
            cycles.append(lengths[i])
        else:
            loops += 1
    key = tuple(sorted(cycles)), sort_core(tuple(cores), tuple(sorted(edges)))
    return key, loops


def restore(key):
    cycles, edges = key
    core = defaultdict(list)
    out = []
    label = count().__next__
    for a, b, length in edges:
        e = [label() for _ in range(length+1)]
        core[a].append(e[0])
        core[b].append(e[-1])
        out.extend(zip(e, e[1:]))
    for length in cycles:
        e = [label() for _ in range(length)]
        out.extend(zip(e, e[1:]+e[:1]))
    assert label() < 100
    result = tuple(tuple(core[i]) for i in sorted(core))+tuple(out)
    assert graph(result) == (key, 0)
    return result


def put(table, fs, *ps):
    key, loops = graph(fs)
    add_into(table[key], times(*ps, ((0, -loops, 1),)))


def collapse(table):
    return {g: collect(p) for g, p in table.items() if any(p.values())}


@lru_cache(None)
def simplify(key):
    fs = restore(key)
    # Process higher valences first. Try every slot pairing in this order.
    for i, v in sorted(enumerate(fs), key=lambda p: -len(p[1])):
        rest = fs[:i]+fs[i+1:]
        if len(set(v)) < len(v):
            a = next(k for k in v if v.count(k) == 2)
            tail = tuple(k for k in v if k != a)
            short = 0
        else:
            for j, w in enumerate(rest):
                if len(w) == len(set(w)) and all(k in v for k in w):
                    tail = tuple(k for k in v if k not in w)
                    rest = rest[:j]+rest[j+1:]
                    short = len(w)
                    break
            else:
                continue
        assert len(tail) == len(v)-(short or 2)
        step = defaultdict(Counter)
        for q, h in rule(short, len(v), tail):
            put(step, h+rest, q)
        return finish(collapse(step))
    return {key: ((0, 0, 1),)}


def finish(data):
    ans = defaultdict(Counter)
    for key, p in data.items():
        for other, q in simplify(key).items():
            add_into(ans[other], times(p, q))
    return collapse(ans)


def validate(words, rank):
    fs = tuple(tuple(w) for w in words)
    cts = Counter()
    for v in fs:
        if v[0] == 'd':
            assert len(v) == 3
            v = v[1:]
        else:
            assert len(v) in (2, 3, 4)
        assert all(type(x) == int and x < 30 for x in v)
        cts.update(v)
    for i in range(1, rank+1):
        assert cts.pop(-i) == 1
    assert all(i >= 0 and k == 2 for i, k in cts.items())
    assert sum(len(v) == 4 for v in fs) <= 1
    return fs


def group(blocks):
    keys = tuple(i for b in blocks for i in b)
    for perm in product(*(permutations(b) for b in blocks)):
        p = dict(zip(keys, (i for b in perm for i in b)))
        parity = 1
        left_over = set(keys)
        while left_over:
            h = left_over.pop()
            while p[h] in left_over:
                h = p[h]
                left_over.remove(h)
                parity *= -1
        yield p, parity


@lru_cache(None)
def square(shape):
    # With Y = CR one has Y*Y = |column group| RCR.
    index = count(-1, -1).__next__
    rows = [[index() for _ in range(size)] for size in shape]
    cols = [[r[j] for r in rows if len(r) > j] for j in range(max(shape, default=0))]
    rg, cg = list(group(rows)), list(group(cols))
    out = Counter()
    for (rho, _), (sigma, e), (tau, _) in product(rg, cg, rg):
        p = tuple(rho[sigma[tau[-i]]] for i in range(1, sum(shape)+1))
        out[p] += len(cg)*e
    return [(p, h) for p, h in out.items() if h]


def positive(a):
    # Complete one square at a time. Drop its row and column and divide
    # by the positive content of the residual integer matrix.
    while a:
        k = min(range(len(a)), key=lambda i: a[i][i])
        p = a[k][k]
        assert p > 0
        jset = [i for i in range(len(a)) if i != k]
        if not jset:
            break
        s = [[p*a[i][j]-a[i][k]*a[k][j] for j in jset] for i in jset]
        factor = gcd(*(v for r in s for v in r))
        assert factor > 0
        a = [[v//factor for v in r] for r in s]


def gram(block, target):
    side, shape = block['side'], tuple(block['shape'])
    assert side in (0, 1) and tuple(sorted(shape, reverse=True)) == shape
    assert sum(shape) <= 5 and all(k > 0 for k in shape)
    base = [validate(f, sum(shape)) for f in block['tensors']]
    rows = block['rows']
    n = len(rows)
    for row in rows:
        assert all(len(v) == 3 and all(type(x) is int for x in v) for v in row)
    data = block['matrices']
    assert len(data) == n*(n+1)//2 and n
    assert all(len(row) == 3 and all(type(h) == int for h in row) for row in data)

    def get(i, j):
        k, l = sorted((i, j))
        return data[l*(l+1)//2+k]

    for h in range(3):
        positive([[get(i, j)[h] for i in range(n)] for j in range(n)])
    pair_sum = defaultdict(Counter)
    for i, row in enumerate(rows):
        for j in range(i+1):
            m = bern(get(i, j), 'u')
            for s, a, b in row:
                for z, h, k in rows[j]:
                    assert 0 <= s < len(base) and 0 <= z < len(base)
                    q = times(m, (1 if i == j else 2), ((0, 0, a), (0, 1, b)),
                              ((0, 0, h), (0, 1, k)))
                    add_into(pair_sum[min(s, z), max(s, z)], q)
    for (s, z), value in collapse(pair_sum).items():
        A, B = base[s], base[z]
        shift = sum(len(v) == 4 for v in A+B)
        assert shift <= 2
        coeff = times(value, (right if side else left), 20 >> shift)
        partial = Counter()
        for p, h in square(shape):
            def change(i):
                return i if i == 'd' else (i+30 if i >= 0 else p[-i-1])
            f = tuple(tuple(change(i) for i in v) for v in B)
            partial[graph(A+f)] += h
        for (key, num), h in partial.items():
            add_into(target[key], times(coeff, ((0, -num, h),)))


def extracted_terms(cert):
    # Check the four claims as zero norm differences using only symmetries,
    # labelling, and metric elimination. Use factor 4 to clear denominators.
    N = 10**74
    assert min(map(min, cert['positive'])) > 2*N
    side = [s for s in cert['blocks'] if s['side'] == 1]
    cases = [
        (0, 0, [], 4, [(2, 0, 'ij jk kl li'), (0, -3, '')]),
        (1, 0, [], 4, [(1, 0, 'ij jk ki')]),
        (2, 0, [1], 36, [(1, 0, 'ij jk ikx')]),
        (5, 1, [2], 1, [(4, 0, 'xi ij jy'), (0, -6, 'xy')])]
    for idx, row, shape, weight, expected in cases:
        s = side[idx]
        assert s['shape'] == shape
        n = len(s['rows'])
        for h in range(3):
            data = iter(s['matrices'])
            A = [[0]*n for _ in range(n)]
            for i in range(n):
                for j in range(i+1):
                    A[i][j] = A[j][i] = 4*next(data)[h]
            A[row][row] -= weight*N
            positive(A)
        # Here the only nontrivial Young operator is I plus interchange.
        slots = 'xy'[:sum(shape)]
        def difference():
            for i, a, b in s['rows'][row]:
                fs = s['tensors'][i]
                for order in permutations((-1, -2)[:len(slots)]):
                    ren = defaultdict(new)
                    ren.update({-k-1: y for k,y in enumerate(order)})
                    ren['d'] = 'd'
                    yield ((0,0,a),(0,1,b)), tuple(tuple(ren[j] for j in w) for w in fs)
            for a, b, words in expected:
                yield ein(((0,0,-a),(0,1,-b)), slots, (-1,-2)[:len(slots)], words)
        norm_sq = defaultdict(Counter)
        for c1, v in difference():
            for c2, w in difference():
                put(norm_sq, v+w, c1, c2)
        assert not collapse(norm_sq)


def verify(path):
    cert = json.loads(path.read_text(encoding='ascii'))
    assert sorted(cert) == ['blocks', 'fields', 'positive']
    pp = cert['positive']
    assert len(pp) == 3 and all(len(row) == 6 for row in pp)
    assert all(type(h) == int and h > 0 for row in pp for h in row)
    raw = defaultdict(Counter)
    for i, row in enumerate(pp):
        ind = [int(i == j) for j in range(3)]
        put(raw, (), 20, t, left, bern(ind, 't'), bern(row, 'u'))
    blocks = cert['blocks']
    assert [sum(1 for b in blocks if b['side'] == i) for i in (0, 1)] == [23, 23]
    eq = [b for b in blocks if b['side'] == 1][5]
    assert eq['shape'] == [2]
    assert [(eq['tensors'][i], a, b) for i, a, b in eq['rows'][1]] == [
        ([[-1, -2]], 0, -3), ([[1, -1], [-2, 0], [0, 1]], 2, 0)]
    for b in blocks:
        gram(b, raw)
    print('Integer squares completed for', 3*len(blocks), 'control matrices.', flush=True)
    extracted_terms(cert)
    print('All four norm differences vanish. The 12 shifted controls are positive definite.', flush=True)
    assert len(cert['fields']) == 259
    for v, p in cert['fields']:
        fs = validate(v, 1)
        assert all(type(x) == int for triple in p for x in triple)
        h = -1 if any(len(w) == 4 for w in fs) else -2
        for q, f in differential(fs, -1):
            put(raw, f, p, q, h)
    data = collapse(raw)
    print('Distinct scalar path diagrams before substitution:', len(data), flush=True)
    print('Nonzero monomials before substitution:', sum(map(len, data.values())), flush=True)
    result = finish(data)
    print('Nonzero path diagrams at the end:', len(result), flush=True)
    if result:
        raise ArithmeticError(next(iter(result.items())))
    print('PASS: the integer expansion of 20 times the residual vanishes.')


if __name__ == '__main__':
    verify(Path(__file__).with_name('certificate.json'))

