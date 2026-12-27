"""Additional audit, using the standard library. This file is not needed by verify.py.

The positive definiteness and tensor-model checks below read only the integer
table. The two hand identities and the rejection tests exercise verify.py.
This is a cross-check, not a formalization of the differential geometry.
"""
from collections import Counter, defaultdict
from contextlib import redirect_stdout
from fractions import Fraction as Q
from functools import cache
from importlib.util import module_from_spec, spec_from_file_location
from io import StringIO
from itertools import combinations, permutations, product
from pathlib import Path
import json

if not __debug__:
    raise SystemExit("This audit needs assertions. Remove -O.")

root = Path(__file__).resolve().parent


def reversed_schur(table):
    """Strict lower bound using rational Schur complements, bottom pivot first."""
    floor = 10**60
    count = 0
    for block in table["blocks"]:
        n = len(block["rows"])
        entries = block["matrices"]
        assert len(entries) == n*(n+1)//2
        for column in zip(*entries):
            A = [[Q(column[i*(i+1)//2+j] - (floor if i == j else 0))
                  for j in range(i+1)] for i in range(n)]
            while A:
                row = A.pop()
                pivot = row.pop()
                assert pivot > 0
                for i, line in enumerate(A):
                    z = row[i]/pivot
                    for j in range(i+1):
                        line[j] -= z*row[j]
            count += 1
    assert count == 138
    assert min(map(min, table["positive"])) > 10**74
    print("All 138 control matrices exceed 10^60 I in reverse Schur tests.", flush=True)
    print("All 18 scalar control values exceed 10^74.", flush=True)


def sign(p):
    return (-1)**sum((i-j)*(a-b)<0 for (i, a), (j, b) in combinations(enumerate(p), 2))


def fills(shape):
    rows = []
    d = 0
    for size in shape:
        rows.append(tuple(range(d, d+size)))
        d += size
    cols = [tuple(row[k] for row in rows if len(row) > k)
            for k in range(max(shape, default=0))]
    return rows, cols


def arrange(values, subsets, alt):
    """Apply one row or column at a time, by actual component permutations."""
    for ids in subsets:
        out = defaultdict(int)
        for p in permutations(ids):
            coef = sign(p) if alt else 1
            for key, a in values.items():
                seq = list(key)
                for i, j in zip(ids, p):
                    seq[i] = key[j]
                out[tuple(seq)] += coef*a
        values = {k: v for k, v in out.items() if v}
    return values


@cache
def component_list(m, kind):
    # Coordinates: positive, zero, negative eigenspaces in this order.
    # a = r X, T = tau K, U = -r/(4m) sum over 6 pairs of X times P_zero.
    # r^2 = 1/(2m), tau^2 = 1/(12m^2). Only integers enter this list.
    n = 3*m
    X = [1]*m+[0]*m+[-1]*m
    data = Counter()
    if kind == 'd':
        for i in range(n):
            data[i, i] = 1
    if kind == 2:
        for i in range(n):
            if X[i]:
                data[i, i] = X[i]
    if kind == 3:
        # Real or complex multiplication in an orthonormal basis.
        assert m in (1, 2)
        for i, j in product(range(m), repeat=2):
            for coords in permutations((i, m+(i+j)%m, 2*m+j)):
                data[coords] = 1 if i+j<m else -1
    if kind == 4:
        for i in range(n):
            if X[i]:
                for j in range(m, 2*m):
                    for coords in set(permutations((i, i, j, j))):
                        data[coords] = X[i]
    assert data
    return tuple(data.items())


def evaluate_tensor(term, m):
    """Sum actual nonzero entries over internal indices. No graph rules."""
    factors = []
    nr, nt, nu = 0, 0, 0
    for v in term:
        kind = len(v) if v[0] != 'd' else 'd'
        nr += kind in (2, 4)
        nu += kind == 4
        nt += kind == 3
        factors.append((v if kind != 'd' else v[1:], component_list(m, kind)))
    coefficient = Q(1, 2*m)**(nr//2) * Q(1, 12*m*m)**(nt//2) * Q(-1, 4*m)**nu
    radical = nr%2, nt%2
    values = defaultdict(int)
    def contract(unsummed, fixed, prod):
        if not unsummed:
            idx = tuple(fixed[x] for x in sorted((x for x in fixed if x<0), reverse=True))
            values[idx] += prod
            return
        j = min(range(len(unsummed)),
                key=lambda i: (len(unsummed[i][1])*(3*m)**(4-sum(x in fixed for x in unsummed[i][0])), i))
        labels, components = unsummed[j]
        rest = unsummed[:j]+unsummed[j+1:]
        for coords, b in components:
            args = fixed.copy()
            if all(args.setdefault(x,y) == y for x, y in zip(labels, coords)):
                contract(rest, args, prod*b)
    contract(factors, {}, 1)
    return radical, coefficient, {x: a for x, a in values.items() if a}


def cartan(table, m):
    count = 0
    for block in table["blocks"]:
        if block["side"] == 0:
            # At t=0 both T and U are zero.
            for b in block["tensors"]:
                assert any(v[0] != 'd' and len(v) in (3,4) for v in b)
            continue
        rows, cols = fills(block["shape"])
        vectors = []
        for base in block["tensors"]:
            tag, c, G = evaluate_tensor(base, m)
            G = arrange(arrange(G, rows, False), cols, True)
            vectors.append((tag, c, G))
        for rule in block["rows"]:
            out = defaultdict(int)
            for i, a, b in rule:
                tag, c, vals = vectors[i]
                const = (a+Q(b, 3*m))*c
                for addr, z in vals.items():
                    out[tag, addr] += z*const
            assert not any(out.values()), (m, count, rule)
            count += 1
    assert count == 259
    print("All 259 endpoint tensors vanish component by component for m =",m, flush=True)


def load_verifier():
    spec = spec_from_file_location("verifier",root/"verify.py")
    m = module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def examples(v, cert):
    # Two scalar divergences derived separately in the text.
    def div(i):
        factors = tuple(map(tuple,cert["fields"][i][0]))
        return v.reduce_sum(v.expand(v.derive([(1,factors)],-1)))
    f = v.graph(((0,1),(1,2),(2,3),(3,0)))
    g2 = v.graph(((0,1),(1,2),(2,0),(3,4),(4,5),(5,3)))
    A = v.graph(((0,1),(1,2),(0,3,4),(2,3,4)))
    B = v.graph(((0,1),(2,3),(0,2,4),(1,3,4)))
    assert div(0) == {f:-v.t, A:v.const(2),B:v.const(1)}
    assert div(1) == {f:v.const(1),g2:v.const(-1),A:v.const(-1),B:v.const(2),():-v.c}
    print("The first two divergences agree with the hand formulas.",flush=True)


def negative_controls(v, cert):
    def reject(arr, index, value, err, name):
        old = arr[index]
        try:
            arr[index] = value
            try:
                with redirect_stdout(StringIO()):
                    v.verify(cert)
            except err as ex:
                if err is ArithmeticError:
                    assert str(ex).startswith("Nonzero formal residual")
                print("Rejected deliberate change:",name,flush=True)
            else:
                raise AssertionError("corrupted data accepted")
        finally:
            arr[index] = old
    reject(cert["positive"][0], 0, -1, AssertionError, "negative control value")
    reject(cert["blocks"][0]["matrices"][0], 0, -1, AssertionError, "negative diagonal")
    p = cert["positive"][2]
    reject(p, 1, p[1]+1, ArithmeticError, "one unit in a large positive integer")
    d = cert["fields"][0][1][0]
    reject(d, 2, d[2]-1, ArithmeticError, "one unit in a divergence coefficient")
    x = cert["blocks"][-1]["matrices"][1]
    reject(x, 0, x[0]+1, ArithmeticError, "one unit in a matrix off-diagonal")


if __name__ == "__main__":
    with (root/"certificate.json").open(encoding="utf-8") as src:
        data = json.load(src)
    reversed_schur(data)
    cartan(data, 1)
    cartan(data, 2)
    verify_module = load_verifier()
    examples(verify_module, data)
    negative_controls(verify_module, data)
    print("Additional checks passed.")

