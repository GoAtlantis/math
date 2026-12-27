"""Compare the independent expansions *before* trace and product rules.

The two proofs do not require this test. It compares all coefficients of
each matrix block and each differentiated field separately. It then checks
the substituted values of every single diagram appearing in either one.
"""
import json
from collections import Counter, defaultdict
from pathlib import Path
import sys

if not __debug__:
    raise SystemExit('Run without -O.')
sys.path.insert(0, str(Path(__file__).resolve().parent))
import verify as a
import integer_check as b


def factor(fs):
    # The alternate procedure represents U by B/2 and W by C/20.
    return 2**sum(len(v) == 4 for v in fs)*20**sum(len(v) == 5 for v in fs)


def in_a_units(data):
    out = defaultdict(a.Poly)
    for key, p in data.items():
        fs = b.restore(key)
        d = a.graph(fs)
        assert (key, 0) == b.graph(d)
        for i, j, x in p:
            out[d] += a.Poly({(i, j): x*factor(fs)})
    return {d: p for d, p in out.items() if p}


def compare(label, direct, other, all_diagrams, summary):
    L = {d: 20*p for d, p in direct.items() if p}
    R = in_a_units(b.collapse(other))
    if L != R:
        raise ArithmeticError(label)
    summary[0] += len(L)
    summary[1] += sum(len(x) for x in L.values())
    all_diagrams.update(L)


def main():
    with Path(__file__).with_name('certificate.json').open(encoding='ascii') as f:
        cert = json.load(f)
    all_diagrams = set()
    summary = [0, 0]
    pp = cert['positive']
    L = {(): a.t*(1-2*a.t)*a.positive_poly(pp)}
    R = defaultdict(Counter)
    for k in range(3):
        row = b.bern(pp[k], 'u')
        ind = b.bern([int(i == k) for i in range(3)], 't')
        b.put(R, (), 20, b.t, b.left, row, ind)
    compare('positive', L, R, all_diagrams, summary)
    for i, block in enumerate(cert['blocks']):
        L, R = defaultdict(a.Poly), defaultdict(Counter)
        a.gram_terms(block, L)
        b.gram(block, R)
        compare(('gram', i), L, R, all_diagrams, summary)
    print('Scalar term and', len(cert['blocks']), 'individual block expansions agree.', flush=True)
    for i, (v, p) in enumerate(cert['fields']):
        L, R = defaultdict(a.Poly), defaultdict(Counter)
        a.vector_terms(v, a.poly(p), L)
        fs = b.validate(v, 1)
        for c, w in b.differential(fs, -1):
            b.put(R, w, p, c, -2//factor(fs))
        compare(('field', i), L, R, all_diagrams, summary)
    print('All', len(cert['fields']), 'individual field expansions agree.', flush=True)
    print('Diagrams counted with separate summands:', summary[0])
    print('Coefficients counted with separate summands:', summary[1])
    print('Distinct diagrams in the union:', len(all_diagrams), flush=True)
    for d in sorted(all_diagrams):
        key, loops = b.graph(d)
        assert not loops and d == a.graph(b.restore(key))
        L = {f: p*factor(d) for f, p in a.normal(d).items() if p}
        R = in_a_units(b.simplify(key))
        if L != R:
            raise ArithmeticError(('substitution', d, L, R))
    print('Every single diagram has the same reduced expression.')


if __name__ == '__main__':
    main()

