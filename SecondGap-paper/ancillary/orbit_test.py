"""Independent component test at an SO(2) x SO(3) orbit with S = 3n.

No routine from verify.py or the search is used. See CHECKS.md for the frame.
Elements of Z[sqrt(2)] are pairs (a,b) representing a+b*sqrt(2).
No floating point operations occur.
"""
from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import product, permutations
from math import comb, lcm
from pathlib import Path
import json

if not __debug__:
    raise SystemExit("This check needs assertions. Remove -O.")

zero = (0, 0)
one = (1, 0)
sqrt2 = (0, 1)
X2 = (4, -2)
I = range(4)


def plus(x, y):
    return x[0]+y[0], x[1]+y[1]


def times(x, y):
    a, b = x
    c, d = y
    return a*c+2*b*d, a*d+b*c


def scale(k, x):
    return k*x[0], k*x[1]


def sum_sq(x, y):
    if len(x)>len(y):
        x, y = y, x
    z = zero
    for i, a in x.items():
        if i in y:
            z = plus(z, times(a, y[i]))
    return z


def build():
    """Frame components of a, T and U, with common scalar factors removed."""
    lam = [(1,1), (1,-1), (-1,1), (-1,-1)]
    g = defaultdict(lambda: zero)
    # Gamma[k,i,j] = (X/(2 sqrt(12))) g[k,i,j].
    for k, i, j, x in [(0,2,3,(1,1)), (1,2,3,one),
                        (2,0,3,sqrt2), (2,1,3,sqrt2),
                        (3,0,2,(2,1)), (3,1,2,(-2,-1))]:
        g[k,i,j] = x
        g[k,j,i] = scale(-1,x)
    T = {}
    for i,j,k in product(I,repeat=3):
        a,b = times(plus(lam[i],scale(-1,lam[j])),g[k,i,j])
        assert a%2==0 and b%2==0
        T[i,j,k] = a//2,b//2
    assert all(T[i,j,k]==T[k,i,j]==T[j,i,k] for i,j,k in product(I,repeat=3))
    assert times(X2,sum_sq(T,T))==(96,0)  # |T|^2 = 96 / 144
    assert sum_sq({j:a for j,a in enumerate(lam)}, dict(enumerate(lam)))==(12,0)
    H = {}
    for i,j,k,l in product(I,repeat=4):
        z = zero
        for p in I:
            z = plus(z,times(g[l,i,p],T[p,j,k]))
            z = plus(z,times(g[l,j,p],T[i,p,k]))
            z = plus(z,times(g[l,k,p],T[i,j,p]))
        H[i,j,k,l] = times(X2, scale(-1,z))
    U = {}
    for i,j,k,l in product(I,repeat=4):
        U[i,j,k,l] = plus(plus(H[i,j,k,l], H[j,k,l,i]),plus(H[k,l,i,j], H[l,i,j,k]))
    for i,j in product(I,repeat=2):
        z = zero
        for k in I:
            z = plus(z, H[i,j,k,k])
        assert z == (scale(-16,lam[i]) if i==j else zero)
        # Compare the antisymmetric part with the Gauss equation.
        lhs = plus(H[i,i,j,j], scale(-1,H[j,j,i,i]))
        rhs = scale(2,times(plus(lam[i],scale(-1,lam[j])),plus(one,times(lam[i],lam[j]))))
        assert lhs==rhs
    result = {'d': {(i,i):one for i in I}, 2:{(i,i):x for i,x in enumerate(lam)}, 3:T, 4:U}
    return {k:[(row,x) for row,x in A.items() if x!=zero] for k,A in result.items()}


model = build()


@cache
def contract(factors):
    a = t = u = 0
    pending = []
    for v in factors:
        k = 'd' if v[0]=='d' else len(v)
        a += k == 2
        t += k == 3
        u += k == 4
        pending.append((k, v[1:] if k=='d' else v))
    r = sum(z<0 for _,v in pending for z in v)
    power = ((a+u)%2, t%2)
    den = 12**((a+u)//2+t)*96**u
    factor = one
    for _ in range(t//2):
        factor = times(factor, X2)
    out = defaultdict(lambda: zero)

    def combine(left, labels, coeff):
        if not left:
            addr = tuple(labels[-i-1] for i in range(r))
            out[addr] = plus(out[addr], coeff)
            return
        def cost(pair):
            k,v=pair
            return len(model[k]) * 4**sum(x not in labels for x in v)
        k,v = min(left,key=cost)
        tail=left.copy()
        tail.remove((k,v))
        for idx,b in model[k]:
            new=labels.copy()
            if all(new.setdefault(i,j)==j for i,j in zip(v,idx)):
                combine(tail,new,times(coeff,b))
    combine(pending,{},factor)
    return power,den,{k:x for k,x in out.items() if x!=zero}


def apply(values, ids, alternate):
    if len(ids)<2:
        return values
    z=defaultdict(lambda: zero)
    for p in permutations(ids):
        inv=sum(x>y for i,x in enumerate(p) for y in p[i+1:])
        sign=(-1)**inv if alternate else 1
        for addr,c in values.items():
            b=list(addr)
            for i,j in zip(ids,p):
                b[i]=addr[j]
            l=tuple(b)
            z[l]=plus(z[l],scale(sign,c))
    return {k:v for k,v in z.items() if v!=zero}


def block_value(B):
    values=[contract(tuple(map(tuple,w))) for w in B['tensors']]
    p, = set(tag for tag,d,g in values)
    den=lcm(*(d for _,d,g in values))
    rows=[];s=0
    for count in B['shape']:
        rows.append(tuple(range(s,s+count)))
        s+=count
    columns=[tuple(r[j] for r in rows if j<len(r)) for j in range(max(B['shape'],default=0))]
    F=[]
    for entries in B['rows']:
        w=defaultdict(lambda:zero)
        for i,a,b in entries:
            _,d,g = values[i]
            for addr,x in g.items():
                w[addr]=plus(w[addr],scale((4*a+b)*(den//d),x))
        for r in rows:
            w=apply(w,r,False)
        for c in columns:
            w=apply(w,c,True)
        F.append(w)
    z=zero
    for j, (b0,b1,b2) in enumerate(B['matrices']):
        i=0
        while (i+1)*(i+2)//2<=j:
            i+=1
        h=j-i*(i+1)//2
        wt=(b0+2*b1+b2)*(1 if i==h else 2)
        z=plus(z,scale(wt,sum_sq(F[i],F[h])))
    if p[1]:
        z=times(z,X2)
    return scale(Q(1,4*(4*den)**2*12**p[0]),z)


def main():
    with Path(__file__).with_name('certificate.json').open(encoding='utf-8') as f:
        cert=json.load(f)
    E=[zero,zero]
    for block in cert['blocks']:
        s=block['side']
        E[s]=plus(E[s],block_value(block))
    P=sum(Q(c*(1,-8,16)[i]*comb(5,j),9*32)
          for i,row in enumerate(cert['positive']) for j,c in enumerate(row))
    assert E[0][1]==E[1][1]==0
    assert E[0][0]>0 and E[1][0]>0 and P!=0
    print("E0 =", E[0][0])
    print("E1 =", E[1][0])
    print("P  =", P)
    assert -3*E[0][0]+12*E[1][0]-2*P == 0
    print("S=3n orbit: -3 E0 + 12 E1 - 2 P = 0 exactly.")


if __name__=="__main__":
    main()

