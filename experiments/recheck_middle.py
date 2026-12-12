"""Independent finite check of the polynomial minorant and Kloosterman bounds.
Requires Python 3, NumPy and SymPy. Does not import the submitted scripts.
Uses reciprocal field polynomials, actual absolute traces and direct cyclic sums.
"""
from fractions import Fraction as Q
from math import isqrt
from collections import Counter
import numpy as np
import sympy as sp


def reciprocal(p, m):
    return sum(((p >> j) & 1) << (m-j) for j in range(m+1))


def field_cycle(m, p):
    q = 1 << m
    def mul(a, b):
        out = 0
        while b:
            if b & 1: out ^= a
            b >>= 1
            a <<= 1
            if a & q: a ^= p
        return out
    # Full nonzero cycle also certifies the field representation.
    for g in range(2, q):
        v = 1
        cycle = []
        visited = set()
        while v and v not in visited:
            cycle.append(v)
            visited.add(v)
            v = mul(v, g)
        if v == 1 and len(cycle) == q-1:
            return cycle, mul, g
    raise ValueError('no primitive element found')


def check_middle(m, p):
    q = 1 << m
    r = reciprocal(p, m)
    cycle, mul, g = field_cycle(m, r)
    def trace(a):
        acc = 0
        for _ in range(m):
            acc ^= a
            a = mul(a, a)
        assert acc in (0, 1)
        return acc
    signs = np.array([1-2*trace(x) for x in cycle], dtype=np.int64)
    # k=g^j and x=g^i, so k/x=g^(j-i).
    idx = np.arange(q-1)
    hist = Counter(int(np.dot(signs, signs[(j-idx) % (q-1)])) for j in range(q-1))
    assert sum(hist.values()) == q-1
    assert sum(k*v for k,v in hist.items()) == 1
    assert sum(k*k*v for k,v in hist.items()) == q*(q-1)-1
    parity = int(m % 2 == 0)
    eps = Q(1,q*isqrt(q)) + Q(1,q**4)
    upper = Q(5*parity,3)
    for k, count in hist.items():
        t = Q(k*k,q)
        w = t*(t-2)**2
        assert t <= 4
        if t > 2 and w > 4:
            root_up = Q(isqrt(w.numerator*10**18//w.denominator)+1,10**9)
            D = 4*root_up-4
        else:
            D = w
        residual = D-parity*(2*t*t+t)/3
        upper += Q(count,q)*(residual+eps*abs(residual))
    assert upper < Q(98,100)
    print(m, 'poly', r, 'generator', g, 'upper ceil/1e6', (upper*10**6).__ceil__())
    return (upper*10**6).__ceil__()


def check_polynomial():
    s = sp.symbols('s')
    coeff = [24000,83593,128880,140681,115422,68241,23532]
    P = sp.Poly(sum(c*sp.chebyshevu(2*j,s/2) for j,c in enumerate(coeff)),s)
    cut = sp.Rational(177,100)
    assert cut**3-2*cut-2 > 0
    for a,b,F in [(0,cut,-P),(cut,2,sp.Poly(10**6*(s**3-2*s-2)**2,s)-P)]:
        assert F.eval(a)>0 and F.eval(b)>0
        assert F.count_roots(a,b)==0
        print('minorant exact root count', a, b, 0)
    q = 8192
    bound = (1+Q(1,90*q)+Q(1,q**4))*(Q(976,1000)+Q(4,q)+Q(1,90))+Q(12,q)
    assert bound < Q(99,100)
    print('large q exact rational upper',bound,'approx',float(bound))
    q=32; N=q**5
    margin=Q(1,200)-Q(6,N)-Q(8,5*q**2)-Q(5,5*q**3)
    assert margin>Q(1,1000)
    print('C/N rational lower',margin)

if __name__ == '__main__':
    check_polynomial()
    expected = [937866,964331,975141,957450,957506,964499,961997,960129]
    got = [check_middle(m,p) for m,p in enumerate([37,67,131,285,529,1033,2053,4179],5)]
    assert got == expected
    print('ALL INDEPENDENT CHECKS PASSED')
