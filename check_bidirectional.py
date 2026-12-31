"""Exact finite checks for the estimate with two positive differences.

Python 3.10+ and NumPy, with assertions on. Run from the repository root.
The sieve application and limits are written arguments.
"""

from fractions import Fraction as F
from itertools import product
from collections import Counter
from math import prod

SLOPES = [80, 52, 22, -18, -95]
TOPS = [8001, 6149, 5126, 4716, 6034]


def support():
    import numpy as np
    from check_far_phase import S, N, trig, ceil
    assert N == 512 and S == 10**8
    c, s = trig()
    for a, p in zip(SLOPES, TOPS):
        g = ceil((-np.roll(c, N) if a >= 0 else c)*a-100*np.roll(s, N), 100)
        v = np.zeros(N, dtype='int64')
        t = np.zeros(2*N, dtype='int64')
        for it in range(350):
            assert np.max(np.abs(v)) < 10**11
            t[::2] = v
            t[1::2] = ceil(v+np.roll(v, -1), 2)
            t += g
            w = np.maximum(t[:N], t[N:])
            if it == 349:
                upper = (w-v).max()+ceil(80*S, 8*(2*N)**2)
                assert upper*10000 < p*S
                print('Slope numerator', a, 'upper in 1e-8 units', upper)
            v = ceil(w+v, 2)
            v -= v[0]


def vertices():
    # Ax+By <= C for all lines. Walk in order of outward normals.
    top = [(100*a, 10000, p) for a, p in zip(SLOPES, TOPS)]
    lines = [(1, 0, 1)] + top + [(-2, 0, 1)]
    lines += [(a, -b, p) for a, b, p in top[::-1]]
    v = []
    for (a, b, p), (c, d, q) in zip(lines, lines[1:]+lines[:1]):
        det = a*d-b*c
        assert det > 0
        x, y = F(p*d-q*b, det), F(a*q-c*p, det)
        assert all(t*x+u*y <= w for t, u, w in lines)
        v.append((x, y))
    return v


def energy(a, b):
    x, r = a
    y, s = b
    return (F(386, 1000)*((x+y)**2+(r+s)**2)
            + 2*((x*y+r*s)**2-(x*s-y*r)**2))


def triples(row):
    a, b = row
    return a, tuple((x+y)/2 for x, y in zip(a, b)), b


def bern(lines):
    return [[a, 2*b-(a+c)/2, c] for a, b, c in lines]


def verify_edge(e, f, depth=0):
    assert depth <= 14
    abc = triples(e)
    xyz = triples(f)
    values = [[energy(a, b) for b in xyz] for a in abc]
    coeff = bern(zip(*bern(values)))
    if min(min(row) for row in coeff) > 0:
        return 1, depth
    assert min(min(row) for row in values) > 0
    n, d = 0, 0
    for i, j in product(range(2), repeat=2):
        k, m = verify_edge(abc[i:i+2], xyz[j:j+2], depth+1)
        n += k
        d = max(d, m)
    return n, d


def polygon():
    v = vertices()
    edges = list(zip(v, v[1:]+v[:1]))
    results = [verify_edge(e, f) for e, f in product(edges, repeat=2)]
    print('Polygon vertices, certified rectangles, maximum depth',
          len(v), sum(n for n, _ in results), max(m for _, m in results))

SCALE = 10000


def halves(r, w, u):
    assert r == 6 and w % 2 == 0 and 9*(u+w-SCALE) > SCALE and 3*u > SCALE
    slack = w+u-SCALE
    seen = 0

    def test(lo, hi):
        nonlocal seen
        seen += 1
        for i in range(r):
            b = 3 if i % 2 == 0 else 2
            hi[i] = min(hi[i], (SCALE-sum(lo[:i])+b-1)//b)
            if i:
                hi[i] = min(hi[i], hi[i-1])
            if hi[i] < lo[i]:
                return
        n = next((i for i in range(r) if hi[i] <= slack), r)
        if n == 0:
            return
        ranges = []
        for pos in product(range(3), repeat=n):
            totals = [0, 0, 0]
            for i, x in enumerate(pos):
                totals[x] += hi[i]
            if totals[0] <= u:
                ranges.append((totals[1], w-totals[2]))
        reach = 0
        for x, y in sorted(ranges):
            if x > reach:
                break
            reach = max(reach, y)
            if reach >= w//2:
                return
        k = max(range(n), key=lambda i: hi[i]-lo[i])
        m = (lo[k]+hi[k])//2
        assert lo[k] < m < hi[k], (lo, hi)
        up = lo.copy()
        for j in range(k+1):
            up[j] = max(up[j], m)
        test(up, hi.copy())
        hi[k] = m
        test(lo, hi)

    test([0]*r, [SCALE-w]*r)
    print('Visited boxes', seen)
    return seen


def verify(level, alpha, W, U, cells):
    w, u = F(W, SCALE), F(U, SCALE)
    d, t = F(level, 1000), F(7, 32)
    assert d*w > F(1, 3)+F(2, 10**7)
    margins = (1-d*(1+w), 2-d*(2+3*u)-t*alpha, 2-d*(2+2*t+u*(3-4*t)))
    assert min(margins) > F(15, 100000)
    print('Level', d, 'slack', margins, 'pair coefficient', 2/d)
    assert halves(6, W, U) == cells
    return 2/d


def fourth(q):
    # Local character sum for D_1 + D_2.
    a = [1]
    while (j := a[-1]*2 % q) != 1:
        a.append(j)
    primes = [p for p in range(2, q+1)
              if q % p == 0 and all(p % m for m in range(2, p))]
    assert prod(primes) == q and q % 2 == 1
    phi = prod(p-1 for p in primes)
    hist = Counter((i+j) % q for i in a for j in a)

    def ramanujan(k):
        return prod(p-1 if k % p == 0 else -1 for p in primes)

    total = sum(x*y*ramanujan(v-u) for u, x in hist.items() for v, y in hist.items())
    return F(total, len(a)**4 * phi**2)


def constants():
    from check_fixed_corners import prime_orders, D, ceildiv, order_bound, log_bounds
    groups = [(3, 2), (5, 4)]+[(p, t) for p, t, _ in prime_orders()]
    data = [(p, t, ceildiv(D, p-2)) for p, t in groups]
    c = D
    for p, _ in groups:
        c -= c//(p-1)**2
    bound = order_bound(data, 2)*F(c, D)**2
    beta = F('1.304')
    assert bound < beta**2
    mods = [3, 5, 7, 15, 21, 31, 17, 11, 13, 33, 35, 39, 51, 73, 85, 93, 105, 127, 255]
    assert len(set(mods)) == len(mods)
    gamma = 1+sum(fourth(q) for q in mods)
    assert gamma > F('1.0524')
    low = verify(588, F(2501, 10000), 7000, 4360, 365)
    high = verify(583, F(5001, 10000), 7150, 4140, 511)
    assert (low+high)/2 < F('3.416')
    assert log_bounds()[1] < F('0.69315')
    gain = F('1.0524') - F('0.386')*(F('0.69315') + F('1.416')*beta)
    assert gain == F('0.072108996')
    print('Beta squared below', beta**2, 'fourth lower in millionths', (10**6*gamma)//1)
    print('Lower margin', gain)


def example():
    from math import isqrt

    def least(n):
        return next((p for p in range(2, isqrt(n)+1) if n % p == 0), n)

    X = 1 << 22
    shifts = {2**v-2**u for u, v in product((1, 3), (6, 8))}
    assert shifts == {62, 254, 56, 248}
    seen = set()
    for m, a in product((510861, 580845), (11, 13)):
        y = m*a
        p, q = y-254, y+56
        assert X < p < q < 2*X
        assert least(p) == p and least(q) == q
        roots = {p+h for h in shifts}
        assert y in roots and len(roots) == 4
        assert all(least(n) < isqrt(X) for n in roots)
        assert not seen.intersection(roots | {p, q})
        seen.update(roots | {p, q})
        for n in roots:
            assert p+q-n in roots
            entries = {n+sign*h for sign, h in product((-1, 1), shifts)}
            assert {p, q} <= entries and len(entries) == 8
            assert all(least(r) < isqrt(X) for r in entries-{p, q})
        print('Multiplier, factor, endpoints, origins', m, a, p, q, sorted(roots))


if __name__ == '__main__':
    support()
    polygon()
    constants()
    example()
