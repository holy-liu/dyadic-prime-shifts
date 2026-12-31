"""Exact finite checks for the periodic prime spectrum. Python 3.10+."""

from fractions import Fraction as Q
from itertools import combinations
from math import lcm


def entropy_bound(n=8192, terms=24):
    # log(2) = 2 atanh(1/3), using a geometric majorant on the rest
    upper = sum(Q(2, (2*i + 1)*3**(2*i + 1)) for i in range(10))
    upper += Q(2, 21*3**21)*Q(9, 8)
    assert upper < Q(693148, 10**6)
    den = [(2*j + 1)*(2*j + 2) for j in range(terms)]
    scale = lcm(*den)
    smallest = Q(2)
    for i in range(n):
        # Lower bound for (1 - F)/r^2 on [i/n, (i+1)/n].
        a, b = 2*i*i, n*(n+i+1)
        num, power = 0, 1
        for d in reversed(den):
            num = num*a + (scale//d)*power
            power *= b
        val = Q(2*n*n*num*10**6, scale*power*693148)
        smallest = min(smallest, val)
    assert smallest > Q(9412, 10000)
    print('entropy slope exceeds', (10**8*smallest)//1 / 10**8)


def vertices(lo, hi):
    # Both coordinates in units of 1/10000.
    lines = [(1, 0, 1332), (1, 0, 2000), (0, 1, lo), (0, 1, hi),
             (1, -1, 0), (1, 1, 2500), (1, -2, -500), (0, 1, 1000)]
    pts = set()
    for (a, b, c), (d, e, f) in combinations(lines, 2):
        det = a*e - b*d
        if det:
            s, u = Q(c*e-b*f, det), Q(a*f-c*d, det)
            if 1332 <= s <= 2000 and lo <= u <= min(hi, s):
                pts.add((s/10000, u/10000))
    assert len(pts) == 7
    return sorted(pts)


def cells(s, u):
    d, l, r, h = s-u, s+u, s+Q(3, 10), s+Q(3, 10)-2*u
    points = sorted({Q(0), Q(1, 4), Q(1, 2), d, l, h, r})
    rows = []
    for a, b in zip(points, points[1:]):
        x = (a+b)/2
        rows.append((4*(b-a), x > Q(1, 4), int(x < l), int(x < d or h < x < r)))
    for j in (0, 1):
        assert sum(row[0] for row in rows if row[1] == j) == 1
        assert sum(row[0]*row[2+j] for row in rows) == 4*(s+u)
    return rows


def tangent(k, n):
    # Intersection of tangents at parameters k/n and (k+1)/n.
    a, b = Q(k, n), Q(k+1, n)
    x, y = (1-a*b)/(1+a*b), (a+b)/(1+a*b)
    for t in (a, b):
        assert (1-t*t)*x+2*t*y == 1+t*t
    return x, y


def quadratic(t, w):
    if t >= 2*w:
        return t-w
    return t*t/(4*w)


def records(n=64):
    directions = [tangent(k, n) for k in range(n)]
    for lo, hi, lam, v, upper in [(0, 1000, Q(3, 2), Q(2, 5), Q(632, 1000)),
                                   (1000, 2000, Q(17, 20), Q(9, 20), Q(636, 1000))]:
        vals = []
        for s, u in vertices(lo, hi):
            intervals = cells(s, u)
            for direction in directions:
                total = 4*lam*u
                for length, high, i, j in intervals:
                    w = Q(941, 1000)*lam*(v*i+(1-v)*j)
                    total += length*quadratic(direction[high], w)
                vals.append(total**2/2)
        assert max(vals) < upper
        print('u range', lo, hi, 'checks', len(vals),
              'upper bound', (1 + (10**8*max(vals))//1) / 10**8)


def costs():
    m = Q(638, 1000)
    assert 2 - 2*Q(941, 1000)*m == Q(799284, 10**6) < Q(4, 5)
    assert Q(240001, 100000)*Q(83323, 100000) < 2
    assert Q(6*1332, 10000) < 1
    t = Q(125, 256)
    L, M = m*(1+t*t), 2*m*t
    assert L+M > Q(14, 10)
    assert L > M > 0
    assert Q(2048, 1000)*L-M < Q(99511, 100000)
    print('center cost', Q(2048, 1000)*L-M, 'mixed coefficient', M)


def example():
    from math import isqrt
    p = 1049791
    i, k, j, l = 4, 2, 8, 10
    d, e = 2**j - 2**i, 2**l - 2**k
    assert (j-i) % 12 == 4 and (l-k) % 12 == (-4) % 12
    assert d+e == (2**l - 2**i) + (2**j - 2**k)
    values = (p, p+d, p+e, p+d+e)
    for n in values:
        assert 2**20 <= n < 2**21 and n % 30 == 1
        assert all(n % t for t in range(2, isqrt(n)+1))
    print('four primes', values)


if __name__ == '__main__':
    entropy_bound()
    records()
    costs()
    example()
