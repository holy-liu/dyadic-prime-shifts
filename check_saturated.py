"""Rational checks for SATURATED_STARTS.md and SHARED_LABELS.md.

Python 3.10+ and NumPy, with assertions on. The checks do not
extrapolate from samples to a statement about the prime spectrum.
"""

from array import array
from fractions import Fraction as Q
from itertools import combinations, product
from math import comb


def radius():
    """One additional supporting line for the doubling polygon."""
    import numpy as np
    from check_far_phase import S, N, trig, ceil
    from check_bidirectional import SLOPES, TOPS, vertices
    assert N == 512 and S == 10**8
    c, s = trig()
    g = -2*c - np.roll(s, N)
    assert np.max(np.abs(g)) < 4*S
    v = np.zeros(N, dtype="int64")
    t = np.zeros(2*N, dtype="int64")
    for it in range(550):
        assert np.max(np.abs(v)) < 10**11
        t[::2] = v
        t[1::2] = ceil(v + np.roll(v, -1), 2)
        t += g
        w = np.maximum(t[:N], t[N:])
        if it == 549:
            upper = (w-v).max() + ceil(120*S, 8*(2*N)**2)
            assert upper < 10001*S//10000
        v = ceil(w+v, 2)
        v -= v[0]

    assert all(abs(y) < Q(1, 2) for x, y in vertices())
    lines = [(1, 0, 0), (-2, 0, 1), (0, -1, 0), (-20000, 10000, 10001)]
    lines += [(100*a, 10000, p) for a, p in zip(SLOPES, TOPS)]
    corners = set()
    for (a, b, p), (c, d, r) in combinations(lines, 2):
        det = a*d-b*c
        if det:
            x, y = Q(p*d-r*b, det), Q(a*r-p*c, det)
            if all(i*x+j*y <= k for i, j, k in lines):
                corners.add((x, y))
    maximum = max(x*x+y*y for x, y in corners)
    assert maximum < Q(".25001")
    print("Support upper in 1e-8 units, vertices, radius squared", upper,
          len(corners), maximum)


def spectral():
    m, a = Q(".25001"), Q(".35435")
    l, b = Q(".727"), Q(".281")
    v = Q(".638")
    assert v < b*(1+2*v)
    assert m < (2*l-b)*(1-2*m)
    # Multiply the bound for r=-u >= m by 2m (1-2r).
    def h(r):
        return (1-2*r)*(l*(m+r)**2-2*m*b*r)-2*m*r*r
    row = [Q(".00006330366867986"), Q(".5708152972984"),
           -Q("1.76471254"), Q("1.454")]
    for i in range(4):
        assert h(a-i) == sum(c*i**k for k, c in enumerate(row))
    assert min(row[0], row[1]+row[2]*(a-m), row[3]) > 0
    beta = Q("1.304")
    save = sum(t*(1-t)/(3+6*t)/phi for t, phi in
               [(Q(1, 4), 2), (Q(1, 16), 4), (Q(2, 9), 6)])
    c = l*(Q(".69315")+Q("3.416")*beta)-b*beta+(beta-1)/3-save
    assert c < Q("3.45")
    assert 2*Q(".69315")+Q("3.416")*beta < Q("5.841")
    print("Resolvent cost below", c, "< 3.45")
    a, y = Q(".31"), Q(".036")
    assert (a-y)**2 > Q("3.45")*(a-3*a*a)
    assert Q(69, 227) < Q(".304")


def bernstein(k, error):
    """Check error >= (3-4t)t^k + (k-3-(k-4)t)t^(2k) on [0,1].

    Degree 2k+1. For q=1-t the substitution t=z/(1+z)
    gives the Bernstein coefficients after division by binom(n,j).
    Subdivisions use only integer addition and shifts.
    """
    n = 2*k+1
    def choose(i, j):
        return comb(i, j) if 0 <= j <= i else 0

    def value(i):
        return (3*choose(k, i-k) - choose(k, i-k-1)
                + (k-3)*(i == 2*k) + (i == n))
    # Check the coefficients independently by exact interpolation.
    for i in range(n+1):
        assert (sum(value(j)*i**j for j in range(n+1)) ==
                (3-i)*i**k*(1+i)**k + (k-3+i)*i**(2*k))
    from math import lcm
    factor = lcm(*(comb(n, j) for j in range(n+1)))
    a = [error.numerator*factor -
         error.denominator*value(i)*(factor//comb(n, i)) for i in range(n+1)]

    def test(row, depth):
        if min(row) >= 0:
            return 1, depth
        assert depth < 22 and row[0] >= 0 and row[-1] >= 0
        left, right = [], []
        while row:
            shift = len(row)-1
            left.append(row[0] << shift)
            right.append(row[-1] << shift)
            row = [x+y for x, y in zip(row, row[1:])]
        a, d = test(left, depth+1)
        b, e = test(right[::-1], depth+1)
        return a+b, max(d, e)

    print("Exponent, leaves and depth", k, *test(a, 0))

def populations():
    N, scale = 100000, 10**14
    ends = [29*N//5, 146*N//25]
    top = max(ends)
    last = array("Q", [scale])*(top+1)
    result = {i: [Q(1)] for i in ends}
    for k in range(2, 6):
        curr = array("Q", [0])*(top+1)
        value = 0
        for j in range((k-1)*N, top-N):
            value += (last[j+1]+j-1)//j
            curr[j+N+1] = value
        for i in ends:
            result[i].append(Q(curr[i], scale))
        last = curr
    return list(result.values())


CASES = [
    (20, ".00018", ".307006", "3.25648", "3.2571", ".000241", ".0000507", "14.86"),
    (64, ".000000001", ".304723", "3.279", "3.2795", ".000813", ".0006609", "46.63"),
]


def margins():
    C, D = Q("3.45"), Q("5.841")
    loss = Q(".722")
    assert 1 < 2*Q(".693147")*loss
    for case, data in zip(CASES, populations()):
        k = case[0]
        eps, a, raw, eq, r1, r2, cost = map(Q, case[1:])
        bernstein(k, eps)
        d = 3+1/C-D/(C*C*(k-4))
        assert d > 0 and d*a*a > a+eps and 2 < Q(".178")*C*d
        assert sum(data) < raw and 2*sum(data[::2]) < eq
        assert min(1-raw*a-r1, 1-eq*a-r2) > 0
        assert cost > loss*(k+Q(".178")*max(raw, eq))
        print("k, total upper, twice odd upper, area bound", k,
              sum(data), 2*sum(data[::2]), a)


def shared():
    """Check the two signs and the common-label charges on a cyclic set."""
    modulus = 9
    bands = [(1, 2), (3, 4)]
    shifts = [[pow(2, i, modulus) for i in band] for band in bands]
    f = [Q(i % 4, 3) for i in range(modulus)]
    F = [Q(2*(i*i % 7 == 1)) for i in range(modulus)]
    vertices = range(modulus)

    def avg(t):
        row = list(t)
        return sum(row)/len(row)

    def band(H, sign, s):
        return [avg(H[(m-sign*u) % modulus] for u in shifts[s]) for m in vertices]

    def T(H):
        return [avg(H[(n+s*(j-i)) % modulus]
                    for s, i, j in product([-1, 1], *shifts)) for n in vertices]

    def dot(a, b):
        return avg(x*y for x, y in zip(a, b))

    x, y = dot(f, T(f)), dot(f, T(F))
    count = 0
    for sign in [-1, 1]:
        A, B = (band(f, sign, s) for s in range(2))
        U, V = (band(F, sign, s) for s in range(2))
        assert dot(A, B) == x and dot(A, V) + dot(B, U) == 2*y
        D = (dot(U, U) + dot(V, V))/2
        for G in product([0, 1], repeat=modulus):
            q = [Q(sum(G[(n+sign*u) % modulus] != s
                       for s in range(2) for u in shifts[s]), 4) for n in vertices]
            assert x <= 2*dot(f, q)
            b = dot(F, q)
            assert max(Q(0), y-b)**2 <= D*dot([a*a for a in f], q)
            for n in vertices:
                ok = [Q(sum(G[(n+sign*u) % modulus] == s for u in shifts[s]), 2)
                      for s in range(2)]
                assert ok[0]*ok[1] <= (1-q[n])**2
            count += 1
    print("Shared label tests", count)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    radius()
    spectral()
    margins()
    shared()
