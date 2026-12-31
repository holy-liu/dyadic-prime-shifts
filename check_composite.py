"""Exact arithmetic for the two cutoffs in COMPOSITE_COLUMNS.md.

The checks cover finite identities and integral bounds. They do not estimate
the signed correlation of shifted divisor sums.
"""

from itertools import product
from math import isqrt

from check_rectangles import F, UNIT, log_bounds, log_interval, triple, up


def four(z, b, steps):
    """Upper rectangles for the unsymmetrized four-prime integral."""
    scale = 6000 * steps
    last = 1 - 3 * b
    assert 4*b > 1 and z < last < b
    start, stop, threshold = (int(a*scale) for a in (z, last, b))
    assert [F(i, scale) for i in (start, stop, threshold)] == [z, last, b]
    step = (stop-start)//steps
    assert start + steps*step == stop
    total = 0
    for u in range(start, stop, step):
        width = scale-u-3*threshold
        assert width > 0
        # At this u, integrate b <= v <= (1-u)/3.
        s, t = 3*steps*scale, 3*steps*u
        row = 0
        for j in range(steps):
            v = 3*steps*threshold+j*width
            assert t < v and 3*v <= s-t
            upper = log_bounds(s-t-2*v, v)[1]
            row += up(upper*s**3, t*v*(s-t-v))
        total += row*width
    return (last-z)*total/(steps*steps*UNIT*3*scale)


def margins():
    z, b, half = F(1, 8), F(11, 40), F(1, 2)
    assert half/z == 4 and 1 < (half-b)/z < (half-z)/z == 3
    assert z+4*b > 1 and 4*b > 1 and z+3*b < 1
    f = 4*log_interval(half/z-1)[0]
    g = 2*log_interval(b*(half-z)/(z*(half-b)))[1]
    t = triple(z, b, True, 32768)/2 + triple(b, F(1, 3), False, 32768)
    q = four(z, b, 128)/2
    c = f-g-4*(t+q)
    print("four-factor cost upper (millionths)", -((-4*q*10**6)//1))
    print("one-sided lower (millionths)", (c*10**6)//1)
    assert c > F(228, 1000)
    assert F(228, 1000)**2 == F(51984, 10**6)
    assert F(228, 1000)**2 > F(4575321, 10**8)


def factor_list(n):
    a = []
    for p in range(2, isqrt(n)+1):
        while n % p == 0:
            a.append(p)
            n //= p
    if n > 1:
        a.append(n)
    return a


def mu(n):
    a = factor_list(n)
    return (-1)**len(a) if len(a) == len(set(a)) else 0


def divisor_checks():
    # Include multiplicities in Omega and include m divisible by the mark.
    count = central = repeated = dominant = 0
    for d in (6, 11, 17, 29, 43):
        for x in range(d*d+1, 2*d*d+1):
            primes = factor_list(x)
            factors = [j for j in range(1, d+1) if x % j == 0]
            h = sum(mu(j) for j in factors)
            for low, high in ((2, d), (3, d//2), (5, d-1)):
                marks = [p for p in set(primes) if low <= p <= high]
                for weight in (lambda p: 1, lambda p: p % 3 - 1):
                    l = sum(weight(p)*mu(j//p) for p in marks
                            for j in factors if j % p == 0)
                    r, z = (-h, -l) if len(primes) >= 3 else (0, 0)
                    j = int(len(primes) == 2 and primes[0] > d)
                    s = (weight(primes[0]) if len(primes) == 2 and
                         low <= primes[0] <= high else 0)
                    assert r == int(len(primes) == 1) + j - h
                    assert z == s-l
                    count += 1
                    repeated += len(set(primes)) < len(primes)
                    if len(primes) >= 3 and x//primes[-1] <= d:
                        assert r == z == 0
                        dominant += 1
                    if len(primes) == 3 and len(set(primes)) == 3 and primes[-1] <= d:
                        assert r == 2 and z == -sum(weight(p) for p in marks)
                        central += 1
    assert min(central, repeated, dominant) > 0
    print("identities, repeated, dominant, central", count, repeated, dominant, central)


def determinant_checks():
    vectors = [(0, 0), (2, -3), (2, -2), (1, -2), (-2, 1), (1, 0)]

    def wedge(x, y):
        return x[0]*y[1]-x[1]*y[0]

    def shear(x):
        return x[0], 2*x[1]+3*x[0]

    n = 0
    for a, b, c, d in product(vectors, repeat=4):
        assert wedge(shear(a), shear(c)) == 2*wedge(a, c)
        m = [[a[i]*b[j]+c[i]*d[j] for j in range(2)] for i in range(2)]
        assert wedge(m[0], m[1]) == wedge(a, c)*wedge(b, d)
        n += 1
    print("two-row determinants", n)


if __name__ == "__main__":
    margins()
    divisor_checks()
    determinant_checks()
