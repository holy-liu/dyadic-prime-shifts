"""Exact checks for the grouped-frequency extension to cutoff 6/11."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, product
from math import gcd
from check_ellipse import estimate, fixed, bernstein_minimum
from check_region import vertex


def region(lo, hi):
    # Coordinates u,v,w,a. Replace log_X r <= k by k in the lower bound
    # for a.  The relaxed region contains the actual parameter set.
    rows = [(-1, 1, 0, 0, 0), (22, 0, 22, 0, 13), (0, 0, -1, 0, 0),
            (-1, -1, -1, 0, -1), (11, 11, 22, 0, 12),
            (0, -1, -1, -3, -1), (-1, 0, 0, 2, 0),
            (0, 0, 0, -1, -lo), (0, 0, 0, 1, hi)]
    def test(p):
        return all(sum(x*y for x, y in zip(p, r)) <= r[-1] for r in rows)
    return {p for four in combinations(rows, 4)
            if (p := vertex(four)) and test(p)}


def exponents():
    cut = (F(0), F(2, 9), F(3, 11), F(1))
    h = F(6, 11)
    for i in range(3):
        pts = region(cut[i], cut[i+1])
        eq = 0
        assert pts
        for u, v, w, a in pts:
            s, t = u+v, u-a
            k = s+w-1
            assert 0 <= k <= F(1, 11) and a >= F(5, 33)
            assert t-v <= -F(1, 66) and 0 < t+2*a-v <= 2*a
            assert 3*v/2+u/3 <= 11*s/12
            assert s-(a+k)/2 <= F(32, 33) and s-u/2 <= F(9, 11)
            if i == 0:
                e = (3*(s+a)/4 + max(F(0), h+k-3*a)/8
                     + F(7, 128)*max(F(0), s-5*a))
                assert e <= 3*(F(12, 11)+F(2, 9))/4 < 1, (u, v, w, a, e)
            elif i == 1:
                assert k-a/2 <= -F(2, 99)
                e = (3*(s+a)/4-k/4+max(F(0), h-2*a)/8
                     + F(7, 128)*max(F(0), 2*t-k-3*a))
                assert e <= s/2 + F(5, 11)-F(29, 128)*(F(3, 11)-a)
            else:
                assert k+t-v <= -F(1, 11)
                e1 = 1-w-s+v+3*(k+t)/4+v/4+a/2
                e2 = 1-w-s+v+3*(k+t)/4+a
                assert e1 <= (1+3*s-F(3, 11))/4
                assert e2 <= (1+11*s/4)/4
                e = max(e1, e2)
            assert e <= 1
            if e == 1:
                assert s == F(12, 11)
                eq += 1
        print("Range", i+1, "vertices", len(pts), "at one", eq)


def supported(u, s):
    d = 1
    while (g := gcd(u, s)) > 1:
        d *= g
        u //= g
    return d


def counts():
    checked = large = 0
    for m in (3, 7, 12, 19, 27):
        k = int(m**0.5)
        for x, y in product(range(m, 2*m), repeat=2):
            g = gcd(x, y)
            coeffs = Counter(a*y-b*x for a, b in product(range(k, 2*k), repeat=2))
            for u, mult in coeffs.items():
                if u == 0:
                    continue
                assert (mult-1)*max(x, y) <= g*(k-1)
                d = supported(abs(u), x*y)
                assert d == g*supported(abs(u)//g, x*y)
                large += d > gcd(u, x*y)
                r = d//g
                r //= supported(r, g)
                assert r == supported(r, (x//g)*(y//g))
                for a in range(k, 2*k):
                    if (a*y-u) % x:
                        continue
                    assert supported(r, a*y//g) == r
                    checked += 1
    assert large > 0
    print("Determinant tests", checked, "full part exceeds gcd", large)


def column():
    # Test the inverted Hecke relation and the factorization of P^2.
    def prime_power(p, a):
        x, y = 1, p % 11-5
        for _ in range(a):
            x, y = y, (p % 11-5)*y-x
        return x

    def eigen(n, mu=False):
        val = 1
        p = 2
        while p*p <= n:
            a = 0
            while n % p == 0:
                n //= p
                a += 1
            if a:
                val *= (-int(a == 1) if mu else prime_power(p, a))
            p += 1
        if n > 1:
            val *= (-1 if mu else prime_power(n, 1))
        return val

    for h, v in product(range(1, 81), repeat=2):
        rhs = sum(eigen(e, True)*eigen(h//e)*eigen(v//e)
                  for e in range(1, gcd(h, v)+1) if gcd(h, v) % e == 0)
        assert rhs == eigen(h*v)
    for n in range(1, 25):
        b = [0]+[(u**3+2*n*u) % 13-6 for u in range(1, n+1)]
        lhs = sum(b[u]*eigen(u) for u in range(1, n+1))**2
        rhs = sum(b[q*v]*b[q*w]*eigen(v*w) for q in range(1, n+1)
                  for v, w in product(range(1, n//q+1), repeat=2))
        assert lhs == rhs
    print("Hecke inversion tests 6400, column squares 24")


def tail():
    base, h, j, _ = estimate(16384, 10**24, 96500)
    b, r = F("0.033191792"), F("0.48822932")
    assert h == F("10.0965") and base > b and j < F("0.382476497")
    assert F(1, 2)-1/(22*h*F("0.382476497")) < r
    k = F("0.400274")
    linear = b+F(5, 2)-r*(1+k*h/4)**2/(2*k)
    zero = b+F(5, 2)-r*h/2
    assert linear > F("0.06842290") and zero > F("0.06848812")
    u, v = F("0.401912"), F("0.064922")
    d = r*h*h/8
    floor = bernstein_minimum(
        [b+F(5, 2), -r*h/2-u*d, u*d-v*d*d, 2*v*d*d, -v*d*d], 512)
    assert floor > F("0.06728555")
    print("J < 0.382476497, r < 0.48822932")
    print("Lower bounds >", fixed(zero), fixed(linear), fixed(floor))
    print("Conditional margin >", fixed(linear-F("0.0340367")))


if __name__ == "__main__":
    exponents()
    counts()
    column()
    tail()
