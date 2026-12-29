"""Exact checks of the two reciprocal estimates and the divisor region."""
from fractions import Fraction as F
from itertools import combinations, product
from math import gcd, lcm


def vertex(rows):
    rows = [list(map(F, r)) for r in rows]
    for i in range(4):
        k = next((j for j in range(i, 4) if rows[j][i]), None)
        if k is None:
            return None
        rows[i], rows[k] = rows[k], rows[i]
        pivot = rows[i][i]
        rows[i] = [x/pivot for x in rows[i]]
        for j in range(4):
            if j != i:
                rows[j] = [a-rows[j][i]*b for a, b in zip(rows[j], rows[i])]
    return tuple(r[-1] for r in rows)


def polytope(spectral):
    # The rows encode linear inequalities in u, v, w, a, in that order.
    rows = [(-1, 1, 0, 0, 0), (12, 0, 12, 0, 7), (12, 12, 24, 0, 13),
            (-1, -1, -1, 0, -1), (0, 0, -1, 0, 0),
            (1, 0, 0, -3, 0), (-1, 0, 0, 2, 0)]
    rows.append((0, 0, 0, 4, 1) if spectral else (0, 0, 0, -4, -1))
    def keep(x):
        return all(sum(z*a for z, a in zip(x, r)) <= r[-1] for r in rows)
    return {p for four in combinations(rows, 4) if (p := vertex(four)) and keep(p)}


def exponents():
    for spectral in (False, True):
        pts = polytope(spectral)
        bound = set()
        for u, v, w, a in pts:
            s = u+v
            t = u-a
            k = s+w-1
            assert 0 <= k <= F(1, 12) and a >= F(11, 72)
            assert t-v <= -F(1, 36) and 0 < t+2*a-v <= 2*a
            assert 3*v/2+u/3 <= F(143, 144)
            assert s-(a+k)/2 <= F(139, 144) and s-u/2 <= F(13, 16)
            if spectral:
                h = F(2, 3)
                val = (3*(s+a)/4 + max(0, h+k-3*a)*F(1, 8)
                       + F(7, 128)*max(0, s-5*a))
                assert val <= 1-F(13, 128)*(F(1, 4)-a)
            else:
                assert t+k-v <= -F(1, 12)
                first = 1-w-s+v+3*(k+t)/4+v/4+a/2
                second = 1-w-s+v+3*(k+t)/4+a
                assert second <= F(191, 192)
                val = max(first, second)
            assert val <= 1
            if val == 1:
                assert s == F(13, 12) and w == 0 and a == F(1, 4)
                bound.add((u, v, w, a))
        assert bound
        print("Spectral" if spectral else "Fourth moment",
              "vertices", len(pts), "equality vertices", len(bound))
    assert F(13, 24)-F(7, 13) == F(1, 312)
    assert F(11, 24)**2 == F(121, 576) < F(36, 169)
    assert F(-1, 4)+F(3, 2)*F(7, 64) == -F(11, 128)


def arithmetic():
    tests = 0
    for m, n, j, k, h in product(range(1, 15), range(1, 15), range(1, 8),
                                  range(1, 8), (1, -2, 12, 455, 2431)):
        d = gcd(m, n)
        b = h*(j*n-k*m)
        assert gcd(b, m*n) <= d*d*gcd(h*j, m//d)*gcd(h*k, n//d)
        tests += 1
    print("GCD tests", tests)
    count = 0
    for q, c in product(range(2, 130), repeat=2):
        if gcd(q, c) == 1:
            assert (c*pow(c, -1, q)+q*pow(q, -1, c)-1) % (c*q) == 0
            count += 1
    print("Reciprocity tests", count)


def divisor_main():
    # Count exact pairs over a full period for several signed weights.
    x = 12
    den = lcm(*range(1, x+1))
    a = [(d*d*31+9) % 19-9 for d in range(x+1)]
    b = [(d*7+3) % 13-6 for d in range(x+1)]
    f = [sum(a[d] for d in range(1, x+1) if n % d == 0) for n in range(den)]
    g = [sum(b[d] for d in range(1, x+1) if n % d == 0) for n in range(den)]
    for h in (-128, -41, -6, 0, 1, 32, 100):
        lhs = sum(v*g[(n+h) % den] for n, v in enumerate(f))
        rhs = sum(a[d]*b[e]*(den//lcm(d, e))
                  for d in range(1, x+1) for e in range(1, x+1)
                  if h % gcd(d, e) == 0)
        assert lhs == rhs
    print("Complete periods 7, length", den)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    exponents()
    arithmetic()
    divisor_main()
