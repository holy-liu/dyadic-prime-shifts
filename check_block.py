"""Checks for FULL_BLOCK.md, BLOCK_RESPONSE.md and BLOCK_UPPER.md.

Run using Python 3.10+ with no third-party imports. The finite examples
exercise carries and exact coefficient identities, not asymptotic error rates.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import product, combinations
from math import factorial


def signs(k, l):
    """Two monomials for each cross difference, also marking the positions."""
    for i, j, s in product(range(1, k+1), range(k+1, l+1), (-1, 1)):
        yield i, j, s*(2**i), -s*(2**j)


def carry_check(k, l):
    low = range(1, k+1)
    high = range(k+1, l+1)
    within = {2**i-2**j for group in (low, high)
              for i in group for j in group if i != j}
    edges = list(signs(k, l))
    cross = {x+y for i, j, x, y in edges}
    assert len(cross) == 2*k*(l-k) and not cross.intersection(within)
    # Nonconstant weights on the marked edge.
    def m(i, j):
        return (2*i*i+11*i*j+7*j+5) % 37
    rows = Counter()
    for i, j in product(low, high):
        rows[i] += m(i, j)
        rows[j] += m(i, j)
    expected = {2**i-2**j: rows[i]+rows[j] for group in (low, high)
                for i in group for j in group if i != j}
    actual = Counter()
    boundary = Counter()
    for (i, j, a, b), (_, _, c, d) in product(edges, edges):
        h = a+b+c+d
        if h == 0:
            continue
        letters = (a, b, c, d)
        if any(x+y == 0 for x, y in combinations(letters, 2)):
            assert h in within
            actual[h] += m(i, j)
        if h not in within and h in letters:
            assert abs(h) in (2**k, 2**l)
            boundary[h] += 1
    assert actual == expected and boundary
    for degree in range(1, 40, 2):
        assert [(i, 2-i) for i in range(3)
                if (degree+1-i) % 2 == (degree-1+i) % 2 == 0] == [(0, 2), (2, 0)]
    separated = set()
    all_hits = Counter()
    for i, j, u, v in product(low, high, low, high):
        h = 2**i+2**u-2**j-2**v
        assert h < 0
        all_hits[h] += 1
        if i < u and j < v and min(u-i, j-u, v-j) >= 4:
            assert h not in cross and h not in within and h not in separated
            separated.add(h)
    assert separated and all(all_hits[x] == 4 for x in separated)
    print("Cross", len(cross), "within", len(within), "triple cases",
          sum(boundary.values()), "separated signs", 2*len(separated))


def polynomial_checks():
    # Clipped moments via exact integration of the polynomial tails.
    # For each polynomial P, integrate P(r) r over the whole axis and
    # P(c+s) s over s>0 against a rate-one exponential density.
    def values(coeff):
        raw = sum(a*factorial(i+1) for i, a in enumerate(coeff))
        shift = [sum(a * factorial(i)//factorial(j)//factorial(i-j)
                     * factorial(i-j+1)
                     for i, a in enumerate(coeff) if i >= j)
                 for j in range(len(coeff))]
        return raw, shift
    assert values((0,1)) == (2,[2,1])
    assert values((0,-1,1)) == (4,[4,3,1])
    assert values((0,-1,-1,1)) == (16,[16,13,5,1])
    for n in range(-121, 122):
        x = F(n, 7)
        f = max(-5, min(5, x))
        m, v = max(0, x-5), max(0, -x-5)
        assert x*f-f**2 == 5*(m+v) and x == f+m-v


def show(x, upper=False):
    y = x*10**10
    n = -(-y.numerator//y.denominator) if upper else y.numerator//y.denominator
    return f"{n//10**10}.{n%10**10:010d}"


def scalar():
    blo = sum(F(4, (2*i+1)*3**(2*i+1)) for i in range(26))
    bhi = blo + F(4, 53*3**53)*F(9,8)
    clo, chi = 5/bhi, 5/blo
    def expminus(x, degree):
        term = total = F(1)
        for i in range(1, degree+1):
            term *= -x/i
            total += term
        return total
    zlo, zhi = expminus(chi, 61), expminus(clo, 60)
    assert 0 < zlo <= zhi < 1
    c4 = 2 - zhi*(chi**3+5*chi**2+13*chi+16)/8
    assert c4 > F("1.40682") and c4**2/2 > F("0.98957")
    print("Fourth coefficient >", show(c4), "square cost >", show(c4**2/2))
    rho = F("0.4976203")
    upper = (1+rho)*bhi*zhi/4
    assert upper < F("0.01408676")
    assert F("0.01408676")+F("0.099749")/5 < F("0.0340367")
    t0 = bhi**2*(1-(1+clo/2)*zlo)
    a = 5*F("1.278488746030") - rho*(t0+F(25,8))
    g = 2/rho
    print("Upper cost <", show(upper, True), "signed threshold >", show(a))
    assert a > F("3.9538093") and g > F("4.019128")
    a, g, d = F("3.9538093"), F("4.019128"), F("3.8436242")
    assert 2*bhi*bhi < d
    assert a*a/d > F("4.06715")
    assert 2*a*g/d > F("8.2686") and g*g/d > F("4.2026")
    print("Positive squares >", show(a*a/d), show(2*a*g/d), show(g*g/d))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    carry_check(12, 25)
    polynomial_checks()
    scalar()
