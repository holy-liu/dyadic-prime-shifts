"""Rational checks for truncation at a prescribed difference."""
from fractions import Fraction as F
from itertools import product
from math import gcd, isqrt, prod

from check_critical import blocks, logarithm, unitary


def check_rates():
    l2, u2 = logarithm(F(2))
    ls, _ = logarithm(F(13, 10))
    lr, _ = logarithm(F(8, 3))
    assert F("0.693147") < l2 < u2 < F("0.693148")
    assert F("0.262364") < ls and F("0.980829") < lr
    d = F("1.0204")
    gain = F(25, 2551)
    assert 4-3*d-F("1.325")*u2 > F("0.02037")
    assert 1-d*F("1.3001")+F("1.324")*ls > F("0.02074")
    assert (F(25, 9)-F("0.0009"))*lr-F(8, 3)-F("0.0001") > F("0.056")
    assert 2*F(25, 9)*l2-F("16.001")/5 > F(1, 5)
    assert F(1, 100)/d == gain < F("0.495")*(1-1/d)
    assert gain*F(9, 25) == F(9, 2551) > F(8, 2448)
    assert F(1, 10)*F(9, 25) == F(9, 250)
    print("Rational rate checks: 9/2551, 9/250")


def check_selected():
    count = 0
    for n in range(2, 751):
        bs = blocks(n)
        us = list(unitary(n))
        weights = {v: v % 9 + 1 for v in us if len(blocks(v)) == 1 and v <= 75}
        h = sum((-1)**len(blocks(d)) * max(0, isqrt(2*n)-d) for d in us)
        expected = h*h*sum(weights.values())
        grouped = 0
        for label in product(range(4), repeat=len(bs)):
            # Place the single distinguished block into a cell of the extra index.
            for selected, block in enumerate(bs):
                if block > 75:
                    continue
                cell = [1]*8
                for j, (v, c) in enumerate(zip(bs, label)):
                    cell[c+4*(j == selected)] *= v
                assert prod(cell[4:]) == block
                assert sum(k > 1 for k in cell[4:]) == 1
                d1 = prod(cell[1::2])
                d2 = prod(cell[k] for k in (2, 3, 6, 7))
                sign = (-1)**sum(len(blocks(cell[i])) for i in (1, 2, 5, 6))
                grouped += (block % 9 + 1)*sign*max(0, isqrt(2*n)-d1)*max(0, isqrt(2*n)-d2)
                count += 1
        assert grouped == expected
    print("Products with a selected full prime power:", count)


def check_progressions():
    count = 0
    for d in (1, 3, 5, 7, 15, 21, 35):
        for n in range(1, 45):
            for h in (-30, -11, -2, 1, 6, 35):
                if gcd(d, h) != 1:
                    continue
                hits = [j for j in range(d) if (n*j+h) % d == 0]
                assert len(hits) == int(gcd(n, d) == 1)
                if not hits:
                    continue
                for p in (3, 5, 7, 11):
                    if d % p == 0:
                        continue
                    for penalty in (F(1, 2), F(1)):
                        # Vary the free factor along the prescribed progression.
                        local = F(0)
                        for k in range(p):
                            v = hits[0]+d*k
                            weight = 1-penalty*int(v % p == 0)
                            if (n*h) % p != 0:
                                weight *= int((n*v+h) % p != 0)
                            local += F(weight)/p
                        matched = int(n*h % p != 0)
                        assert local == 1-(penalty+matched)/p
                        assert local <= (1-penalty/p)*(1-F(matched, p))
                        count += 1
    print("Local progressions and penalties:", count)


def check_crossed():
    # Generate all the weighted endpoints first. Cauchy uses the opposite tests.
    def make(n, c):
        smooth = sum((-1)**len(blocks(d))*max(0, isqrt(n)-d) for d in unitary(n))
        u = smooth**2 + n % c
        w = n % (c+1)
        return isqrt(u*w), u, w

    size = 320
    tables = [[make(n, c) for n in range(2, size+2)] for c in range(2, 7)]
    count = 0
    for left, right in product(tables, repeat=2):
        for h in range(1, 85):
            joined = list(zip(left, right[h:]))
            lhs = sum(x*y for (x, _, _), (y, _, _) in joined)
            r1 = sum(u*t for (_, u, _), (_, _, t) in joined)
            r2 = sum(v*w for (_, _, w), (_, v, _) in joined)
            assert lhs**2 <= r1*r2
            count += 1
    print("Crossed square and test products:", count)


if __name__ == "__main__":
    check_rates()
    check_selected()
    check_progressions()
    check_crossed()
