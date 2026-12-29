"""Finite checks for the two odd composite filters, using exact fractions.

The polynomial density here tests the finite identities only. The analysis
uses smooth compactly supported bumps, as specified in ODD_FACTORS.md.
"""
from fractions import Fraction as F
from math import comb


HALF = F(1, 2)
RADIUS = F(1, 200)
THETA = F(54, 100)
ALPHA = 1-THETA


def integrate(k):
    # Integral of (1-x^2)^k on [-1,1].
    return sum((-1)**j*comb(k, j)*F(2, 2*j+1) for j in range(k+1))


NORMAL = 1/integrate(2)
NORM = NORMAL**2*integrate(4)/RADIUS
MIX = 2/NORM


def upper(x, center):
    t = (x-center)/RADIUS
    if t <= -1:
        return F(1)
    if t >= 1:
        return F(0)
    return HALF-NORMAL*(t-2*t**3/3+t**5/5)


def pair(x):
    center = upper(x, HALF)
    side = (upper(x, HALF-F(1, 50))+upper(x, HALF+F(1, 50)))/2
    return center, MIX*center+(1-MIX)*side


def partitions(n, k, low=1):
    if k == 1:
        if n >= low:
            yield (n,)
    else:
        for a in range(low, n//k+1):
            for b in partitions(n-a, k-1, a):
                yield (a,)+b


def mobius(parts, n):
    coeff = [1]+[0]*n
    total = 0
    for d in parts:
        for j in range(total, -1, -1):
            coeff[j+d] -= coeff[j]
        total += d
    assert sum(coeff) == 0
    assert coeff[::-1] == [(-1)**len(parts)*a for a in coeff]
    return [(j, v) for j, v in enumerate(coeff) if v]


def test(n, levels):
    table = [pair(F(i, n)) for i in range(n+1)]
    for a, b in zip(table, reversed(table)):
        assert all(x+y == 1 for x, y in zip(a, b))
    cnt = merges = 0
    for k in levels:
        for parts in partitions(n, k):
            terms = mobius(parts, n)
            for i in (0, 1):
                value = sum(v*table[j][i] for j, v in terms)
                if k == 1:
                    assert value == 1
                elif k % 2 == 0 or parts[-1] >= n*THETA:
                    assert value == 0
                if k == 3:
                    assert 0 <= -value <= 2
                    assert -value == 2*(sum(table[j][i] for j in parts)-2)
                if k >= 3 and k % 2 and sum(parts[-(k//2):]) <= n*ALPHA:
                    assert -value == (-1)**(1+k//2)*comb(k-1, k//2)
                cnt += 1
            if k >= 3 and k % 2 and parts[-1] < n*THETA:
                data = list(parts)
                while len(data) > 3:
                    assert 2*(data[0]+data[1]) <= n
                    data = sorted([data[0]+data[1]]+data[2:])
                    merges += 1
                assert sum(data) == n and data[-1] < n*THETA
    return cnt, merges


def masks():
    # The two filters have disjoint components and overlap two.
    assert integrate(2) == F(16, 15) and F(1, 2) < THETA < F(6, 11)
    assert NORM == F(1000, 7) and MIX == F(7, 500)
    assert MIX*NORM == 2 and 0 < MIX < 1
    checks = 0
    for i in range(2001):
        x = F(i, 2000)
        for a, b in zip(pair(x), pair(1-x)):
            assert 0 <= a <= 1 and a+b == 1
            if x <= ALPHA:
                assert a == 1
            if x >= THETA:
                assert a == 0
            checks += 1
    return checks


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    print("Reflection checks", masks(), "mixed diagonal", MIX*NORM)
    tests = [test(32, range(1, 11)), test(240, (2, 3)), test(41, (4, 5, 7))]
    print("Signed subset checks", sum(t[0] for t in tests),
          "factor merges", sum(t[1] for t in tests))
    print("Balanced odd coefficients", *[(-1)**(l+1)*comb(2*l, l)
                                        for l in range(1, 5)])
