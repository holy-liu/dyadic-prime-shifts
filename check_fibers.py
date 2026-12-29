"""Finite exact checks for the prime fibers and the eight-factor gap."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement
from math import factorial
from check_critical import logarithm
from check_rank import pi_bounds, floor, decimal


def gap():
    a = F("0.138227")
    assert 7*(175*a)**2 < 64**2
    r2 = 2*F(16, 175)**2
    assert (70*F(5, 16))**2*2*r2 == 16
    assert 56*r2 < 1 and 24*r2 < 1
    assert F(15, 8)*(1-F(2, 3)+F(1, 5)) == 1
    assert F(15, 8)*(F(1, 2)-F(1, 2)+F(1, 6)) == F(5, 16)
    scale = 10**24
    n = 4096

    def primitive(x):
        return x**7/7 - x**8/4 + x**9/9

    total = 0
    previous = F(0)
    for i in range(n):
        x = a*i/n
        den = (1+7*x)*(1-x)**7
        current = primitive(F(i+1, n))
        assert 0 < den <= 1 and previous < current
        total += floor((current-previous)/den, scale)
        previous = current
    volume = 16*pi_bounds()[0]**3/105
    low = (F(8**8, factorial(8))*7*volume*4*F(16, 175)**7*16*F(total, scale))
    assert low > F("0.0002284")
    beta = F("1.2784733159593")
    log2hi = logarithm(F(2))[1]
    bound = 4*beta**2*F("2.0002284")-4*log2hi**2
    assert bound > F("11.155633")
    print("Eight-factor contribution >", decimal(floor(low, 10**12)))
    print("Cross square threshold >", decimal(floor(bound, 10**12)))


def eight():
    groups = [list(combinations(range(8), k)) for k in range(9)]
    count = crossings = 0
    for xs in combinations_with_replacement(range(1, 7), 8):
        s = sum(xs)
        if 2*sum(xs[-2:]) > s:
            continue
        groupsums = [[sum(xs[i] for i in group) for group in g] for g in groups]
        h = sum((-1)**k * sum(max(s-2*v, 0) for v in g)
                for k, g in enumerate(groupsums))
        extra = sum(max(2*v-s, 0) for v in groupsums[3])
        main = sum(abs(2*v-s) for v in groupsums[4])
        assert 2*h == -10*s + main - 4*extra
        if xs[0] == xs[-1]:
            assert h == -5*s
        count += 1
        crossings += int(extra > 0)
    assert crossings > 0
    print("Eight-block identities", count, "including triple crossings", crossings)


def energy():
    w = [F(1, 8), F(1, 12), F(1, 16), F(1, 40)]
    a = [F(1), F(-1, 2), F(0), F(-5)]
    rho = 1 - sum(b*u*u for b, u in zip(w, a))
    assert 0 < rho < 1
    for c in range(-4, 5):
        for x in range(-4, 5):
            e = [c, -x, 2*x+c, c*x-1]
            y = sum(b*u*v for b, u, v in zip(w, a, e))
            lhs = sum(b*(v-u*x)**2 for b, u, v in zip(w, a, e))+(y+rho*x)**2/rho
            assert lhs == sum(b*v*v for b, v in zip(w, e)) + y*y/rho + x*x
    print("Simultaneous energy identities", 81)


def shifts():
    for length in range(4, 41):
        k = length//2
        pairs = [(s*((1 << j)-(1 << i)), i, j, s)
                 for i in range(1, k+1) for j in range(k+1, length+1)
                 for s in (-1, 1)]
        data = {h for h, *_ in pairs}
        assert len(data) == len(pairs) == 2*k*(length-k)
        counts = Counter(h-l for h in data for l in data)
        assert counts[0] == len(data)
        for h, i, j, s in pairs:
            for l, a, b, t in pairs:
                if h-l in data:
                    assert s != t or (i != a and j != b)
        # Numerical check only. The note proves the order estimate.
        assert sum(counts[m] for m in data) < 20*length**2
    print("Cross-band deletion checks through length", length)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    gap()
    eight()
    energy()
    shifts()
