"""Exact finite checks of the residual comparison and quartic test. Python 3.10+."""
from collections import Counter
from fractions import Fraction as Q
from itertools import product
from math import factorial, prod

from check_clipping import ord2, primes


def margins():
    # b = 4 atanh(1/3). Bound the omitted tail by a geometric series.
    lo = sum(4*Q(1, 3)**i/i for i in range(1, 36, 2))
    hi = lo + Q(9, 2)*Q(1, 3)**37/37
    beta = Q("1.2784733159593")  # computed independently by check_clipping.py
    D = Q("4.9965")
    k = Q("0.400274")/16
    delta = 5-D
    cost = k*delta**2+(Q(1, 4)-50*k/D)**2/(4*k)
    assert cost < Q(".000001507")
    c0, c1 = D/hi, D/lo

    def half_exp(x, n):
        return sum((-x)**j/factorial(j) for j in range(n+1))/2

    a0, a1 = half_exp(c1, 33), half_exp(c0, 34)
    assert 0 < a0 < a1
    assert lo*a0/4 > Q(".0047149")
    lower = beta+lo*a0/4-D/4-cost
    assert lower > Q(".0340617")
    r = 4096
    upper = hi*a1*(2+(c1+Q(3, 2))*Q(r, r-1))/4
    assert upper < Q(".0335018")
    assert Q(".0335018")+Q(".000534") < Q(".034036")
    assert Q(".0340617")-Q(".0335018")-Q(".000534") == Q(".0000259")
    for c, a in [(c0, a1), (c1, a0)]:
        m = a*(c+Q(3, 2))*Q(r, r-1)
        alpha = 2/(1+a/(2*m))
        assert alpha > 1
        assert m*(2/alpha-Q(1, r)) == a*(c+2)
        assert m*(2/alpha+Q(1, r)-2) == -a*(c+1)
    assert beta-hi/4*(Q(1, 2)+Q(256, 341)) > Q(".84500224")
    assert 2*(2*beta/hi-1)**2-1 > Q(".42618185")
    assert 2*(2*(beta-Q(".0000373"))/hi-1)**2 > Q("1.426")
    print("Residual lower > 0.0340617, upper cost < 0.0335018")
    print("Fourth moment threshold > 0.42618185, positive correction > 0.84500224")


def orbit_energy(n, d):
    orbit = [pow(2, i, d) for i in range(1, n+1)]
    w = Counter()
    for i, x in enumerate(orbit):
        w[x] += 1 if i < n//2 else -1
    assert max(map(abs, w.values())) <= 1
    pair = Counter()
    for x, a in w.items():
        for y, b in w.items():
            pair[(x+y) % d] += a*b
    return sum(a*a for a in pair.values())


def signed_tuples(n):
    powers = [2**i for i in range(1, n+1)]
    sign = {x: (1 if i < n//2 else -1) for i, x in enumerate(powers)}
    extended = powers+[2**(n+1)]
    gaps = {x-y for x in extended for y in extended if x != y}
    common, all_h, star = Counter(), Counter(), Counter()
    for a, b, c, d in product(powers, repeat=4):
        h = a+b-c-d
        weight = sign[a]*sign[b]*sign[c]*sign[d]
        all_h[h] += weight
        if h != 0 and (a in (c, d) or b in (c, d)):
            common[h] += weight
        if len({a, b, c, d}) == 4 and h not in gaps:
            assert h
            star[h] += weight
    assert all_h[0] == 2*n*n-n
    assert len(common) == n*(n-1)
    for x in powers:
        for y in powers:
            if x != y:
                assert common[x-y] == (4*n-4)*sign[x]*sign[y]
    return all_h, star


def local_checks():
    pp = primes(13)
    trials = 0
    for n in range(2, 19, 2):
        all_h, star = signed_tuples(n)
        weights = {1: Q(1)}
        for p in pp:
            weights.update({p*d: w/(p-2) for d, w in weights.items()})
        full, kept = Q(0), Q(0)
        for d, coeff in weights.items():
            e = orbit_energy(n, d)
            assert 0 <= e <= n**3
            assert e == sum(w for h, w in all_h.items() if h % d == 0)
            for p in pp:
                if d % p:
                    continue
                s = ord2(p)
                if s <= n:
                    H = {pow(2, i, p) for i in range(s)}
                    pairs = Counter((x+y) % p for x in H for y in H)
                    assert e*s**3 <= (2*n)**3*sum(v*v for v in pairs.values())
                    trials += 1
            full += coeff*e
            kept += coeff*sum(w for h, w in star.items() if h % d == 0)

        def direct(counts):
            return sum(w*prod(Q(p-1, p-2) for p in pp if h % p == 0)
                       for h, w in counts.items())

        assert full == direct(all_h)
        assert kept == direct(star)
        # Independent convolution on a finite set of primes. Use unscaled counts.
        sample = [p for p in primes(2800) if p >= 1400]
        gaps = Counter(p-q for p in sample for q in sample)
        phases = {2**i: (1 if i <= n//2 else -1) for i in range(1, n+1)}
        shifted = Counter()
        for p in sample:
            for a, u in phases.items():
                for b, v in phases.items():
                    shifted[p+a+b] += u*v
        assert sum(z*z for z in shifted.values()) == sum(
            w*gaps[h] for h, w in all_h.items())
    print("Signed fourth moments through N = 18, prime projections checked:", trials)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    margins()
    local_checks()
