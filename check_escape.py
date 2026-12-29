"""Finite checks for the localized tests. Uses exact rational arithmetic."""
from collections import Counter
from fractions import Fraction as F
from math import gcd, prod
from check_block import show
from check_clipping import primes


def test_orientation():
    # Keep pairs oriented. A class attaches to the first prime in the pair.
    x, w = 509, 30
    ps = [p for p in primes(2*x-1) if x <= p < 2*x]
    units = [r for r in range(w) if gcd(r, w) == 1]
    block = {e*(2**j-2**i) for e in (-1, 1)
             for i in range(1, 4) for j in range(4, 7)}
    tables = {r: Counter(q-p for p in ps if p % w == r for q in ps)
              for r in units}
    assert sum(tables[r][d] for r in units for d in block) > 0
    assert any(t[d] != t[-d] for t in tables.values() for d in block)
    def kernel(k):
        # A symmetric test with nonzero coefficients also outside the block.
        return (abs(k)*133+9) % 47 - 22
    count = 0
    for h in (-77, -18, -7, -2, 0, 2, 7, 18, 77):
        rows = []
        for r, t in tables.items():
            for remove in (False, True):
                live = {s: v for s, v in t.items() if not remove or s not in block}
                sums = [sum(v*kernel(h+s) for s, v in live.items()),
                        sum(live.get(d-h, 0) for d in block)]
                pairs = [(p-h, q) for p in ps if p % w == r for q in ps
                         if not remove or q-p not in block]
                assert sums == [sum(kernel(q-n) for n, q in pairs),
                                sum(q-n in block for n, q in pairs)]
                count += 1
                if remove:
                    rows.append(sums[0])
        assert sum(rows) == sum(kernel(h+q-p) for p in ps for q in ps
                                if q-p not in block)
    print("Oriented table tests", count)


def local_factors():
    count = 0
    for w in (2, 6, 30, 210):
        units = [r for r in range(w) if gcd(r, w) == 1]
        for s in range(-130, 131):
            if not s:
                continue
            local = F(w, 2*len(units))
            avg = sum(local for r in units if gcd(r+s, w) == 1)/F(len(units))
            calc = prod(F(p, p-1) if s % p == 0 else F(p*(p-2), (p-1)**2)
                        for p in (3, 5, 7) if w % p == 0)
            assert avg == (calc if s % 2 == 0 else 0)
            count += 1
    print("Local means", count)


def square_check():
    k = F("0.400274")
    w, a = F("7.99"), F(7, 6)
    q = 20*a*k
    penalty = q*w/(w*a*a+q)
    assert penalty > F("3.69")
    for j in range(-90, 91):
        t = F(j, 8)
        f = max(-5, min(5, t))
        r = max(0, -t-5)+max(0, t-5)
        for u in (a, F(1), F(7, 8), F(11, 10)):
            assert t*t == (t-u*f)**2+(2*u-u*u)*f*f+10*u*r
        c = w*a*t/(w*a*a+q)
        assert penalty*t*t == w*(t-a*c)**2+q*c*c
    print("Nonzero shift penalty >", show(penalty))


def constants():
    lo = sum(F(4, (2*i+1)*3**(2*i+1)) for i in range(24))
    hi = lo+F(4, 49*3**49)*F(9, 8)
    def expminus(t, n):
        s = z = F(1)
        for i in range(1, n+1):
            z *= -t/i
            s += z
        return s
    zl, zh = expminus(5/lo, 51), expminus(5/hi, 52)
    assert 0 < zl < zh < 1
    h = lo*lo*(1-(1+5/lo)*zh)
    assert h > F("1.6815317637") and hi**2 < F("1.9218120558")
    n = hi*zh/4
    assert n < F("0.0094060922")
    u0, u1 = 1/(1-(1+5/(2*hi))*zl), 1/(1-(1+5/(2*lo))*zh)
    assert F("1.08234961") < u0 <= u1 < F("1.08234962")
    def lower(u, v):
        return 20*u*(F("0.0340367")-n/2)-hi**2+(2*v-v*v)*h
    a = lower(u0, u1)
    b = lower(F(7, 6), F(7, 6))
    assert a > F("0.3833018") and b > F("0.3974624")
    print("Inverse coefficient >", show(u0), "budgets >", show(a), show(b))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    test_orientation()
    local_factors()
    square_check()
    constants()
