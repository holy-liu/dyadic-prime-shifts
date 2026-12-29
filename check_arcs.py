"""Exact checks for the rational-arc argument. Python 3.10+."""
from collections import Counter
from fractions import Fraction as Q
from math import factorial, gcd


def tot(n):
    return sum(gcd(i, n) == 1 for i in range(n))


def mobius(n):
    ans = 1
    for p in range(2, n+1):
        if n % p == 0:
            ans = -ans
            n //= p
            if n % p == 0:
                return 0
    return ans


def ramanujan(d, h):
    return sum(l*mobius(d//l) for l in range(1, d+1) if gcd(d, h) % l == 0)


def character(d, i):
    # Primitive real characters of conductors 1, 3, 4, 5, 7, 8, 12.
    if gcd(i, d) != 1:
        return 0
    if d == 1:
        return 1
    if d == 4:
        return 1 if i % 4 == 1 else -1
    if d == 8:
        return 1 if i % 8 in (1, 7) else -1
    if d == 12:
        return character(3, i)*character(4, i)
    return 1 if pow(i, (d-1)//2, d) == 1 else -1


def gauss_and_crt():
    conductors = (1, 3, 4, 5, 7, 8, 12)
    checked = 0
    for q in range(1, 76):
        units = [x for x in range(q) if gcd(x, q) == 1]
        coeffs = [d for d in conductors if q % d == 0]
        for d in coeffs:
            v = q//d
            # Square the Gauss sum, then sum its conjugates over unit frequencies.
            diff = Counter()
            for x in units:
                for y in units:
                    diff[(x-y) % q] += character(d, x)*character(d, y)
            trace = sum(w*ramanujan(q, h) for h, w in diff.items())
            assert trace == len(units)*d*mobius(v)**2*int(gcd(v, d) == 1)
        for D in range(1, q+1):
            if q % D:
                continue
            w = q//D
            if gcd(D, w) > 1:
                continue
            for h in (-12, -1, 0, 2, 15, 43):
                for r in range(D):
                    if gcd(r, D) == 1:
                        image = Counter((x*h) % w for x in units if x % D == r)
                        expected = Counter((x*h) % w for x in range(w) if gcd(x, w) == 1)
                        assert image == expected
                        checked += 1
    print("Gauss traces through q = 75, CRT residue tests:", checked)


def orbit_and_overlap():
    for q in range(1, 211):
        odd = q
        e = 0
        while odd % 2 == 0:
            odd //= 2
            e += 1
        orbit = {pow(2, i, q) for i in range(e, e+q)}
        pre = {pow(2, i, q) for i in range(e)}
        assert pre.isdisjoint(orbit) and len(pre) == e
        for start in (1, 4, 11):
            for length in (0, 1, 7, 18, 49, 103):
                counts = Counter(pow(2, i, q) for i in range(start, start+length))
                m = sum(counts[x] for x in orbit)
                assert sum(counts[x]**2 for x in pre)+sum(
                    (counts[x]-Q(m, len(orbit)))**2 for x in orbit) <= length
    for q in range(1, 46):
        for r in range(q, 46):
            d = gcd(q, r)
            counts = Counter((a*r-b*q) % (q*r) for a in range(q) for b in range(r))
            assert counts == Counter({j: d for j in range(0, q*r, d)})
            for D in (Q(1, 2), Q(7, 3), Q(25), Q(31, 3)):
                assert sum(v for k, v in counts.items()
                           if k and min(k, q*r-k) <= D) <= 2*D
    print("Orbit rounding through q = 210, determinant fibers through q = 45")


def constants():
    lo = sum(4*Q(1, 3)**i/i for i in range(1, 36, 2))
    hi = lo+Q(9, 2)*Q(1, 3)**37/37

    def exp_minus(x, n):
        return sum((-x)**k/factorial(k) for k in range(n+1))

    def lower(d):
        return lo*exp_minus(d/lo, 33)/4

    def upper(d):
        return hi*exp_minus(d/hi, 34)/4

    assert Q(".00940609210489") < lower(5) <= upper(5) < Q(".00940609210490")
    assert upper(5)+Q(".02463060") < Q(".0340367")
    assert upper(Q("4.9965")) < Q(".00942988")
    assert Q(".00942988")+Q(".0246068") < Q(".0340367")
    assert Q(".0340617")-Q(".00942988")-Q(".0246068") > Q(".000025")
    assert Q("1.27")+Q(".65")-2 == -Q(".08")
    assert Q(".01")-Q(".08")/2 < 0 and Q("-.49")+Q(".27") < 0
    print("Both complementary thresholds checked")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    constants()
    gauss_and_crt()
    orbit_and_overlap()
