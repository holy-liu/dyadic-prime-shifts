"""Lower bounds for the conditional second moments of shifted prime counts."""
from collections import defaultdict
from fractions import Fraction as F
from math import gcd, isqrt, lcm, prod
from check_clipping import primes, ord2
from check_critical import logarithm
from check_rank import decimal, floor


SCALE = 10**28


def tail(pr, orders, period, cap):
    # Values in the table are scaled integers rounded down.
    base = SCALE
    coeff = {1: SCALE}
    for p in pr:
        base = base*p*(p-2)//(p-1)**2
        k = orders[p]
        if k > cap:
            continue
        add = {}
        if k <= 64:
            for j, c in coeff.items():
                d = lcm(k, j)
                if d <= cap:
                    add[d] = add.get(d, 0)+c//(p-2)
        else:
            # lcm(k, j) = k*t exactly for j = g*t, g | k, gcd(k/g, t) = 1.
            small = [g for g in range(1, 1+isqrt(k)) if k % g == 0]
            divisors = small+[k//g for g in small if g*g != k]
            for t in range(1, cap//k+1):
                v = sum(coeff.get(g*t, 0) for g in divisors if gcd(k//g, t) == 1)
                if v:
                    add[k*t] = v//(p-2)
        for d, c in add.items():
            coeff[d] = coeff.get(d, 0)+c
    sums = defaultdict(int)
    for d, c in coeff.items():
        sums[gcd(d, period)] += c//d
    return {g: base*v//SCALE for g, v in sums.items()}


def masks(ps, orders, period, limit):
    full = (1 << period)-1

    def rotate(m):
        # Maximal circular rotation. If m != 0 its top bit is set.
        v, best = m, m
        twice = (m << period) | m
        while v:
            k = v.bit_length()-1
            v ^= 1 << k
            best = max(best, (twice >> (k+1)) & full)
        return best

    data = {full: 1}
    left = sum(period//orders[p] for p in ps)
    for p in ps:
        d = orders[p]
        left -= period//d
        first = full//((1 << d)-1)
        keep = [full ^ (first << j) for j in range(d)]
        out = defaultdict(int)
        for m, f in data.items():
            possible = m.bit_count() <= limit+left
            if possible:
                out[m] += f*(p-d)
            for c in keep:
                v = c & m
                if v == m:
                    if possible:
                        out[m] += f
                elif v.bit_count() <= limit+left:
                    out[rotate(v)] += f
        data = out
    return data


def lower(ps, pr, orders, cap, limit, cutoff):
    r = lcm(*(orders[p] for p in ps))
    mod = prod(ps)
    phi = prod(p-1 for p in ps)
    vals = tail([p for p in pr if p not in ps], orders, r, cap)
    local = [prod(p*(p-2+int(i % orders[p] == 0)) for p in ps) for i in range(r)]
    main = sum(c*g*sum(local[::g]) for g, c in vals.items())
    mean = F(main, SCALE*r*phi**2)
    groups = [(c*g, [sum(1 << i for i in range(a, r, g)) for a in range(g)])
              for g, c in vals.items()]
    data = masks(ps, orders, r, limit)
    threshold = floor(cutoff, SCALE)
    gain = positive = slope = 0
    for m, f in data.items():
        s = sum(c*sum((m & v).bit_count()**2 for v in vs) for c, vs in groups)
        diff = threshold*m.bit_count()*r*phi-mod*s
        if diff > 0:
            gain += f*diff
            positive += 1
            slope += f*m.bit_count()
    extra = F(gain, SCALE*r*r*phi**2)
    return mean, extra, len(data), positive, F(slope, r*phi)


def sample():
    # Compare both terms with direct enumeration over all odd center classes.
    pr = [3, 5, 7, 13, 17]
    orders = {p: ord2(p) for p in pr}
    r = lcm(*orders.values())
    w = prod(pr)
    phi = prod(p-1 for p in pr)
    req = [pow(2, i, w) for i in range(r)]
    mu1 = mu2 = 0
    for a in range(w):
        j = sum(gcd(a-t, w) == 1 for t in req)
        mu1 += j
        mu2 += j*j
    assert mu1 == r*phi
    exact = F(w*mu2, (r*phi)**2)
    for ps in [pr[:1], pr[:3], pr]:
        mean, _, _, _, _ = lower(ps, pr, orders, 1000, r, F(1))
        assert 0 <= exact-mean < F(1, 10**20)
    # Taking every prime in the small mask makes the conditional maximum exact.
    cutoff = F(3, 4)
    total = 0
    for a in range(w):
        j = sum(gcd(a-t, w) == 1 for t in req)
        total += max(4*w*j*j, 3*r*phi*j)
    mean, gain, _, _, _ = lower(pr, pr, orders, 1000, r, cutoff)
    assert mean+gain == F(total, 4*(r*phi)**2)
    for k in range(1, 41):
        ds = [g for g in range(1, k+1) if k % g == 0]
        for t in range(1, 301//k):
            assert {g*t for g in ds if gcd(k//g, t) == 1} == {
                j for j in range(1, 301) if lcm(k, j) == k*t}
    print("Exhaustive checks at period", r, "on", w, "odd classes")


def test():
    lo, hi = logarithm(F(2))
    pr = primes(50000)
    orders = {p: ord2(p) for p in pr}
    assert all(pow(2, d, p) == 1 and (p-1) % d == 0 for p, d in orders.items())
    ps = [3, 5, 7, 13, 17, 11, 31, 41, 19, 73, 37, 109]
    a, b, n, nn, slope = lower(ps, pr, orders, 200000, 37, lo/2)
    def show(u):
        return decimal(floor(u, 10**12))
    print("Full interval masks", n, "with positive correction", nn)
    print("Periodic part >", show(a), "correction >", show(b))
    print("Mass >", show(slope), "slope gain >", show(lo*slope/2))
    print("Total >", show(a+b), "pair mean >", show(a+b-hi/2))
    print("Signed fourth moment >", show(2*((a+b)/hi-1)**2-1))
    print("P at 0.432 >", show(a+b-hi*F("1.84616784")))
    assert a+b > F("1.2796834948")
    assert lo*slope/2 > F("0.0052459755")
    assert hi < F("0.69314718056")
    assert F("0.84616784")**2 > F("0.716")
    assert a+b-hi*F("1.84616784") > F("0.00001746")
    assert a+b-hi/2 > F("0.9331099")
    assert 2*((a+b)/hi-1)**2-1 > F("0.432085")
    a, b, n, nn, slope = lower(ps[:8], pr, orders, 200000, 120, lo)
    print("Single band masks", n, "with positive correction", nn)
    print("Single band total >", show(a+b), "pair mean >", show(a+b-hi))
    assert a+b > F("1.3027620727")
    assert a+b-hi > F("0.60961489")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    sample()
    test()
