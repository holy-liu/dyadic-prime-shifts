"""Finite checks for SHIFT_MATRIX.md and SPARSE_TAIL.md."""
from fractions import Fraction as F
from math import gcd, isqrt, lcm, prod
from check_clipping import primes, ord2
from check_critical import logarithm
from check_block import show


SCALE = 10**28


def square_mean(pr, orders, cap):
    # Values in the table are scaled integers rounded down.
    base = SCALE
    coeff = {1: SCALE}
    for p in pr:
        base = base*p**2*(p-2)**2//(p-1)**4
        k = orders[p]
        if k > cap:
            continue
        add = {}
        if k <= 64:
            for j, c in coeff.items():
                d = lcm(k, j)
                if d <= cap:
                    add[d] = add.get(d, 0)+c*(2*p-3)//(p-2)**2
        else:
            # lcm(k, j) = k*t exactly for j = g*t, g | k, gcd(k/g, t) = 1.
            small = [g for g in range(1, 1+isqrt(k)) if k % g == 0]
            divisors = small+[k//g for g in small if g*g != k]
            for t in range(1, cap//k+1):
                v = sum(coeff.get(g*t, 0) for g in divisors if gcd(k//g, t) == 1)
                if v:
                    add[k*t] = v*(2*p-3)//(p-2)**2
        for d, c in add.items():
            coeff[d] = coeff.get(d, 0)+c
    return F(base*sum(c//d for d,c in coeff.items()), SCALE**2)


def finite_edges():
    def cross(k, l):
        return {s*(2**j-2**i) for s in (1, -1)
                for i in range(1, k+1) for j in range(k+1, l+1)}
    count = 0
    for k in range(1, 13):
        for l in range(k+1, 2*k+2):
            table = cross(k, l)
            assert len(table) == 2*k*(l-k)
            for h in table:
                actual = {t for t in table if h-t in table}
                expected = table.intersection({2*h, h//2})
                if 2*h in table:
                    expected.add(-h)
                assert actual == expected
                count += 1
    print("Cross rows checked", count)


def small_period():
    # Exact comparison including a prime with order larger than 64.
    for pr in ([3, 5], [3, 5, 7, 13], [3, 5, 7, 13, 83]):
        orders = {p: ord2(p) for p in pr}
        period = lcm(*orders.values())
        exact = sum(prod(F(p*(p-2+(j % orders[p] == 0)), (p-1)**2)**2
                         for p in pr) for j in range(period))/period
        assert 0 <= exact-square_mean(pr, orders, period) < F(1, 10**22)


def verify():
    lo, hi = (2*v for v in logarithm(F(2)))
    pr = primes(50000)
    orders = {p: ord2(p) for p in pr}
    assert all(pow(2, k, p) == 1 and (p-1) % k == 0 for p, k in orders.items())
    v = square_mean(pr, orders, 200000)
    assert v > F("2.0665040307")
    rho = F("0.4976203")
    beta = F("1.278488746030")
    eig = 2*v/(rho*hi**2)-rho
    assert eig > F("3.82410")
    u2 = 4*beta**2/rho-2*hi**2*rho
    u4 = 16*beta**4/rho**3-24*hi**4*rho
    assert u2 > F("11.226135") and u4 > F("302.7978")
    print("Mean square >", show(v), "Rayleigh bound >", show(eig))
    print("Failure forces U2 >", show(u2), "U4 >", show(u4))
    # The even Taylor truncation is an upper bound at -5/hi.
    z = term = F(1)
    for j in range(1, 61):
        term *= -5/(hi*j)
        z += term
    n0 = hi*z/4
    assert (1-rho)*n0 < F("0.004725430")
    kappa = F("0.400274")
    for r, dd, kk, c0, credit, margin in [
        (F(20, 3), 0, F(64000, 27), "0.023334084", "948.79762", "25.369"),
        (F("6.565"), F("4.00465"), F("2158.409188"),
         "0.022537140", "863.95507", "24.820"),
    ]:
        d = 20*r-3*r*r
        k = 32*r*r*(r-5)
        assert 2*d == dd and k == kk
        c = (1-rho)*n0 + rho*(24*hi**4-4*d*lo**2+d*d)/k
        assert c < F(c0) and k*kappa > F(credit)
        assert F(c0)+F(margin)/k < F("0.0340367")
        print("Cost <", show(c, True), "permitted margin >", margin)
        for a in range(-80, 81):
            x = F(a, 7)
            assert ((x*x-d)**2-k/2*(x-5) ==
                    (x-r)**2*((x+r)**2+8*r*(r-5)))
            assert k/2*max(0, x-5) <= (x*x-d)**2


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    finite_edges()
    small_period()
    verify()
