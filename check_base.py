"""Starting classes, local availability and the variance modulo 31."""
from fractions import Fraction as F
from itertools import product
from math import gcd, lcm, prod
from check_cells import SCALE, tail
from check_clipping import primes, ord2
from check_block import show


def orbit_check():
    sets = [{pow(2, i, 31)*(2**k-1) % 31 for i in range(5)} for k in range(1, 5)]
    union = set.union(*sets)
    assert len(union) == 20 and union == {-x % 31 for x in union}
    assert {len(v) for v in sets} == {5}
    # For each residue, check forbidden positions using both orientations.
    for s in (1, -1):
        for r in range(1, 31):
            ct = sum((r+s*(2**i)*(2**k-1)) % 31 == 0
                     for i in range(5) for k in range(5))
            assert ct == int(r in union)
    print("Modulus 31, orbit sizes", [len(v) for v in sets])


def available(sm, more):
    # Direct conditional average over differences and unit classes.
    q = prod(more)
    o = {p: ord2(p) for p in sm+more}
    b0, b = lcm(*(o[p] for p in sm)), lcm(*o.values())
    steps = [(pow(2, i, q)*(pow(2, k, q)-1)) % q
             for i in range(b) for k in range(0, b, b0)]
    denom = prod(p-2 for p in more)
    weights = {h: prod((p-2 if h % p == 0 else p-1) for p in more)
               for h in set(steps)}
    units = [r for r in range(q) if gcd(r, q) == 1]
    v = [F(sum(weights[h] for h in steps if gcd(h+r, q) == 1),
           denom*len(steps)) for r in units]
    assert sum(v) == len(v)
    second = sum((x-1)**2 for x in v)/len(v)
    cap = F(0)
    for bits in product((0, 1), repeat=len(more)):
        ps = [p for p, k in zip(more, bits) if k]
        if ps:
            cap += F(1, lcm(*(o[p] for p in ps))*prod(p-2 for p in ps))
    assert second <= cap
    # Compare the lower bound for each conditional survival proportion.
    factor = prod(F(p, p-1) for p in more)
    c0 = prod(F(p*(p-2), (p-1)**2) for p in more)
    for r, y in zip(units, v):
        ct = sum(gcd(h+r, q) == 1 for h in steps)
        assert factor*ct/len(steps) >= c0*y
    return len(units)


def constants():
    ps = [p for p in primes(50000) if p != 31]
    orders = {p: ord2(p) for p in ps}
    keep = [p for p in ps if orders[p] % 5]
    a = tail(keep, orders, 1, 200000)[1]
    for p in ps:
        if orders[p] % 5 == 0:
            a = a*p*(p-2)//(p-1)**2
    a = F(a, SCALE)*F(49998, 49999)
    v = F(2, 9)*(F(31, 750)*a)**2
    b = F("1.278488746030")
    th = 8*(b*b+v)
    test = th-16*F(75, 73)*b*F("0.00385")
    assert a > F("1.2437344452") and v > F("0.0005872779")
    assert 8*(b*b+F("0.0005872779")) > F("13.080966")
    assert test > 13 and F("13.080966")-16*F(75, 73)*b*F("0.00385") > 13
    print("Nonzero exponent classes >", show(a), "variance >", show(v))
    print("Sifted threshold >", show(th), "at P = 0.00385 >", show(test))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    orbit_check()
    count = sum(available(sm, more) for sm, more in [
        ([3], [5]), ([3], [5, 7]), ([3], [5, 7, 13]),
        ([3, 5], [7, 11]), ([3, 5, 7], [11, 13]),
    ])
    print("Conditional unit classes checked", count)
    constants()
