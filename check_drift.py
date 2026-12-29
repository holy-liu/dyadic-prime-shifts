"""Validate the density drift and finite local terms using integers."""
from fractions import Fraction as F
from math import gcd, isqrt
from check_critical import logarithm
from check_block import show


def orbit(q):
    x, out = 1, []
    while not out or x != 1:
        out.append(x)
        x = (2*x) % q
    return out


def total(q, k):
    # Sum over all numerators of the 4k-th power of the orbit mean modulus.
    if q == 1:
        return F(1)
    a = orbit(q)
    bound = len(a)**(4*k)
    bits = (bound+1).bit_length()
    ring = (1 << (bits*q))-1
    v = sum(1 << (bits*x) for x in a)
    w = sum(1 << (bits*(q-x)) for x in a)
    # Folding a product once suffices since both inputs are at most ring.
    def fold(u):
        z = (u & ring)+(u >> (bits*q))
        return z if z < ring else z-ring
    assert k == 2
    z = fold(v*w)
    z = fold(z*z)
    n = fold(z*z) & ((1 << bits)-1)
    return F(q*n, bound)


def partial(top, k):
    # Strip off all proper reduced denominators by exact subtraction.
    primitive = {}
    scale = 10**20
    z = 0
    for q in range(1, top+1, 2):
        if any(q % (j*j) == 0 for j in range(3, isqrt(q)+1, 2)):
            continue
        divs = [d for d in primitive if q % d == 0]
        s = total(q, k)-sum(primitive[d] for d in divs)
        primitive[q] = s
        phi = sum(gcd(i, q) == 1 for i in range(1, q+1))
        if q == 1:
            assert s == 1
        if q in (3, 5):
            assert s == F(1, (q-1)**(4*k-1))
        if q == 7:
            assert s == 6*F(2,9)**(2*k)
        assert s >= 0
        z += s.numerator*scale//(phi**2*s.denominator)
    return F(z, scale), len(primitive)

def direct():
    from itertools import product
    for q in (3, 5, 7, 15):
        z = orbit(q)
        pairs = [sum(v) % q for v in product(z, repeat=4)]
        count = sum(pairs.count(i)**2 for i in range(q))
        assert total(q, 2) == F(q*count, len(z)**8)


def verify():
    direct()
    val, count = partial(2047, 2)
    var = 1-2*logarithm(F(2))[1]**2
    assert val > F("1.0030886610")
    assert var > F("0.0390939721")
    assert 2*var*val > F("0.0784294403")
    assert count == 830
    print("Odd squarefree denominators", count, "orbit sum >", show(val))
    print("Density variance >", show(var), "drift >", show(2*var*val))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    verify()
