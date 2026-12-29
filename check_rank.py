"""Rank masses and clipped-vector constants using integer and rational bounds."""
from fractions import Fraction as F
from itertools import product
from math import isqrt
from check_critical import logarithm


def atan_inv(n):
    terms = 32
    lo = sum(F((-1)**k, (2*k+1)*n**(2*k+1)) for k in range(terms))
    return lo, lo+F(1, (2*terms+1)*n**(2*terms+1))


def pi_bounds():
    a, b = atan_inv(5)
    c, d = atan_inv(239)
    lo, hi = 16*a-4*d, 16*b-4*c
    assert F('3.14159265358979323846') < lo < hi < F('3.14159265358979323847')
    return lo, hi


def floor(x, scale):
    return (x.numerator*scale)//x.denominator


def ceil(x, scale):
    return -floor(-x, scale)


def decimal(n, digits=12):
    return f"{n//10**digits}.{n%10**digits:0{digits}d}"


def sqrt_upper(x, digits=9):
    n = isqrt(floor(x, 10**(2*digits)))+1
    assert F(n, 10**digits)**2 > x
    return decimal(n, digits)


def rank_bounds():
    pil, pih = pi_bounds()
    ll, lh = logarithm(F(2))
    scale = 10**36
    limit = 2**15
    ks = list(range(4, 22, 2))
    sums = dict.fromkeys(ks, 0)
    hi_sums = sums.copy()
    h = c = 0
    for m in range(1, limit+1):
        h += scale//(2*m-1)
        c += h
        cu = c + m*(m+1)//2
        for k in ks:
            numer = 1 << (k+1)
            denom = (2*m+1)**(k+1)
            sums[k] += (c*numer)//denom
            hi_sums[k] += (cu*numer+denom-1)//denom
    bounds = {2: (4*ll-2, 4*lh-2)}
    for k in ks:
        # c_m <= m (1+log m), then integrate the decreasing majorant.
        tail = F(1, limit**(k-1))*((1+15*lh)/(k-1)+F(1, (k-1)**2))
        lo = 8*F(sums[k], scale)/pih**2
        hi = 8*(F(hi_sums[k], scale)+tail)/pil**2
        assert 0 < lo < hi and hi-lo < F(1, 10**12)
        bounds[k] = lo, hi
    return bounds


def report():
    lo_tail = hi_tail = F(1)
    print("k  mass interval  tail interval  mixed upper  self upper")
    for k, (lo, hi) in rank_bounds().items():
        lo_tail -= hi
        hi_tail -= lo
        assert 0 < lo_tail < hi_tail < F(1, 4)
        mass = (decimal(floor(lo, 10**12)), decimal(ceil(hi, 10**12)))
        tail = (decimal(floor(lo_tail, 10**12)), decimal(ceil(hi_tail, 10**12)))
        mixed = sqrt_upper(F(25, 8)*(hi_tail-lo_tail**2/2))
        pure = sqrt_upper(F(25, 4)*(2*hi_tail-2*lo_tail**2+hi_tail**4/4))
        print(k, *mass, *tail, mixed, pure)


def simplex_check():
    # Check the two expressions for the homogeneous function on integer tuples.
    count = 0
    for k in (2, 4, 6, 8):
        signs = [((-1)**sum(bits), [1-2*b for b in bits])
                 for bits in product((0, 1), repeat=k)]
        for x in product((1, 2, 3), repeat=k):
            if list(x) != sorted(x):
                continue
            signed = [(sign, sum(q*r for q, r in zip(s, x))) for sign, s in signs]
            h = sum(sign*max(v, 0) for sign, v in signed)
            assert 2*h == sum(sign*abs(v) for sign, v in signed)
            assert abs(h) <= 2**k * min(x)
            if k == 2:
                assert h == 2*min(x)
            if k == 4:
                assert h == -2*max(0, min(2*min(x), sum(x)-2*max(x)))
            count += 1
    print("Integral block tests:", count)


if __name__ == "__main__":
    report()
    simplex_check()
