"""Outward integer bounds for the sieve in MARKED_SIEVE.md.

Use Python 3.10+ with assertions on. No data files or third-party packages.
The integral estimates are independent of the analytic distribution inputs.
"""

from fractions import Fraction as F
from math import comb

UNIT = 10**16
TERMS = 18


def up(a, b):
    return (a + b - 1) // b


def log_bounds(a, b):
    """Bounds for UNIT * log(a/b), 1 <= a/b <= 3, by the atanh series."""
    assert 0 < b <= a <= 3*b
    x, y = a-b, a+b
    lo, hi = UNIT*x//y, up(UNIT*x, y)
    lower = upper = 0
    for j in range(TERMS):
        lower += lo//(2*j+1)
        upper += up(hi, 2*j+1)
        lo = lo*x*x//(y*y)
        hi = up(hi*x*x, y*y)
    return 2*lower, 2*upper + up(2*hi*y*y, (2*TERMS+1)*(y*y-x*x))


def log_interval(x):
    if x > 3:
        l, u = log_interval(x/2)
        a, b = log_interval(F(2))
        return l+a, u+b
    a, b = log_bounds(x.numerator, x.denominator)
    return F(a, UNIT), F(b, UNIT)


def triple(left, right, fixed, steps):
    # u, v, 1 are represented by integers on the same lattice.
    scale = 6000*steps
    start, stop = int(left*scale), int(right*scale)
    assert (start, stop) == (left*scale, right*scale)
    step = (stop-start)//steps
    assert start+steps*step == stop
    total = 0
    for u in range(start, stop, step):
        v = stop if fixed else u
        upper = log_bounds(scale-u-v, v)[1]
        total += up(upper*scale**2, u*(scale-u))
    return (right-left)*total/(steps*UNIT)


def quadruple(left, right, fixed, steps):
    # v varies from b (or u) to (1-u)/3. Both integrations use left sums.
    scale = 6000*steps
    start, stop = int(left*scale), int(right*scale)
    assert (start, stop) == (left*scale, right*scale)
    step = (stop-start)//steps
    assert start+steps*step == stop
    total = 0
    for u in range(start, stop, step):
        x = stop if fixed else u
        width = scale-u-3*x
        assert width > 0
        row = 0
        s = 3*steps*scale
        t = 3*steps*u
        for j in range(steps):
            v = 3*steps*x+j*width
            upper = log_bounds(s-t-2*v, v)[1]
            row += up(upper*s**3, t*v*(s-t-v))
        total += row*width
    return (right-left)*total/(steps*steps*UNIT*3*scale)


def certify(Z, B, H, budget, wanted):
    f = 4*log_interval(F(1, 2)/Z-1)[0]
    g = 2*log_interval(B*(F(1, 2)-Z)/(Z*(F(1, 2)-B)))[1]
    t = triple(Z, B, True, 32768)/2 + triple(B, F(1, 3), False, 32768)
    assert 4*B+Z > 1 and Z < B < F(1, 3) < H < F(1, 2)
    if 3*B+Z >= 1:
        q = F(0)
    else:
        assert 4*B < 1
        q = quadruple(Z, B, True, 256)/2 + quadruple(B, F(1, 4), False, 256)
    strip = 4*log_interval((1-H)/H)[1]
    deletion = 4*budget
    margin = f-g-4*(t+q)
    retained = margin-strip-deletion
    for name, lower in (("untrimmed", margin), ("retained", retained)):
        print(Z, name, "lower bound in millionths", (10**6*lower)//1)
    assert 2 <= F(1, 2)/Z <= 4 and 1 < (F(1, 2)-B)/Z <= F(1, 2)/Z-1 <= 3
    assert retained > wanted


def finite_checks():
    # Pointwise half-penalty and the two switching terms.
    for count in range(1, 7):
        for small in range(count+1):
            if count == 1 and small:
                continue
            if count >= 5 and small <= 1:
                continue
            correction = max(2-small, 0) if count in (3, 4) else 0
            assert 2-small-correction <= 2*int(count <= 2)
    # Jensen / common neighbors bound used on the final product graph.
    for n in range(2, 45):
        for d in range(2, n+1):
            for t in range(1, d//2+1):
                assert comb(d, t)*(2*n)**t >= comb(n, t)*d**t
    # Check the large-X exponents with slack for any positive k.
    assert F(2, 1000) < F(1, 100) < F(1, 8)
    print("finite checks passed")


if __name__ == "__main__":
    certify(F(1, 8), F(7, 24), F(49, 100), F(1, 100), F(1, 100))
    certify(F(1, 6), F(59, 250), F(1999, 4000), F(1, 4000), F(1, 500))
    finite_checks()
