"""Rational checks for JOINT_CHANNELS.md. Run with assertions enabled."""
from itertools import combinations, combinations_with_replacement
from math import comb, factorial, lcm

from check_rectangles import F, UNIT, log_bounds, log_interval, up
from check_even_determinant import delay

R = F(819, 1000)
V = [F(c, 10**5) for c in (
    0, -440532, 4944195, -36465914, 162757535, -450979465,
    779858631, -817029482, 473583987, -116258377)]
IDX = range(1, len(V))


def mass2():
    return R**2 + sum(V[i]*V[j]*(
        F(1, (i+j)*(i+j+1))
        + F(factorial(i-1)*factorial(j-1), factorial(i+j+1))
        - F(1, i*(i+1)*j*(j+1))) for i in IDX for j in IDX)


def shape():
    # Power coefficients of the response on a semiprime up to t=1.
    h = [F(0)]*(len(V)+1)
    h[1] = R
    for i in IDX:
        h[i] -= V[i]
        h[i+1] += V[i]
        w = V[i]/(i*(i+1))
        h[1] -= w
        for j in range(1, i+2):
            h[j] -= w*(-1)**j*comb(i+1, j)
    assert h[0] == 0 and sum(h) == R
    # Power coefficients of 1/2 - h(t)^2/t.
    poly = [F(1, 2)] + [F(0)]*(2*len(h)-3)
    for i in range(1, len(h)):
        for j in range(1, len(h)):
            poly[i+j-1] -= h[i]*h[j]
    return poly


def local_bound(power, depth=10):
    # Exact Bernstein coefficients on [0,1], then midpoint subdivision.
    n = len(power)-1
    bern = [sum(power[i]*F(comb(k, i), comb(n, i)) for i in range(k+1))
            for k in range(n+1)]
    base = lcm(*(x.denominator for x in bern))
    whole = [int(x*base) for x in bern]
    assert all(F(y, base) == x for y, x in zip(whole, bern))

    def split(row, d, left):
        if d == depth:
            size = 2**d
            den = (base << (d*n))*(n+1)*(4*size-left-1)
            return up(4*UNIT*sum(max(0, x) for x in row), den)
        a, b = [], []
        for j in range(n+1):
            a.append(row[0] << (n-j))
            b.append(row[-1] << (n-j))
            row = [x+y for x, y in zip(row, row[1:])]
        return split(a, d+1, left*2)+split(b[::-1], d+1, left*2+1)
    return F(split(whole, 0, 0), UNIT)


def upper():
    first = local_bound(shape())
    w = R**2
    assert F(1, 2) < w < 1
    last = (2-w)*log_interval(2-w)[1] - w*log_interval(1/w)[0]
    value = 4*(mass2()+first+last)
    for name, v in (("norm", mass2()), ("short", first), ("long", last),
                    ("capacity", value), ("16 times capacity squared", 16*value**2)):
        print(name, "upper, in millionths", -((-v*10**6)//1))
    assert value < F(353296, 100000)
    assert 16*F(353296, 100000)**2 < F(199709, 1000)


def lower(n=40000):
    z, a = F(203, 2000), F(141, 500)
    b = F(3, 10)
    assert z < a/2 < b < F(1, 3) and z+3*b >= 1
    s = 1/(2*z)
    assert 4 < s <= 5 and 1 < (F(1, 2)-b)/z < s-1 <= 4
    lo, hi = delay(n)
    cells = int((s-4)*n)
    lower = sum(lo[i]//(3*n+i+1) for i in range(cells))
    f = 4*(log_interval(s-1)[0]+F(lower, UNIT))
    # Work on a common lattice for u. The two inner-table endpoints
    # for the g integral use the ceiling in the delay function.
    scale = 6000*n
    Z, A, B = (int(k*scale) for k in (z, a, b))
    assert [F(j, scale) for j in (Z, A, B)] == [z, a, b]
    H = scale//2
    g, t = 0, 0
    for left, right in ((Z, A//2), (A//2, B), (B, scale//3)):
        step = (right-left)//n
        assert left+n*step == right
        for u in range(left, right, step):
            v = u+step
            if u < B:
                w = max(A//2, A-u)
                j = up(max(0, H-u-3*Z)*n, Z)
                assert j <= n
                denom = min(u*(H-u), v*(H-v))
                g += up((2*w*UNIT+A*hi[j])*scale*step, A*denom)
                keep, cut = min(A//2, v), B
            else:
                keep, cut = A, u
            log_hi = log_bounds(scale-u-cut, cut)[1]
            t += up(keep*log_hi*scale*step, A*u*(scale-u))
    g, t = F(g, UNIT), F(t, UNIT)
    margin = 8*a*(f-g-4*t)
    for name, lower in (("f", f), ("-g", -g), ("-4T", -4*t), ("margin", margin)):
        print(name, "lower, in millionths", (lower*10**6)//1)
    assert (F(1, 2)-a/2)/b > 1 and (F(1, 2)-z)/b < 3
    assert margin > F(7214, 10000)
    assert F(7214, 10000)**2 == F(52041796, 10**8)
    assert 2*log_interval(F(2))[0] > F(138, 100)


def direct(logs):
    """Evaluate the even coefficient and the two Selberg responses."""
    even = psi = base = F(0)
    for j in range(len(logs)+1):
        for part in combinations(logs, j):
            u = sum(part, F(0))
            even += (-1)**j*max(0, 1-2*u)
            t = 4*u
            if t >= 1:
                continue
            v = sum(V[i]*(4*x)**i for x in part for i in IDX)
            corr = sum(V[i]*((1-t)**i-1)/(i*(i+1)) for i in IDX)
            psi += (-1)**j*(1-t)*(R+v+corr)
            base += (-1)**j*(1-t)
    return even, psi, base


def examples():
    for logs, wanted, hit in (
        ([F(1, 4)]*4, -1, F(56, 100)),
        ([F(1, 6)]*6, 2, F(39, 100)),
        ([F(1, 8)]*5+[F(3, 8)], -F(1, 2), F(49, 100)),
    ):
        e, psi, _ = direct(logs)
        assert e == wanted
        k = sum(F(203, 2000) <= x < F(3, 10) for x in logs)
        cap = min(abs(e), psi**2, F(564, 1000)*max(0, F(k, 2)-1))
        assert cap > hit
        print("E, square, retained (last two in millionths)", e,
              (psi**2*10**6)//1, (cap*10**6)//1)
    # Test the integer tent formula on sorted sextuples including ties.
    cases = [0, 0, 0]
    for x in combinations_with_replacement(range(1, 14), 6):
        s = sum(x)
        a, b, c, d, e, f = x

        def tent(y):
            return max(0, min(2*a, s-2*y, 2*(a+b+y)-s))

        pairs = sum(tent(c+y) for y in (d, e, f))
        singles = sum(tent(y) for y in (c, d, e, f))
        val = sum((-1)**j*max(0, s-2*sum(v))
                  for j in range(7) for v in combinations(x, j))
        assert val == 2*(pairs-singles)
        cases[1+(val > 0)-(val < 0)] += 1
    assert min(cases) > 0
    print("sextuples by sign (negative, zero, positive)", cases, sum(cases))


if __name__ == "__main__":
    upper()
    lower()
    examples()
