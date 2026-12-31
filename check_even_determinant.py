"""Directed integer bounds and finite tests for EVEN_DETERMINANT.md.

Python 3.10+ with assertions enabled. No floating point or external packages.
"""
from itertools import combinations, combinations_with_replacement

from check_rectangles import F, UNIT, log_bounds, log_interval, up


def delay(n):
    # J(3+i/n), scaled by UNIT. Bound log(t)/(1+t) on each cell.
    lo, hi = [0], [0]
    for j in range(n):
        lo.append(lo[-1]+log_bounds(n+j, n)[0]//(2*n+j+1))
        hi.append(hi[-1]+up(log_bounds(n+j+1, n)[1], 2*n+j))
    return lo, hi


def bounds(z, a, n=40000):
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
    scale = 1200*n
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
                g += up(2*w*(UNIT+hi[j])*scale*step, A*denom)
                keep, cut = min(A//2, v), B
            else:
                keep, cut = A, u
            log_hi = log_bounds(scale-u-cut, cut)[1]
            t += up(keep*log_hi*scale*step, A*u*(scale-u))
    g, t = F(g, UNIT), F(t, UNIT)
    margin = 8*a*(f-g-4*t)
    for name, lower in (("f", f), ("-g", -g), ("-4T", -4*t), ("margin", margin)):
        print(name, "lower, in millionths", (lower*10**6)//1)
    return f-g, 4*t, margin


def certify():
    _, _, margin = bounds(F(41, 400), F(27, 100))
    c = F(697, 1000)
    assert margin > c and c*c == F(485809, 10**6)
    b2 = 2*log_interval(F(2))[1]
    defect = 2-14*log_interval(F(8, 7))[0]
    upper = 4+4*defect
    assert upper < F(45223, 10000)
    assert upper+F(17, 108) < F(468, 100)
    net, triple, _ = bounds(F(1, 10), F(3, 10))
    bmin = 2*log_interval(F(2))[0]
    lower = F(3, 5)*(net*(1+bmin-defect)-triple)+F(2, 5)*c/4
    print("net, minus triple, signed lower in millionths",
          [(x*10**6)//1 for x in (net, -triple, lower-4*b2)])
    assert lower-4*b2 > -F(4035, 1000)
    assert 8*(F(1, 8)**2 + F(28, 9)*2*F(1, 8)*F(1, 192)) == F(17, 108)
    assert 16*upper**2 < F(327211, 1000)
    print("determinant constants passed")


def four_layers():
    # The coordinates here model full prime-power blocks. Sum in both
    # the unitary and the three complementary-pair formulas.
    checked = boundary = dominant = 0
    for x in combinations_with_replacement(range(1, 25), 4):
        s = sum(x)
        a, b, c, d = x
        weight = sum((-1)**k*max(0, s-2*sum(v)) for k in range(5)
                     for v in combinations(x, k))
        pairs = sum(abs(s-2*(a+v)) for v in (b, c, d))
        if 2*d <= s:
            assert weight == -s+pairs
        assert -weight == 2*max(0, min(2*a, s-2*d))
        assert (2*d >= s) == (weight == 0)
        checked += 1
        boundary += 2*(a+d) == s or 2*d == s
        dominant += 2*d > s
    print("quartets, boundary, dominant", checked, boundary, dominant)


def matrix():
    # Rows are normalized counts in the P,B basis. E replaces P and K=B-E.
    from itertools import product
    for a, x, y, f in product(range(6), repeat=4):
        b = F(7, 5)
        eb, be = 2*b-x, 2*b-y
        ek, ke = eb-a, be-a
        kk = f-eb-be+a
        assert a*f-x*y == a*(4*b+kk)-(2*b-ek)*(2*b-ke)
    print("matrix identities", 6**4)


if __name__ == "__main__":
    certify()
    four_layers()
    matrix()
