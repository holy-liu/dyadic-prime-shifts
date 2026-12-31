"""Verify the constants and small incidence examples for the two-table notes."""

from fractions import Fraction as F
from itertools import product
from check_rectangles import log_interval, triple


def lower(d, b=F(7, 24)):
    z = F(1, 8)
    assert 2 <= d/z <= 4 and 1 < (d-b)/z <= d/z-1 <= 3
    f = 2*log_interval(d/z-1)[0]/d
    g = log_interval(b*(d-z)/(z*(d-b)))[1]/d
    return f-g


def margins():
    z, b, d = F(1, 8), F(7, 24), F(489, 1000)
    T = triple(z, b, True, 32768)/2 + triple(b, F(1, 3), False, 32768)
    assert z+3*b == 1
    assert F(1, 50)+d*F(49, 50) < F(1, 2)
    assert F(7, 5)*F(1001, 1000) < F(14015, 10000)
    assert (F(14015, 10000)-F(11999, 10000))/F(1, 5) <= F(101, 100)
    assert T < F(3276, 10000)
    left = lower(F(1, 2))-F(101, 100)*2*T/d
    right = lower(d)-4*T
    assert left > F(17, 100) and right > F(76, 1000)
    print("prime column margin in millionths", (10**6*left)//1)
    print("prime output margin in millionths", (10**6*right)//1)
    # Actual prime factors in the first window of the midpoint argument.
    b1 = F(38, 125)
    d1 = F(857, 2000)
    assert z+3*b1 > 1 and 4*b1 > 1
    assert z + (1-z)*d1 < F(1, 2)
    assert F(7, 5)*F(1000001, 1000000) < F(1400002, 1000000)
    loss = F(50001, 50000)
    assert (F(1400002, 1000000)-F(1199999, 1000000))/F(1, 5) < loss
    T1 = triple(z, b1, True, 65536)/2 + triple(b1, F(1, 3), False, 65536)
    first_window = lower(F(1, 2), b1)-loss*2*T1/d1
    assert first_window > F(9, 10000)
    print("first factor window margin in millionths", (10**6*first_window)//1)
    # Polynomial slack in the rank collision estimate and rectangle sizes.
    assert F(7, 2)-6 < -2-F(1, 8)
    assert F(20, 10000) < F(1, 50)


def examples():
    # A record contains two lists for each eligible label.
    # Count joint hits for each pair, deleting labels with an adjacent hit.
    for sizes in product(range(3), repeat=6):
        left = [set(range(i)) for i in sizes[:3]]
        right = [set(range(2-i, 2)) for i in sizes[3:]]
        union = [set(product(a, b)) for a, b in zip(left, right)]
        edges = sum(map(len, union))
        clashes = sum(len(a & b) for a, b in zip(union, union[1:]))
        kept = 0
        for pair in product(range(2), repeat=2):
            hits = [s for s in range(3) if pair in union[s]]
            kept += sum(1 for i in hits if i-1 not in hits and i+1 not in hits)
        assert edges <= kept + 2*clashes
    print("729 incidence examples checked")


if __name__ == "__main__":
    margins()
    examples()
