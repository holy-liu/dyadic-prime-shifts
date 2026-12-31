"""Integer checks for the seven-point bound and the arithmetic thresholds."""
from array import array
from fractions import Fraction as Q
from itertools import product
from math import gcd
from pathlib import Path
import re

import numpy as np

SOURCE = Path(__file__).with_name("SevenPointChecks.lean").read_text(encoding="utf-8")


def unpack(name, n=81):
    # Treat the first packed number of this declaration as the lookup table.
    chunk = SOURCE.split("def " + name + " ", 1)[1].split("\n\n", 1)[0]
    digits = re.findall(r"entry 0x([a-f0-9]+)", chunk)
    assert len(digits) == 1 and len(digits[0]) == 4*n
    p = int(digits[0], 16)
    return np.array([((p >> (16*i)) % 65536)-4096 for i in range(n)], dtype=np.int64)


def check_tables():
    edges = [(i, i+h) for h in (1, 2, 4) for i in range(7-h)]
    tables = [unpack(f"t{a}{b}").reshape(9, 9) for a, b in edges]
    digits = np.array([(i % 3, i//3) for i in range(9)], dtype=np.int64)
    choices = np.minimum(digits[:, None], 2-digits[None, :])
    score = choices.max(axis=2)
    assert np.array_equal(sum(tables), 77792*score)
    best = -10**8
    count = 0
    tail = np.indices((9,)*5, dtype=np.int16).reshape(5, -1)
    for x, y in product(range(9), repeat=2):
        word = [x, y, *tail]
        weight = sum(a[word[i], word[j]] for a, (i, j) in zip(tables, edges))
        best = max(best, int(weight.max()))
        count += weight.size
    assert count == 9**7 and best == 106480
    assert Q(best, 2*77792) == Q(605, 884)

    phi = unpack("phi", 9)
    j1, j2, j3 = [unpack(f"j{i}").reshape(9, 9) for i in range(1, 4)]
    sign = [0, -1, 0, 0, 0, 1, 0, 0, 0]
    for a, b in product(range(9), repeat=2):
        cap = 16 + phi[a] - phi[b] + j1[a, b] + j2[a, b] + j3[a, b]
        for t in (0, 1):
            assert 12*choices[a, b, t] + (1-2*t)*3*(sign[a] + sign[b]) <= cap
        for c in range(9):
            assert j1[a, b] + j2[b, c] + j3[a, c] <= 0

    pattern = list(map(int, "772761172762171"))
    cycle = sum(int(score[pattern[i], pattern[(i+s) % 15]])
                for i in range(15) for s in (1, 2, 4, 8))
    assert cycle == 82 and Q(cycle, 120) > Q(2, 3)
    print("Words checked", count, "maximum without offsets", best, "cycle", Q(cycle, 120))


def check_entries():
    # X=2^24, W=42, d=2, u=0, b=6, C=7. Each row has a unique partner.
    X = 2**24
    low, high = range(1, 7), range(7, 13)
    columns = [list(range(2, 7, 2)), list(range(8, 13, 2))]
    marks = {1, 4, 7, 10}
    labels = {}

    def prime(n):
        return all(n % p for p in range(2, int(n**0.5)+2))

    def label(z):
        if z not in labels:
            labels[z] = int(not any(prime(z-2**i) for i in marks if i in low))
        return labels[z]

    start = X + (7-X) % 42
    tested = hits = 0
    for i, k in zip(low, high):
        assert (2**k-2**i) % 42 == 0
        for y in range(start, start+42*60, 42):
            x = y-2**i
            t = label(x)
            origins = (y, x+2**k)
            kept = [[j for j in columns[t] if label(z-2**j) == a]
                    for a, z in enumerate(origins)]
            choice = int(len(kept[1]) < len(kept[0]))
            assert len(kept[choice]) == min(map(len, kept))
            for j in columns[t]:
                n = x-2**j
                assert gcd(n, 42) == 1
                assert n == origins[1]-2**k-2**j
                if {i, j, k} & marks:
                    continue
                for l in marks:
                    assert n != x-2**l
                    for z in origins:
                        for r in columns[0]+columns[1]:
                            assert n != z-2**r-2**l
                tested += 1
                hits += int(prime(n))
    assert 0 < hits < tested
    print("Held-out entries checked", tested, "prime hits", hits)


def masses(N=500000, unit=10**15):
    """Upper Riemann bounds. Round every increment up to a multiple of 1/unit."""
    assert N % 5 == 0
    top = 26*N//5
    last = array("Q", [unit])*(top+1)
    ans = {j: [Q(1)] for j in (5*N, top)}
    for k in range(2, 6):
        curr = array("Q", [0])*(top+1)
        value = 0
        for j in range((k-1)*N, top-N):
            value += (last[j+1]+j-1)//j
            curr[j+N+1] = value
        for j in ans:
            ans[j].append(Q(curr[j], unit))
        last = curr
    return list(ans.values())


def mean_interval():
    """Enclose the population integral using the marked-center polynomial operations."""
    import check_marked_center as mc

    n, unit, step, d = mc.DENS, mc.T, mc.V, mc.D
    model = mc.massmodels()
    kernel = [mc.ZERO]*(n+1)
    for j in range(step, 2*step):
        kernel[j] = mc.divmodel(mc.ONE, j)
    v, err = unit, 0
    for j in range(2*step, n+1):
        v, err, q = mc.cumstep(v, err, kernel[j-step])
        kernel[j] = mc.divmodel(q, j)
    factor = mc.fac(2*d+1)
    beta = [[factor*mc.fac(i)*mc.fac(j)//mc.fac(i+j+1)
             for j in range(d+1)] for i in range(d+1)]
    val = kernel[n][0]*unit*n*factor
    cost = kernel[n][-1]*unit*n*factor
    for e in range(1, len(model)):
        end = mc.WEIGHTS[e-1][0][-1]*(n//80)
        for j in range(e*step, end):
            a, b = model[e][j], kernel[n-1-j]
            val += (-1)**e*sum(v*sum(w*t for w, t in zip(b, row))
                               for v, row in zip(a, beta))
            cost += factor*(a[-1]*sum(map(abs, b))+b[-1]*sum(map(abs, a[:-1])))
    denom = unit*unit*n*factor
    return Q(val-cost, denom), Q(val+cost, denom)


def thresholds():
    five, longer = masses()
    assert sum(five) < Q("2.807275")
    assert sum(longer) < Q("2.919575")
    assert sum(five[::2]) < Q("1.406093")
    lo, hi = mean_interval()
    assert Q("2.2799774086061") < lo < hi < Q("2.2799774086069")
    print("Density bounds", sum(five), sum(longer), sum(five[::2]))
    print("Signed mean interval", lo, hi)

    gamma = Q(605, 884)
    assert 2 - gamma*Q("2.807275") > Q(".078731")
    assert 2 - gamma*Q("2.919575") > Q(".001874")
    assert 2/Q("1.406093") - 2*gamma > Q(".05360")
    # The repair bound is checked independently by check_marked_center.py.
    repair = Q(".21123")
    base = Q("2.279977409")
    assert 2 - gamma*(base + repair) > Q(".29504")
    assert 2 - gamma*base - 2*repair > Q(".01714")
    assert 2 - gamma*Q("2.3614") - Q(".020") > Q(".36388") > 2*repair*Q(".86")
    assert 2 - Q(2, 3)*Q("2.807275") > Q(".12848")
    assert 2 - Q(2, 3)*Q("2.919575") > Q(".05361")
    assert 2 - Q(2, 3)*base - 2*repair > Q(".05755")
    print("All rectangle margins verified")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    check_tables()
    check_entries()
    thresholds()
