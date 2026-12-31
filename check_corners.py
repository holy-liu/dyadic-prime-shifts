"""Exact finite tests for THREE_CORNERS.md and PRIME_TREES.md."""

from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt


def separated(indices):
    return all(abs(a - b) > 1 for a, b in combinations(indices, 2))


def decode(d):
    a = (abs(d) & -abs(d)).bit_length() - 1
    t = (abs(d) >> a) + 1
    assert t & (t - 1) == 0
    b = a + t.bit_length() - 1
    return (b, a) if d > 0 else (a, b)


def prime_mask(limit):
    mask = bytearray([1]) * (limit + 1)
    mask[:2] = b"\x00\x00"
    for p in range(2, isqrt(limit) + 1):
        if mask[p]:
            mask[p*p::p] = bytes((limit - p*p) // p + 1)
    return mask


def check_digits():
    seen = {}
    for length in range(1, 7):
        for indices in combinations(range(12), length):
            if not separated(indices):
                continue
            for signs in product((-1, 1), repeat=length):
                value = sum(s*(1 << j) for s, j in zip(signs, indices))
                assert value and value not in seen
                seen[value] = (indices, signs)
    return len(seen)


def check_finite_weights():
    count = 0
    for u, v in product(product(range(1, 4), repeat=3), repeat=2):
        for z in product((0, 1), repeat=3):
            w = (F(1, 7), F(2, 7), F(4, 7))
            a = sum(t/x for t, x in zip(w, u))
            b = sum(t/y for t, y in zip(w, v))
            g = sum(t*f for t, f in zip(w, z))
            T = sum(t*f*x*y for t, f, x, y in zip(w, z, u, v))
            assert g**3 <= T*a*b
            count += 1
    return count


def test_rectangles():
    # W = 6, b = 2, c = 3. Both classes r_t are used.
    X = 1 << 16
    A, B = tuple(range(1, 5)), tuple(range(5, 9))
    mask = prime_mask(2*X + 512)
    vertices = [n for n in range(X, 2*X) if mask[n]]
    N = len(vertices)
    d = 2
    # The finite identities hold for any positive scale.
    lam = F(12, 11)
    rows = {}
    alpha = {}
    for band in (A, B):
        S = defaultdict(list)
        for a in band:
            for n in vertices:
                m = n + (1 << a)
                if m % 6 == 3:
                    S[m].append(a)
        assert sum(map(len, S.values())) == N*d
        alpha[band] = lam*len(S)/(N*d)
        outgoing = defaultdict(list)
        incoming = Counter()
        for m, hits in S.items():
            J = len(hits)
            for i, k in product(hits, repeat=2):
                n, p = m - (1 << i), m - (1 << k)
                outgoing[n].append((i, k, p, J))
                incoming[p] += F(1, d*J)
        assert all(incoming[p] == 1 for p in vertices)
        rows[band] = outgoing

    good, total = Counter(), Counter()
    H = composite = signed = 0
    triples = set()
    for n in vertices:
        for (i, k, p, u), (j, l, q, v) in product(rows[A][n], rows[B][n]):
            total[u, v] += 1
            if not separated((i, k, j, l)):
                continue
            good[u, v] += 1
            a, b, c, e = (1 << h for h in (i, j, k, l))
            y, z, r = n+a-e, n+b-c, p+q-n
            fwd = (e-a, b-a, e-c, b-c)
            assert tuple(y+h for h in fwd) == (n, q, p, r)
            assert tuple(z-h for h in reversed(fwd)) == (n, q, p, r)
            assert (p-z) % 6 == (q-y) % 6 == 0
            assert len({n, p, q, r, y, z}) == 6
            assert decode(p-n) == (i, k) and decode(q-n) == (j, l)
            triples.add((n, p, q))
            H += 1
            composite += int(not (mask[y] or mask[z] or mask[r]))

    def mass(table):
        return sum(F(count, N*d*d*u*v) for (u, v), count in table.items())

    assert mass(total) == 1
    assert sum(F(count, N*d*d*u*v)*lam/u for (u, v), count in total.items()) == alpha[A]
    assert sum(F(count, N*d*d*u*v)*lam/v for (u, v), count in total.items()) == alpha[B]
    g = mass(good)
    T = sum(F(count, N*d*d*u*v)*(u/lam)*(v/lam) for (u, v), count in good.items())
    assert T == H/(N*d*d*lam**2)
    assert g**3 <= T*alpha[A]*alpha[B]
    assert g >= 1 - 3*alpha[A]/lam - F(6, d) - 9*alpha[B]/lam
    assert H == len(triples) and 0 < composite <= H

    # Independently start at every eligible integer, including composites.
    def pi(n):
        return int(X <= n < 2*X and mask[n])

    pos = left = right = 0
    for i, k, j, l in product(A, A, B, B):
        if i % 2 != j % 2 or not separated((i, k, j, l)):
            continue
        a, b, c, e = (1 << h for h in (i, j, k, l))
        for n in range(X + (3-a-X) % 6, 2*X, 6):
            p, q = n+a-c, n+b-e
            if not pi(p)*pi(q):
                continue
            pos += pi(n)
            left += pi(n+a-e)
            right += pi(n+b-c)
            signed += 2*pi(n) - pi(n+a-e) - pi(n+b-c)
    assert pos == H and signed == 2*H-left-right
    for sign, sub in ((1, left), (-1, right)):
        upper = sum(sum(pi(n + sign*((1 << j)-(1 << i)))
                        for i, j in product(A, B))**2 for n in vertices)
        assert sub <= upper
    print("prime roots, triples, three composite positions", N, H, composite)
    print("two origin counts, doubled signed count", left, right, signed)
    print("spacing probability, normalized count", g, T)


if __name__ == "__main__":
    print("signed digit strings", check_digits())
    print("finite weight tests", check_finite_weights())
    test_rectangles()
