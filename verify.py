#!/usr/bin/env python3
"""Checks the statements of the paper

    A counterexample to the last conjecture of Hutchinson and Lai on Spearman's rho and Kendall's tau

Python 3, no other packages. Every test uses fractions, nothing is rounded. The numbers of lemmas and sections are
those of the paper. Run it with  python3 verify.py . The last line is CONFIRMED, or the program stops with an error.

A table is a matrix p of nonnegative numbers with sum 1. The unit interval is cut twice, once into pieces as long as
the row sums and once into pieces as long as the column sums. The point (U, V) falls into the cell (row i, column j)
with probability p[i][j] and is uniformly distributed inside this cell. Then U and V are uniform on [0, 1].

rho = 12 E[UV] - 3, and tau = P(concordant) - P(discordant) for two independent points: they are concordant if one of
them is to the right of the other and above it.
V is stochastically increasing in U if P(V <= v | U = u) never increases with u. The conjecture said: if this holds in
both directions, then rho <= 2 tau - tau^2.
"""
import json
import os
import random
import time
from fractions import Fraction as F


# ------------------------------------------------------------------ tables, straight from the definitions

def sums(p):
    return [sum(row) for row in p], [sum(col) for col in zip(*p)]


def turned(p):
    return [list(col) for col in zip(*p)]


def midpoints(lengths):
    out, left = [], F(0)
    for x in lengths:
        out.append(left + x / 2)
        left += x
    assert left == 1
    return out


def sign(x):
    return (x > 0) - (x < 0)


def rho_tau(p):
    """Lemma 2.1 (a) and (b). For tau the sums over pairs of cells are taken row by row."""
    r, c = sums(p)
    assert min(r) > 0 and min(c) > 0 and all(x >= 0 for row in p for x in row)
    x, y = midpoints(r), midpoints(c)
    rho = 12 * sum(q * x[i] * y[j] for i, row in enumerate(p) for j, q in enumerate(row) if q) - 3
    above = [F(0)] * len(c)                     # masses of the columns in the rows before the current one
    half = F(0)
    for row in p:
        left, total = F(0), sum(above)
        for j, q in enumerate(row):
            if q:
                half += q * (left - (total - left - above[j]))
            left += above[j]
        above = [a + q for a, q in zip(above, row)]
    return rho, 2 * half


def tau_by_pairs(p):
    """The same number as a sum over all pairs of cells."""
    cells = [(i, j, q) for i, row in enumerate(p) for j, q in enumerate(row) if q]
    return sum(q * s * sign((i - k) * (j - l)) for i, j, q in cells for k, l, s in cells)


def increasing(p):
    """Lemma 2.1 (c): is V stochastically increasing in U? Rows belong to U."""
    r, _ = sums(p)
    old = None
    for row, length in zip(p, r):
        new, s = [], F(0)
        for q in row:
            s += q
            new.append(s / length)
        if old is not None and any(b > a for a, b in zip(old, new)):
            return False
        old = new
    return True


def both(p):
    return increasing(p) and increasing(turned(p))


def excess(rho, tau):
    return rho - 2 * tau + tau * tau


def ordinal(blocks):
    """The ordinal sum of the tables in blocks = [(weight, table), ...] is a table again."""
    n = sum(len(p) for _, p in blocks)
    m = sum(len(p[0]) for _, p in blocks)
    out = [[F(0)] * m for _ in range(n)]
    a = b = 0
    for w, p in blocks:
        for i, row in enumerate(p):
            for j, q in enumerate(row):
                out[a + i][b + j] = w * q
        a, b = a + len(p), b + len(p[0])
    assert sum(w for w, _ in blocks) == 1
    return out


def T(h, t):
    """The family of Section 4."""
    return [[F(1, 2) - t, t, F(0)], [t, 2 * h * h - t, h - 2 * h * h], [F(0), h - 2 * h * h, 2 * (F(1, 2) - h) ** 2]]


def S(m):
    """The symmetric family of Section 6."""
    N = 2 * m * (m - 1)
    return [[F(q, N) for q in row] for row in
            [[(m - 1) * (m - 2), m - 2, 1, 0], [m - 2, 0, 0, 1], [1, 0, 0, m - 2], [0, 1, m - 2, (m - 1) * (m - 2)]]]


ONE = [[F(1)]]                                   # the table with one cell: U and V are independent


# ------------------------------------------------------------------ the tests

def test_examples():
    path = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'examples.json')
    with open(path) as f:
        data = json.load(f)
    P = {}
    for name in ('P1', 'P2', 'S9', 'large'):
        e = data[name]
        N = int(e['denominator'])
        p = [[F(int(q), N) for q in row] for row in e['numerators']]
        assert sum(map(sum, p)) == 1
        rho, tau = rho_tau(p)
        assert tau == tau_by_pairs(p)
        assert both(p), 'not stochastically increasing'
        assert (F(e['tau']), F(e['rho'])) == (tau, rho)
        assert excess(rho, tau) > 0, 'the inequality holds'
        P[name] = p
        show = lambda x: str(x) if len(str(x)) < 24 else '(long fraction)'
        print('  %-5s %2d rows  tau = %s = %.6f  rho = %s = %.6f  2 tau - tau^2 = %.6f  rho - (2 tau - tau^2) = %.7f  (1-rho)/(1-tau)^2 = %.6f'
              % (name, len(p), show(tau), tau, show(rho), rho, 2 * tau - tau * tau, excess(rho, tau), (1 - rho) / (1 - tau) ** 2))
    p, q = P['P1'], P['P2']
    assert sums(p) == ([F(1, 2), F(1, 20), F(9, 20)],) * 2 and sums(q) == ([F(1, 3), F(1, 30), F(3, 10), F(1, 3)],) * 2
    assert rho_tau(p) == (F(59637, 80000), F(9899, 20000)) and rho_tau(q) == (F(79879, 90000), F(29899, 45000))
    assert excess(*rho_tau(p)) == F(215201, 400000000) and excess(*rho_tau(q)) == F(317701, 2025000000)
    assert p == T(F(1, 20), F(1, 200)) and q == ordinal([(F(2, 3), p), (F(1, 3), ONE)])
    r, t = rho_tau(q)
    assert 2 * t - t * t < F(3, 2) * t             # the second example refutes the bound where it is the smaller one
    r, t = rho_tau(P['large'])
    assert (1 - r) / (1 - t) ** 2 < F(9906, 10000)
    return P


def random_table(rng, rows, cols):
    """A table in which V is stochastically increasing in U, with cells of different sizes and many zeros."""
    cdf = []
    for _ in range(rows):
        w = [rng.choice([0, 0, 1, 2, 5, 20]) for _ in range(cols)]
        if not any(w):
            w[rng.randrange(cols)] = 1
        s, line = 0, []
        for q in w:
            s += q
            line.append(F(s, sum(w)))
        cdf.append(line)
    cdf = turned([sorted(col, reverse=True) for col in zip(*cdf)])
    length = [rng.randint(1, 12) for _ in range(rows)]
    p = [[(line[j] - (line[j - 1] if j else 0)) * F(x, sum(length)) for j in range(cols)] for line, x in zip(cdf, length)]
    keep = [j for j, c in enumerate(sums(p)[1]) if c > 0]
    return [[row[j] for j in keep] for row in p]


def test_ordinal_sums(rng):
    for _ in range(300):
        blocks, n = [], rng.randint(2, 4)
        w = [rng.randint(1, 9) for _ in range(n)]
        for x in w:
            blocks.append((F(x, sum(w)), random_table(rng, rng.randint(1, 3), rng.randint(1, 3))))
        s = ordinal(blocks)
        rho, tau = rho_tau(s)
        parts = [(x, rho_tau(p)) for x, p in blocks]
        assert 1 - tau == sum(x ** 2 * (1 - t) for x, (r, t) in parts)
        assert 1 - rho == sum(x ** 3 * (1 - r) for x, (r, t) in parts)
        assert increasing(s)
    for _ in range(300):                         # a table with two rows: rho = 3 tau / 2 and tau <= 1/2
        rho, tau = rho_tau(random_table(rng, 2, rng.randint(1, 6)))
        assert rho == F(3, 2) * tau and tau <= F(1, 2) and excess(rho, tau) <= 0


def test_family():
    tested = increasing_ones = 0
    for d in range(3, 41):
        for k in range(1, d):
            h = F(k, d)
            if h >= F(1, 2):
                break
            for i in range(1, 9):
                t = 2 * h * h * F(i, 8)
                p = T(h, t)
                assert sums(p) == ([F(1, 2), h, F(1, 2) - h],) * 2
                rho, tau = rho_tau(p)
                assert tau == F(1, 2) - (1 + 4 * h * h) * t and rho == F(3, 4) * (1 - (1 + 2 * h) ** 2 * t)
                assert excess(rho, tau) == (F(1, 4) - 3 * h + h * h) * t + (1 + 4 * h * h) ** 2 * t * t
                ok = both(p)
                assert ok == (t * (1 + 2 * h) <= h)
                if 4 * h * h + 2 * h <= 1:
                    assert ok
                if h * h - 3 * h + F(1, 4) >= 0:
                    assert ok and excess(rho, tau) > 0
                tested, increasing_ones = tested + 1, increasing_ones + ok
    return tested, increasing_ones


def test_left_of_one_minus_one_over_N():
    """Theorem 1.1 (c)."""
    h = F(1, 12)
    for N in range(2, 13):
        for i in (1, 2, 5, 9, 10):
            t = F(1, 72) * F(i, 10)
            p = ordinal([(F(2, N), T(h, t))] + [(F(1, N), ONE)] * (N - 2))
            rho, tau = rho_tau(p)
            assert both(p) and excess(rho, tau) == t / (18 * N ** 3) + (F(37, 9) * t) ** 2 / N ** 4 > 0
            assert 1 - tau == F(1, N) + F(37, 9) * t / N ** 2
        assert 1 - tau >= F(1, N) + F(1, 18 * N * N)      # t = 1/72 reaches the left end of the interval


def test_all_values_near_one(P):
    """Theorem 1.1 (d)."""
    rho, tau = rho_tau(P['P1'])
    alpha, beta = 1 - tau, 1 - rho
    eps = 1 - beta / alpha ** 2
    assert (alpha, beta, eps) == (F(10101, 20000), F(20363, 80000), F(215201, 102030201))
    assert 71 * eps > F(4, 27) and 1 - alpha / 71 < F(993, 1000)
    for i in range(-3, 9):                       # identities between polynomials, tested at more points than the degrees need
        x = F(i, 5)
        assert F(4, 27) - x * (1 - x) ** 2 == (3 * x - 1) ** 2 * (4 - 3 * x) / 27
        for n in range(-2, 5):
            assert (n + x * x) ** 2 == (n + x ** 3) * (n + x) - n * x * (1 - x) ** 2
    count = 0
    for n, x in [(n, x) for n in (1, 2, 3) for x in (F(1, 3), F(1, 2), F(1))] + [(71, F(0)), (71, F(1, 3)), (71, F(1)), (80, F(2, 5))]:
        blocks = [(1 / (n + x), P['P1'])] * n + ([(x / (n + x), P['P1'])] if x else [])
        p = ordinal(blocks)
        rho, tau = rho_tau(p)
        assert increasing(p) and increasing(turned(p))
        assert 1 - tau == alpha * (n + x * x) / (n + x) ** 2 and 1 - rho == beta * (n + x ** 3) / (n + x) ** 3
        assert excess(rho, tau) > 0 or n < 71
        if x == 0:
            assert 1 - tau == alpha / n
        if x == 1:
            assert 1 - tau == alpha / (n + 1)
        count += 1
    return count


def test_symmetric_family():
    """Proposition 6.1."""
    for m in range(3, 61):
        p = S(m)
        a, b = F(m - 1, 2 * m), F(1, 2 * m)
        assert both(p) and sums(p) == ([a, b, b, a],) * 2
        rho, tau = rho_tau(p)
        assert tau == F(1, 2) - F(m + 1, m * m * (m - 1))
        assert rho == F(3, 4) - F(3, 4 * m * m) - F(3 * (m + 1), m ** 3 * (m - 1))
        assert excess(rho, tau) == F(m ** 4 - 6 * m ** 3 - 3 * m * m + 20 * m + 4, 4 * m ** 4 * (m - 1) ** 2)
        assert (excess(rho, tau) > 0) == (m >= 6)
    best = max(range(6, 61), key=lambda m: excess(*rho_tau(S(m))))
    assert best == 9 and rho_tau(S(9)) == (F(715, 972), F(157, 324)) and rho_tau(S(6)) == (F(511, 720), F(83, 180))
    return best


def test_upper_bound(rng):
    """Theorem 1.2 and the steps of its proof on random tables in which V is stochastically increasing in U."""
    one_way = two_way = violations = 0
    for _ in range(4000):
        p = random_table(rng, rng.randint(2, 5), rng.randint(2, 5))
        assert increasing(p)
        rho, tau = rho_tau(p)
        gap = 3 * tau - rho                      # rho <= 3 tau - 2 tau^(3/2) means gap >= 0 and gap^2 >= 4 tau^3
        assert tau >= 0 and gap >= 0 and gap * gap >= 4 * tau ** 3
        if 0 < tau < 1:
            assert gap * gap > 4 * tau ** 3
        r, _ = sums(p)
        x = midpoints(r)
        f = [[q / length for q in row] for row, length in zip(p, r)]        # conditional masses of the columns
        I1 = Id = F(0)
        for i in range(len(p)):
            for k in range(i + 1, len(p)):
                s = sum(f[i][j] * f[k][l] * sign(l - j) for j in range(len(f[i])) for l in range(len(f[k])))
                assert 0 <= s <= 1
                dist, low, up = F(0), F(0), F(0)
                for j in range(len(f[i])):
                    low, up = low + f[k][j], up + f[i][j]
                    dist = max(dist, up - low)
                assert s >= dist * dist / 2      # Lemma 5.1 (c)
                I1 += r[i] * r[k] * s
                Id += r[i] * r[k] * (x[k] - x[i]) * s
        assert tau == 2 * I1 and rho == 6 * Id   # Lemma 5.1 (b)
        one_way += 1
        two_way += increasing(turned(p))
        violations += excess(rho, tau) > 0
    return one_way, two_way


def test_strict_version(P):
    """Mixing with C(u,v) = uv + uv(1-u)(1-v)/2 makes the density positive and the monotonicity strict."""
    p = P['P1']
    r, _ = sums(p)
    cut = [sum(r[:i]) for i in range(len(r) + 1)]
    C = lambda u, v: u * v + u * v * (1 - u) * (1 - v) / 2
    e = F(1, 2000)
    mix = [[(1 - e) * p[i][j] + e * (C(cut[i + 1], cut[j + 1]) - C(cut[i], cut[j + 1]) - C(cut[i + 1], cut[j]) + C(cut[i], cut[j]))
            for j in range(3)] for i in range(3)]
    rho, tau = rho_tau(mix)
    assert sums(mix) == sums(p) and all(q > 0 for row in mix for q in row) and excess(rho, tau) > 0
    for i in range(2):
        for j in range(2):
            assert sum(mix[i][:j + 1]) / r[i] > sum(mix[i + 1][:j + 1]) / r[i + 1]


def main():
    start = time.time()
    rng = random.Random(1990)
    print('Tables of the file examples.json. All are stochastically increasing in both directions, and rho > 2 tau - tau^2')
    P = test_examples()
    test_strict_version(P)
    test_ordinal_sums(rng)
    print('Lemma 2.2 on 300 random ordinal sums, tables with two rows on 300 random tables')
    print('Lemma 4.1 on %d tables T(h,t), %d of them stochastically increasing' % test_family())
    test_left_of_one_minus_one_over_N()
    print('Theorem 1.1 (c) for N = 2, ..., 12')
    print('Theorem 1.1 (d): the two identities, the estimate for n >= 71, and %d ordinal sums cell by cell' % test_all_values_near_one(P))
    print('Proposition 6.1 for m = 3, ..., 60, the largest excess is at m = %d' % test_symmetric_family())
    print('Theorem 1.2 and Lemma 5.1 on %d random tables with V increasing in U, %d of them increasing both ways' % test_upper_bound(rng))
    print('%.0f seconds' % (time.time() - start))
    print('CONFIRMED')


if __name__ == '__main__':
    main()
