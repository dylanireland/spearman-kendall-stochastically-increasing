#!/usr/bin/env python3
"""Second check of the paper

    A counterexample to the last conjecture of Hutchinson and Lai on Spearman's rho and Kendall's tau

It shares no code with verify.py and works in another way. Every example is written on a grid of N x N equal squares.
From the masses of the squares the distribution function C(u, v) = P(U <= u, V <= v) is computed at the grid points, and

    rho = 12 * (integral of C over the unit square) - 3,      tau = 4 * (mean of C(U, V)) - 1,

which are finite sums because C is bilinear on every square. V is stochastically increasing in U exactly if C(u, v) is a
concave function of u for every v. For the examples all numbers are whole numbers with a common denominator.
The comparison with other bounds and the copula of the preprint of 2004 use floating point numbers.

Python 3, no other packages. Run it with  python3 second_check.py . The last line is CONFIRMED or there is an error.
"""
import json
import math
import random
import sys
import time
from fractions import Fraction
from pathlib import Path


def fail(text):
    print('ERROR: ' + text)
    sys.exit(1)


# ------------------------------------------------------------------ distribution functions

class Copula:
    """Masses a[i][j] / total on the rectangles between the points cu[i], cu[i+1] and cv[j], cv[j+1] (whole numbers)."""

    def __init__(self, a, cu, cv, total):
        self.a, self.cu, self.cv, self.total = a, cu, cv, total
        n, m = len(a), len(a[0])
        C = [[0] * (m + 1)]
        for i in range(n):
            line, s = [0], 0
            for j in range(m):
                s += a[i][j]
                line.append(C[i][j + 1] + s)
            C.append(line)
        self.C = C
        if C[n][m] != total:
            fail('the masses do not add up')
        for i in range(n + 1):                  # U and V are uniform: C(u, 1) = u and C(1, v) = v
            if C[i][m] * cu[n] != cu[i] * total:
                fail('U is not uniform')
        for j in range(m + 1):
            if C[n][j] * cv[m] != cv[j] * total:
                fail('V is not uniform')

    def rho_tau(self):
        C, cu, cv = self.C, self.cu, self.cv
        area = mean = 0                         # four times the integral of C, four times the mean of C(U, V)
        for i in range(len(self.a)):
            for j in range(len(self.a[0])):
                corners = C[i][j] + C[i + 1][j] + C[i][j + 1] + C[i + 1][j + 1]
                area += corners * (cu[i + 1] - cu[i]) * (cv[j + 1] - cv[j])
                mean += corners * self.a[i][j]
        rho = Fraction(3 * area, self.total * cu[-1] * cv[-1]) - 3
        tau = Fraction(mean, self.total ** 2) - 1
        return rho, tau

    def concave_in_u(self):
        """V stochastically increasing in U."""
        C, cu = self.C, self.cu
        for j in range(1, len(self.cv)):
            for i in range(1, len(self.a)):
                if (C[i + 1][j] - C[i][j]) * (cu[i] - cu[i - 1]) > (C[i][j] - C[i - 1][j]) * (cu[i + 1] - cu[i]):
                    return False
        return True

    def concave_in_v(self):
        C, cv = self.C, self.cv
        for i in range(1, len(self.cu)):
            for j in range(1, len(self.a[0])):
                if (C[i][j + 1] - C[i][j]) * (cv[j] - cv[j - 1]) > (C[i][j] - C[i][j - 1]) * (cv[j + 1] - cv[j]):
                    return False
        return True


def on_equal_grid(numerators, denominator):
    """The table written on the coarsest grid of equal squares that contains its cells."""
    rows = [sum(r) for r in numerators]
    g = denominator
    for r in rows:
        g = math.gcd(g, r)
    lengths = [r // g for r in rows]
    if [sum(c) for c in zip(*numerators)] != rows:
        fail('rows and columns have different sums')
    N = sum(lengths)
    scale = 1
    for x in lengths:
        scale = scale * x // math.gcd(scale, x)
    big = []
    for r, x in zip(numerators, lengths):
        line = []
        for q, y in zip(r, lengths):
            line += [q * (scale // x) * (scale // y)] * y
        big += [line] * x
    edge = list(range(N + 1))
    return Copula(big, edge, edge, denominator * scale * scale)


def check_examples():
    data = json.loads((Path(__file__).resolve().parent / 'examples.json').read_text())
    found = {}
    for name, e in data.items():
        N = int(e['denominator'])
        c = on_equal_grid([[int(q) for q in r] for r in e['numerators']], N)
        rho, tau = c.rho_tau()
        if not (c.concave_in_u() and c.concave_in_v()):
            fail(name + ' is not stochastically increasing')
        if rho != Fraction(e['rho']) or tau != Fraction(e['tau']):
            fail(name + ' has other values than the data file')
        if not 1 - rho < (1 - tau) ** 2:
            fail(name + ' is no counterexample')
        print('  %-5s on %3d x %3d squares: tau = %.7f, rho = %.7f, bound 2 tau - tau^2 = %.7f, quotient %.6f'
              % (name, len(c.a), len(c.a), tau, rho, 1 - (1 - tau) ** 2, (1 - rho) / (1 - tau) ** 2))
        found[name] = (tau, rho)
    want = {'P1': ('9899/20000', '59637/80000'), 'P2': ('29899/45000', '79879/90000'), 'S9': ('157/324', '715/972')}
    for name, (t, r) in want.items():
        if found[name] != (Fraction(t), Fraction(r)):
            fail(name + ' is not the example of the paper')
    if not found['P2'][0] > Fraction(1, 2):
        fail('P2')
    # known values, to test the class Copula: n equal squares on the diagonal give tau = 1 - 1/n and rho = 1 - 1/n^2
    for n in range(1, 9):
        c = Copula([[int(i == j) for j in range(n)] for i in range(n)], list(range(n + 1)), list(range(n + 1)), n)
        if c.rho_tau() != (1 - Fraction(1, n * n), 1 - Fraction(1, n)):
            fail('equal squares')
    # and without the diagonal direction the test of the assumption has to fail
    if Copula([[0, 1], [1, 0]], [0, 1, 2], [0, 1, 2], 2).concave_in_u():
        fail('the test of stochastic increase accepts a decreasing pair')
    return found


# ------------------------------------------------------------------ given tau, find the example

def check_ranges(found):
    """Theorem 1.1 (c) and (d): for many given values of tau the parameters are computed and the inequality is tested."""
    alpha, beta = 1 - found['P1'][0], 1 - found['P1'][1]
    small = 1
    for k in range(400):                        # (d): tau from 0.993 to 0.99999
        d = Fraction(7, 1000) * Fraction(400 - k, 400) + Fraction(1, 10 ** 5) * Fraction(k, 400)       # d = 1 - tau
        n = int(alpha / d)                      # alpha/(n+1) < d <= alpha/n
        if n < 71:
            fail('n is too small')
        lo, hi = Fraction(0), Fraction(1)       # alpha (n + x^2)/(n + x)^2 falls from alpha/n to alpha/(n+1) for x in [0, 1]
        for _ in range(40):
            x = (lo + hi) / 2
            if alpha * (n + x * x) >= d * (n + x) ** 2:
                lo = x
            else:
                hi = x
        x = lo.limit_denominator(10 ** 6)
        one_minus_tau = alpha * (n + x ** 2) / (n + x) ** 2
        one_minus_rho = beta * (n + x ** 3) / (n + x) ** 3
        if abs(one_minus_tau - d) > Fraction(1, 10 ** 8):
            fail('tau is not reached')
        margin = 1 - one_minus_rho / one_minus_tau ** 2
        if margin <= 0:
            fail('the inequality holds at tau = %.6f' % (1 - d))
        small = min(small, margin)
    count = 0
    for N in range(2, 60):                      # (c)
        for k in range(1, 21):
            d = Fraction(1, N) + Fraction(1, 18 * N * N) * Fraction(k, 20)
            t = (d - Fraction(1, N)) * 9 * N * N / 37
            if not 0 < t <= Fraction(1, 72):
                fail('t outside its range')
            one_minus_rho = Fraction(1, N * N) + Fraction(49, 6) * t / N ** 3
            if not one_minus_rho < d * d:
                fail('(c) fails')
            count += 1
    # the formulas used for (c), on a grid: N = 2, 3, 4, 5 and t = 1/72, 1/100
    for N in (2, 3, 4, 5):
        for t in (Fraction(1, 72), Fraction(1, 100)):
            q = [[Fraction(1, 2) - t, t, 0], [t, Fraction(1, 72) - t, Fraction(5, 72)], [0, Fraction(5, 72), Fraction(25, 72)]]
            size = 3 + N - 2
            a = [[0] * size for _ in range(size)]
            unit = 72 * 100 * N
            for i in range(size):
                for j in range(size):
                    v = Fraction(2, N) * q[i][j] if i < 3 and j < 3 else Fraction(int(i == j), N)
                    if (v * unit).denominator != 1:
                        fail('unit')
                    a[i][j] = int(v * unit)
            c = on_equal_grid(a, unit)
            rho, tau = c.rho_tau()
            if not (c.concave_in_u() and c.concave_in_v()):
                fail('(c): not stochastically increasing')
            if 1 - tau != Fraction(1, N) + Fraction(37, 9) * t / N ** 2 or 1 - rho != Fraction(1, N * N) + Fraction(49, 6) * t / N ** 3:
                fail('(c): formulas')
    return float(small), count


# ------------------------------------------------------------------ the upper bound

def random_bands(rng):
    """V given U = u is uniform on a union of one or two random intervals whose ends move to the right with u; then V is
    replaced by G(V), where G is its distribution function. Returns a Copula in which V increases in U."""
    n = rng.randint(2, 6)
    L = 12
    parts = rng.randint(1, 2)
    ends = [sorted(rng.randint(0, L) for _ in range(n)) for _ in range(2 * parts)]
    dens = [[0] * L for _ in range(n)]
    for i in range(n):
        for k in range(parts):
            a, b = sorted((ends[2 * k][i], ends[2 * k + 1][i]))
            if a == b:
                a, b = (a, a + 1) if a < L else (a - 1, a)
            for z in range(a, b):
                dens[i][z] += Fraction(1, parts * (b - a))
    length = [rng.randint(1, 9) for _ in range(n)]
    mass = [[Fraction(length[i], sum(length)) * dens[i][z] for z in range(L)] for i in range(n)]
    keep = [z for z in range(L) if any(row[z] for row in mass)]
    unit = 1
    for row in mass:
        for x in row:
            unit = unit * Fraction(x).denominator // math.gcd(unit, Fraction(x).denominator)
    a = [[int(row[z] * unit) for z in keep] for row in mass]
    cu = [0]
    for row in a:
        cu.append(cu[-1] + sum(row))
    cv = [0]
    for col in zip(*a):
        cv.append(cv[-1] + sum(col))
    return Copula(a, cu, cv, unit)


def check_upper_bound(rng):
    used = 0
    closest = 1.0
    while used < 6000:
        c = random_bands(rng)
        if not c.concave_in_u():
            continue
        rho, tau = c.rho_tau()
        if tau < 0:
            fail('tau is negative')
        g = 3 * tau - rho
        if g < 0 or g * g < 4 * tau ** 3:
            fail('Theorem 1.2 fails')
        if 0 < tau < 1:
            if g * g == 4 * tau ** 3:
                fail('equality')
            closest = min(closest, 3 * float(tau) - 2 * float(tau) ** 1.5 - float(rho))
        used += 1
    # the function s that is 1 for u' - u > d and 0 for u' - u < d: sums over a grid against the formula
    for d in (0.2, 0.5, 0.8):
        N = 1000
        i1 = i2 = 0.0
        for k in range(N):                      # u' - u lies between k/N and (k+1)/N on a strip of area (1 - z)/N
            z = (k + 0.5) / N
            if z > d:
                i1 += (1 - z) / N
                i2 += z * (1 - z) / N
        t = 2 * i1
        if abs(t - (1 - d) ** 2) > 1e-5 or abs(6 * i2 - (3 * t - 2 * t ** 1.5)) > 1e-5:
            fail('extremal function')
    return used, closest


def ours(t):
    return 3 * t - 2 * t ** 1.5


def all_copulas(t):
    """Largest rho for given tau among all copulas: -Phi(-tau) with (18) and (19) of Schreyer, Paulin and Trutschnig."""
    if t >= 1:
        return 1.0
    x, n = -t, 2
    while not (2 - n) / n <= x <= (3 - n) / (n - 1):
        n += 1
    return 1 + 4 / n ** 2 - 3 / n - 3 * x / n + (n - 2) / (math.sqrt(2) * n ** 2 * math.sqrt(n - 1)) * max(0.0, n - 2 + n * x) ** 1.5


def through_xi(x):
    """Largest rho for given xi: M in Theorem 1 of Ansari and Rockel."""
    if x <= 0.3:
        b = math.sqrt(6 * x) / (2 * math.cos(math.acos(-3 * math.sqrt(6 * x) / 5) / 3))
        return b - 0.3 * b * b
    b = (5 + math.sqrt(5 * (6 * x - 1))) / (10 * (1 - x))
    return 1 - 1 / (2 * b * b) + 1 / (5 * b ** 3)


def compare_bounds():
    for k in range(1, 5000):
        t = k / 5000
        o, a, x = ours(t), all_copulas(t), through_xi(t)
        if not 2 * t - t * t < o < min(a, x):
            fail('order of the bounds at tau = %.4f' % t)
        if (1 - o) < 0.75 * (1 - t) ** 2 - 1e-12 or (1 - a) >= 0.75 * (1 - t) ** 2:
            fail('constant 3/4')
    for k in range(1, 101):                     # the formula of M against its description by the parameters b and c
        b = c = k / 100
        if abs(through_xi(b * b / 2 - b ** 3 / 5) - (b - 0.3 * b * b)) > 1e-9:
            fail('M, first part')
        if abs(through_xi(1 - c + 0.3 * c * c) - (1 - c * c / 2 + c ** 3 / 5)) > 1e-9:
            fail('M, second part')
    # the formula of the region against ordinal sums of decreasing pairs: weights r, ..., r, l
    for n in range(2, 12):
        for k in range(1, 10):
            r = 1 / n + (1 / (n - 1) - 1 / n) * k / 10
            l = 1 - (n - 1) * r
            t = 1 - 2 * ((n - 1) * r * r + l * l)
            if abs(all_copulas(t) - (1 - 2 * ((n - 1) * r ** 3 + l ** 3))) > 1e-9:
                fail('region of all copulas')
    print('      tau    conjecture    Theorem 1.2    through xi    all copulas')
    for t in (0.1, 0.25, 0.5, 0.75, 0.9):
        print('     %.2f      %.4f         %.4f         %.4f         %.4f' % (t, min(1.5 * t, 2 * t - t * t), ours(t), through_xi(t), all_copulas(t)))


# ------------------------------------------------------------------ the copula of the preprint of 2004

def archimax(p, q, r, a):
    """The function l with C(u, v) = exp(-l(-log u, -log v)) for the Gumbel generator with parameter a and
    A(t) = (1-p)(1-t) + (1-q) t + ((p(1-t))^r + (q t)^r)^(1/r)."""
    def A(t):
        return (1 - p) * (1 - t) + (1 - q) * t + ((p * (1 - t)) ** r + (q * t) ** r) ** (1 / r)

    def l(x, y):
        m = max(x, y)
        X, Y = (x / m) ** a, (y / m) ** a
        return m * ((X + Y) * A(X / (X + Y))) ** (1 / a)
    return A, l


def check_preprint():
    p, q, r, target = 0.5, 0.6, 1.5, 0.97836

    def simpson(f, lo, hi, n):
        h = (hi - lo) / n
        return h / 3 * (f(lo) + f(hi) + 4 * sum(f(lo + h * k) for k in range(1, n, 2)) + 2 * sum(f(lo + h * k) for k in range(2, n, 2)))

    def tau_rho(B, n, cuts):
        """tau = 1 - the integral of (B - w B')(B + (1-w) B')/B^2 and rho = 12 * the integral of (1+B)^-2, minus 3."""
        eps = 1e-6

        def f(w):
            w = min(max(w, 2e-6), 1 - 2e-6)
            b, s = B(w), (B(w + eps) - B(w - eps)) / (2 * eps)
            return (b - w * s) * (b + (1 - w) * s) / (b * b)
        return (1 - sum(simpson(f, a, b, n) for a, b in zip(cuts, cuts[1:])),
                12 * sum(simpson(lambda w: (1 + B(w)) ** -2, a, b, n) for a, b in zip(cuts, cuts[1:])) - 3)

    A, _ = archimax(p, q, r, 1.0)
    tau_A, _ = tau_rho(A, 4000, [0.0, 0.02, 0.98, 1.0])
    a = (1 - tau_A) / (1 - target)              # because 1 - tau = (1 - tau_A)/a
    _, l = archimax(p, q, r, a)
    tau, rho = tau_rho(lambda w: l(w, 1 - w), 4000, [0.0, 0.4, 0.6, 1.0])
    if abs(tau - target) > 2e-6:
        fail('tau of the copula of the preprint: %.8f' % tau)
    if abs(rho - 0.99930279) > 2e-7 or rho > 1 - (1 - tau) ** 2:
        fail('rho of the copula of the preprint: %.8f' % rho)
    rng = random.Random(4)
    for _ in range(200):                        # max-stable: l(sx, sy) = s l(x, y), also from the formula with A
        x, y, s = rng.uniform(0.1, 3), rng.uniform(0.1, 3), rng.uniform(0.1, 5)
        direct = ((x ** a + y ** a) * A(x ** a / (x ** a + y ** a))) ** (1 / a)
        if abs(l(x, y) / direct - 1) > 1e-9 or abs(l(s * x, s * y) / (s * direct) - 1) > 1e-9:
            fail('homogeneity')
    N = 500                                     # the approximation by N x N squares, as in the preprint
    C = [[0.0] * (N + 1) for _ in range(N + 1)]
    for i in range(1, N + 1):
        for j in range(1, N + 1):
            C[i][j] = j / N if i == N else i / N if j == N else math.exp(-l(-math.log(i / N), -math.log(j / N)))
    area = mean = 0.0
    for i in range(N):
        for j in range(N):
            m = (C[i][j] + C[i + 1][j] + C[i][j + 1] + C[i + 1][j + 1]) / 4
            area += m / N ** 2
            mean += m * (C[i + 1][j + 1] - C[i][j + 1] - C[i + 1][j] + C[i][j])
    if abs(4 * mean - 1 - 0.978097) > 1e-6 or abs(12 * area - 3 - 0.999295) > 1e-6 or 12 * area - 3 > 1 - (2 - 4 * mean) ** 2:
        fail('grid approximation')
    print('  Gumbel parameter %.4f: tau = %.6f, rho = %.6f, 2 tau - tau^2 = %.6f; %d x %d squares: tau = %.6f, rho = %.6f'
          % (a, tau, rho, 1 - (1 - tau) ** 2, N, N, 4 * mean - 1, 12 * area - 3))


def main():
    start = time.time()
    print('Examples on grids of equal squares')
    found = check_examples()
    margin, count = check_ranges(found)
    print('Theorem 1.1 (d) for 400 values of tau from 0.993 on (smallest margin %.1e), (c) for %d values' % (margin, count))
    used, closest = check_upper_bound(random.Random(2010))
    print('Theorem 1.2 for %d random copulas with V increasing in U, never closer than %.4f' % (used, closest))
    print('Bounds for rho: conjectured, Theorem 1.2, from the results on xi, best for all copulas')
    compare_bounds()
    print('The copula of the preprint of 2004 satisfies the inequality')
    check_preprint()
    print('%.0f seconds' % (time.time() - start))
    print('CONFIRMED')


if __name__ == '__main__':
    main()
