#!/usr/bin/env python3
"""Exact rational check of the closed formulas (Theorems 1-3, Lemma 2) against full enumeration.
Standard library only.  usage: python3 checks/exact.py [trees_per_n] [nmax] [seed]"""
import random, sys
from fractions import Fraction as Fr
from itertools import combinations, permutations
from math import comb, factorial

def C(x, y):
    return comb(x, y) if 0 <= y <= x else 0

# ---------- trees: list of (frozenset of tips, branch length above it), root excluded
def random_ultrametric(n, rng):
    act = [(frozenset([i]), 0) for i in range(n)]      # (tips, height)
    out, h = [], 0
    while len(act) > 1:
        h += rng.randint(0 if h else 1, 3)              # zero-length branches occur
        m = min(len(act), rng.choice([2, 2, 2, 3]))     # polytomies occur
        pick = rng.sample(range(len(act)), m)
        for i in pick:
            out.append((act[i][0], h - act[i][1]))
        new = frozenset().union(*(act[i][0] for i in pick))
        act = [x for i, x in enumerate(act) if i not in pick] + [(new, h)]
    return out

def random_general(n, rng):
    t = random_ultrametric(n, rng)
    return [(v, rng.randint(0, 5)) for v, _ in t]

def dist(n, edges):
    return [[sum(l for v, l in edges if (x in v) != (y in v)) for y in range(n)] for x in range(n)]

# ---------- closed formulas (ultrametric)
class Ultra:
    def __init__(s, n, edges):
        s.n, s.e = n, [(v, len(v), l) for v, l in edges]
        s.dis = [(N, M, l * k) for v, N, l in s.e for w, M, k in s.e if not (v & w)]
        s.nest = [(min(N, M), max(N, M), l * k) for v, N, l in s.e for w, M, k in s.e if v & w]
    def m(s, k):
        n = s.n
        return Fr(2, n) * sum(Fr(l * N * C(n - N, k), C(n - 1, k)) for _, N, l in s.e)
    def sq(s, k):                                        # E D_x^2
        n = s.n
        return Fr(4, n) * sum(Fr(c * N * C(n - M, k), C(n - 1, k)) for N, M, c in s.nest)
    def same(s, k):                                      # E D_x D_x', both foci face the same target set
        n = s.n
        z = sum(c * N * (M - 1) * C(n - M, k) for N, M, c in s.nest)
        z += sum(c * N * M * C(n - N - M, k) for N, M, c in s.dis)
        return Fr(4 * z, n * (n - 1) * C(n - 2, k))
    def opp(s, a, b, sh):                                # E D_x D_y, x only in A, y only in B
        n, p, q, tot = s.n, a - sh - 1, b - sh - 1, 0
        for N, M, c in s.dis:
            o = n - N - M
            tot += c * N * M * C(o, sh) * sum(C(N - 1, p - t) * C(o - sh, t) * C(M - 1 + o - sh - t, q) for t in range(p + 1))
        return Fr(4 * tot, n * (n - 1) * C(n - 2, sh) * C(n - 2 - sh, p) * C(n - 2 - sh - p, q))

# ---------- ball formulas (any tree)
class Balls:
    def __init__(s, n, d):
        s.n, s.d = n, d
        s.lev = [sorted({0} | {d[x][y] for y in range(n) if y != x}) for x in range(n)]
    def m(s, k):
        n, d = s.n, s.d
        z = 0
        for x in range(n):
            r = sorted(d[x][y] for y in range(n) if y != x); prev = 0
            for i, v in enumerate(r):
                z += (v - prev) * C(n - 1 - i, k); prev = v
        return Fr(z, n * C(n - 1, k))
    def sq(s, k):
        n, d, z = s.n, s.d, 0
        for x in range(n):
            r = sorted(d[x][y] for y in range(n) if y != x); prev = 0
            for i, v in enumerate(r):
                z += (v * v - prev * prev) * C(n - 1 - i, k); prev = v
        return Fr(z, n * C(n - 1, k))
    def _cells(s, x, y):
        n, d = s.n, s.d
        for t, t2 in zip(s.lev[x], s.lev[x][1:]):
            for u, u2 in zip(s.lev[y], s.lev[y][1:]):
                yield (t2 - t) * (u2 - u), t, u
    def same(s, k):
        n, d, z = s.n, s.d, 0
        for x in range(n):
            for y in range(n):
                if x == y: continue
                R = [w for w in range(n) if w not in (x, y)]
                for ar, t, u in s._cells(x, y):
                    z += ar * C(n - 2 - sum(d[x][w] <= t or d[y][w] <= u for w in R), k)
        return Fr(z, n * (n - 1) * C(n - 2, k))
    def opp(s, a, b, sh):
        n, d, z, p, q = s.n, s.d, 0, a - sh - 1, b - sh - 1
        for x in range(n):
            for y in range(n):
                if x == y: continue
                R = [w for w in range(n) if w not in (x, y)]
                for ar, t, u in s._cells(x, y):
                    if t >= d[x][y] or u >= d[x][y]: continue
                    # A must avoid the ball of y, B the ball of x
                    al = sum(d[x][w] <= t and d[y][w] > u for w in R)
                    be = sum(d[y][w] <= u and d[x][w] > t for w in R)
                    o = sum(d[x][w] > t and d[y][w] > u for w in R)
                    z += ar * C(o, sh) * sum(C(al, p - i) * C(o - sh, i) * C(be + o - sh - i, q) for i in range(p + 1))
        return Fr(z, n * (n - 1) * C(n - 2, sh) * C(n - 2 - sh, p) * C(n - 2 - sh - p, q))

def combine(e1, e2, q1, q2, cross, a, b):
    """mean and variance of 1/2 (S_A/a + S_B/b), then of (S_A+S_B)/(a+b)"""
    out = []
    for u, v in ((Fr(1, 2 * a), Fr(1, 2 * b)), (Fr(1, a + b), Fr(1, a + b))):
        mean = u * e1 + v * e2
        out += [mean, u * u * q1 + v * v * q2 + 2 * u * v * cross - mean ** 2]
    return tuple(out)

def independent_moments(U, a, b):
    """Theorem 2: A, B independent uniform tip sets of sizes a, b"""
    n, e = U.n, U.e
    miss = lambda N, k: Fr(C(n - N, k), C(n, k))
    def first(a, b): return 2 * sum(l * Fr(a * N, n) * miss(N, b) for _, N, l in e)
    def second(a, b):
        z = sum(c * (Fr(a * N, n) + Fr(a * (a - 1) * N * (M - 1), n * (n - 1))) * miss(M, b) for N, M, c in U.nest)
        z += sum(c * Fr(a * (a - 1) * N * M, n * (n - 1)) * miss(N + M, b) for N, M, c in U.dis)
        return 4 * z
    cross = 4 * sum(c * N * M * Fr(C(n - M - 1, a - 1) * C(n - N - 1, b - 1), C(n, a) * C(n, b)) for N, M, c in U.dis)
    return combine(first(a, b), first(b, a), second(a, b), second(b, a), cross, a, b)

def independent_moments_any(n, d, a, b):
    """Theorem 3: the same for ANY distance matrix. Closed balls include their centre."""
    lev = [sorted(set(d[x])) for x in range(n)]
    ball = lambda x, t: frozenset(w for w in range(n) if d[x][w] <= t)
    cell = [[(t2 - t, t, ball(x, t)) for t, t2 in zip(lev[x], lev[x][1:])] for x in range(n)]
    miss = lambda c, k: Fr(C(n - c, k), C(n, k))
    def first(k): return sum(w * miss(len(K), k) for x in range(n) for w, _, K in cell[x])
    def square(k): return sum(w * w2 * miss(len(K | K2), k) for x in range(n) for w, _, K in cell[x] for w2, _, K2 in cell[x])
    def full(k):                                         # E (sum over all tips of D(x,B))^2 : the only union-of-balls term
        return sum(w * w2 * miss(len(K | K2), k) for x in range(n) for y in range(n) for w, _, K in cell[x] for w2, _, K2 in cell[y])
    def second(a, b):
        r = Fr(a * (a - 1), n * (n - 1)) if n > 1 else 0
        return r * full(b) + (Fr(a, n) - r) * square(b)
    def phi(x, r, k):                                    # needs ball sizes only
        return sum(w * Fr(C(n - 1 - len(K), k - 1), C(n, k)) for w, t, K in cell[x] if t < r)
    cross = sum(phi(x, d[x][y], b) * phi(y, d[x][y], a) for x in range(n) for y in range(n))
    return combine(Fr(a, n) * first(b), Fr(b, n) * first(a), second(a, b), second(b, a), cross, a, b)

def independent_enumeration(n, d, a, b):
    t = [0] * 5; c = 0
    for A in combinations(range(n), a):
        for B in combinations(range(n), b):
            u = sum(min(d[x][y] for y in B) for x in A); v = sum(min(d[x][y] for x in A) for y in B); c += 1
            t[0] += u; t[1] += v; t[2] += u * u; t[3] += v * v; t[4] += u * v
    return combine(*(Fr(z, c) for z in t), a, b)

def within(r, r2, bound):
    """|mean - mean2| <= bound and |sd - sd2| <= bound, decided in exact arithmetic"""
    z = r[1] + r2[1] - bound ** 2
    return abs(r[0] - r2[0]) <= bound and (z <= 0 or z * z <= 4 * r[1] * r2[1])

def spread(n, edges):
    h = [sum(l for v, l in edges if x in v) for x in range(n)]
    return max(h) - min(h)

def moments(F, a, b, sh, f, g):
    """mean and variance of X = 1/2 [ sum_U f_i D_i + sum_V g_j D_j ]"""
    F1, F2, G1, G2 = sum(f), sum(x * x for x in f), sum(g), sum(x * x for x in g)
    u, v = len(f), len(g)
    mb = F.m(b) if u else 0
    ma = F.m(a) if v else 0
    var = 0
    if u: var += F2 * (F.sq(b) - mb ** 2)
    if u > 1: var += (F1 ** 2 - F2) * (F.same(b) - mb ** 2)
    if v: var += G2 * (F.sq(a) - ma ** 2)
    if v > 1: var += (G1 ** 2 - G2) * (F.same(a) - ma ** 2)
    if u and v: var += 2 * F1 * G1 * (F.opp(a, b, sh) - ma * mb)
    return (F1 * mb + G1 * ma) / 2, var / 4

def enumerate_all(n, d, a, b, sh, f, g):
    """species 0..u-1 only in A, u..u+v-1 only in B, next sh shared, rest absent"""
    u, v = a - sh, b - sh
    s1 = s2 = 0
    for pi in permutations(range(n), u + v + sh):
        A = pi[:u] + pi[u + v:]; B = pi[u:]
        X = sum(f[i] * min(d[pi[i]][y] for y in B) for i in range(u)) + \
            sum(g[j] * min(d[pi[u + j]][y] for y in A) for j in range(v))
        s1 += X; s2 += X * X
    N = factorial(n) // factorial(n - u - v - sh)
    e = Fr(s1, N)
    return e / 2, (Fr(s2, N) - e * e) / 4

def main():
    T = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    nmax = int(sys.argv[2]) if len(sys.argv) > 2 else 6
    rng = random.Random(int(sys.argv[3]) if len(sys.argv) > 3 else 1)
    # the two hand-computed examples (tips p,q,r,t = 0,1,2,3)
    ex1 = [(frozenset([0]), 1), (frozenset([1]), 1), (frozenset([2]), 2), (frozenset([3]), 4), (frozenset([0, 1]), 1), (frozenset([0, 1, 2]), 2)]
    ex2 = [(frozenset([0]), 1), (frozenset([1]), 5), (frozenset([2]), 1), (frozenset([3]), 5), (frozenset([0, 1]), 1)]
    f, g = [Fr(1, 2)], [Fr(1, 4)]
    print('hand example 1', *moments(Ultra(4, ex1), 2, 2, 1, f, g), '| enumeration', *enumerate_all(4, dist(4, ex1), 2, 2, 1, f, g))
    print('hand example 2', *moments(Balls(4, dist(4, ex2)), 2, 2, 1, f, g), '| enumeration', *enumerate_all(4, dist(4, ex2), 2, 2, 1, f, g))
    ex3 = [(frozenset([0]), 1), (frozenset([1]), 1), (frozenset([2]), 2), (frozenset([0, 1]), 1)]
    print('hand example 3', *independent_moments(Ultra(3, ex3), 1, 1)[:2], '| enumeration', *independent_enumeration(3, dist(3, ex3), 1, 1)[:2])
    rc = rb = 0
    cases = bad = wrong_applied = ic = ib = gc = gb = 0
    for n in range(3, nmax + 1):
        for _ in range(T):
            eu = random_ultrametric(n, rng); eg = random_general(n, rng)
            du, dg = dist(n, eu), dist(n, eg)
            U, BU, BG = Ultra(n, eu), Balls(n, du), Balls(n, dg)
            ep = [(v, max(0, 50 * l + rng.randint(-1, 1))) for v, l in eu]          # ultrametric up to "rounding"
            dp, UP, UG = dist(n, ep), Ultra(n, ep), Ultra(n, eg)
            for a in range(1, n + 1):
                for b in range(1, n + 1):
                    ic += 1; ib += independent_moments(U, a, b) != independent_enumeration(n, du, a, b)
                    r = independent_enumeration(n, dg, a, b)
                    gc += 1; gb += independent_moments_any(n, dg, a, b) != r
                    for V, e, t in ((UG, eg, r), (UP, ep, independent_enumeration(n, dp, a, b))):
                        w = independent_moments(V, a, b); D = spread(n, e)
                        rc += 1; rb += not (within(t[:2], w[:2], D) and within(t[2:], w[2:], D))
            for a in range(1, n + 1):
                for b in range(1, n + 1):
                    for sh in range(max(0, a + b - n), min(a, b) + 1):
                        if a == b == sh: continue
                        f = [Fr(rng.randint(1, 9), 10) for _ in range(a - sh)]
                        g = [Fr(rng.randint(1, 9), 10) for _ in range(b - sh)]
                        r = enumerate_all(n, du, a, b, sh, f, g)
                        cases += 2
                        bad += moments(U, a, b, sh, f, g) != r
                        bad += moments(BU, a, b, sh, f, g) != r
                        r = enumerate_all(n, dg, a, b, sh, f, g)
                        cases += 1
                        bad += moments(BG, a, b, sh, f, g) != r
                        w = moments(UG, a, b, sh, f, g); c = (sum(f) + sum(g)) / 2
                        wrong_applied += w != r
                        rc += 1; rb += not within(r, w, c * spread(n, eg))
                        r = enumerate_all(n, dp, a, b, sh, f, g); w = moments(UP, a, b, sh, f, g)
                        rc += 1; rb += not within(r, w, c * spread(n, ep))
    print(f'Theorem 1, ultrametric trees: comparisons {cases // 3}; ball version, any tree: comparisons {cases - cases // 3}; disagreements {bad}')
    print(f'Theorem 1 formula used on trees that are not ultrametric: different from the true value in {wrong_applied} of {cases // 3}')
    print(f'Theorem 2, ultrametric trees, both statistics: comparisons {ic}, disagreements {ib}')
    print(f'Theorem 3, any tree, both statistics: comparisons {gc}, disagreements {gb}')
    print(f'Lemma 2, error bound on trees that are not ultrametric: cases {rc}, bound violated {rb}')
    return bad + ib + gb + rb
if __name__ == '__main__':
    sys.exit(1 if main() else 0)
