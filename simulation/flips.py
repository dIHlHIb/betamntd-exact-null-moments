"""How often does the 3-way call (z < -2, |z| <= 2, z > 2) from R shuffles differ from the call with exact moments?
Simulated ultrametric trees and habitat-filtered communities. NEEDS NUMPY (for the shuffling); not part of check.py.
usage: python3 simulation/flips.py [n] [samples] [runs] [trees]      recorded output: 400 20 4 12"""
import os, sys, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from betamntd_exact import NullMoments, Tree, standardise
# some macOS builds of numpy raise spurious floating-point flags in matrix products; finiteness is asserted instead
np.seterr(divide='ignore', over='ignore', invalid='ignore')

def coalescent(n, rng):
    """random ultrametric binary tree (Kingman times)"""
    act = list(range(n)); h = [0.] * n; par = [0] * (2 * n - 1); ln = [0.] * (2 * n - 1); t = 0.; new = n
    while len(act) > 1:
        k = len(act); t += rng.exponential(2 / (k * (k - 1)))
        i, j = rng.choice(k, 2, replace=False)
        for u in (act[i], act[j]): par[u] = new; ln[u] = t - h[u]
        act = [x for z, x in enumerate(act) if z not in (i, j)] + [new]; h.append(t); new += 1
    return par, ln

def yule(n, rng):
    """random ultrametric binary tree with pure-birth times (longer tip branches relative to depth)"""
    act = list(range(n)); h = [0.] * n; par = [0] * (2 * n - 1); ln = [0.] * (2 * n - 1); t = 0.; new = n
    while len(act) > 1:
        k = len(act); t += rng.exponential(1 / k)
        i, j = rng.choice(k, 2, replace=False)
        for u in (act[i], act[j]): par[u] = new; ln[u] = t - h[u]
        act = [x for z, x in enumerate(act) if z not in (i, j)] + [new]; h.append(t); new += 1
    return par, ln

def tip_distances(par, ln, n):
    V = len(par); dep = np.zeros(V)
    for v in range(V - 2, -1, -1): dep[v] = dep[par[v]] + ln[v]
    below = [np.array([i]) if i < n else np.array([], int) for i in range(V)]; d = np.zeros((n, n))
    for v in range(V - 1):
        p = par[v]
        if len(below[p]): d[np.ix_(below[p], below[v])] = 2 * (dep[0] - dep[p]); d[np.ix_(below[v], below[p])] = 2 * (dep[0] - dep[p])
        below[p] = np.concatenate([below[p], below[v]])
    return d

n, S, runs, trees = [int(x) for x in (sys.argv[1:] + ['400', '20', '5', '6'][len(sys.argv) - 1:])]
R = 999; rows = []; te = ts = 0; share = []
for t in range(trees):
    rng = np.random.default_rng(100 + t)
    par, ln = (coalescent if t % 2 else yule)(n, rng)
    d = tip_distances(par, ln, n); V = len(par); tr = np.zeros(V)
    for v in range(V - 2, -1, -1): tr[v] = tr[par[v]] + rng.normal() * np.sqrt(ln[v])
    tr = (tr[:n] - tr[:n].mean()) / tr[:n].std(); reg = rng.lognormal(0, 1, n); P = np.zeros((S, n))
    for j in range(S):
        w = rng.uniform(.6, 3); pr = reg * np.exp(-(tr - rng.choice([-1, 1]) * .8) ** 2 / (2 * w * w)) + 1e-12
        sp = rng.choice(n, rng.integers(30, 121), replace=False, p=pr / pr.sum()); x = pr[sp] * rng.lognormal(0, 1, len(sp)); P[j, sp] = x / x.sum()
    mem = [np.flatnonzero(P[j]) for j in range(S)]; iu = np.triu_indices(S, 1)
    def stat(tip):                                     # species -> tip
        Q = np.stack([d[:, tip[m]].min(1)[tip] for m in mem]); X = P @ Q.T; return ((X + X.T) / 2)[iu]
    obs = stat(np.arange(n))
    t0 = time.perf_counter(); M = NullMoments(Tree(par, [float(x) for x in ln], {str(i): i for i in range(n)}))
    W = [{str(i): float(P[j, i]) for i in mem[j]} for j in range(S)]
    moments = [M.shuffle(W[i], W[j]) for i, j in zip(*iu)]
    mv = np.array([r[::2] for r in moments])
    # Use the same exact strict-cut comparison as the library. The Monte
    # Carlo estimates below still use sampled distances in floating point.
    scores = [standardise(M.observed(W[i], W[j]), r) for (i,j),r in zip(zip(*iu), moments)]
    if any(score is None for score in scores):
        raise ValueError('a pair has an unresolved score')
    z = np.array([score[0] for score in scores])
    te += time.perf_counter() - t0
    t0 = time.perf_counter()
    X = np.stack([stat(rng.permutation(n)) for _ in range(R * runs)]); ts += (time.perf_counter() - t0) / runs
    assert np.isfinite(X).all()
    c = (X - mv[:, 0]) / np.sqrt(mv[:, 1]); share.append((c.mean(), (c ** 2).mean()))
    sk, ku = (c ** 3).mean(0), (c ** 4).mean(0)
    for r in range(runs):
        Y = X[r * R:(r + 1) * R]; z9 = (obs - Y.mean(0)) / Y.std(0, ddof=1); Y = Y[:99]; z1 = (obs - Y.mean(0)) / Y.std(0, ddof=1)
        rows += list(zip([t] * len(z), [r] * len(z), z, z9, z1, sk, ku))
a = np.array(rows); z, z9, z1, sk, ku = a[:, 2:].T; call = lambda q: (q > 2).astype(int) - (q < -2)
print(f'n={n} samples={S} trees={trees} runs={runs} R={R}; pairs {len(z) // runs}; time exact {te:.2f}s, one 999-shuffle run {ts:.2f}s (all trees)')
print('per tree: mean and mean square of (shuffled X - exact mean)/exact sd (should be 0, 1):', ' '.join(f'({x:.3f},{y:.3f})' for x, y in share))
print('z quantiles 5/25/50/75/95:', np.quantile(z, [.05, .25, .5, .75, .95]).round(2), ' calls -/0/+ (%):', [round(100 * float(np.mean(call(z) == k)), 1) for k in (-1, 0, 1)])
print('null skewness, kurtosis, median over pairs:', np.median(sk).round(2), np.median(ku).round(2))
for nm, q, r in (('R=999', z9, 999), ('R=99', z1, 99)):
    se = np.sqrt(np.maximum(1 + z * sk + z * z * (ku - 1) / 4, 0) / r)
    print(f'{nm}: calls differing from exact-moment call {100 * np.mean(call(q) != call(z)):.2f} %; rms(z_shuffle - z) {np.sqrt(np.mean((q - z) ** 2)):.3f}, delta-method {np.sqrt(np.mean(se ** 2)):.3f}')
    for lo, hi in ((0., .05), (.05, .1), (.1, .2), (.2, .5), (.5, np.inf)):
        k = (abs(abs(z) - 2) >= lo) & (abs(abs(z) - 2) < hi); print(f'   distance of |z| to 2 in [{lo},{hi}): {k.sum() // runs} pairs, differing {100 * np.mean(call(q[k]) != call(z[k])) if k.any() else 0:.1f} %')
se2 = 1 + 2 * np.sign(z) * sk + (ku - 1); k = np.abs(np.abs(z) - 2) < .5
print(f'R * se(z)^2 at |z|=2, median over the pairs within 0.5 of the line: {np.median(se2[k]):.2f} (normal null: 3)')
two = [np.mean(call(a[(a[:, 0] == t) & (a[:, 1] == r), 3]) != call(a[(a[:, 0] == t) & (a[:, 1] == r + 1), 3])) for t in range(trees) for r in range(runs - 1)]
print(f'two independent 999-shuffle runs disagree on {100 * np.mean(two):.2f} % of pairs')
