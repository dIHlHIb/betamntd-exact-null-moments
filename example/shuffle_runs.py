"""The example pair by ordinary shuffling: 20 runs of 999 shuffles, next to the exact value.
Standard library only.  usage: python3 example/shuffle_runs.py"""
import os, random, statistics, sys
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.dirname(here))
from betamntd_exact import NullMoments, presence_weights, read_list, read_newick, standardise
M = NullMoments(read_newick(open(os.path.join(here, 'tree.nwk')).read())); names = sorted(M.pool)
A, B = (sorted(read_list(os.path.join(here, f'site_{x}.txt'))[0]) for x in 'AB')
p, q = presence_weights(A, B); x = M.observed(p, q); z = standardise(x, M.shuffle(p, q))[0]
d = {u: M.nearest(names, [u]) for u in names}; rng = random.Random(1); runs = []
for _ in range(20):
    X = []
    for _ in range(999):
        t = dict(zip(names, rng.sample(names, len(names)))); a, b = [t[u] for u in A], [t[u] for u in B]
        X.append((sum(min(map(d[u].get, b)) for u in a) + sum(min(map(d[u].get, a)) for u in b)) / (len(a) + len(b)))
    runs.append((x - statistics.fmean(X)) / statistics.stdev(X))
print(f'exact betaNTI: {z:.3f}')
print('20 runs of 999 shuffles:', ' '.join(f'{r:.3f}' for r in sorted(runs)))
print(f'runs below -2: {sum(r < -2 for r in runs)}, runs above -2: {sum(r >= -2 for r in runs)}')
