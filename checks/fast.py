"""betamntd_exact.py (reported numbers) against exact fractions, random shuffles and brute force; rounded trees; messages.
Standard library only.  usage: python3 checks/fast.py"""
import math, os, random, sys
from fractions import Fraction as Fr
here = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [here, os.path.dirname(here)]
from exact import Ultra, moments, independent_moments
from betamntd_exact import NullMoments, read_newick, standardise, presence_weights, decision, Result
rng = random.Random(3); fails = []
def check(ok, text):
    print(('ok    ' if ok else 'FAIL  ') + text)
    if not ok: fails.append(text)

def tree(n, step=lambda: rng.randint(0, 3), extra=0):
    """random ultrametric tree with polytomies and zero-length branches: Newick text and (clade, length) list.
    The last `extra` tips are left out of the list: they do not belong to the pool."""
    act = [(f'sp_{i}', 0, frozenset([i] if i < n - extra else [])) for i in range(n)]; h = 0; E = []
    while len(act) > 1:
        h += step() or (h == 0); pick = rng.sample(range(len(act)), min(len(act), rng.choice([2, 2, 2, 3])))
        for i in pick: E.append((act[i][2], h - act[i][1]))
        new = ('(' + ','.join(f'{act[i][0]}:{h - act[i][1]!r}' for i in pick) + ')', h, frozenset().union(*(act[i][2] for i in pick)))
        act = [x for i, x in enumerate(act) if i not in pick] + [new]
    return act[0][0] + ';', [e for e in E if e[0]]

# 1. against exact fractions
w1 = w2 = w3 = 0; c1 = c2 = 0
for n in (2, 3, 4, 6, 9, 15, 25, 40):
    for extra in (0, 0, 3):
        text, E = tree(n + extra, extra=extra); U = Ultra(n, E); T = read_newick(text)
        M = NullMoments(T, [f'sp {i}' for i in range(n)]); d = [[sum(l for v, l in E if (x in v) != (y in v)) for y in range(n)] for x in range(n)]
        for _ in range(12):
            a, b = rng.randint(1, n), rng.randint(1, n); sh = rng.randint(max(0, a + b - n), min(a, b))
            e = [float(x) for x in independent_moments(U, a, b)]; r, r2 = M.independent(a, b, 'halves'), M.independent(a, b, 'pooled'); c2 += 1
            scale = max(e[0], e[2]) or 1
            w2 = max(w2, abs(r.mean - e[0]) / scale, abs(r2.mean - e[2]) / scale, abs(r.var - e[1]) / scale ** 2, abs(r2.var - e[3]) / scale ** 2)
            if a == b == sh: continue
            t = rng.sample(range(n), n); A, B = t[:a], t[a - sh:a - sh + b]; both = set(A) & set(B)
            p = {x: Fr(rng.randint(1, 20), 100) for x in A}; q = {x: Fr(rng.randint(1, 20), 100) for x in B}
            m, v = moments(U, a, b, sh, [w for x, w in p.items() if x not in both], [w for x, w in q.items() if x not in both])
            obs = float(sum(w * min(d[x][y] for y in B) for x, w in p.items()) + sum(w * min(d[x][y] for x in A) for y, w in q.items())) / 2
            P, Q = ({f'sp_{x}': float(w) for x, w in S.items()} for S in (p, q)); r = M.shuffle(P, Q); c1 += 1
            w1 = max(w1, abs(r.mean - float(m)) / (float(m) or 1), abs(r.var - float(v)) / (float(m) ** 2 or 1)); w3 = max(w3, abs(M.observed(P, Q) - obs))
check(w1 < 1e-12, f'shuffling against exact fractions, up to 40 tips: {c1} cases, largest error {w1:.1e} (variance: relative to the squared mean)')
check(w2 < 1e-12, f'independent samples against exact fractions: {c2} cases, largest error {w2:.1e} (variance: relative to the squared mean)')
check(w3 < 1e-12, f'observed value against brute force: {c1} cases, largest error {w3:.1e}')

# 2. against shuffles with a fixed seed
n, R = 60, 20000; text, E = tree(n, lambda: rng.random()); T = read_newick(text); M = NullMoments(T); names = list(T.tips); worst = 0
d = {x: M.nearest(names, [x]) for x in names}
for a, b, sh in ((10, 25, 4), (6, 6, 0), (12, 8, 7)):
    A, B = names[:a], names[a - sh:a - sh + b]; p = {x: rng.random() for x in A}; q = {x: rng.random() for x in B}; r = M.shuffle(p, q); X = []
    for _ in range(R):
        s = dict(zip(names, rng.sample(names, n))); sa, sb = [s[x] for x in A], [s[x] for x in B]
        X.append((sum(p[x] * min(map(d[s[x]].get, sb)) for x in A) + sum(q[y] * min(map(d[s[y]].get, sa)) for y in B)) / 2)
    m = sum(X) / R; dev = [(x - m) ** 2 for x in X]; v = sum(dev) / (R - 1); se = math.sqrt(sum((y - v) ** 2 for y in dev)) / R
    worst = max(worst, abs(m - r.mean) / (r.sd / math.sqrt(R)), abs(v - r.var) / se)
check(worst < 5, f'three settings against {R} shuffles each, 60 tips: largest deviation {worst:.1f} standard errors')

# 3. branch lengths rounded as in a tree file
def rounded(text, digits):
    out = ''
    while ':' in text:
        i = text.index(':') + 1; j = i
        while text[j] not in ',);': j += 1
        out += text[:i] + f'{float(text[i:j]) / M.height:.{digits}f}'; text = text[j:]
    return out + text
p, q = presence_weights(names[:20], names[12:40]); full = NullMoments(read_newick(rounded(text, 15))); f = full.shuffle(p, q)
check(full.exact and f.bound < 1e-9, 'a tree written with 15 decimals counts as exactly ultrametric')
for digits in (8, 6, 4):
    N = NullMoments(read_newick(rounded(text, digits))); r = N.shuffle(p, q); z = standardise(N.observed(p, q), r); z0 = standardise(full.observed(p, q), f)[0]
    check(not N.exact and z[1] <= z[0] <= z[2] and abs(r.mean - f.mean) < 10 ** -digits * 60 and abs(z[0] - z0) < 0.1,
          f'{digits} decimals: accepted, relative spread {N.relative:.1e}, bound {r.bound:.1e}; mean moved by {abs(r.mean - f.mean):.1e}, '
          f'sd by {abs(r.sd - f.sd):.1e}, betaNTI by {abs(z[0] - z0):.1e}')

# 4. refusals
def refuses(part, f):
    try: f()
    except ValueError as e: return part in str(e)
    return False
g = lambda text, **k: (lambda: NullMoments(read_newick(text), **k))
check(refuses('--tol', g('((p:1,q:1):1,r:2.1);')), 'a tree that is not ultrametric is refused, with a hint to --tol')
check(NullMoments(read_newick('((p:1,q:1):1,r:2.1);'), tol=.1).n == 3, 'the same tree is accepted with tol = 0.1')
check(NullMoments(read_newick("(('p q':1,q:1)x:1,r:9)[c]:3;"), pool=['p_q', 'q']).exact, 'tips outside the pool do not count; quotes, labels, comments')
for bad, part in (('((p:1,q:1):1,r:2)', 'semicolon'), ('((p:1,q:1):1,r:2;', 'parentheses'), ('(p:1,q);', 'without a length'), ('(p:1,p:1);', 'twice'),
                  ('(p:-1,q:1);', 'branch of length'), ('(p:x,q:1);', 'number'), ('(p:1,,q:1);', 'no name'), ('(p:1 q:1);', 'comma')):
    check(refuses(part, g(bad)), f'refused: {bad}')
M2 = NullMoments(read_newick('((p:1,q:1):1,r:2);'))
check(refuses('not in the tree', lambda: M2.shuffle({'p': 1}, {'zebra': 1})), 'a species that is not in the tree is refused')
check(standardise(0.0, M2.shuffle({'p': 1}, {'p': 1})) is None, 'identical samples: the standardised value is undefined, no division by zero')

# A shared stem must affect neither tip distances nor the pool tolerance.
stem = '(((a:1,b:1):1,c:2):36028797018963968,(d:2,e:2):36028797018963968);'
M = NullMoments(read_newick(stem), 'abc')
p, q = {'a': 1}, {'b': 1}
r = M.shuffle(p, q)
check(M.height == 2 and M.observed(p, q) == 2 and
      math.isclose(standardise(2, r)[0], -math.sqrt(2)), 'large common stem')
check(refuses('--tol', g(stem.replace('c:2', 'c:3'), pool='abc')), 'unequal depths under common stem')
M = NullMoments(read_newick('((a:0.999999,b:0.999999):0.000001,c:1);'))
r = M.shuffle(p, q)
check(r.var > 0 and standardise(M.observed(p, q), r) is None, 'small positive variance withheld')
M = NullMoments(read_newick('(a:1,b:1,c:1);'))
check(all(M.observed(*presence_weights('a', 'bc', k)) == 2 for k in ('pooled', 'halves')),
      'unequal sizes can agree')
check(M.independent(3, 3).mean == M.independent(3, 3).var == 0, 'two full samples')
# Six equal-depth tips, two legs split into four half-ulp additions.
# Change one pair height in both directions and include equality.
from decimal import Decimal
for e in (-1, 0, 1):
    h, H = 9/8 + 2**-51, 1259/1024
    t = h + e*2**-52
    legs = ','.join('(((('+x+':1'+('):'+str(Decimal(1/32 + 2**-53)))*4 for x in 'ab')
    tree = (f'((c:{Decimal(t)},d:{Decimal(t)}):{Decimal(H-t)},'
            f'(e:{Decimal(h)},f:{Decimal(h)}):{Decimal(H-h)},({legs}):{Decimal(H-h)});')
    M = NullMoments(read_newick(tree))
    r, x = M.shuffle(p,q), M.observed(p,q)
    z = standardise(x,r)[0]
    check(not M.spread and x == 2*h and decision(x,r) == (-1 if e > 0 else 0)
          and (z < -2) - (z > -2) == e, f'six-tip strict cut, perturbation {e}')

for sign in (-1, 1):
    r = Result(3, 1, 1, 0)
    for e in (-1, 0, 1):
        x = 3 + sign*(2 + Fr(e, 2**90))
        z = sign*standardise(x,r)[0]
        check((z > 2) - (z < 2) == e and decision(x,r) == (sign if e > 0 else 0),
              f'below float resolution, sign {sign}, perturbation {e}')
for e in (-1, 0, 1):
    r = Result(1, 0., Fr(1,10**11)+Fr(e,10**40), 0)
    check((standardise(1,r) is None) == (e <= 0), f'variance cutoff, perturbation {e}')
for k in (-400,-250,250,400):
    M = NullMoments(read_newick(f'((a:1e{k},b:1e{k}):1e{k},c:2e{k});'))
    check(math.isclose(standardise(M.observed(p,q), M.shuffle(p,q))[0], -math.sqrt(2)),
          f'underflow or overflow of displayed variance at 10^{k}')
sys.exit(1 if fails else 0)
