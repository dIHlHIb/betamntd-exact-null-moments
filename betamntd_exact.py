#!/usr/bin/env python3
"""Exact null mean and standard deviation of the mean nearest taxon distance between two communities (betaMNTD).

ULTRAMETRIC trees only. Python 3.8 or later, standard library only. Formulas and proofs: PROOF.md.

Command line
    python3 betamntd_exact.py TREE.nwk SITE_A.txt SITE_B.txt [options]        (--help lists them)
Library
    tree = read_newick(open('tree.nwk').read())
    null = NullMoments(tree)
    r = null.shuffle(p, q)            # p, q: dict species -> weight; r.mean, r.sd, r.bound
    r = null.independent(a, b)        # two independent uniform samples of a and b tips
    x = null.observed(p, q)
"""
import argparse, math, sys
from collections import defaultdict, namedtuple

ROUNDED = 1e-9        # up to this relative spread of the tip depths the tree counts as exactly ultrametric
TOL = 1e-3            # default: largest relative spread that is accepted as rounding of the branch lengths
Tree = namedtuple('Tree', 'parent length tips')          # children before parents, root last; tips: name -> node
Result = namedtuple('Result', 'mean sd var bound')       # bound: see PROOF.md, Lemma 2

def key(name):
    """species names are compared with blanks and underscores identified"""
    return '_'.join(name.replace('_', ' ').split())

def read_newick(text):
    """one rooted tree in Newick format; every branch except the root needs a length"""
    tok, i, n = [], 0, len(text)
    while i < n:                                         # tokens: ( ) , : ; and labels
        c = text[i]
        if c.isspace(): i += 1
        elif c == '[':
            j = text.find(']', i)
            if j < 0: raise ValueError('Newick: comment without closing bracket')
            i = j + 1
        elif c in '(),:;': tok.append((c, None)); i += 1
        elif c == "'":
            s = ''; i += 1
            while True:
                j = text.find("'", i)
                if j < 0: raise ValueError('Newick: quoted name without closing quote')
                s += text[i:j]; i = j + 1
                if text[i:i + 1] != "'": break
                s += "'"; i += 1
            tok.append(('name', s))
        else:
            j = i
            while j < n and text[j] not in "(),:;['" and not text[j].isspace(): j += 1
            tok.append(('name', text[i:j])); i = j
    if not tok or tok[-1][0] != ';' or sum(t == ';' for t, _ in tok) != 1:
        raise ValueError('Newick: expected exactly one tree, ending with a semicolon')
    parent, length, tips = [], [], {}
    open_nodes, pos = [[]], 0                            # stack of lists of finished children
    def finish(children, pos):
        """close a node: optional label, optional length"""
        v = len(parent); parent.append(-1); length.append(None); words = []
        for u in children or (): parent[u] = v
        while tok[pos][0] == 'name': words.append(tok[pos][1]); pos += 1
        if children is None:
            name = key(' '.join(words))
            if not name: raise ValueError('Newick: a tip has no name')
            if name in tips: raise ValueError(f'Newick: the tip name {name} occurs twice')
            tips[name] = v
        if tok[pos][0] == ':':
            try: x = float(tok[pos + 1][1])
            except (TypeError, ValueError): raise ValueError('Newick: a colon is not followed by a number') from None
            if not (0 <= x < math.inf): raise ValueError(f'the tree has a branch of length {x}; lengths must be 0 or positive')
            length[v] = x; pos += 2
        open_nodes[-1].append(v); return pos
    while tok[pos][0] != ';':
        t = tok[pos][0]
        if t == '(': open_nodes.append([]); pos += 1
        elif t == ')':
            if len(open_nodes) < 2: raise ValueError('Newick: too many closing parentheses')
            pos = finish(open_nodes.pop(), pos + 1)
        elif t == ',': pos += 1
        else: pos = finish(None, pos)
        if t in '(,' and tok[pos][0] in '),:;': raise ValueError('Newick: a tip has no name')
        if t not in '(,' and tok[pos][0] not in '),;': raise ValueError('Newick: a comma is missing')
    if len(open_nodes) != 1 or len(open_nodes[0]) != 1: raise ValueError('Newick: parentheses do not match')
    if any(x is None for x in length[:-1]): raise ValueError('the tree has branches without a length')
    length[-1] = 0.0
    return Tree(parent, length, tips)

class NullMoments:
    """Exact moments for one tree. pool: the species that take part in the null model (default: all tips)."""
    def __init__(s, tree, pool=None, tol=TOL):
        par, l, V = tree.parent, tree.length, len(tree.parent)
        s.tree = tree
        s.pool = set(tree.tips) if pool is None else {key(x) for x in pool}
        s._known(s.pool, 'the pool')
        n = s.n = len(s.pool)
        if n < 2: raise ValueError('at least two tips are needed')
        size = [0] * V
        for x in s.pool: size[tree.tips[x]] = 1
        for v in range(V - 1): size[par[v]] += size[v]
        dep = s.depth = [0.0] * V
        for v in range(V - 2, -1, -1): dep[v] = dep[par[v]] + l[v]
        ds = [dep[tree.tips[x]] for x in s.pool]
        top = dep[size.index(n)]                          # depth of the last common ancestor of the pool
        s.height = max(ds) - top; s.spread = max(ds) - min(ds)
        s.relative = s.spread / s.height if s.height > 0 else 0.0
        s.exact = s.relative <= ROUNDED
        if not s.exact and s.relative > tol:
            raise ValueError(
                f'the tree is not ultrametric: the root-to-tip distances differ by {s.spread:.3g}, which is {s.relative:.2g} '
                f'of the tree height; accepted up to {tol:.2g}.\n'
                'The formulas do not hold for such a tree. If the difference comes only from branch lengths that were rounded\n'
                'when the file was written, raise the limit with --tol (argument tol). Otherwise use shuffling.')
        s.lf = [math.lgamma(i + 1) for i in range(n + 2)]
        # s.H[M]: sum over nested ordered pairs of l*l'*(smaller size), M the larger size.  D: disjoint ordered pairs by sizes.
        T = [0.0] * V; hist = [None] * V; L = defaultdict(float); H = defaultdict(float); D = defaultdict(float)
        for v in range(V):
            N = size[v]
            if not N: continue
            h = hist[v] or {}
            if v < V - 1:
                L[N] += l[v]; H[N] += l[v] ** 2 * N + 2 * l[v] * T[v]
                h[N] = h.get(N, 0.0) + l[v]
                u = par[v]; T[u] += T[v] + l[v] * N
                if hist[u] is None: hist[u] = h
                else:
                    g = hist[u]
                    for x, lx in g.items():
                        for y, ly in h.items():
                            D[x, y] += lx * ly; D[y, x] += lx * ly
                    if len(g) < len(h): g, h = h, g
                    for y, ly in h.items(): g[y] = g.get(y, 0.0) + ly
                    hist[u] = g
            hist[v] = None
        s.L, s.H = dict(L), dict(H)
        s.W = defaultdict(list); s.H2 = defaultdict(float)
        for (N, M), x in D.items():
            s.W[N].append((M, x * N * M)); s.H2[N + M] += x * N * M
        s._one, s._cross, s._J = {}, {}, {}

    def _known(s, names, where):
        bad = sorted(set(names) - set(s.tree.tips))
        if bad: raise ValueError(f'{len(bad)} species of {where} are not in the tree, for example: ' + ', '.join(bad[:5]))

    def _lc(s, x, y):
        """logarithm of the binomial coefficient"""
        return s.lf[x] - s.lf[y] - s.lf[x - y] if 0 <= y <= x else -math.inf

    def one(s, k):
        """m(k), q(k) - m(k)^2, c(k) - m(k)^2 of Theorem 1"""
        if k not in s._one:
            n, lc = s.n, s._lc
            pr = {N: math.exp(lc(n - N, k) - lc(n - 1, k)) for N in s.L}
            m = 2 / n * math.fsum(x * N * pr[N] for N, x in s.L.items())
            q = 4 / n * math.fsum(x * pr[N] for N, x in s.H.items()); c = math.nan
            if k <= n - 2:
                z = lc(n - 2, k)
                c = 4 / (n * (n - 1)) * (math.fsum(x * (N - 1) * math.exp(lc(n - N, k) - z) for N, x in s.H.items())
                                         + math.fsum(x * math.exp(lc(n - t, k) - z) for t, x in s.H2.items()))
            s._one[k] = m, q - m * m, c - m * m
        return s._one[k]

    def cross(s, a, b, sh):
        """chi - m(a) m(b) of Theorem 1. e: number of species of A, other than the focal one, outside the first clade"""
        if (a, b, sh) not in s._cross:
            n, lf, lc, J, tot = s.n, s.lf, s._lc, s._J, []
            r = b - sh - 1; base = lc(n - 2, a - 1) + lc(a - 1, sh) + lc(n - 1 - a, r) + lf[sh] + lf[r]
            for N, row in s.W.items():
                for e in range(max(sh, a - N), min(a - 1, n - 1 - N - r) + 1):
                    if (N, e) not in J:
                        z = lc(n - 1 - N, e)
                        J[N, e] = math.fsum(w * math.exp(lc(n - N - M, e) - z) for M, w in row if e <= n - N - M)
                    x = lf[N - 1] - lf[a - 1 - e] - lf[N - a + e] + lf[n - 1 - N] - lf[e - sh] - lf[n - 1 - N - e - r] - base
                    tot.append(J[N, e] * math.exp(x))
            s._cross[a, b, sh] = 4 / (n * (n - 1)) * math.fsum(tot) - s.one(a)[0] * s.one(b)[0]
        return s._cross[a, b, sh]

    def _weights(s, p):
        p = {key(x): float(w) for x, w in p.items() if w != 0}
        if not p: raise ValueError('a sample is empty')
        if min(p.values()) < 0: raise ValueError('negative abundance')
        s._known(p, 'a sample')
        out = set(p) - s.pool
        if out: raise ValueError('species outside the pool: ' + ', '.join(sorted(out)[:5]))
        return p

    def shuffle(s, p, q):
        """Theorem 1: the names of all tips of the pool are shuffled; abundances and the shared species stay fixed.
        Statistic: 1/2 [ sum_A p_i D(i,B) + sum_B q_j D(j,A) ]"""
        p, q = s._weights(p), s._weights(q); a, b = len(p), len(q); sh = len(p.keys() & q.keys())
        f = [w for x, w in p.items() if x not in q]; g = [w for x, w in q.items() if x not in p]
        F, G, mean, var = math.fsum(f), math.fsum(g), 0.0, 0.0
        for h, S, k in ((f, F, b), (g, G, a)):
            if h:
                m, v, c = s.one(k); S2 = math.fsum(w * w for w in h)
                mean += S * m; var += S2 * v
                if len(h) > 1: var += (S * S - S2) * c
        if f and g: var += 2 * F * G * s.cross(a, b, sh)
        return s._result(mean / 2, var / 4, (F + G) / 2)

    def independent(s, a, b, statistic='pooled'):
        """Theorem 2: two independent uniform samples of a and b tips, presence/absence.
        'pooled': (S_A + S_B)/(a+b), the averaged CDNT of PhyloMeasures;  'halves': 1/2 (S_A/a + S_B/b)"""
        n, lc = s.n, s._lc
        if not (1 <= a <= n and 1 <= b <= n): raise ValueError('sample sizes must lie between 1 and the number of tips')
        def side(a, b):
            z = lc(n, b); r = a * (a - 1) / (n * (n - 1)); pr = {N: math.exp(lc(n - N, b) - z) for N in s.L}
            return (2 * a / n * math.fsum(x * N * pr[N] for N, x in s.L.items()),
                    4 * math.fsum((a / n + r * (N - 1)) * x * pr[N] for N, x in s.H.items())
                    + 4 * r * math.fsum(x * math.exp(lc(n - t, b) - z) for t, x in s.H2.items()))
        (e1, q1), (e2, q2) = side(a, b), side(b, a)
        ga = {N: math.exp(lc(n - N - 1, a - 1) - lc(n, a)) for N in s.L}
        gb = {N: math.exp(lc(n - N - 1, b - 1) - lc(n, b)) for N in s.L}
        cr = 4 * math.fsum(w * gb[N] * ga[M] for N, row in s.W.items() for M, w in row)
        wa, wb = {'pooled': (1 / (a + b), 1 / (a + b)), 'halves': (.5 / a, .5 / b)}[statistic]
        mean = wa * e1 + wb * e2
        return s._result(mean, wa * wa * q1 + wb * wb * q2 + 2 * wa * wb * cr - mean * mean, 1.0)

    def _result(s, mean, var, c):
        return Result(mean, math.sqrt(max(var, 0.0)), var, c * s.spread)

    def nearest(s, X, B):
        """path length in the tree from every tip of X to the nearest tip of B"""
        par, dep, tips, low = s.tree.parent, s.depth, s.tree.tips, {}
        for y in B:
            v = tips[y]; d = dep[v]
            while v != -1 and low.get(v, math.inf) > d: low[v] = d; v = par[v]
        out = {}
        for x in X:
            v = tips[x]; d = dep[v]; best = math.inf
            while v != -1:
                if v in low: best = min(best, d - dep[v] + (low[v] - dep[v]))
                v = par[v]
            out[x] = 0.0 if x in B else best
        return out

    def observed(s, p, q):
        """the statistic itself, for the same weights as in shuffle()"""
        p, q = s._weights(p), s._weights(q)
        da, db = s.nearest(p, q), s.nearest(q, p)
        return (math.fsum(w * da[x] for x, w in p.items()) + math.fsum(w * db[x] for x, w in q.items())) / 2

def presence_weights(A, B, statistic='pooled'):
    """weights of the unweighted statistic, for shuffle() and observed()"""
    a, b = len(A), len(B)
    wa, wb = {'pooled': (2 / (a + b), 2 / (a + b)), 'halves': (1 / a, 1 / b)}[statistic]
    return dict.fromkeys(A, wa), dict.fromkeys(B, wb)

def standardise(x, r):
    """(observed - mean)/sd and the interval in which rounding of the branch lengths can move it; None if the sd is 0"""
    if r.var <= 1e-11 * r.mean ** 2: return None
    u, lo_sd, hi_sd = x - r.mean, r.sd - r.bound, r.sd + r.bound
    lo, hi = u - r.bound, u + r.bound
    if lo_sd <= 0: return u / r.sd, -math.inf if lo < 0 else lo / hi_sd, math.inf if hi > 0 else hi / hi_sd
    return u / r.sd, lo / (lo_sd if lo < 0 else hi_sd), hi / (lo_sd if hi > 0 else hi_sd)

def read_list(path):
    """one species per line; optionally a tab or comma and an abundance. Lines starting with # are skipped."""
    out, given = {}, 0
    with open(path, encoding='utf-8-sig') as f:
        for line in f:
            line = line.strip()
            if not line or line[0] == '#': continue
            for sep in '\t,':
                if sep in line:
                    name, x = line.rsplit(sep, 1)
                    try: x = float(x)
                    except ValueError: raise ValueError(f'{path}: "{line}": the abundance is not a number') from None
                    if not 0 <= x < math.inf: raise ValueError(f'{path}: "{line}": abundances must be 0 or positive')
                    given += 1; break
            else: name, x = line, 1.0
            name = key(name.strip().strip('"'))
            if name in out: raise ValueError(f'{path}: {name} occurs twice')
            out[name] = x
    if given not in (0, len(out)): raise ValueError(f'{path}: some lines have an abundance and some do not')
    out = {x: w for x, w in out.items() if w > 0}
    if not out: raise ValueError(f'{path}: no species')
    return out, given > 0

def main(argv=None):
    ap = argparse.ArgumentParser(description='Exact null mean and standard deviation of betaMNTD on an ultrametric tree.')
    ap.add_argument('tree', help='rooted ultrametric tree, Newick'); ap.add_argument('site_a', help='species list, one name per line')
    ap.add_argument('site_b', help='species list; with "name<TAB>abundance" in both lists the weighted statistic is used')
    ap.add_argument('--null', choices=['shuffle', 'independent'], default='shuffle',
                    help='shuffle: tip names shuffled over the whole tree (default); independent: two independent uniform samples of the two sizes')
    ap.add_argument('--statistic', choices=['pooled', 'halves'], default='pooled',
                    help='without abundances. pooled: mean over all a+b nearest distances (default); halves: mean of the two one-sided means')
    ap.add_argument('--pool', help='file with the species that take part in the null model (default: all tips of the tree)')
    ap.add_argument('--tol', type=float, default=TOL, help=f'accepted relative spread of the root-to-tip distances (default {TOL:g})')
    o = ap.parse_args(argv)
    try:
        with open(o.tree, encoding='utf-8-sig') as f: tree = read_newick(f.read())
        (A, wa), (B, wb) = read_list(o.site_a), read_list(o.site_b)
        if wa != wb: raise ValueError('only one of the two lists has abundances')
        if wa and o.null == 'independent': raise ValueError('--null independent is for lists without abundances')
        if wa and o.statistic == 'halves': raise ValueError('--statistic halves is for lists without abundances')
        s = NullMoments(tree, read_list(o.pool)[0] if o.pool else None, o.tol)
        if wa: p, q = ({x: w / math.fsum(S.values()) for x, w in S.items()} for S in (A, B))
        else: p, q = presence_weights(A, B, o.statistic)
        x = s.observed(p, q); r = s.shuffle(p, q) if o.null == 'shuffle' else s.independent(len(A), len(B), o.statistic)
    except (ValueError, OSError) as e:
        print(f'error: {e}', file=sys.stderr); return 2
    what = 'weighted by relative abundance' if wa else {'pooled': 'mean over all a+b nearest distances', 'halves': 'mean of the two one-sided means'}[o.statistic]
    print(f'tips in the null model   {s.n}')
    print(f'species                  A {len(A)}, B {len(B)}, shared {len(A.keys() & B.keys())}')
    print('null model               ' + {'shuffle': 'tip names shuffled over all these tips', 'independent': 'two independent uniform samples of these sizes'}[o.null])
    print(f'statistic                betaMNTD, {what}')
    print(f'observed                 {x:.6g}\nnull mean                {r.mean:.6g}\nnull sd                  {r.sd:.6g}')
    z = standardise(x, r)
    print('standardised (betaNTI)   ' + ('undefined: the statistic is constant under this null model' if z is None else f'{z[0]:.4f}'))
    if not s.exact:
        print(f'note: the root-to-tip distances differ by a relative {s.relative:.2g}; taken as rounding of the branch lengths.\n'
              f'      Compared with the path lengths of this tree, mean and sd are each off by at most {r.bound:.2g}'
              + ('.' if z is None else f',\n      and the standardised value lies between {z[1]:.4f} and {z[2]:.4f}.'))
    return 0
if __name__ == '__main__':
    sys.exit(main())
