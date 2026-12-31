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
    call = decision(x, r)            # -1, 0, +1 or None
"""
import argparse, math, sys
from collections import defaultdict, namedtuple
from decimal import Decimal, InvalidOperation
from fractions import Fraction as Q
from operator import index

ROUNDED = Q(1, 10**9)        # up to this relative spread of the tip depths the tree counts as exactly ultrametric
TOL = 1e-3            # default: largest relative spread that is accepted as rounding of the branch lengths
Tree = namedtuple('Tree', 'parent length tips')          # children before parents, root last; tips: name -> node
Result = namedtuple('Result', 'mean sd var bound')       # bound: see PROOF.md, Lemma 2

def _float(q):
    try:
        return float(q)
    except OverflowError:
        return math.inf if q > 0 else -math.inf


class _Value(float):
    """Float for reporting, retaining its rational source for standardise()."""
    def __new__(cls, q):
        value = super().__new__(cls, _float(q))
        value.ratio = q
        return value

    def __reduce__(self):
        return _Value, (self.ratio,)


def _rational(x):
    if isinstance(x, _Value):
        return x.ratio
    if hasattr(x, 'as_integer_ratio'):
        a, b = x.as_integer_ratio()
        return Q(index(a), index(b))
    if hasattr(x, 'numerator'):
        return Q(index(x.numerator), index(x.denominator))
    return Q(x)


def _decimal(text):
    # Parse the file once without first rounding its decimal digits to binary.
    try:
        x = Decimal(text)
    except (InvalidOperation, TypeError):
        raise ValueError('invalid decimal') from None
    if not x.is_finite():
        raise ValueError('a finite number is required')
    return Q(x) if x else Q(0)


def _sqrt(x):
    """Avoid overflowing or underflowing the square before taking the root."""
    if not x:
        return 0.
    e = (x.numerator.bit_length() - x.denominator.bit_length()) // 2
    try:
        return math.ldexp(math.sqrt(x / Q(2)**(2*e)), e)
    except OverflowError:
        return math.inf


def _choose(n, k):
    return math.comb(n, k) if 0 <= k <= n else 0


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
            try: x = _decimal(tok[pos + 1][1])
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
    length[-1] = Q(0)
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
        # One integer unit for all relevant edges. Keep all sums and products
        # integral until the final divisions in each moment formula.
        lengths = [_rational(x) for x in l]
        unit = 1
        for x in lengths:
            unit *= x.denominator // math.gcd(unit, x.denominator)
        s.unit = unit
        l = s.edges = [x.numerator * (unit // x.denominator) for x in lengths]
        dep = [0] * V
        for v in range(size.index(n) - 1, -1, -1):
            if size[v]: dep[v] = dep[par[v]] + l[v]
        ds = [dep[tree.tips[x]] for x in s.pool]
        height, spread = max(ds), max(ds) - min(ds)
        s.depth = [_float(Q(x, unit)) for x in dep]
        s.height, s.spread = _Value(Q(height, unit)), _Value(Q(spread, unit))
        s.relative = _Value(Q(spread, height) if height else Q(0))
        s.exact = s.relative.ratio <= ROUNDED
        if not s.exact and s.relative.ratio > Q(str(tol)):
            raise ValueError(
                f'the tree is not ultrametric: the root-to-tip distances differ by {s.spread:.3g}, which is {s.relative:.2g} '
                f'of the tree height; accepted up to {tol:.2g}.\n'
                'The formulas may fail for such a tree. If the difference comes only from branch lengths that were rounded\n'
                'when the file was written, raise the limit with --tol (argument tol). Otherwise use shuffling.')
        # s.H[M]: sum over nested ordered pairs of l*l'*(smaller size), M the larger size.  D: disjoint ordered pairs by sizes.
        T = [0] * V; hist = [None] * V; L = defaultdict(int); H = defaultdict(int); D = defaultdict(int)
        for v in range(V):
            N = size[v]
            if not N or N == n: continue  # shared stems never separate pool tips
            h = hist[v] or {}
            if v < V - 1:
                L[N] += l[v]; H[N] += l[v] ** 2 * N + 2 * l[v] * T[v]
                h[N] = h.get(N, 0) + l[v]
                u = par[v]; T[u] += T[v] + l[v] * N
                if hist[u] is None: hist[u] = h
                else:
                    g = hist[u]
                    for x, lx in g.items():
                        for y, ly in h.items():
                            D[x, y] += lx * ly; D[y, x] += lx * ly
                    if len(g) < len(h): g, h = h, g
                    for y, ly in h.items(): g[y] = g.get(y, 0) + ly
                    hist[u] = g
            hist[v] = None
        s.L, s.H = dict(L), dict(H)
        s.W = defaultdict(list); s.H2 = defaultdict(int)
        for (N, M), x in D.items():
            s.W[N].append((M, x * N * M)); s.H2[N + M] += x * N * M
        s._one, s._cross, s._J = {}, {}, {}

    def _known(s, names, where):
        bad = sorted(set(names) - set(s.tree.tips))
        if bad: raise ValueError(f'{len(bad)} species of {where} are not in the tree, for example: ' + ', '.join(bad[:5]))

    def one(s, k):
        """Theorem 1, with integer binomial counts. Omit unused two-focus terms."""
        if k not in s._one:
            n, u = s.n, s.unit
            z = n * math.comb(n-1, k)
            ways = {N: _choose(n-N, k) for N in s.L}
            m = Q(2*sum(x*N*ways[N] for N,x in s.L.items()), z*u)
            q = Q(4*sum(x*ways[N] for N,x in s.H.items()), z*u*u)
            c = None
            if k <= n-2:
                same = sum(x*(N-1)*ways[N] for N,x in s.H.items())
                other = sum(x*_choose(n-t, k) for t,x in s.H2.items())
                c = Q(4*(same+other), n*(n-1)*math.comb(n-2,k)*u*u) - m*m
            s._one[k] = m, q - m*m, c
        return s._one[k]

    def _outside(s, N, e):
        # J[N,e] = sum_M W[N,M] C(n-N-M,e). Extend an entire row by
        # Pascal's multiplicative recurrence and share it across pairs.
        if N not in s._J:
            s._J[N] = [], [(s.n-N-M, w) for M,w in s.W[N]]
        values, terms = s._J[N]
        while len(values) <= e:
            j = len(values)
            values.append(sum(w for _,w in terms))
            terms = [(o, w*(o-j)//(j+1)) for o,w in terms if o > j]
        s._J[N] = values, terms
        return values[e]

    def cross(s, a, b, sh):
        """Opposite foci. Of a-1 further A tips, e lie outside both
        clades, including the sh shared tips. Place B-only tips last."""
        if a > b:
            a, b = b, a
        if (a, b, sh) not in s._cross:
            n, r = s.n, b-sh-1
            total = 0
            for N in s.W:
                for e in range(max(sh, a-N), min(a-1, n-1-N-r)+1):
                    total += (s._outside(N,e) * math.comb(N-1, a-1-e)
                              * math.comb(e,sh) * math.comb(n-1-N-e,r))
            placements = math.comb(n-2,a-1) * math.comb(a-1,sh) * math.comb(n-1-a,r)
            chi = Q(4*total, n*(n-1)*placements*s.unit**2)
            s._cross[a,b,sh] = chi - s.one(a)[0]*s.one(b)[0]
        return s._cross[a,b,sh]

    def _weights(s, p):
        p = {key(x): _rational(w) for x, w in p.items() if w != 0}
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
        F, G, mean, var = sum(f, Q(0)), sum(g, Q(0)), Q(0), Q(0)
        for h, S, k in ((f, F, b), (g, G, a)):
            if h:
                m, v, c = s.one(k); S2 = sum(w * w for w in h)
                mean += S * m; var += S2 * v
                if len(h) > 1: var += (S * S - S2) * c
        if f and g: var += 2 * F * G * s.cross(a, b, sh)
        return s._result(mean / 2, var / 4, (F + G) / 2)

    def independent(s, a, b, statistic='pooled'):
        """Theorem 2: two independent uniform samples of a and b tips, presence/absence.
        'pooled': (S_A + S_B)/(a+b), the averaged CDNT of PhyloMeasures;  'halves': 1/2 (S_A/a + S_B/b)"""
        n, u = s.n, s.unit
        if not (1 <= a <= n and 1 <= b <= n):
            raise ValueError('sample sizes must lie between 1 and the number of tips')
        a, b = index(a), index(b)

        def side(a, b):
            z = n * math.comb(n,b)
            miss = {N: _choose(n-N,b) for N in s.L}
            first = sum(x*N*miss[N] for N,x in s.L.items())
            nested = sum((n-1+(a-1)*(N-1))*x*miss[N] for N,x in s.H.items())
            other = sum(x*_choose(n-t,b) for t,x in s.H2.items())
            return Q(2*a*first, z*u), Q(4*a*(nested+(a-1)*other), z*(n-1)*u*u)

        (e1,q1), (e2,q2) = side(a,b), side(b,a)
        ga = {N: _choose(n-N-1, a-1) for N in s.L}
        gb = {N: _choose(n-N-1, b-1) for N in s.L}
        both = sum(w*gb[N]*ga[M] for N,row in s.W.items() for M,w in row)
        cr = Q(4*both, math.comb(n,a)*math.comb(n,b)*u*u)
        wa, wb = {'pooled': (Q(1,a+b), Q(1,a+b)), 'halves': (Q(1,2*a), Q(1,2*b))}[statistic]
        mean = wa*e1 + wb*e2
        return s._result(mean, wa*wa*q1 + wb*wb*q2 + 2*wa*wb*cr - mean*mean, 1)

    def _result(s, mean, var, c):
        return Result(_Value(mean), _sqrt(var), _Value(var), _Value(c*s.spread.ratio))

    def nearest(s, X, B):
        """path length in the tree from every tip of X to the nearest tip of B"""
        par, length, tips, low = s.tree.parent, s.edges, s.tree.tips, {}
        # Sum only the two legs of each path. A shorter leg to an ancestor
        # stays at least as good when extended by the same edges.
        for y in B:
            v, d = tips[y], 0
            while v != -1 and d < low.get(v, math.inf):
                low[v] = d
                if v == len(par) - 1: break
                d += length[v]
                v = par[v]
        out = {}
        for x in X:
            v, d, best = tips[x], 0, math.inf
            while v != -1 and d < best:
                if v in low: best = min(best, d + low[v])
                if v == len(par) - 1: break
                d += length[v]
                v = par[v]
            out[x] = _Value(Q(best, s.unit))
        return out

    def observed(s, p, q):
        """the statistic itself, for the same weights as in shuffle()"""
        p, q = s._weights(p), s._weights(q)
        da, db = s.nearest(p, q), s.nearest(q, p)
        return _Value((sum(w * da[x].ratio for x, w in p.items()) +
                       sum(w * db[x].ratio for x, w in q.items())) / 2)


def presence_weights(A, B, statistic='pooled'):
    """Weights retaining the exact ratios used by independent()."""
    a, b = len(A), len(B)
    wa, wb = {'pooled': (Q(2,a+b), Q(2,a+b)), 'halves': (Q(1,a), Q(1,b))}[statistic]
    return dict.fromkeys(A, _Value(wa)), dict.fromkeys(B, _Value(wb))


def decision(x, r):
    """Return -1, 0, +1 for z < -2, |z| <= 2, z > 2. None if withheld.
    Pass observed() and the Result directly to preserve their exact inputs."""
    m, v = _rational(r.mean), _rational(r.var)
    if 10**11 * v <= m*m:
        return None
    u = _rational(x) - m
    return 0 if u*u <= 4*v else (1 if u > 0 else -1)


def standardise(x, r):
    """Score preserving both strict cuts, and approximate sensitivity limits."""
    call = decision(x, r)
    if call is None:
        return None
    u, v, b = _rational(x) - _rational(r.mean), _rational(r.var), _rational(r.bound)
    sq = u*u / v
    magnitude = _sqrt(sq)
    # Preserve strict inequalities even when the exact score rounds to 2.
    if call:
        magnitude = max(magnitude, 2. + 2.**-51)
    elif sq < 4:
        magnitude = min(magnitude, 2. - 2.**-52)
    else:
        magnitude = 2.
    z = -magnitude if u < 0 else magnitude
    if not b:
        return z, z, z

    def limit(t, lower):
        # Rationalize t / (sqrt(v) +/- b) to avoid loss near sqrt(v) = b.
        if not t:
            return 0.
        if (t < 0) == lower:
            if b*b >= v:
                return -math.inf if lower else math.inf
            a = abs(t) / (v-b*b)
            value = _sqrt(a*a*v) + _float(a*b)
        else:
            den = _sqrt(v/(t*t)) + _float(b/abs(t))
            value = 1 / den if den else math.inf
        return -value if t < 0 else value
    return z, min(z, limit(u-b, True)), max(z, limit(u+b, False))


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
                    try: x = _decimal(x)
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
        if wa:
            def normalize(S):
                total = sum(S.values())
                return {x: w / total for x, w in S.items()}
            p, q = normalize(A), normalize(B)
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
    print('standardised (betaNTI)   ' + ('unresolved (zero or numerically small variance)' if z is None else f'{z[0]:.4f}'))
    if z is not None and format(abs(z[0]), '.4f') == '2.0000':
        print('strict formula call      ' + {-1: 'z < -2', 0: '-2 <= z <= 2', 1: 'z > 2'}[decision(x, r)])
    if not s.exact:
        print(f'note: the root-to-tip distances differ by a relative {s.relative:.2g}; taken as rounding of the branch lengths.\n'
              f'      Approximate branch-rounding bound for mean and sd is {r.bound:.2g}'
              + ('.' if z is None else f',\n      with approximate score limits (positive true sd) {z[1]:.4f} and {z[2]:.4f}.'))
    return 0
if __name__ == '__main__':
    sys.exit(main())
