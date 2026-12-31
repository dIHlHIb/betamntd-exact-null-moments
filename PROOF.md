# Statements and proofs

*Written with an AI system (Claude). No human expert has reviewed it. What was checked by machine is listed in README.md.*

## 1. Setting

A rooted tree has n tips and branch lengths ℓ_v ≥ 0. Each branch v is identified with the set of tips below it (its clade); N_v is the size of the clade. Any two clades are nested or disjoint. h(x) is the length of the path from the root to the tip x. The tree is ultrametric if h is the same for all tips.

The path length between two tips is d(x,y) = Σ ℓ_v over the branches v that contain exactly one of x and y. Put

  d'(x,y) = 2 Σ ℓ_v over the branches v with x ∈ v, y ∉ v.

Then d'(x,y) − d(x,y) = h(x) − h(y), because both sides are the sum over v ∋ x, y ∉ v minus the sum over v ∋ y, x ∉ v. In an ultrametric tree d' = d.

For a non-empty tip set B let D(x,B) = min over y ∈ B of d(x,y), so D(x,B) = 0 for x ∈ B.

Samples A and B have a and b species, s of them shared, with weights p and q. The statistic is

  X = ½ [ Σ_{i∈A} p_i D(i,B) + Σ_{j∈B} q_j D(j,A) ].

With relative abundances as weights this is the abundance-weighted βMNTD. Shared species contribute 0 but remain in the average; this is the default definition in the R package iCAMP. The unweighted version, the mean over all a+b entries, is the case p = q = 2/(a+b). The mean of the two one-sided means is the case p = 1/a, q = 1/b.

C(x,y) is the binomial coefficient, and 0 unless 0 ≤ y ≤ x. "Ordered pairs (v,w)" includes both orders and, for nested pairs, v = w once. Two different branches with the same tip set count as nested.

**Lemma 1.** In any rooted tree with ℓ_v ≥ 0, the minimum of d'(x,y) over y ∈ B is

  D'(x,B) = 2 Σ_v ℓ_v 1[x ∈ v, v ∩ B = ∅].

In an ultrametric tree this is D(x,B).

*Proof.* If y ∈ B and v ∩ B = ∅, then y ∉ v, so the right side is at most d'(x,y) for every y ∈ B. For equality, the clades containing x form a chain. If some of them meet B, take the smallest such clade v₀ and y ∈ v₀ ∩ B. Every clade containing x either contains v₀, hence y, or is smaller and misses B. So "y ∉ v" and "v ∩ B = ∅" agree on the whole chain. If no clade containing x meets B, any y ∈ B works. ∎

**Lemma 2 (rounded branch lengths).** Let Δ = max h − min h be the spread of the root-to-tip distances of a tree that need not be ultrametric. Put c = ½ (Σ_{i∈A∖B} p_i + Σ_{j∈B∖A} q_j) under tip shuffling, and c = 1 for Y and Z of Section 3. Then the mean and the standard deviation given by Theorems 1 and 2 for this tree differ from the true mean and standard deviation of the statistic, computed with the path lengths d of the same tree, by at most cΔ each.

*Proof.* The proofs below use only the right side of Lemma 1. So for any tree the theorems give the exact mean and variance of the statistic X' that has D' in place of D. By |d' − d| ≤ Δ, and since a minimum moves by no more than its entries, |D'(x,B) − D(x,B)| ≤ Δ; both are 0 for x ∈ B. Hence |X' − X| ≤ cΔ for every arrangement. The means then differ by at most cΔ. The standard deviations differ by at most the standard deviation of X' − X (triangle inequality), which is at most cΔ. ∎

The lemma compares with the path lengths of the tree in the file. It does not say how far that tree is from the tree before rounding.

## 2. Tip shuffling

The n species are assigned to the n tips by a uniform random permutation. Abundances and the sets A, B of species are fixed. Let U = A∖B, V = B∖A and

  F = Σ_U p_i, F₂ = Σ_U p_i², G = Σ_V q_j, G₂ = Σ_V q_j².

**Theorem 1.** For an ultrametric tree with n ≥ 2 tips

  E X = ½ [ F m(b) + G m(a) ],

  Var X = ¼ [ F₂ V(b) + (F²−F₂) K(b) + G₂ V(a) + (G²−G₂) K(a) + 2FG ( χ − m(a)m(b) ) ],

with V(k) = q(k) − m(k)², K(k) = c(k) − m(k)², and

- m(k) = (2/n) Σ_v ℓ_v N_v C(n−N_v,k) / C(n−1,k)
- q(k) = (4/n) Σ_{nested (v,w)} ℓ_vℓ_w N C(n−M,k) / C(n−1,k), where N ≤ M are the two sizes
- c(k) = 4/(n(n−1)C(n−2,k)) · [ Σ_{nested} ℓ_vℓ_w N(M−1) C(n−M,k) + Σ_{disjoint (v,w)} ℓ_vℓ_w N_vN_w C(n−N_v−N_w,k) ]
- χ = 4/(n(n−1)) Σ_{disjoint (v,w)} ℓ_vℓ_w N_vN_w R(N_v,N_w), where, with p' = a−s−1, q' = b−s−1 and o = n−N−M,

  R(N,M) = C(o,s) Σ_t C(N−1,p'−t) C(o−s,t) C(M−1+o−s−t,q') / [ C(n−2,s) C(n−2−s,p') C(n−2−s−p',q') ].

A term whose prefactor is empty (for instance F²−F₂ when |U| ≤ 1) is omitted.

*Proof.* Shared species have D = 0. By symmetry the first two moments of the D's depend only on the type of species, which gives the decomposition with m, q, c and χ equal to E D_i, E D_i², E D_iD_i' (same side) and E D_iD_j (i ∈ U, j ∈ V).

*One species.* i ∈ U sits on a uniform tip, and the k = b tips of B are a uniform k-subset of the other n−1. By Lemma 1, E D_i = 2Σ ℓ_v P(i∈v, B∩v=∅), and this probability is (N_v/n)·C(n−N_v,k)/C(n−1,k). For the square, both v and w contain i, so they are nested, and B must miss the larger one.

*Same side.* i, i' ∈ U sit on a uniform ordered pair of distinct tips, and B is a uniform k-subset of the other n−2. If v and w are disjoint, P(i∈v, i'∈w) = N_vN_w/(n(n−1)) and B avoids N_v+N_w tips. If they are nested with sizes N ≤ M, the probability is N(M−1)/(n(n−1)) and B avoids M tips, two of which are occupied by i and i'; C(n−M,k) of the C(n−2,k) sets remain.

*Opposite sides.* Now i ∈ v, B misses v, j ∈ w, A misses w. Since i ∈ A and j ∈ B, i ∉ w and j ∉ v; so v and w are not nested and are therefore disjoint. Put i in v and j in w (probability N_vN_w/(n(n−1))). There remain N−1 free tips in v, M−1 in w and o outside. The s shared species must avoid both clades: C(o,s) ways. The other p' species of A must avoid w; let t of them lie outside, giving C(o−s,t)C(N−1,p'−t). The other q' species of B must avoid v, which leaves M−1+o−s−t tips. The denominator counts all placements. ∎

## 3. Two independent samples

For this section assume n ≥ 2 and 1 ≤ a,b ≤ n. In the separate case n = a = b = 1 all distances and moments vanish. Now A and B are independent, uniform among the tip sets of size a and b; the overlap is random. Let

  Y = ½ [ (1/a) Σ_{x∈A} D(x,B) + (1/b) Σ_{y∈B} D(y,A) ], S_A = Σ_{x∈A} D(x,B), S_B = Σ_{y∈B} D(y,A).

Write μ(N,k) = C(n−N,k)/C(n,k), the probability that a random k-set misses N given tips.

**Theorem 2.** For an ultrametric tree, E S_A = 2 Σ_v ℓ_v (aN_v/n) μ(N_v,b),

 E S_A² = 4 Σ_{nested} ℓ_vℓ_w [ aN/n + a(a−1)N(M−1)/(n(n−1)) ] μ(M,b) + 4 Σ_{disjoint} ℓ_vℓ_w · a(a−1)N_vN_w/(n(n−1)) · μ(N_v+N_w,b),

 E S_AS_B = 4 Σ_{disjoint (v,w)} ℓ_vℓ_w · N_v C(n−N_w−1,a−1)/C(n,a) · N_w C(n−N_v−1,b−1)/C(n,b).

The formulas for S_B follow by exchanging a and b. Hence E Y = ½(E S_A/a + E S_B/b) and Var Y = ¼( E S_A²/a² + E S_B²/b² + 2 E S_AS_B/(ab) ) − (E Y)².

For the averaged CDNT of PhyloMeasures, Z = (S_A+S_B)/(a+b): E Z = (E S_A + E S_B)/(a+b) and Var Z = (E S_A² + E S_B² + 2 E S_AS_B)/(a+b)² − (E Z)². In fact Z − Y = (a−b)(S_A/a − S_B/b)/(2(a+b)). Equal sizes or equal directional means give agreement. Otherwise use the formula that matches the statistic you compute. In the program Z is `pooled` and Y is `halves`.

*Proof.* By Lemma 1, S_A = 2 Σ_v ℓ_v |A∩v| 1[B∩v=∅]; tips in A∩B contribute 0 automatically. The first two lines use the independence of A and B and the moments of |A∩v||A∩w|. For the cross term, S_AS_B = 4 ΣΣ ℓ_vℓ_w · |A∩v| 1[A∩w=∅] · |B∩w| 1[B∩v=∅]. If v ⊆ w the A-factor vanishes, and if w ⊆ v the B-factor does. For disjoint v, w the two factors are independent, and the number of a-sets missing w, weighted by |A∩v|, is N_v C(n−N_w−1,a−1): choose a tip of v, then a−1 more tips outside w. ∎

**Theorem 3.** Let d be any metric on n points. For a point x let t run through the distinct values 0 = t₀ < t₁ < … of d(x,·), with K_x(t) the closed ball (which contains x) and Δt the step to the next value. Put

  Φ_k(x,r) = Σ_{t<r} Δt · C(n−1−|K_x(t)|, k−1)/C(n,k).

Then

- E S_A = (a/n) Σ_x Σ_t Δt μ(|K_x(t)|,b),
- E S_AS_B = Σ_{x,y} Φ_b(x,d(x,y)) Φ_a(y,d(x,y)),
- E S_A² = (a/n)(1−(a−1)/(n−1)) Σ_x E D(x,B)² + a(a−1)/(n(n−1)) · E[(Σ_x D(x,B))²].

*Proof.* D(x,B) = Σ_t Δt 1[B ∩ K_x(t) = ∅]. In S_AS_B the term for x ∈ A, y ∈ B with radii t, u requires y ∉ K_x(t) and x ∉ K_y(u), that is t, u < d(x,y), and then x ∈ A, A∩K_y(u)=∅ and y ∈ B, B∩K_x(t)=∅. These are independent events, with probabilities C(n−1−|K_y(u)|,a−1)/C(n,a) and C(n−1−|K_x(t)|,b−1)/C(n,b). The last line uses that A is independent of B. ∎

The cross term takes O(n²) operations per pair (a,b) once the tables Φ_a and Φ_b exist. The only quantity that needs unions of two balls is E[(Σ_x D(x,B))²], a single number for each richness b. We have no fast exact algorithm for it. For **tip shuffling** (fixed overlap) on a general tree the cross term does not factorise in this way, and we have no practical exact algorithm.

### Implementation of the strict cutoff

For the opposite-side count in Theorem 1 let e = s+t be the number of further A tips outside both clades. Write r = b−s−1. The implementation sums

  C(o,e) C(e,s) C(N−1,a−1−e) C(n−1−N−e,r)

over e, then divides by C(n−2,a−1) C(a−1,s) C(n−1−a,r). This counts the same placements by choosing the A tips first. For fixed N and e the first factor alone depends on M. The program caches its sum weighted by the disjoint clade products and both clade sizes. Counts for successive e use C(o,e+1) = C(o,e)(o−e)/(e+1).

For observation x, formula mean m and variance v, the retained rule suppresses the score when 10¹¹v ≤ m². In the remaining cases v > 0. The score has the sign of x−m, and its squared magnitude is (x−m)²/v. Comparing (x−m)² with 4v over the rationals gives the strict cut, including equality. This calculation assumes the same weights and null model for the observation and moments. Lemma 2 still governs the interpretation on an unequal-depth tree.

## 4. Two examples by hand

**Tip shuffling.** Tips p, q join at height 1, r joins at 2 and t at 4, so d(p,q)=2, d(p,r)=d(q,r)=4, and t is at distance 8 from the others. Species 1, 2, 3, 4; A={1,2}, B={2,3}; p₁=½, q₃=¼. Then X=(2D₁+D₃)/8. Values of 2D₁+D₃ over the six orders of species 1, 2, 3 on each triple of tips:

| tips | values | sum | sum of squares |
|---|---|---|---|
| p,q,r | 8,6,8,6,10,10 | 48 | 400 |
| p,q,t | 12,6,12,6,18,18 | 72 | 1008 |
| p,r,t | 16,12,16,12,20,20 | 96 | 1600 |
| q,r,t | 16,12,16,12,20,20 | 96 | 1600 |

Mean 312/24 = 13, mean square 4608/24 = 192, variance 23; so E X = 13/8 and Var X = 23/64. Theorem 1: m(2)=13/3, q(2)=24, χ=18, V=47/9, χ−m²=−7/9, and ¼[(¼+1/16)·47/9 + 2·⅛·(−7/9)] = 23/64.

**Independent samples.** Tips p, q join at height 1, r at height 2; a=b=1. Over the 9 pairs, Y=d(A,B) is 0 three times, 2 twice and 4 four times: mean 20/9, mean square 8, variance 248/81. Theorem 2: E S_A = 2(2/9+2/9+2/9+4/9) = 20/9, E S_A² = 8, E S_AS_B = (4/9)(2+4+4+8) = 8, so Var Y = (8+8+16)/4 − 400/81 = 248/81.

## 5. Relation to the one-sample formulas

Tsirogiannis, Sandel and Kalvisa (WABI 2014) treat the mean nearest taxon distance *within one* sample. Part of Theorem 1 is this result with a shifted sample size. If M(r) is their mean for r tips, then m(k) = M(k+1), so E X = ½[F·M(b+1) + G·M(a+1)] is not new. q(k) is (k+1) times the nested part of their second moment for k+1 tips, and the disjoint part of c(k) is (k+2)/(k+1) times its disjoint part for k+2 tips. Grouping branches by clade size, used in the program, is also theirs. Not found in the one-sample source code: the nested part of c(k), the cross term χ for a fixed overlap, the abundance weights, and the cross term of Theorem 2.

For b = n the target contains every tip, so E S_A = E S_A² = 0. For b < n the one-sided terms of Theorem 2 follow from C(n−N,b)/C(n,b) = (1−b/n)·C(n−N,b)/C(n−1,b),

  E S_A = a(1−b/n) m(b), E S_A² = a(1−b/n) q(b) + a(a−1)(n−b)(n−b−1)/(n(n−1)) · c(b)

(omit the last term for b = n−1, when its coefficient vanishes and c(b) is undefined). So E Y and E Z are not new either, and in the variance only the nested part of c(b) and the cross term E S_AS_B go beyond the one-sample formulas.

The comparison was made with the source code of their package PhyloMeasures 2.1 (`Mean_nearest_taxon_distance_impl.h`), not with the paper, whose full text we could not read. If the paper contains a two-sample variance, Theorems 1 and 2 are not new. The relations are tested in `checks/second.py`.
