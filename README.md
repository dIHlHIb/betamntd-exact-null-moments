# Exact null mean and standard deviation of βMNTD (for βNTI) on ultrametric trees

*Written with an AI system (Claude): text, proofs, programs and Lean file. **No human expert has reviewed it.** Parts of the formulas are known from earlier work, and we could not read one paper that may contain more of them: see "Earlier work".*

The mean nearest taxon distance between two communities (βMNTD) is usually compared with its values after random shuffling of the species names on the tree. The standardised value, (observed − null mean) / null standard deviation, is called βNTI. The null mean and standard deviation are normally estimated from about 1,000 shuffles, so the result changes a little from run to run. The program here computes them by a formula, without shuffling.

## What is computed, and when it applies

| | |
|---|---|
| **Trees** | Rooted **ultrametric** trees only: all tips equally far from the root, as in dated trees. Polytomies and zero-length branches are allowed. Trees inferred from 16S sequences are usually not ultrametric; the formulas can then fail. The program checks the selected pool and accepts small depth differences as described below. |
| **Null model `shuffle`** (default) | The species names are shuffled over **all** tips of the tree, or of a pool that you give. Abundances and the number of shared species stay fixed. Theorem 1. |
| **Null model `independent`** | Two independent uniform random samples of tips with the two observed richnesses; the overlap is random. Presence/absence only. Theorem 2. |
| **Statistic** | Weighted by relative abundance; or unweighted as the mean over all a+b nearest distances (`pooled`, the averaged CDNT of the R package PhyloMeasures); or unweighted as the mean of the two one-sided means (`halves`). For a ≠ b the last two can differ. Shared species count with distance 0. |
| **Not covered** | Shuffling within bins or groups, and null models with fixed row and column sums. The default pipeline of iCAMP shuffles within bins and uses a different statistic, so it does not benefit. |

PROOF.md also has a formula for the independent model on any tree or finite metric (Theorem 3). It leaves one number per richness for which we have no fast algorithm, and it is not in the program.

## What it changes in practice

**A borderline call becomes reproducible. What βNTI means does not change.** In simulated data (400 tips, communities of 30 to 120 species, abundance-weighted, 2,280 pairs), 0.88 % of the calls at |βNTI| = 2 from 999 shuffles differed from the call with exact moments:

| distance of \|βNTI\| from 2 | pairs | 999 shuffles | 99 shuffles |
|---|---|---|---|
| all | 2,280 | 0.88 % | 2.73 % |
| below 0.05 | 32 | 32 % | 54 % |
| 0.05–0.1 | 21 | 17 % | 32 % |
| 0.1–0.2 | 50 | 5.5 % | 27 % |
| 0.2–0.5 | 183 | 1.8 % | 9.8 % |
| above 0.5 | 1,994 | 0.0 % | 0.4 % |

Two independent runs of 999 shuffles disagreed with each other on 1.26 % of the pairs. The share depends on how many pairs lie near ±2. For real data it has not been measured.

If you prefer to shuffle: in this simulation, placing a pair at distance δ from the line on the correct side with 95 % probability took about 11/δ² shuffles, that is 1,100 for δ = 0.1 and 4,400 for δ = 0.05 (an estimate by the delta method).

## Use

Python 3.8 or later. Nothing to install.

```
python3 betamntd_exact.py example/tree.nwk example/site_A.txt example/site_B.txt
```

```
tips in the null model   40
species                  A 10, B 13, shared 2
null model               tip names shuffled over all these tips
statistic                betaMNTD, mean over all a+b nearest distances
observed                 1.27213
null mean                1.93594
null sd                  0.327107
standardised (betaNTI)   -2.0293
note: the root-to-tip distances differ by a relative 1.6e-06; taken as rounding of the branch lengths.
      Approximate branch-rounding bound for mean and sd is 3.3e-06,
      with approximate score limits (positive true sd) -2.0293 and -2.0293.
```

The example is invented and was chosen to lie close to −2. `python3 example/shuffle_runs.py` repeats it with 20 runs of 999 shuffles: 12 runs give a value below −2 and 8 a value above.

**Your own data.** The tree is one Newick tree with branch lengths. Each list has one species per line. For the weighted statistic add a tab (or comma) and the abundance on every line of both lists. Blanks and underscores in names are treated as the same.

- `--null independent`: the second null model.
- `--statistic halves`: the other unweighted statistic (not for lists with abundances).
- `--pool FILE`: the species that take part in the shuffling. **Use it if the tree has more species than your study**; the null model counts every tip it is given.
- `--tol X`: see below.

From Python, for many pairs on one tree:

```python
from betamntd_exact import read_newick, NullMoments, standardise, decision
null = NullMoments(read_newick(open('tree.nwk').read()))
p = {'species_01': 0.7, 'species_02': 0.3}          # relative abundances, one dictionary per community
q = {'species_02': 0.5, 'species_05': 0.5}
r = null.shuffle(p, q)                              # r.mean, r.sd
x = null.observed(p, q)
call = decision(x, r)                             # -1, 0, +1 or None
score = standardise(x, r)
if score is not None:
    z, low, high = score  # approximate sensitivity limits assuming positive true SD
```

### Strict decisions at ±2

Pass the observation and result straight to `decision` or `standardise`. Both withhold a score if 10¹¹ times the variance is at most the squared mean. Otherwise the call is −1 for z < −2, +1 for z > 2 and 0 for everything in between, including equality. The comparison uses the sign of the deviation and its **exact square** against four times the variance. It never needs a rounded standard deviation. The command line prints the decision separately when the four-place score looks like ±2.0000.

The file readers retain decimal branch lengths and abundances as fractions. The CLI normalizes abundances by their exact sum. In Python, floats supplied directly count as their stored binary values. Use `Fraction` or `Decimal` for other exact ratios, and `presence_weights` for the unweighted conventions. A common scale converts the tree edges to integers. All path sums, clade tables, binomial counts and moment calculations use integers or fractions. These numbers can grow large. The recorded 2,280-pair simulation spent about 13 seconds on observations and analytic scores in one run on a shared machine. Cost varies with tree shape, richness and denominator sizes.

The observation and the mean, variance and bound in the four-field result are float subclasses. Their `.ratio` attribute holds the underlying fraction. Casting to float, doing floating-point arithmetic or saving only the display discards this information. The SD and sensitivity limits are approximate. The displayed variance can underflow to zero or overflow to infinity even when a score is available. The returned floating score preserves the exact comparison with ±2 by using the adjacent float if necessary. Recheck earlier decisions close to these cuts, the variance threshold, and pools with a long common stem.

### Rounded branch lengths

With unequal depths the exact comparison uses the observed tree paths and the formula moments for D′ (Lemma 2). The null moments for true nearest paths can differ. The strict call in this case describes the formula and can change with branch rounding. Let Δ be the spread of tip depths in the selected pool. Measure height from the last common ancestor of those tips.

- Δ up to 10⁻⁹ of the tree height: treated as exact.
- Δ up to 10⁻³ of the tree height (the default of `--tol`): accepted, with a note. In exact arithmetic, mean and standard deviation each differ by at most Δ from the values for the paths in the file (Lemma 2 in PROOF.md). Displayed limits assume a positive true SD, omit arithmetic error and can round inward.
- Larger: refused, with a message that gives the difference. Raise `--tol` only if you know that rounding is the cause. Making a tree ultrametric by force changes the statistic.

## Checks

```
python3 check.py
```

needs Python only and ends with `PASS` or `FAIL`. The original three-command transcript is a numerical reference with historical labels. The check updates only those two labels in memory. See `checks/cli.txt` for current messages on four small trees, including exact equality and a strict crossing with the same displayed score. All comparisons marked "exact" are between fractions, with full enumeration of all arrangements on trees with up to 6 tips.

| check | cases | disagreements |
|---|---|---|
| Theorem 1, exact, all (a,b,s), random weights | 411 | 0 |
| the same with a slower formula for any tree | 822 | 0 |
| Theorem 2, exact, both statistics | 258 | 0 |
| Theorem 3, exact, trees that are not ultrametric | 258 | 0 |
| Lemma 2, error bound for trees that are not ultrametric, exact | 1,338 | 0 |
| second program, also written by an AI system, from the statements in PROOF.md: Theorem 1 / 2 / 3 | 640 / 360 / 540 | 0 |
| relation to the one-sample formulas (PROOF.md, Section 5) | 60 | 0 |
| the reported values against fractions, up to 40 tips | 248 + 288 | largest error below 10⁻¹² (mean: relative to the mean; variance: relative to the squared mean) |
| the program against 20,000 random shuffles, 60 tips | 3 settings | within 5 standard errors |

The Theorem 1 formula, used on trees that are not ultrametric, was wrong in 411 of 411 cases.

The simulation above is not part of `check.py`, because it needs numpy: `python3 simulation/flips.py 400 20 4 12`, recorded in `simulation/flips_output.txt`.

### Lean

`Bmntd.lean` (Lean 4.19 with Mathlib; optional) proves that the nearest-taxon distance equals a sum over the clades that contain the tip and miss the other sample (Lemma 1), and the cross term of Theorem 2, the sum over all pairs of samples of S_A·S_B.

It does **not** cover Theorem 1, Theorem 3, Lemma 2, the other terms of Theorem 2, or the program. It takes the formula d(x,y) = 2 Σ ℓ_v as the definition of the distance and does not derive it from a tree. It contains no `sorry` and uses only the standard axioms. To check it, run `lake env lean /path/to/Bmntd.lean` inside a built Mathlib checkout for Lean 4.19.

## Earlier work

We make no claim of priority.

- **The index itself.** βNTI from shuffled tip names, and the threshold |βNTI| = 2, are due to Stegen et al. (ISME J 2012, doi 10.1038/ismej.2012.22; ISME J 2013, doi 10.1038/ismej.2013.93). For βMNTD they refer to Fine and Kembel (Ecography 2011).
- **Tsirogiannis, Sandel, Kalvisa, "New Algorithms for Computing Phylogenetic Biodiversity" (WABI 2014)**, doi 10.1007/978-3-662-44753-6_15. We could not read the full text of WABI 2014. Its abstract announces the one-sample mean and variance; the authors' own later software and manual state that expectation and deviation of the two-sample measure are not available. If the paper contains a two-sample variance, Theorems 1 and 2 are not new.
  Whatever the paper contains, the means in Theorems 1 and 2 and part of both variances are their one-sample result with a shifted sample size, and grouping branches by clade size is also theirs. PROOF.md, Section 5, says exactly which parts, by comparison with their source code.
- **PhyloMeasures** (Tsirogiannis, Sandel, Ecography 2016, doi 10.1111/ecog.01814; R package, version 2.1): computes the two-sample nearest taxon distance ("CDNT") for presence/absence. Its manual lists the standardised versions as "not yet available". In the source, the functions for expectation, variance and deviation of the CDNT only return the message that they are "not available".
- **Tsirogiannis, Sandel (PLoS ONE 2016)**, doi 10.1371/journal.pone.0151167: two samples, exact mean and variance for the mean over all pairs and for the common branch length; as far as its abstract shows, not for nearest taxon distances. We did not read its full text.
- **iCAMP, picante-based scripts, microeco, MicEco, qdiv**: βNTI by randomisation; about 1,000 shuffles in iCAMP, MicEco and microeco.

## Limits

1. Ultrametric trees only (see above).
2. Exact moments are not an exact p-value. The null distribution was clearly skewed in the simulation (median skewness 0.85), so |βNTI| > 2 is not a 5 % test.
3. The program retains the 10⁻¹¹ variance screen for comparability. A zero SD makes the score undefined. Small positive variances can also trigger the screen. The exact comparison eliminates numerical cancellation in the variance calculation.
4. No real data set was analysed.

## Files

| | |
|---|---|
| `betamntd_exact.py` | the program and library |
| `PROOF.md` | statements and proofs, two examples by hand |
| `example/` | invented tree, species lists, expected output, comparison with shuffling |
| `check.py`, `checks/` | all checks that need Python only |
| `Bmntd.lean` | formal proof of the parts named above |
| `simulation/` | how often calls change (needs numpy) |
| `SHA256SUMS` | checksums, tested by `check.py` |

## Licence and citation

Programs and Lean file: MIT. Text (`README.md`, `PROOF.md`): CC BY 4.0. See `LICENSE`. The Lean file imports Mathlib (Apache 2.0). No code from PhyloMeasures (GPL-3) or other packages was copied. To cite, see `CITATION.cff`.
