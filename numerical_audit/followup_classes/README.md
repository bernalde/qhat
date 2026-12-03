# Follow-up class, parent and duplication experiments

This opt-in research module addresses discussion Q2/Q3/Q6/Q12/Q13/Q16. It
leaves the historical benchmark paths and previous frozen campaigns unchanged.
Use the locally pinned H2O environment (`numerical_audit/h2o_recovery/requirements.txt`).
The entry points require QHAT's parent directory on `PYTHONPATH` (the independent
rechecker does not). Run from the QHAT repository root:

```sh
PYTHONPATH=.. python numerical_audit/followup_classes/run_class_comparison.py --output /tmp/new-class-comparison
PYTHONPATH=.. python numerical_audit/followup_classes/count_duplication.py --output /tmp/new-duplication-counts
PYTHONPATH=.. python numerical_audit/followup_classes/slide23_example.py --output /tmp/new-slide23-example
python numerical_audit/followup_classes/recheck_saved.py --run /tmp/new-class-comparison --output /tmp/new-independent-check.json
PYTHONPATH=.. MPLCONFIGDIR=/tmp/qhat-class-mpl python -m unittest discover -s numerical_audit/followup_classes -p 'test*.py' -v
```

Each output path must be new. The saved designs contain exact dyadic
coefficients and schedules; input tensors, source snapshots and state arrays
are retained. Graphs are exact computational integer certificates for these
binary coefficients, not Lean certificates. The protocol defines a shared
whole-parent-truncated Hermitian target; this is a separate comparison from
historical final-Pauli-pruned runs. Maximum target changes are reported.

The completed comparison has 106 evolutions: 72 primary (eight fixtures,
nine methods), 18 HCN convergence-anchor rows, and 16 parent formulas with
matched rotation budgets. An independent NumPy/SciPy implementation imports
no QHAT/OpenFermion/Numba and reproduces every final vector within 1.88e-14.
All eight reference matrices also match independent occupation action.

The graph-coloring rules do not improve accuracy uniformly. Original-parent
color ordering loses to signed parent ordering on all eight primary fixtures.
Complete-class coloring beats class lexicographic ordering on two of eight.
These counts describe one deterministic heuristic, HF states and the stated
small molecular fixtures; they are not a general result against coloring.

A crucial negative finding concerns the sign-retaining *suffix Pauli-l1*
objective. It is identical for all complete-class orders tested, and the
adjacent-swap refinement accepts no swaps. For fixed flip mask x, commutators
[H_x,H_y] for distinct y have distinct x xor y masks. Consequently they have
disjoint Pauli support and the l1 norm of their sum is additive. Summing this
bound over the order merely counts each unordered pair once. Thus this
particular cheap bound cannot select an improved complete-mask ordering.
Its greedy schedule can change actual errors despite leaving the bound
unchanged. The true sector operator norm is not this coefficient-l1 norm.

The counting audit has 104 rows: 11 original fixtures plus 15 reconstructed
unpruned H2O inputs, each at four parent thresholds. Exact binary counts and
thresholded final-Pauli counts are kept separate. At threshold 1e-12 all 26
four-distinct ratios are 4; exact binary residuals prevent literal cancellation
in two of those inputs. Exact synthetic checks verify 24 permutations become
three eight-member classes and physical quartet ratios are 4 (generic free
weights can instead give 3). Finite whole-H ratios do not identify an
asymptotic limit. Already consolidated schedules have ratio exactly 1.

The slide-23 example uses actual hopping JW expansions, not invented Pauli
factors. Its grouped and contiguous-parent circuit matrices differ only by
4e-16, while the interleaved circuit is different. This is a pedagogical
factorization check, not evidence of a molecular accuracy improvement.

An explicitly **exploratory** ten-row supplement was declared after the flat
suffix-bound diagnosis. It starts from `class_lex` and makes two adjacent-swap
passes, accepting only exact strict decreases of the **global signed BCH-l1**
sum. Its eight primary errors improve relative to class_lex, but the median
ratio is 0.996982: a small improvement, not a general accuracy advantage or a
finite-time ranking theorem. The supplement remains separate from the 106
original rows, and does not change their predeclared treatments.

```sh
PYTHONPATH=.. python numerical_audit/followup_classes/analyze_class_bound.py --run /tmp/new-class-comparison --output /tmp/new-suffix-bound-diagnostic.json
PYTHONPATH=.. python numerical_audit/followup_classes/bch_order_supplement.py --parent-run /tmp/new-class-comparison --output /tmp/new-bch-supplement
python numerical_audit/followup_classes/recheck_saved.py --run /tmp/new-bch-supplement --output /tmp/new-bch-independent-check.json
```

`bch_supplement_protocol.md` records scope and candidate choices before the
supplement ran. Exact adjacent updates are checked by recomputing the final
full BCH sum. All ten vectors also pass the independent rechecker. The
Frobenius bound idea remains a future theoretical direction, with no extra
experiment. JW comparators sort their float64 simulation coefficients;
canonical parent priorities use the exact dyadic parent weights. This
interface detail and all resulting schedules are explicitly saved.

## Exact best endpoint exchange

The opt-in exchange audit replays the frozen comparison targets with five
methods. These are class lexicographic, the historical adjacent order, and
fresh best-improvement adjacent, insertion, and all-pairs searches. The
three new searches start from class lexicographic order, use the same global
signed BCH coefficient L1 objective, and retain the lexicographically first
pair of positions on a tie. Stop after a complete sweep with no strict
improvement or at a declared cap. The historical input files are read as
archived.

For written positions `i < j`, let `C_ij = -2[G_i,G_j]`. Exchanging the
endpoints shifts the BCH polynomial by `C_ij` and `C_ik + C_kj` for every
interior position `k`. The direct implementation assembles this sparse shift.
For distinct complete flip masks, the optimized implementation computes
interval sums of single-pair score changes using scalar prefixes. For each
word, nonzero pair contributions have disjoint endpoints. Two such pairs
overlap in exactly one candidate when their outer endpoints are on different
pairs. The scorer corrects the sum of single-pair magnitudes for that candidate.
The general direct scorer handles repeated or mixed masks. Insertion keeps
the order of every unit except the one moved.

From the QHAT repository root, run with the pinned replay environment:

```sh
PYTHONPATH=.. python numerical_audit/followup_classes/bch_exchange_audit.py \
  --parent-run numerical_audit/followup_classes/results/comparison \
  --adjacent-run numerical_audit/followup_classes/results/bch_supplement \
  --output /tmp/new-bch-exchange-audit --max-moves 20 --search-cpu-seconds 2
python numerical_audit/followup_classes/recheck_saved.py \
  --run /tmp/new-bch-exchange-audit --output /tmp/new-bch-exchange-recheck.json
```

The default case set is the archived eight and includes HCN scale-1 anchors
at 50 and 200 steps alongside the 100-step comparison. Repeat `--case` to
select specific archived cases. All selected schedules are frozen before any
propagation. Use `--prepare-only` to record just the frozen schedules. An
optional `--max-evaluations` bounds examined positions per case and new method.
The driver checks caps at sweep boundaries, records work spent on over-budget
sweeps, and discards their proposed moves. Cache setup is shared and outside
the search allowance. Trace files record setup, search, and final exact
verification separately, and the per-arm constructor field charges the
three phases. Propagation time is recorded separately. Comparison menus such as
the historical two-pass method do not claim a construction budget match.

BCH arithmetic uses exact integer coefficients of the commutator divided by
the imaginary unit. Restore the square of the input dyadic denominator for
the Pauli L1 norm. The recorded signed sum follows the serialized chronological
list. Reading the evolution as a written matrix product reverses that list
and negates the signed sum. The norm and the score change of each corresponding
candidate are invariant under that reversal.

## Benchmark caching and endpoint scoring

Build the commutator cache once for a set of blocks with fixed coefficients.
Generation visits all `N(N-1)/2` unordered block-label pairs and stores
only nonzero commutators. The benchmark compares the audit’s current builder
with an opt-in exact builder that prepares Pauli masks once, skips commuting
word pairs, and accumulates integer coefficients by output masks before
decoding surviving words. Both builders retain the same cache entries.

The benchmark reuses those entries for the class-lexicographic order, the
archived adjacent order, and a seeded permutation. It times orientation of the
signed BCH polynomial and a full swap score sweep separately. The sweep
enumerates endpoint positions in the current order. It uses the cached
commutators to score all `N(N-1)/2` exchanges and select the best candidate.
These are two distinct passes over pairs with different work per pair.
A changed schedule leaves the block-label commutators usable. It changes the
current BCH polynomial and the scores of possible exchanges.

From the QHAT root, prepare the same Python environment as above and run

```sh
PYTHONPATH=.. python -B numerical_audit/followup_classes/bch_pair_benchmark.py \
  --repeats 5 --output /tmp/new-bch-pair-benchmark.json
```

The JSON preserves raw CPU and wall clock samples and their medians and
ranges, fixture/source hashes, the counts of possible and nonzero pairs,
and the number of cached coefficient entries. Reachable Python object size
counts shared cache objects once. It excludes temporary maps, the global
Pauli lookup tables, library memory, and peak allocation. The timers exclude
fixture parsing, imports, equality checks, and state propagation. The script
clears Pauli lookup tables before each cold build, alternates builder order,
and independently compares the archived order’s entire score table with
direct sparse candidate updates.

### Measured results on the eight archived cases

The table uses median process CPU time in milliseconds over five repeats on
one Intel Xeon w5-2565X logical CPU, with Python 3.12.12 on WSL2. See the
[raw receipt](results/bch_pair_benchmark.json) for fixture and source hashes,
the run revision, every sample, wall times, and min–max ranges. The raw
`git_head` identifies the original timing run. Published commit
`ca118ae6ccffbbbb4c67cd10e8297c93e0d39a8b` has the same source tree.
Orientation and scoring columns use the archived adjacent order. The raw
data also records the class-lexicographic and seeded orders.

| Case | Block pairs visited / nonzero | Pauli word pairs | Cold reference (ms) | Cold packed (ms) | BCH orientation, all / nonzero (ms) | Full swap sweep (ms) | Reachable cache (MiB) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| CH₂O 1.00 | 595 / 524 | 29,080 | 22.17 | 15.40 | 2.85 / 2.22 | 9.47 | 1.82 |
| CH₂O 1.25 | 595 / 524 | 29,080 | 27.48 | 14.51 | 2.49 / 2.44 | 10.44 | 1.82 |
| H₂S 1.00 | 595 / 524 | 29,080 | 29.82 | 11.42 | 2.23 / 2.30 | 8.98 | 1.81 |
| H₂S 1.25 | 595 / 532 | 35,104 | 33.46 | 15.42 | 2.81 / 2.42 | 9.82 | 1.86 |
| HCN 1.00 | 1,953 / 1,784 | 94,696 | 79.21 | 34.83 | 10.30 / 8.97 | 50.15 | 4.47 |
| HCN 1.25 | 1,953 / 1,784 | 94,696 | 90.71 | 38.56 | 10.71 / 10.04 | 47.59 | 4.46 |
| SiH₄ 1.00 | 8,001 / 7,242 | 346,504 | 318.05 | 172.37 | 46.16 / 48.00 | 291.84 | 13.78 |
| SiH₄ 1.25 | 8,001 / 7,286 | 336,920 | 295.60 | 160.39 | 41.82 / 50.52 | 267.38 | 13.90 |

The current builder took 1.44–2.61 times as long as the packed builder
when comparing median generation times. The reference builder ran first
on each fixture's initial repetition, and that sample was its slowest
on every fixture. Using the last four repetitions for both builders
gives median-time ratios of 1.63–2.27. All samples are retained.
Iterating only nonzero commutators saved orientation time on some
cases and cost more on both 127-block cases. Once cached, each new order
costs a BCH refresh and a score sweep. Three queries from the same cache
avoid two cold builds. For SiH₄ 1.00 this represents roughly 345 ms of CPU
at the measured packed-build median. Each largest cached sweep evaluates
8,001 endpoint pairs. The direct sparse shifts for those choices took
6.73–7.07 s on the two SiH₄ archived orders in one measurement each.
Exact cache coefficient maps and complete candidate score tables agreed.
The packed builder and sparse refresh measured here are benchmark variants.
