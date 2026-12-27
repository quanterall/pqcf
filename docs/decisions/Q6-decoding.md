# Q6: decoding, with a proof that nothing lighter exists

**Decision: PQCF decodes by exact minimum-weight matching in integers (`pq_matching`), and every correction comes with a finite
certificate of its optimality that Lean 4 checks (`pq_lean:decoding/3`).** Additive under the API freeze.

## Why

A decoder's answer makes two claims. That the correction explains the syndrome is easy to check. That no lighter one does is a claim
about all other corrections, and `quantum_computing_simulations` rests it on agreement with
[PyMatching](https://github.com/oscarhiggott/PyMatching) ([arXiv:2303.15933](https://arxiv.org/abs/2303.15933)). The plan expected this second
claim to be a research step. It is not: the dual of the matching problem, turned from the fired detectors' distances back into the
decoding graph, is a list of sets that a reader can check with additions only.

## What is computed

- **FR-Q09** `pq_matching:from_dem/2`, `graph/2`: the decoding graph of Stim's error model with decomposed errors. Weights are the integers
  round(Unit · log((1 - p)/p)).
- **FR-Q10** `pq_matching:correct/2`: a correction of the least weight, by Edmonds' algorithm on the distances of the fired detectors (and
  the boundary, if their number is odd), the observables it flips, and its **cuts**: sets S of detectors, each with a number y > 0.
- **FR-Q11** `pq_matching:check/3`: verifies syndrome, weight and optimality from the graph alone.

## The certificate

Each S contains an odd number of fired detectors. Every edge adds an even number of ends inside S unless it leaves S, so every correction
has an edge that leaves S. If for each edge the y of the sets it leaves sum up to at most twice its weight, then for every correction J

    sum of y  ≤  sum over S of y · (edges of J that leave S)  =  sum over J of the y of the sets left  ≤  2 · weight(J).

PQCF's cuts sum up to exactly twice the weight of its own correction. The factor 2 keeps the dual variables integers. That such a packing
always exists is Edmonds and Johnson's theorem (Math. Programming 5, 88 (1973), https://doi.org/10.1007/BF01580113); PQCF does not rely on it, since
each answer is checked.

`priv/lean/decoding.lean` proves the inequality for every graph, syndrome and packing (`bound`). `pq_lean:decoding/3` appends the instance as
lists and the theorem that the correction explains the syndrome with weight W and that every correction made of the graph's edges, repetitions
allowed, weighs at least W. The instance is decided by Lean's kernel.

## Limits

- **Minimal for the integer weights.** The logarithms are rounded to 1/1000 at Unit = 1000. For a correction of k edges the true weight is
  within k/2000 of the integer one over 1000; Lean proves nothing about the logarithms.
- **The least weight is not the most probable logical outcome.** Matching ignores the correlations of a decomposed error's parts and the number of
  equally light corrections. Where several corrections are equally light, PQCF and PyMatching can choose different ones.
- **The union-find decoder of `quantum_computing_simulations`** returns only the predicted observable, not its correction, so its answers cannot be
  certified as they are. Given the edges, `pq_matching:syndrome/2` and `weight/2` check them, and the cuts say how far from minimal they are.
- `pq_matching` is written to be checked, not to be fast: a few milliseconds for a syndrome at distance 7, where PyMatching takes about 10 µs.
- **The Lean check grows quickly with the instance**: 17 s for 502 edges and 9 cuts (distance 5, 8 fired detectors); 1,558 edges and 25 cuts
  (distance 7, 23 fired) had not finished after 14 minutes. The sets as bit masks instead of lists would be the next step. `check/3` has no such limit.
