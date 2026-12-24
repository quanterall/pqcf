# Q2: the exact part of sampling, and code capacity

**Decision: PQCF computes the quantities around a sample — the point probabilities, the tails, the p-values and
the code-capacity failure probabilities — in exact arithmetic, and Lean certifies them; the value of a sample is
never exact and is never certified.** A new module `pq_mc`, two functions in `pq_qec`, and three certificate kinds
in `pq_lean`. Additive under the API freeze.

## Why

Two numbers published by `quantum_computing_simulations` are exact mathematics computed in floating point:

- the **p-values** of the comparisons between our stabilizer sampler and Stim (`reproduce/noise.md`, "Exact tests")
  come from SciPy's `binomtest`, although a binomial tail at P = 1/2 is a sum of binomial coefficients over 2^N;
- the **repetition-code sweep** publishes an enumeration over the 2^d error patterns beside the binomial closed
  form and compares them numerically, worst difference 8e-22, although the two are the same polynomial in p.

The first becomes exact; the second becomes a theorem for every p instead of an agreement at 22 values of it.

## What is computed

- **FR-M01** `pq_mc:binomial_pmf/3`, `binomial_cdf/3`, `binomial_sf/3`: Binomial(N, P) with P a rational, exactly.
- **FR-M02** `pq_mc:binomial_test_half/2`: the two-sided p-value of K of N against P = 1/2, as twice the smaller
  tail capped at 1. Every point probability has 2^N under it, so the tail is one sum of binomial coefficients and
  the whole computation is in integers: 35 ms at N = 10,000, where the same sum in rationals is minutes.
- **FR-Q05** `pq_qec:repetition_failure/1`: the logical failure probability of a distance-d repetition code under
  majority decoding, as the sum over the error patterns that fail, one term per pattern.
- **FR-Q06** `pq_qec:repetition_failure_binomial/1`: the same as the binomial tail over the failing weights.

## What is certified

- `pq_lean:repetition_failure/2`: FR-Q05's enumeration equals FR-Q06's closed form, as polynomials in p. Integer
  coefficients, so the reflective path (`PqcfCert`, decided by Lean's kernel) carries it. A statement about every p.
  The cost grows steeply with the distance: d = 3 and 5 in 2 s, d = 7 (64 patterns, 5 kB) in 7 s, d = 9 (256
  patterns, 20 kB) in 14 to 20 minutes, so the caller passes a `timeout` for it. The tactic path (`ring`) does not carry
  d = 9 at all, and the kernel needs `maxRecDepth` raised with the statement, which it now is. Beyond d = 9 the
  enumeration needs a statement that computes the multiplicities in Lean (`Nat.choose`) rather than listing the
  patterns; writing the multiplicities out from PQCF's own count would make the two sides the same text and prove
  nothing.
- `pq_lean:binomial_test/3`: twice the smaller tail is the rational PQCF reports, as a sum of the exact point
  probabilities (`norm_num`).
- `pq_lean:identity/3`: any identity between two canonical expressions, which the two above are built on and which
  the next results in the plan will reuse.

## The limits, and the next step

**The certificate for a p-value lists every point probability**, so it grows with the smaller tail: it is written
up to `max_terms` (256) of them and refused above, where a reader could check the list against nothing and the
source would run to megabytes. The p-value itself stays exact at any N. The published comparisons run at N of
100,000, so the useful certificate there is not the value but the **decision**, p < alpha, which is an inequality
between two integers (2 * tail sum against alpha * 2^N) and needs an inequality path in `pq_lean`. That is the next
step of this record.

**Not certified, and stated as such**: the value of any sample, the detection shares over trials, the decoded
failure rates, and the quality of a random stream. When `pq_mc` grows its generators (counter-based streams,
reproducible across nodes for a federated run), what is certifiable about them is that the implementation
reproduces the generator's published test vectors, not that the stream is good.

## Order of the rest of `pq_mc`

Reproducible counter-based streams; samplers with exact rational parameters; Clopper-Pearson and Wilson intervals
with their bracketing certified; control variates from the exact means of Q1; rare-event sampling (splitting,
importance sampling) for logical error rates below what direct sampling reaches; stopping rules. Each ships with a
certificate or with its "not certifiable, because".
