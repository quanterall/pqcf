# Q1: detector error models, exactly

**Decision: PQCF reads a detector error model as text and computes its detector statistics in exact rationals
(`pq_qec`), and `pq_lean` certifies them. PQCF does not build the model: a stabilizer circuit's error model comes
from the simulator that owns the circuit (Stim's `detector_error_model`), and PQCF starts from its flattened
text.** Additive under the API freeze: a new module, two new `pq_lean` certificates.

## Why

Comparisons of a surface-code memory against a nominal reference (`quantum_computing_simulations`,
`reproduce/noise.md`) test deployment shots against a *simulated* reference of 20,000 shots. The reference then
carries its own sampling noise, which is of the same size as the smallest faults the test is meant to catch: at
d = 5, p = 0.6 %, a readout increase of 1.25 p is caught in 39 % of trials on 512 deployment shots, and part of
what is lost is the reference. Under the error model those rates are not statistics at all: they are rational
functions of the mechanisms' probabilities, and PQCF computes them exactly.

## What is computed

For independent error mechanisms, each flipping a set of detectors with probability p_e, the expectation of
(−1)^(sum of the detectors in S) is Π(1 − 2p_e) over the mechanisms flipping an odd number of them. Hence

- **a detector's firing probability** P_i = (1 − A_i)/2, A_i = Π over the mechanisms that flip it (FR-Q01);
- **a pair's joint probability** P_ij = (1 − A_i − A_j + A_ij)/4 (FR-Q02);
- **the expected detection events per shot** Σ P_i, exact by linearity although the detectors are correlated
  (FR-Q03);
- **the same per round**, from the detectors' third coordinate (FR-Q04).

Each is a rational number, computed with `pq_sym_exact`'s rationals.

## The model is the text, not the floats

The probabilities are read as the decimals written in the file (`error(0.011522670706966683...)`), not as the
nearest binary floats. The certified object is then exactly the published model: a reader checks the mechanism list
against the file by eye, and Lean checks the arithmetic. Stim prints 35 significant digits, so the exact values have
numerators and denominators of hundreds to thousands of digits; `pq_qec:decimal_string/2` prints a rounded decimal
for the consumer, in integer arithmetic, because no float conversion survives a denominator of 10^2800.

## What is not decided here

- **The model itself is not certified.** That the circuit's noise has these mechanisms with these probabilities is
  Stim's statement, not PQCF's and not Lean's. What is certified is that the rate follows from the mechanism list.
- **Decoding and thresholds.** Exact rates make model-based variances and thresholds possible (the variance of the
  total needs the pairwise rates, which FR-Q02 gives); the decoder stays outside.
- **Building models.** PQCF has no stabilizer circuit simulator; QxStab, in the Elixir service of
  `quantum_computing_simulations`, samples such circuits, and Stim writes their models.
