# PQCF results certified by Lean 4

## Goals

PQCF's solvers are fast and not formally verified: polynomial factorisation, gcds, exact linear algebra,
reconstruction, integral reduction. Each is tested against independent programs, but a test covers the cases it
runs. For a single result, a stronger guarantee is possible: PQCF writes the result as a **Lean 4 statement** that a
reader can check by eye, with a **proof** that Lean's kernel checks by machine. PQCF stays the solver; Lean is the
judge of each result it is asked about.

- **Soundness of individual results**: the factors multiply back to the polynomial; the gcd divides both
  polynomials with the given cofactors; the solution satisfies every equation of the system. Exactly, over ℚ.
- **A small, named trusted base**: Lean's kernel, Mathlib and the pinned toolchain, and Lean's three standard axioms;
  each verdict lists the axioms its theorems use.
- **No build dependency**: PQCF writes the certificates itself (`pq_lean`, tested without Lean); the checking is
  done by [lean-check](#lean-check), a separate application ([quanterall/erlang-lean4](https://github.com/quanterall/erlang-lean4)), in the same node or on another.

Not certified (yet): that a result is complete or optimal where only its soundness is checked: that the gcd is
the *greatest* common divisor, that factors are irreducible, that a linear system has no other solution.

## lean-check

lean-check ([quanterall/erlang-lean4](https://github.com/quanterall/erlang-lean4), Apache 2.0) runs a supervised pool of Lean 4 workers with
Mathlib and returns a verdict per check: `valid` or `invalid` (with Lean's errors), `timeout` or `unavailable`, and
the axioms each theorem depends on. A submission is screened for constructs that would run code, and workers run
in a container without network access.

## Using it

`pq_lean` writes a certificate and, when a checker is available, returns lean-check's verdict:

| function | certifies | Lean proof |
| --- | --- | --- |
| `pq_lean:factor(E, Opts)` | `pq_symbolic:factor/1`'s result: E equals the product of the factors | `ring` |
| `pq_lean:gcd(A, B, Opts)` | `pq_symbolic:gcd/2`'s result G: A = G A' and B = G B' with the cofactors | `ring` |
| `pq_lean:linear(Rows, X, Opts)` | X solves the system, Rows = `[{[a_i1, .., a_in], b_i}]` | `norm_num` |
| `pq_lean:detector_rate(Ps, Opts)` | `pq_qec:rate/1`'s firing probability of one detector of an error model: (1 − Π(1 − 2p_e))/2 = r, over the mechanisms that flip it ([Q1](decisions/Q1-detector-error-models.md)) | `norm_num` |
| `pq_lean:detector_total(Rs, Opts)` | `pq_qec:total/1`'s expected detection events per shot: Σ r_i = T | `norm_num` |
| `pq_lean:repetition_failure(D, Opts)` | `pq_qec`'s enumeration over the 2^d error patterns equals its binomial closed form, as polynomials in p, so for every p ([Q2](decisions/Q2-exact-tests-and-code-capacity.md)) | kernel (reflection) |
| `pq_lean:binomial_test(K, N, Opts)` | `pq_mc:binomial_test_half/2`'s p-value: twice the smaller tail of Binomial(N, 1/2) is the rational PQCF reports, as a sum of the exact point probabilities (up to `max_terms`) | `norm_num` |
| `pq_lean:decoding(Graph, Fired, Correction, Opts)` | `pq_matching:correct/2`'s correction explains the syndrome with the stated weight, and no correction made of the graph's edges is lighter ([Q6](decisions/Q6-decoding.md)) | a general theorem in the source, the instance by `decide +kernel` |
| `pq_lean:identity(L, R, Opts)` | any identity between two canonical expressions; `name` and `tactic` in `Opts` | kernel or `ring` |
| `pq_lean:qubit_run(N, Gates, Opts)` | `pq_qubit`'s run of a qubit circuit, gate by gate: every amplitude after a gate is the sum over the gate's matrix entries of the amplitudes before it, with s² = 2 and j² = −1 carried as cofactors ([Q3](decisions/Q3-exact-qubit-circuits.md)) | `ring` |
| `pq_lean:qubit_probability(N, Gates, Pattern, Opts)` | the same run's outcome probability as the sum of the squared moduli of the matching amplitudes | `ring` |

`detector_rate` and `detector_total` take `claim => Rational` as well: the value to certify instead of PQCF's own,
which is how a wrong result is shown to be rejected.

`Opts`: `checker => local | {node, Node} | none` (default: local when lean-check is loaded in the node, else none),
`timeout => Ms`. The result is `{ok, #{source => LeanSource, verdict => Verdict}}` (no verdict with `none`).

## Example (real output)

`examples/lean/run.sh` starts a lean-check node and a PQCF node on an internal Docker network (no outside access)
and certifies three results, then a wrong one. This is its output from 25 Nov 2026:

```erlang
{ok, E} = pq_symbolic:parse(<<"x^4 - y^4">>),
pq_lean:factor(E, #{checker => {node, 'lean_check@lc'}}).
```
```lean
theorem pqcf_factor (x y : ℚ) :
    (((x ^ 4) + ((-1) * (y ^ 4))) : ℚ) = (1 * ((1 * x) + ((-1) * y)) * ((1 * x) + (1 * y)) * ((1 * (x ^ 2)) + (1 * (y ^ 2)))) := by
  ring
```
```
-> valid (450 ms), axioms [{<<"pqcf_factor">>, [<<"propext">>, <<"Classical.choice">>, <<"Quot.sound">>]}]
```

The gcd of x^3 - x and x^2 + 2x + 1, with its cofactors:

```lean
theorem pqcf_gcd (x : ℚ) :
    (((x ^ 3) + ((-1) * x)) : ℚ) = ((1 + (1 * x)) * (((-1) * x) + (1 * (x ^ 2)))) ∧ (((x ^ 2) + (2 * x) + 1) : ℚ) = ((1 + (1 * x)) * (1 + (1 * x))) := by
  constructor <;> ring
```
```
-> valid (380 ms)
```

The solution x = 9/14, y = -13/28 of 3x + 2y = 1, x - 4y = 5/2:

```lean
theorem pqcf_linear :
    (((3 * ((9 : ℚ) / 14)) + (2 * ((-13 : ℚ) / 28))) : ℚ) = 1 ∧ (((1 * ((9 : ℚ) / 14)) + ((-4) * ((-13 : ℚ) / 28))) : ℚ) = ((5 : ℚ) / 2) := by
  norm_num
```
```
-> valid (604 ms)
```

A wrong solution (y = 13/28) is rejected: Lean reduces the statement to `False`.

```
-> invalid, errors
  unsolved goals
⊢ False
```

## Running the example

```sh
docker build -t pqcf-dev .
git clone https://github.com/quanterall/erlang-lean4 ../erlang-lean4 && (cd ../erlang-lean4 && docker build -t lean-check docker)
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/run.sh     # about 20 s once both images exist
```

The lean-check image is large (11.8 GB: Lean 4.36.0, the Lean REPL and Mathlib's prebuilt cache) and takes 10 to
30 minutes to build the first time.

## Published results certified

| part | results | certificates | status |
| --- | --- | --- | --- |
| 1 | the polynomial gcds (T7, 10) and factorisations (T8, 5) of the published comparison with FORM (`comparison/form`) | 15, valid, 27-99 s each | [results](../examples/lean/results/part1-2026-11-25.txt), [how to reproduce](../examples/lean/REPRODUCE.md) |

These polynomials have 572-751 terms. Lean's `ring` tactic does not finish on identities of that size (more than 30
minutes on the first gcd), so for integer coefficients `pq_lean` writes a **reflective certificate**: the statement
is `PqcfCert.eval ρ A = PqcfCert.eval ρ (G * A')` for every assignment ρ of the variables, and the proof is
`PqcfCert.cert _ _ (by decide +kernel) ρ`. `PqcfCert` (in lean-check's base environment) is a polynomial normaliser
with one soundness theorem proved in Lean once; the kernel computes the two normal forms and compares them. No new
axioms and no compiled code are trusted. Expressions with fractional coefficients still use `ring` (or `norm_num`).

## Every module: the rule and the manifest

From December 2026 Lean is part of development: every new functionality ships with its certificate in
[`examples/lean/certificates/`](../examples/lean/certificates/), or with a stated reason why its results cannot be
certified (floating-point results, for which Lean has no exact statement). The manifest
[`MANIFEST.md`](../examples/lean/certificates/MANIFEST.md) lists every module with its status (certified, partial,
planned, numerical, infrastructure), and the test `pq_lean_manifest_tests` fails when a module in `src/` is missing
from it or a certificate it names is missing. `examples/lean/certify_all.sh` checks every certificate with lean-check.

## Part 2: the brane and M-theory instruments (BR3-BR7)

| certificate | what Lean checks | how |
| --- | --- | --- |
| `worldsheet.lean` | the central charges 1, −26, 11, 1 and the commutator's cubic form; the critical dimensions 26 and 10; Harer-Zagier = the ribbon-graph count for k ≤ 4; the planar Catalan numbers | the mode sums and the pairings recomputed in the kernel (`decide +kernel`) |
| `elliptic.lean` | Appell's F₁(1/2; ±1/2, −j; 1; x, y), j = 1, 2, equals e E(x) + k K(x) with the stated rational coefficients, for 0 < x < 1 and every y | Mathlib's fundamental theorem of calculus, with an explicit antiderivative |
| `mirror.lean` | the quintic's period recurrence n⁴ a_n = 5(5n−4)(5n−3)(5n−2)(5n−1) a_(n−1), for every n; the instanton numbers 2875 .. 229305888887625 | a Mathlib proof (factorials); the series computation over ℚ in the kernel |
| `modular.lean` | E4² = E8, E4E6 = E10, Δ = (E4³ − E6²)/1728 = q ∏(1−qⁿ)²⁴, τ(1..10), the E8 lattice's theta series = E4, D16+'s = E4² | integer q-series in the kernel |
| `d7_mesons.lean` | the D7-brane's meson eigenfunctions ₂F₁(−n−1, −n; 2; −ρ²)/(1+ρ²)^(n+1) solve the fluctuation equation at M² = 4(n+1)(n+2), n ≤ 3; M² = 9 does not | polynomial identities with Mathlib's `Polynomial.derivative` |
| `anomaly.lean` | the gravitational anomaly cancels exactly at n = 496; I12 = (tr R² − Tr F²/30) X8 for SO(32) and E8 × E8 | `ring` on pq_anomaly's polynomial and pq_sym_factor's factors |
| `so32_traces.lean`, `e8_traces.lean` | the trace identities of SO(32) (Tr F⁶ = 15 tr F² tr F⁴) and E8 (Tr F⁴ = (Tr F²)²/100, Tr F⁶ = (Tr F²)³/7200) over the root systems | reflective, `PqcfCert.cert2`; for E8 with the 128 dense roots' sum factored by the binomial theorem (below) |

`PqcfCert.cert2` (lean-check 0.4.0) normalises as it goes: sums by merging sorted term lists, products as sums of
shifted copies, powers step by step, each with its soundness proved once. With the first normaliser, which expands
everything and sorts at the end, (x_i ± x_j)⁶ over the 480 roots of SO(32) exceeded the kernel's recursion; with
`cert2` the three SO(32) identities take 26 s (lean-check 0.4.1).

E8's 128 roots Σ ±x_i are dense: one (s·x)⁶ has 1716 monomials, and the normaliser keeps the cancelled ones as zeros
until the end. Expanded root by root, the identities exceeded the kernel's memory. `e8_traces.lean` therefore splits
each root into its first and last four coordinates. An even number of minus signs means (even, even) or (odd, odd)
halves, and the sum over the roots becomes Σ_m C(k, m) (E_m E′_(k−m) + O_m O′_(k−m)), where each factor is a sum over
8 vectors in four variables. Lean proves this factoring once, for any lists (`key`). The factors are normalised
before they are multiplied, and the root set is checked by computation (`roots_ok`). The file takes about 60 s
within 8 GB.

## Reading a verdict

`valid` means Lean accepted the proof of the statement shown, from the axioms listed. It does not mean the
statement is the claim one had in mind: read the statement. The certificates above are written by PQCF from its own
inputs and results, so the statement is exactly "this input equals that output" in each case.

## Next

The gcd's greatestness (a Bezout certificate u A + v B = G), the identities PQCF already compares with other
programs (Wigner symbols, colour factors, beta-function coefficients), exact steady states of master equations,
and interval certificates for high-precision numerical results.
