# Reproducing the Lean 4 certificates of PQCF's published results

This page takes you from nothing to Lean 4 checking PQCF's published results, on your machine. Part 1 covers the
symbolic engine: the polynomial gcds (task T7) and factorisations (task T8) of the published comparison with FORM
(`comparison/form`). What the certificates are and what they prove: [docs/lean-certificates.md](../../docs/lean-certificates.md).

## What you need

- **Docker**, about 15 GB of disk: PQCF's development image (2.5 GB) and lean-check's image (about 12 GB: Lean
  4.36.0, the Lean REPL, Mathlib's prebuilt cache, and lean-check's certificate library).
- **git**, and a network connection for the first builds (the certificate checks themselves run without network).
- A Linux machine, x86_64 or aarch64, with about 16 GB of memory (a Lean worker holds Mathlib).

## Steps

```sh
git clone https://github.com/quanterall/pqcf.git
git clone https://github.com/quanterall/erlang-lean4.git
cd pqcf
docker build -t pqcf-dev .                                   # a few minutes
(cd ../erlang-lean4 && docker build -t lean-check docker)    # 15-30 minutes the first time
LEAN_CHECK_SRC=../erlang-lean4 DEMO=certify_published sh examples/lean/run.sh
```

The script starts a lean-check node and a PQCF node on an internal Docker network (no outside access) and joins
them by Erlang distribution. The PQCF node regenerates the published problems from their fixed seeds
(`compare:gcd_problems("nontrivial")`, `compare:factor_problems("nontrivial")`: T. Ueda's polybench defaults, 5
variables, basic polynomials of 22-30 terms of degree 22-30), computes each result with PQCF's engine, writes it
as a Lean statement with its proof (`pq_lean`), and sends it to the lean-check node, which checks it with Lean.

## What you should see

One line per result, then a summary:

```
T7 gcd 1: 575 input terms, Lean source 177902 bytes -> valid in 66.4 s, axioms [<<"Classical.choice">>,
                                                                                <<"Quot.sound">>,
                                                                                <<"propext">>]
...
T8 factor 5: 623 input terms, Lean source 94151 bytes -> valid in 29.0 s, axioms [...]

summary: 15 of 15 valid
```

Our run (25 Nov 2026, aarch64, one Lean worker) is in [results/part1-2026-11-25.txt](results/part1-2026-11-25.txt):
the ten gcds (572-751 input terms) in 58-99 s each, the five factorisations (572-722 terms) in 27-39 s each, 16
minutes in all, every one valid from the standard axioms.

`valid` means Lean's kernel accepted the certificate: for a gcd G of A and B, that A = G A' and B = G B' with the
cofactors PQCF computed; for a factorisation, that the product of the factors (with their multiplicities and the
constant) is the input polynomial. The axioms listed are Lean's standard ones (`propext`, `Classical.choice`,
`Quot.sound`) and nothing else.

## How to compare with the published results

The problems are the published ones (fixed seeds); every line must say `valid`, and the summary `15 of 15 valid`.
The times depend on your machine.

## All certificates (part 2 and on)

The certificates of [`certificates/`](certificates/) (the brane and M-theory instruments, and every module's from now
on), with the same two clones and images:

```sh
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh
```

One line per certificate and per theorem, then `summary: N of N certificates valid`, written to
`examples/lean/results/certificates-DATE.txt`. Which module each certificate belongs to, and which modules have none
and why: [`certificates/MANIFEST.md`](certificates/MANIFEST.md).

## The exact detector rates of an error model (Q1)

The detector statistics of a stabilizer circuit's error model, computed exactly and certified
([Q1](../../docs/decisions/Q1-detector-error-models.md)). The model is
[`data/surface_d5_p006.dem`](data/surface_d5_p006.dem), the distance-5 rotated memory at p = 0.6 % of
`quantum_computing_simulations` (`tools/dem_export.py` there writes it; Stim 1.16.0, flattened, not decomposed):
120 detectors, 1677 error mechanisms.

```sh
LEAN_CHECK_SRC=../erlang-lean4 DEMO=detector_rates sh examples/lean/run.sh
```

PQCF reads the model, computes every detector's firing probability, the expected detection events per shot and the
per-round sums in exact rationals, writes them to `/tmp/detector-rates.json`, and has Lean check three of them:

```
surface_d5_p006.dem: 120 detectors, 1677 mechanisms; exact rates, total and round sums in 3320 ms
== detector 0 (3 mechanisms), rate 0.0371457108
   Lean source 647 bytes -> valid (1159 ms), axioms [[propext, Classical.choice, Quot.sound]]
== detector 74 (80 mechanisms), rate 0.0994107472
   Lean source 14070 bytes -> valid (1726 ms)
== the total, 9.817251 detection events per shot
   Lean source 367104 bytes -> valid (3475 ms)
== a rate wrong by 1e-9 -> invalid
```

The rates are what the model implies, with no sampling in them: against 400,000 Stim shots of the same circuit the
largest standardised difference over the 120 detectors is 3.06 (the expected maximum of 120 normals is about 2.9),
and the exact total of 9.817251 events per shot sits within half a standard deviation of the sampled 9.814777.

## Minimum-weight decoding (Q6)

PQCF's correction for one syndrome of the distance-5 surface code, and the proof that no correction is lighter
([Q6](../../docs/decisions/Q6-decoding.md)). `certificates/decoding.lean` is the output of

```sh
rebar3 compile && escript examples/lean/decoding.escript > decoding.lean
```

for the model and the second syndrome in `comparison/decoding/data`; two file names and a line number select another. It is checked with the
other certificates:

```sh
LEAN_CHECK_SRC=../erlang-lean4 sh examples/lean/certify_all.sh decoding.lean
```

## Exact tests and code capacity (Q2)

Two numbers that the quantum repository publishes as floating point, made exact and proved
([Q2](../../docs/decisions/Q2-exact-tests-and-code-capacity.md)):

```sh
LEAN_CHECK_SRC=../erlang-lean4 DEMO=exact_tests sh examples/lean/run.sh
```

```
== repetition code, d = 3: 4 enumerated patterns against the binomial form
   Lean source 594 bytes -> valid (616 ms)
== repetition code, d = 5: 16 enumerated patterns against the binomial form
   Lean source 1593 bytes -> valid (664 ms)
== repetition code, d = 7: 64 enumerated patterns against the binomial form
   Lean source 5363 bytes -> valid (2273 ms)
== repetition code, d = 9: 256 enumerated patterns against the binomial form
   Lean source 20223 bytes -> valid (859742 ms)
== binomial test, 3 of 10: p = 0.3437500000
   Lean source 198 bytes -> valid (2215 ms)
== binomial test, 41 of 100: p = 0.0886260801
   Lean source 2857 bytes -> valid (1918 ms)
== binomial test, 120 of 256: p = 0.3485212555
   Lean source 17520 bytes -> valid (3277 ms)
== binomial test, 4812 of 10000: p = 0.000176546784
   {error,{pq_lean,{certificate_too_large,4813}}}
== the enumeration missing one pattern -> invalid
```

The kernel's cost grows steeply with the distance: seconds to d = 7, and 14 minutes for the 256 patterns of d = 9
(20 minutes in another run), which is why that certificate is asked with a `timeout`.

The repetition-code statement is about every p, where the published sweep compares the enumeration with the closed
form at 22 values of p (worst difference 8e-22). The p-value certificate lists every point probability, so it is
written while the smaller tail has at most 256 of them; the p-value itself stays exact at any N, and 4812 of 10,000
is 0.000176546783633..., which agrees with SciPy's float to 4e-13 relative.

## The demos' probabilities, exactly (Q3)

The outcome probabilities quanterall.com publishes for its demo circuits, computed in exact arithmetic and certified
([Q3](../../docs/decisions/Q3-exact-qubit-circuits.md)):

```sh
LEAN_CHECK_SRC=../erlang-lean4 DEMO=qubit_demos sh examples/lean/run.sh
```

```
== Bell pair (published): the run, 2 gates
   Lean source 903 bytes -> valid (1091 ms)
== Bell pair (published): P = 1/2
   Lean source 269 bytes -> valid (496 ms)
== GHZ state: the run, 3 gates
   Lean source 2143 bytes -> valid (1865 ms)
== GHZ state: P = 1/2
   Lean source 269 bytes -> valid (577 ms)
== Grover on two qubits (published): the run, 10 gates
== Grover on two qubits (published): P = 1
== teleportation of a T phase, outcome 00: the run, 6 gates
   Lean source 5806 bytes -> valid (6592 ms)
== teleportation of a T phase, outcome 00: P = 1/4
   Lean source 364 bytes -> valid (744 ms)
== Grover on three qubits, two iterations: the run, 43 gates
   Lean source 41696 bytes -> valid (839611 ms)
== Grover on three qubits, two iterations: P(|101>) = 121/128
   Lean source 281 bytes -> valid (2157 ms)
== Shor 15: counting register 000 (k = 0), P = 1/4
== Shor 15: counting register 010 (k = 2), P = 1/4
== Shor 15: counting register 001 (k = 4), P = 1/4
== Shor 15: counting register 011 (k = 6), P = 1/4
== Shor 15: counting register 100 (k = 1), P = 0
== a wrong probability -> invalid
```

The verdict lines above are from the runs of 24 December 2026 on this machine. **The two-qubit Grover and the
Shor-15 probabilities have no verdict line yet**: their statements are written and their values are in
`pq_qubit_tests`, but the lean-check run that would check them has not been made here. Everything else was checked.
The 43-gate run of Grover is the one certificate whose cost is felt: 14 minutes here, and 7.5 minutes in a run of
its own on the same machine, the difference being what else the machine was doing.

The run certificates say that each amplitude after a gate is the sum over that gate's matrix entries of the
amplitudes before it; the probability certificates say that the published number is the sum of the squared moduli of
the matching amplitudes. Both are polynomials in s for the square root of two and j for the imaginary unit, with
s² = 2 and j² = −1 carried as cofactors, so Lean checks the ring as well as the arithmetic. What they do not check
is that the gate matrices are the right ones, which `pq_qubit_tests` does against a dense reference written
independently of the module.

## Tested

From fresh clones of both public repositories on 25 Nov 2026 (PQCF dd472fc, erlang-lean4 137489b), on an aarch64
machine (Cortex-X925 and Cortex-A725, 20 cores): both images built from the clones (with Docker's layer cache: the
Mathlib download was not repeated), then the script: 15 of 15 valid, the same Lean sources byte for byte as our run,
28-104 s per certificate, 16.5 minutes in all.

The demos' probabilities (Q3) added on 24 December 2026, aarch64: every certificate with a verdict line above
valid, in seconds but for the 43-gate run of Grover at 447 s, and a wrong probability invalid. The two-qubit
Grover's and Shor-15's statements were written but not checked here.

The exact tests and the code-capacity identity (Q2) added on 24 December 2026, aarch64: nine of nine as printed
above, the large p-value certificate refused and the wrong enumeration invalid, in the same single container as Q1's
run below.

The detector-rate certificates (Q1) added on 24 December 2026, aarch64, with the images above: three of three valid
and the wrong rate invalid, as printed above. That run used one container and a local checker
(`detector_rates:main(local, ..)`, lean_check started in the PQCF node), because the machine had no free Docker
subnet left for the two-node network; the two paths differ only in how `pq_lean` reaches lean-check.
