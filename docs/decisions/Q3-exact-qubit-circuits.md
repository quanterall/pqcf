# Q3: exact qubit circuits

**Decision: PQCF runs small qubit circuits in exact arithmetic over ℚ(i)[√2] (`pq_qubit`), and `pq_lean` certifies
both the run, gate by gate, and the outcome probabilities that follow from it.** A new module and two certificate
kinds, additive under the API freeze. PQCF stays a photonic framework; this is the qubit-level arithmetic its
published demos need, not a general simulator.

## Why

The ten demos of `quantum_computing_simulations` publish outcome probabilities — a Bell pair at a half, a
teleportation outcome at a quarter, Grover on three qubits at 121/128 after two iterations. Those numbers are
mathematics; the project obtains them from a NumPy state vector and an Elixir one, in floating point, and checks the
two against each other. Neither is the statement; the statement is the exact value.

## The ring

Every entry of the demos' gate set is a rational multiple of 1, i, √2 or i√2, so the amplitudes stay in
ℚ(i)[√2]: an amplitude is `{U, V}` for U + V√2 with U and V Gaussian rationals. X, Y, Z, H, S, T, a phase of
2π/2^k for k ≤ 3, CNOT, CZ, SWAP, CCX and `control` around any of them close in it. Nothing is rounded, and a
probability comes out as the number it is: rational where the demos' are (121/128), and in ℚ[√2] where a T phase
makes it so ((2 + √2)/4 for H T H), which `rational/1` distinguishes rather than hiding.

An arbitrary rotation angle does not close in this ring. A demo with a free angle (the small classifier) is
therefore outside Q3 and stays a numerical result until `pq_radfun`'s radicals or a series bound it.

## What is certified

- `pq_lean:qubit_run(N, Gates, Opts)`: for every gate of the run and every basis state, the amplitude after the gate
  equals the sum over the gate's matrix entries of the amplitudes before it. The amplitudes are polynomials in two
  variables, s for √2 and j for i, and the relations s² = 2 and j² = −1 are carried as cofactors that Lean checks
  along with the arithmetic (the M3 method of the certification plan), so nothing about the ring is assumed.
- `pq_lean:qubit_probability(N, Gates, Pattern, Opts)`: the probability of a pattern over some of the qubits is the
  sum of the squared moduli of the matching amplitudes — one identity, whatever the circuit's size.

**What this does not cover.** That the gate matrices are the right ones is PQCF's statement, checked against the
textbook entries in `pq_qubit_tests` by a dense reference written independently of the module, not Lean's. The
certificate says the published amplitudes and probabilities follow from those matrices.

## Cost

The run certificate grows with gates × 2^N: 872 bytes for the two gates of a Bell pair, 5.8 kB for the six of
teleportation, 40 kB for the 43 of Grover with two iterations. The probability certificate stays one identity (about
250 bytes) however long the circuit, because it starts from the final amplitudes. Where a run certificate is too
large for the kernel, the probability is still certified and the run is covered by the dense-reference tests, which
the record states rather than leaving implied.
