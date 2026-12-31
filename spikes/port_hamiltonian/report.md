# Port-Hamiltonian optimisation in PQCF: feasibility

Paper: S. Massaroli, M. Poli et al., "Port-Hamiltonian Approach to Neural Network Training",
[arXiv:1909.02702](https://arxiv.org/abs/1909.02702). Investigated on 31 December 2026, branch
`research/port-hamiltonian`. Reproduce with `sh spikes/port_hamiltonian/run.sh`.

## Answer

It can be implemented in PQCF, with little code. The parameters become circuit angles, the loss an observable, and the
gradient comes from `pq_gradient` (adjoint). The useful form is a splitting step with one gradient per step, not the
paper's direct integration of the ODE. The paper's claim of guaranteed convergence to a minimum does not hold.

## Method

Parameters q, momenta w, inertia M = 1, damping b:

    q' = w,   w' = -dJ/dq - b w,   H = J(q) + |w|^2/2,   dH/dt = -b |w|^2 <= 0

`ph_flow:flow/5` integrates this with `pq_integrators:dopri5/5`, as the paper does with an ODE solver.
`ph_flow:split/5` is a kick-drift-damp-drift-kick step with the exact damping factor exp(-b h). In this form the method
is a momentum (heavy-ball type) optimiser.

## Paper's single-sample example (Section V.A)

One sample makes the problem linear, so the output has a closed form: the residual obeys r'' + r' + 1.72 r = 0. PQCF's
flow agrees with it to 5e-12 at t = 1..5, and H decreases at each of these times.

Points in the text of the paper:

- The gradient below eq. (10), and the second-order equation after it, have the wrong sign: d/dq of
  |y - f|^2 / 2 is -(y - f) df/dq. With the printed sign the example diverges (J(5) = 2.9e4), while the paper's figure 5
  shows it decaying, so this looks like a misprint and not an error in the authors' code.
- J_kin = w' M^-1 w is given without the factor 1/2 that eq. (10) has. Without it, eq. (9) gives q' = 2 M^-1 w, not
  q' = M^-1 w.
- 400 points on [0, 8] are 0.02 apart, not 0.2 (Section V.B).

## Convergence claim

dH/dt <= 0 is correct. It gives, for bounded trajectories, convergence towards critical points, not to a minimum. Counterexample:
J = (x^2 - y^2)/2 + y^4/4, b = 2, start (1, 0) with velocity (-1, 0). The solution is (e^-t, 0) and ends at the saddle
(0, 0). The numerical runs (b = 1, start at rest) agree: y = 0 ends at the
saddle, y = 1e-6 leaves it and reaches the minimum, so such starts are exceptional; but local
minima and flat critical points remain (problem A below). In sequential training H also changes at each change of
sample, so the energy law holds only between the changes.

`port_hamiltonian.lean` proves the energy law (any real Hilbert space, M = 1, constant b) and the counterexample.

## Circuits

Gradient evaluations until loss < 1e-6, budget 600. Each method's settings were chosen on a grid with 10 random starts;
the table is for 40 other starts, the same for all methods. Loss evaluations are not counted. A run that misses the
target counts as infinite in the median and quartiles.

A: 4 modes, 12 angles, transfer of |1100> to |0011>.

| Method | Setting | Reached | Median | Quartiles |
|---|---|---|---|---|
| Gradient descent | 0.2 | 32/40 | 42 | 29-71 |
| Adam | 0.2 | 39/40 | 122 | 116-128 |
| Port-Hamiltonian, splitting | h 0.6, b 0.5 | 34/40 | 50 | 47-60 |
| Port-Hamiltonian, dopri5 | rtol 1e-3, b 0.5 | 34/40 | 376 | 344-419 |

B: 3 modes, 9 angles, input |111>, fit of a given output distribution.

| Method | Setting | Reached | Median | Quartiles |
|---|---|---|---|---|
| Gradient descent | 0.5 | 40/40 | 134 | 95-150 |
| Adam | 0.2 | 40/40 | 96 | 90-105 |
| Port-Hamiltonian, splitting | h 1.0, b 0.5 | 40/40 | 29 | 26-33 |
| Port-Hamiltonian, dopri5 | rtol 1e-6, b 0.5 | 34/40 | 444 | 397-516 |

- The splitting form needs about a third of Adam's evaluations on B, and is close to gradient descent on A.
- Direct ODE integration costs about 7 to 15 times more gradients than splitting.
- All 6 splitting runs that miss the target on A stop at a critical point with loss 0.75 (gradient norm below 1e-15,
  unchanged from 600 to 3000 steps). Whether it is a local minimum or a degenerate saddle was not determined.

## Limits

Two small noiseless problems, exact gradients, M = 1, constant damping, zero initial velocity. Ordinary heavy-ball and
Nesterov were not compared; the splitting form is expected to be close to them. The paper's Task 2 (a network of 354
parameters), its sequential training over a dataset and the beta sweep were not reproduced; PQCF has no neural network
layers.

## If it goes into PQCF

A module `pq_optimise` with `split`, Adam and gradient descent, on any `pq_gradient` mode; the energy H as a
diagnostic (a rise signals too large a step); restarts, since no method here avoids all critical points. Before that:
heavy-ball and Nesterov as baselines, one larger circuit, and gradients with shot noise.
