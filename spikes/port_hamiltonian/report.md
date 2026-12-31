# Port-Hamiltonian optimisation in PQCF: feasibility

Paper: S. Massaroli, M. Poli et al., "Port-Hamiltonian Approach to Neural Network Training",
[arXiv:1909.02702](https://arxiv.org/abs/1909.02702). Investigated on 31 December 2026, branch
`research/port-hamiltonian`. Reproduce with `sh spikes/port_hamiltonian/run.sh`.

The full recalculation of the paper, with its figures and the authors' program, is in
`docs/reports/neural/arXiv_1909.02702_port_hamiltonian`. This file is the first feasibility check; it takes the order of
the parameters from the text, which is not the order of the figures.

## Answer

It can be implemented in PQCF, with little code, but it is not a new optimiser: with one gradient per step it is
heavy-ball momentum (see "Momentum methods"). The parameters become circuit angles, the loss an observable, and the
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
  shows it decaying. It is a misprint: the authors' program has the right sign.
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

- The splitting form needs about a third of Adam's evaluations on B, and is close to gradient descent on A. Here only
  Adam's rate was tuned; with its b1 tuned too most of the difference goes (next section).
- Direct ODE integration costs about 7 to 15 times more gradients than splitting.
- All 6 splitting runs that miss the target on A stop at a critical point with loss 0.75 (gradient norm below 1e-15,
  unchanged from 600 to 3000 steps). Whether it is a local minimum or a degenerate saddle was not determined.

## Momentum methods

The splitting step is heavy ball, d' = beta d - rate dJ(q), q' = q + d', with

    beta = exp(-b h),   rate = h^2 (1 + beta) / 2.

Only the first step differs (from rest it is half as long). Started with the same first step, the two agree to 6e-15
over 200 steps on both problems. Same problems with 25 settings for each method, 10 starts for the choice and 100
others for the table:

| Method | A: setting | A: reached | A: median (quartiles) | B: setting | B: reached | B: median (quartiles) |
|---|---|---|---|---|---|---|
| Gradient descent | 0.24 | 79/100 | 38 (25-127) | 0.72 | 100/100 | 79 (58-96) |
| Adam (rate, b1) | 0.05, 0.5 | 94/100 | 37 (33-47) | 0.1, 0.7 | 100/100 | 39 (34-54) |
| Heavy ball (rate, beta) | 0.4, 0.7 | 80/100 | 46 (41-67) | 0.8, 0.6 | 100/100 | 29 (26-32) |
| Nesterov (rate, beta) | 0.1, 0.9 | 81/100 | 54 (47-92) | 0.4, 0.7 | 100/100 | 38 (29-46) |
| Port-Hamiltonian (h, b) | 0.6, 0.5 | 80/100 | 54 (48-76) | 1.0, 0.5 | 100/100 | 28 (25-31) |

The port-Hamiltonian form has no advantage over heavy ball; the small differences come from the grids. On A Adam
reaches the target most often. What the formulation adds is the energy H as a diagnostic and the energy law.

## Limits

Two small noiseless problems, exact gradients, M = 1, constant damping, zero initial velocity. The paper's other
experiments are in the report named above.

## If it goes into PQCF

A module `pq_optimise` with Adam, the momentum methods and the port-Hamiltonian form, on any `pq_gradient` mode, and
restarts, since no method here avoids all critical points. Open: a larger circuit, and gradients with shot noise.
