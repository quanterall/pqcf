# Port-Hamiltonian Approach to Neural Network Training, recalculated with PQCF

Paper: S. Massaroli, M. Poli, F. Califano, A. Faragasso, J. Park, A. Yamashita, H. Asama,
[arXiv:1909.02702](https://arxiv.org/abs/1909.02702) (CDC 2019). Authors' program:
[github.com/Zymrael/PortHamiltonianNN](https://github.com/Zymrael/PortHamiltonianNN), commit 1b78eee. 31 December 2026.
Preprint: the text was written by an AI system from the calculations and is not yet reviewed by a specialist.

## Result

- **The classifier experiments are reproduced**: Fig. 5 to 0.0005 in the outputs, Fig. 7 to 0.0002 in log10 of the loss
  over 100 epochs, Fig. 6 to 0.01 (0.0006 for beta >= 1).
- **They follow the authors' program, not the printed equations.** With the equations and the B of the text, Fig. 5 is
  missed by 1.06 where the outputs are of order 1.
- **The guarantee of convergence to a minimum does not hold.** Lean 4 proves the energy law and a counterexample.
- **The vector-field experiment is reproduced in part**: the network learns the field, but in none of 10 random starts is
  the largest error as small as the paper's scale, about 0.6; the least is 0.90.
- **As an optimiser the method is heavy-ball momentum**, without an advantage over it on two photonic circuits.

## Method

The parameters theta of a network get momenta omega, and H = J + |omega|^2/2 falls: dH/dt = -B |omega|^2. In all
experiments M = 1. Two forms of the equation were calculated, theta'' + D theta' + K grad = 0, with grad the gradient of
|e|^2/2 + beta |theta|^2/2 and e = f - label:

| | K | D | theta'(0) |
|---|---|---|---|
| printed, eqs. (9) and (10), sign corrected | 1 | B | omega(0) |
| authors' program: J* without the factor 1/2 | 4 | 2B | 2 omega(0) |

The curves of the figures were read from the vector graphics of the PDF. The 2000 points of Fig. 3 were made again from
the seeds in the authors' notebook; they agree with the points in the figure to 0.00002 (median).

## Numbers

### One sample (Figs. 4, 5)

Largest difference from the curves on 0 <= t <= 5:

| Equation | B | y1 | y2 | J* |
|---|---|---|---|---|
| printed | 1 (text) | 1.0608 | 0.7516 | 4.2155 |
| program | 1 (text) | 0.3985 | 0.3265 | 1.1585 |
| program | 1.5 | **0.0004** | **0.0005** | **0.0041** |

J* starts at 12.24. So the figure was made with B = 1.5. PQCF's integrator agrees with the closed solution of the
printed equation to 5e-12.

### Regularisation (Fig. 6)

With the program's equation and the notebook's B = 3 (the text says "the same experiment", B = 1), t = 5:

| beta | e_r, PQCF | e_r, exact limit (beta/(beta + 1.72))^2 | norm of theta, PQCF |
|---|---|---|---|
| 0 | 0.0000 | 0.0000 | 2.7046 (curve 2.7139) |
| 1 | 0.1352 | 0.1352 | 0.4868 (curve 0.4874) |
| 2 | 0.2891 | 0.2891 | 0.3526 |
| 3 | 0.4040 (curve 0.4040) | 0.4040 | 0.2779 |

Largest difference from the curves: e_r 0.0098, norm 0.0101; for beta >= 1 both 0.0006. The difference in e_r at small
beta is not explained: there PQCF is on the exact limit and the curve is above it.

### Sequential training (Figs. 7, 8)

1500 training points, 500 test points, B = 100, beta = 0.001, 0.1 s for each point, 100 epochs (150000 intervals, each
solved exactly):

| | Epoch 3 | 12 | 24 | end | Largest difference in log10 |
|---|---|---|---|---|---|
| Curve of Fig. 7 | 0.1385 | 0.0267 | 0.0214 | 0.0198 | |
| PQCF, program's equation | 0.1384 | 0.0267 | 0.0214 | 0.0198 | **0.0002** |
| PQCF, printed equation | 0.2684 | 0.0543 | 0.0264 | 0.0200 | 0.4102 |

- The curve is the loss of one point, the last of each epoch. The mean of |e|^2 over the training set goes 0.2026, 0.0859,
  0.0590 to 0.0487 with the program's equation; the least-squares classifier has 0.0487.
- 499 of the 500 test points are classified correctly (99.8 %), the same as with least squares. The paper says all.
  The one point is (0.7496, 0.2821) of the second class, almost on the boundary (y1 - y2 = 0.0060).
- H never rose while a point was held, and rose at 50.1 % of the changes of point. So the energy law gives no
  decrease over the whole training.

### Vector field (Section V.B, Figs. 9 to 11)

Network 2-16-16-2, 354 parameters, 400 points of one trajectory, with the notebook's settings and start distribution;
the authors' random start is not known, so 10 starts. Median (least to largest):

| | Notebook's equation | Text's equation |
|---|---|---|
| Loss at t = 0 | 1.56 | 0.68 |
| Loss at t = 30 | 0.15 (0.011 to 0.49) | 0.13 (0.0088 to 0.16) |
| Loss at t = 100 | 0.0026 (0.00097 to 0.33) | 0.021 (0.0030 to 0.11) |
| Field error on the grid, median | 0.157 (0.061 to 0.83) | 0.479 (0.26 to 0.94) |
| Field error on the grid, largest | 1.68 (0.90 to 1.99) | 1.95 (1.01 to 3.25) |

The colour scale of Fig. 11 ends near 0.6. The statement that most parameters have converged after 30 s is not typical
here: the loss falls by a further factor of about 60 (median, notebook's equation) from t = 30 to 100.

## Differences between the paper, its figures and the authors' program

1. **Sign.** The gradient below eq. (10), the equation after it and Example 4.6 have +alpha (df/dtheta)(label - f); it must be minus.
   With the printed sign the first example diverges (loss 2.9e4 at t = 5). The program has the right sign.
2. **Factor 1/2.** Eq. (10) has it, the definition of J_kin has not, and the program and the plotted J* have not. The
   program's equation is therefore K = 4, D = 2B, and theta' = 2 omega; the curves labelled theta' are omega.
3. **B.** Fig. 5 needs 1.5 (text: 1; notebook: 0.5). Fig. 6 needs 3.
4. **Order of the parameters.** The start is printed for (w11, w12, w21, w22, b1, b2); the figures and the program use
   (w11, w12, b1, w21, w22, b2). The third velocity is 0.07, not 0.2.
5. **Trajectory.** 400 points on [0, 8] have a distance of 0.02, not 0.2. The notebook's equation is
   u2' = -u1 - 0.5 u2 - u1^3, the text's -u1 - u2 - 0.5 u1^3.
6. **Start of the second network.** The notebook uses PyTorch's default, not the normal distribution of the text.
7. **Accuracy.** The program's `test` function counts only the points of the first class that are right, so its value is not the accuracy.

## The claim of convergence

dH/dt = -B |omega|^2 <= 0 is right; Lean 4 proves it for M = 1 in any real Hilbert space. It gives critical points for
bounded trajectories, not minima. Counterexample, also proved: J = (x^2 - y^2)/2 + y^4/4, B = 2, from (1, 0) with velocity
(-1, 0) the solution is (exp(-t), 0) and ends at the saddle (0, 0). In practice: on a circuit with 12 angles 20 of 100
random starts did not reach the target. Of the 6 failures in a first run with 40 starts, all stopped at one critical value, loss
0.75 with a gradient below 1e-15.

## As an optimiser

With one gradient per step the method is heavy ball with momentum exp(-B h) and rate h^2 (1 + exp(-B h))/2, the first
step apart (formula proved in Lean 4; the two agree to 6e-15 over 200 steps). Gradient evaluations to a loss below 1e-6, 25 settings
for each method, 100 random starts:

| Method | 4 modes, 12 angles: reached | median | 3 modes, 9 angles: reached | median |
|---|---|---|---|---|
| Gradient descent | 79 | 38 | 100 | 79 |
| Adam | 94 | 37 | 100 | 39 |
| Heavy ball | 80 | 46 | 100 | 29 |
| Nesterov | 81 | 54 | 100 | 38 |
| Port-Hamiltonian | 80 | 54 | 100 | 28 |

Solving the differential equation directly, as the paper does, took a median of 376 and 444 evaluations in the first run
(8 settings, 40 starts).

## What PQCF has from it

`pq_ad` (automatic differentiation), `pq_nn` (plain, physics-informed, Hamiltonian and port-Hamiltonian networks) and
`pq_optimise` (the five methods of the table). The port-Hamiltonian network, where the structure is in the model and not in the
training, finds the damping of a pendulum, 0.2, as 0.199, 0.206 and 0.209 from noisy data
([RESULTS.md](../../../../comparison/nn/RESULTS.md)).

## Limits

M = 1 and constant B only, as in the paper's experiments. The control input of Remark 4.4 was not studied. The comparison of
optimisers is on two small circuits without noise.

## How to reproduce the results

In the repository, with Docker (`docker build -t pqcf-dev .` first):

    docker run --rm -v "$PWD":/repo:ro pqcf-dev sh -c 'cd /src && mkdir -p /tmp/e &&
      erlc -o /tmp/e /repo/comparison/nn/ph_paper.erl /repo/spikes/port_hamiltonian/ph_flow.erl &&
      erl -noshell -pa _build/default/lib/*/ebin -pa /tmp/e -eval "ph_paper:main(\"/repo/comparison/nn/data\"), halt()."'

It takes a few seconds; the output is [ph_paper.txt](../../../../comparison/nn/ph_paper.txt). The circuits, the exact
solution and the counterexample: `sh spikes/port_hamiltonian/run.sh` (about two minutes, needs also the image `lean-check`).
Programs: [ph_paper.erl](../../../../comparison/nn/ph_paper.erl), [spikes/port_hamiltonian](../../../../spikes/port_hamiltonian).
Certificates: [nn.lean](../../../../examples/lean/certificates/nn.lean),
[port_hamiltonian.lean](../../../../spikes/port_hamiltonian/port_hamiltonian.lean).
