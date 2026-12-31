# Demonstrations of pq_nn

`nets.erl`, 31 December 2026, DGX Spark (CPU). Decision record: `docs/decisions/NN1-neural-networks.md`. In the
container of the repository's Dockerfile, after `rebar3 compile`:

    erlc comparison/nn/nets.erl
    for p in duffing pendulum damped; do
      erl -noshell -pa _build/default/lib/*/ebin -eval "application:ensure_all_started(pq), nets:main($p), halt()."
    done

Three seeds each (network start and data noise). All three programs together take a few seconds.

## Pendulum: plain and Hamiltonian network

200 states with derivatives, noise 0.05, hidden layers 24-24, 2000 steps of Adam; then the learned motion from
(1.5, 0) to t = 100, H(0) = 0.9293. Largest errors along the motion:

| Network | Loss | Energy error (seeds 1, 2, 3) | State error (seeds 1, 2, 3) |
|---|---|---|---|
| plain | 2.0e-3 to 2.5e-3 | 0.303, 0.416, 0.038 | 3.13, 2.62, 0.97 |
| hamiltonian | 2.0e-3 to 2.2e-3 | 0.031, 0.024, 0.026 | 0.44, 1.17, 0.76 |

The losses are about the same. The energy error of the Hamiltonian network is that of the learned H, and it does not
accumulate. Its state error does grow, through the error of the period.

## Damped pendulum, r = 0.2

The same data with p' = -sin q - 0.2 p, motion to t = 20:

| Network | Loss | Energy error | State error | Learned r |
|---|---|---|---|---|
| plain | 2.0e-3 to 2.5e-3 | 0.033, 0.017, 0.038 | 0.029, 0.030, 0.092 | |
| hamiltonian | 9.8e-3 to 1.1e-2 | 1.12, 1.03, 1.11 | 1.84, 1.63, 1.64 | |
| port_hamiltonian | 2.0e-3 to 2.2e-3 | 0.035, 0.024, 0.020 | 0.037, 0.154, 0.096 | 0.199, 0.206, 0.209 |

A Hamiltonian network cannot describe damping. The port-Hamiltonian network does, and gives the coefficient within 5 %;
its motion is not more accurate than the plain network's here.

## Vector field of arXiv:1909.02702 (Section V.B)

The paper's network (354 parameters) and data (400 points of one trajectory, [arXiv:1909.02702](https://arxiv.org/abs/1909.02702)),
1000 evaluations. Field error on [-1, 1.5] x [-1.9, 1]:

| Seed | Method | Loss at 1000 | Error: median | Error: largest |
|---|---|---|---|---|
| 1 | port-Hamiltonian, h 0.1, b 0.5 | 1.3e-1 | 0.92 | 26.7 |
| 1 | Adam 0.03 | 1.3e-3 | 0.36 | 3.6 |
| 2 | port-Hamiltonian | 3.1e-4 | 0.59 | 8.7 |
| 2 | Adam | 6.3e-4 | 0.59 | 7.6 |
| 3 | port-Hamiltonian | 2.1e-4 | 0.35 | 5.6 |
| 3 | Adam | 2.0e-4 | 0.30 | 3.8 |

The training works on the trajectory, except seed 1 with the port-Hamiltonian method. This run follows the text of the
paper. The authors' program has another start of the parameters and another equation; the calculation with its settings
is in `ph_paper.erl` and in the [report on the paper](../../docs/reports/neural/arXiv_1909.02702_port_hamiltonian/README.md).
