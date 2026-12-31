# NN1: neural networks for physics

**Decision: a small automatic-differentiation engine on matrix graphs (`pq_ad`), fully connected networks with physical
structure on it (`pq_nn`), and one set of optimisers for networks and circuits (`pq_optimise`).** 31 December 2026,
branch `feat/neural-networks`. Additive: no existing function changes; one new kernel, `pq_nif:ad_eval/3`.

## The engine

Physics-inspired networks need derivatives of the network with respect to its input inside the loss, and then the
derivative of that loss with respect to the parameters. So `pq_ad:grad/2` returns ordinary variables of the same graph,
and can be applied again, to any order. The set of 19 operations is closed under differentiation.

The graph is built and differentiated in Erlang, once; Rust (`native/pq_nif/src/ad.rs`) evaluates it, on one core, in
float64. The same programs run in Erlang without the NIF, slowly; the tests compare the two.

A new operation needs four things: a constructor and a rule in `vjp/5`, a line in the Erlang evaluator, and a case in
`ad.rs`. A new type of network usually needs none, only a function on `pq_ad` variables.

## The networks

| Form | Field or loss | Structure that holds for any parameters |
|---|---|---|
| `plain` | x' = f(x), or any loss (physics-informed networks through `derivatives/2`) | none |
| `hamiltonian` ([arXiv:1906.01563](https://arxiv.org/abs/1906.01563)) | q' = ∂H/∂p, p' = -∂H/∂q | dH/dt = 0 |
| `port_hamiltonian` | the same with -r ∂H/∂p, r ≥ 0 trained | dH/dt = -Σ r (∂H/∂p)² ≤ 0 |

`nn.lean` proves the last column. The statements are for the exact flow; an integrator adds its own error.

## The optimisers

Gradient descent, heavy ball, Nesterov, Adam, and the port-Hamiltonian method of
[arXiv:1909.02702](https://arxiv.org/abs/1909.02702). The last is heavy ball after its first step (`nn.lean`) and showed
no advantage on two circuits (`spikes/port_hamiltonian/report.md`); it is there for its energy, which is given in the
history. The default is Adam.

## Limits

Full batches, one core, no GPU. Fully connected layers only. Not included: Lagrangian networks (they need a linear
solve as an operation), networks trained through an integrator (neural ODEs), layers that are quantum circuits, and
convolutions. For large networks a dedicated library is the right tool; `comparison/pinn` uses JAX.
