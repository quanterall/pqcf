# MP1: arbitrary-precision reals in Rust

**Decision: `pq_mpk` evaluates and integrates an expression tree in Rust (`native/pq_nif/src/mpreal.rs`). `pq_mp` and
`pq_quad` stay as they are: the reference, the fallback without the library, and the way to integrate an arbitrary
Erlang function.** Decided on 27 Dec 2026, for the recalculation of worldsheet integrals (arXiv:1105.3084 and its
successors), where nearly all the time went into the integrands.

- **What crosses the boundary is a program, not a number.** One NIF call per operation would cost more than the operation
  saves. `pq_mpk` turns the tree into postfix operations; the kernel runs them at each node.
- **Numbers** are `{mp, M, E}` as in `pq_mp`, on `num-bigint` (already in the lock file through the present
  dependencies), rounded to nearest after each operation. The functions use fixed-point series, so the last bits may
  differ from `pq_mp`. The integral does not depend on the number of threads: the terms are summed in order.
- **Next to log's zero** the kernel keeps the relative accuracy; `pq_mp:log/2` keeps the absolute one.
- **Checks**: every operation against `pq_mp` at 64, 200 and 700 bits; integrals against known values and `pq_quad`; in
  Rust, identities (exp and log, sin 2x, Legendre's relation).

## Measured (150 bits, pqcf-dev container on a shared machine, one run)

| Integral | `pq_quad` | 1 thread | 4 threads |
| --- | --- | --- | --- |
| x^(3/2) / sqrt(x (a - x)(x - b)) from b to a | 32 ms | 9 ms | 6 ms |
| exp(x sin x) from 0 to 3 | 290 ms | 26 ms | 14 ms |
