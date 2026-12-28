# GR1: an exact Grassmann algebra in Rust

**Decision: `pq_grass` calculates with polynomials in up to four commuting variables, cut off at a total degree, over a
Grassmann algebra with up to 48 generators and coefficients in Q(i). The elements stay in Rust
(`native/pq_nif/src/grass.rs`); Erlang holds references. The same operations in Erlang are the fallback and the check.**
Decided on 28 Dec 2026, for the constraint algebras and BRST charges of the tensionless superbranes (hep-th/9806134 and
its successors): a graded Poisson bracket is a derivative by a field, found from the value of a functional at a changed
argument, and nearly all the time goes into sums of products.

- **One operation for sums of products.** `dot(As, Bs)` reduces once at the end; `add`, `mul`, `scale` are special cases.
- **Terms** are sorted by a 64-bit key: 48 bits for the generators, four bits for each exponent. An element has one common
  denominator. A product is calculated in 128-bit integers and again in big integers if anything overflows.
- **The cut-off** is a total degree of at most 15. A derivative keeps the degree of its argument and is exact to one less.
- **Exact, so no tolerance**: a bracket that should vanish is the empty element.
- **Checks**: both kernels give the same terms for random elements, with small numbers and with numbers beyond 128 bits;
  associativity, Leibniz' rule, left and right coefficients, inverses; in Rust, the signs against counting exchanges.

## Measured (one thread, a shared machine, the best of several runs)

| `dot` of 16 products | Erlang | Rust |
| --- | --- | --- |
| 10 by 10 terms | 0.09 ms | 0.03 ms |
| 60 by 60 terms | 2.5 ms | 0.7 ms |
| 200 by 200 terms | 29 ms | 2.4 ms |
