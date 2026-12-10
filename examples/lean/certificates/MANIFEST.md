# Lean 4 certificates: every module's status

Every PQCF module is listed here, with its Lean 4 certificate (checked by
[lean-check](https://github.com/quanterall/erlang-lean4)) or the reason it has none. A new module, or a new result in an
existing one, comes with its certificate in this directory, or with a stated reason, before it is done; the test
`pq_lean_manifest_tests` fails when a module in `src/` is missing from this table or a certificate named here is
missing from the directory. How to run the certificates: [REPRODUCE.md](../REPRODUCE.md).

Statuses: **certified** (the module's exact results have certificates), **partial** (some do, and the rest is named
with the reason it has none: numerical, data, or not yet written),
**planned** (exact results, certificate not written yet; the method in brackets), **numerical** (floating-point or
arbitrary-precision results: Lean proves exact statements, so only an exact core can be certified, named where there
is one), **infrastructure** (no mathematical claim).

Every certificate named in the table has been checked **valid** with lean-check, unless its row says otherwise. Today
the only exception is `e8_traces.lean`. The latest verdicts are in [`../results/`](../results/), one file per day
(certificates-YYYY-MM-DD.txt). So a module marked partial can be relied on for what its certificates state; the rest
of its row says which results are numerical, and how they are checked instead.

| module | status | certificates | what / why |
| --- | --- | --- | --- |
| pq_geopotential | partial | geopotential.lean | Rodrigues = the recurrence, h/g = Legendre in Cartesian form, every gradient term = Cunningham's combination (n, m ≤ 8), the normalised recurrence (n ≤ 70); valid (lean-check, 10 Dec 2026); the float and pq_mp values are numerical |
| pq_frames | partial | frames.lean | rotations orthogonal with determinant 1, the pole of date, the GMST and ERA constants against the IERS file; valid (10 Dec 2026); the nutation series is IERS data, checked against SOFA |
| pq_icgem | infrastructure | | the ICGEM file reader (data, no mathematical claim) |
| pq_vec3 | partial | vec3.lean | a × b ⟂ a, b; Lagrange's identity; unit vectors have norm 1; mod2pi in [0, 2π); valid (10 Dec 2026) |
| pq_kepler | partial | kepler.lean | the Stumpff series' float truncation and the identity (1 − zS)² = C(2 − zC); valid (10 Dec 2026); the propagation itself is numerical (checked against pq_jet) |
| pq_zonal | partial | zonal.lean | the acceleration is the gradient of the potential for every degree n and any axis (formal derivatives, proved term by term and summed by induction), with instances n = 2 .. 8 carrying P_n's coefficients; valid (10 Dec 2026) |
| pq_timescales | infrastructure | | time-scale conversions over the IERS leap-second table (data); round trips tested |
| pq_integrators | partial | integrators.lean | RK4 to order 4, Dormand-Prince 5(4)'s order conditions, Yoshida's weights from c³ = 2; valid (10 Dec 2026) |
| pq_relative | partial | astro.lean | the RTN triad orthonormal, inertial → RTN → inertial the identity, HCW's closed form satisfies its equations; valid (10 Dec 2026) |
| pq_approach | partial | astro.lean | the segment minimum's optimality, the radial band contains the conic; valid (10 Dec 2026) |
| pq_roots | partial | astro.lean | the bisection step's invariant, golden section keeps the minimiser; valid (10 Dec 2026) |
| pq_rocket | partial | astro.lean | Tsiolkovsky from the mass-flow equation, the rocket equation's inverse; valid (10 Dec 2026) |
| pq_linalg | partial | astro.lean | the exact least-squares solution satisfies the normal equations (per result); valid (10 Dec 2026); the float QR is numerical |
| pq_pc | partial | astro.lean | the encounter-plane basis and the cylinder geometry (shared lemmas, valid 10 Dec 2026); the probability itself is a numerical integral |
| pq_sun | partial | astro.lean | the cylinder shadow's distance identity (valid 10 Dec 2026); the ephemerides are numerical (low-precision formulas) |
| pq_atmosphere | partial | astro.lean | drag opposes the relative velocity (valid 10 Dec 2026); the band model's discontinuities are listed by band_jumps/0, not claimed away |
| pq_metrics | numerical | | means, percentiles, histogram quantiles (the bucket's bracket is tested) |
| pq_worldsheet | certified | worldsheet.lean | central charges, critical dimensions 26 and 10, Harer-Zagier = ribbon counts |
| pq_mirror | certified | mirror.lean | the period recurrence for all n (a theorem); the instanton numbers n_1 .. n_5 |
| pq_modular | certified | modular.lean | E4² = E8, E4E6 = E10, Δ, τ(1..10), the E8 and D16+ theta series |
| pq_anomaly | certified | anomaly.lean | n = 496; I12 = Y4 X8 for SO(32) and E8 × E8 (the derivation of I12 from Â and the irreducibility for a generic group: not certified) |
| pq_liealg | partial | so32_traces.lean e8_traces.lean | the SO(32) trace identities (valid); E8's (e8_traces.lean) are written but exceed the kernel's recursion depth (each (α·x)⁶ has 1716 monomials), to be restructured by sign sums; the Weyl dimensions of the fundamental representations planned [finite computation] |
| pq_branes | partial | d7_mesons.lean | the D7 meson eigenfunctions solve the derived equation at M² = 4(n+1)(n+2); the Wilson loop's value is numerical (its closed form through Beta functions planned) |
| pq_lean | infrastructure | | the certifier itself (writes the Lean sources; part 1's factorisations, gcds and linear systems) |
| pq_symbolic | partial | ../certify_published.erl | factorisations, gcds (part 1, 15 of 15 published results); the engine's other operations are checked through their results |
| pq_sym_factor | partial | ../certify_published.erl | each factorisation certified by its product (part 1) |
| pq_sym_gcd | partial | ../certify_published.erl | each gcd certified with its cofactors (part 1) |
| pq_recon | partial | ../pq_lean_demo.erl | exact solutions of linear systems (norm_num); reconstructed reductions planned [part 5] |
| pq_mzv | numerical | | MZVs to arbitrary precision; the PSLQ relations are numerical evidence (an exact proof of ζ(4,2) = ζ(3)² − 4π⁶/2835 is a theorem beyond Mathlib today) |
| pq_mp | numerical | | arbitrary-precision arithmetic; interval enclosures planned [part 7] |
| pq_quad | numerical | | quadrature |
| pq_ode | numerical | | eigenvalues; where a closed-form eigenfunction exists it is certified with the module that uses it (d7_mesons.lean) |
| pq_jet | numerical | | Taylor integration of nonlinear ODEs |
| pq_rroots | planned | | real roots by Sturm sequences [Sturm's theorem is in Mathlib: the sign changes as a finite computation] |
| pq_series | planned | | exact series coefficients [polynomial identities, reflective] |
| pq_radfun | planned | | the radical normal form [M3: radicals as variables with s^q = p, ideal-membership certificates] |
| pq_geometry | planned | | curvature of metrics with radicals [M3]; checked against SymPy (test/oracle/gt_radical_geometry.py) |
| pq_forms | planned | | forms and Hodge duals [M3] |
| pq_sugra | planned | | the supergravity residuals of M2, M5, AdS × S, Dp, F1, NS5 [M3, one certificate per component] |
| pq_clifford | planned | | the blade product rule against explicit matrices [finite computation] |
| pq_spinors | planned | | X P = 0 for the Killing spinors [M3 on Clifford coefficients] |
| pq_tensor | planned | | canonical forms and invariant counts [finite computation] |
| pq_lie | planned | | Wigner 3j/6j/9j by Racah's formula [part 3, finite computation] |
| pq_dirac | planned | | d-dimensional traces [part 3, polynomial identities] |
| pq_diagrams | planned | | symmetry factors of graphs [part 6, automorphism counts] |
| pq_lagrangian | planned | | Feynman-rule algebra [part 6] |
| pq_perturb | planned | | Bender-Wu coefficients, exact rationals [finite computation] |
| pq_qo_exact | planned | | exact quantum-optics steady states [part 2, field_simp; ring] |
| pq_qcd | partial | | beta and gamma_m coefficients exact [planned: polynomial identities from pq_lie invariants]; the running is numerical |
| pq_oneloop | numerical | | one-loop integrals to arbitrary precision |
| pq_ibp | planned | | integral reduction [part 5: the final rational-function algebra] |
| pq_ibp_family | planned | | integral families, symmetries [part 5] |
| pq_ff | planned | | finite-field arithmetic [part 5, with the reductions] |
| pq_ff_task | infrastructure | | finite-field work units |
| pq_rexec | infrastructure | | reconstruction executors |
| pq_rstore | infrastructure | | reconstruction store |
| pq_simplify | planned | | verified rewriting [each rewrite an identity, reflective] |
| pq_sym_cse | planned | | common subexpressions [the program equals the expression, reflective] |
| pq_sym_slp | planned | | straight-line programs [as pq_sym_cse] |
| pq_sym_search | planned | | Horner orders [as pq_sym_cse] |
| pq_sym_diff | planned | | derivatives [Mathlib's derivative, polynomial identities] |
| pq_sym_eval | numerical | | evaluation |
| pq_sym_exact | planned | | exact rational arithmetic [finite computation] |
| pq_sym_norm | planned | | canonical forms [through the operations that use them] |
| pq_sym_poly | planned | | polynomial kernel [through the operations that use them] |
| pq_sym_ratfun | planned | | rational functions [field_simp] |
| pq_sym_parse | infrastructure | | parser |
| pq_sym_print | infrastructure | | printer |
| pq_form | infrastructure | | the interface to FORM (comparisons) |
| pq_gaussian | numerical | | Gaussian states |
| pq_fock | numerical | | Fock-space simulation |
| pq_fock_dm | numerical | | density matrices |
| pq_noise | numerical | | noise channels |
| pq_sampling | numerical | | boson sampling |
| pq_stats | numerical | | statistics |
| pq_cumulant | planned | | cumulant formulas [polynomial identities] |
| pq_dicke | planned | | exact Dicke-state results [finite computation] |
| pq_slh | planned | | SLH network algebra [matrix identities] |
| pq_lindblad | numerical | | master-equation integration (exact steady states: pq_qo_exact) |
| pq_qop | planned | | operator algebra [polynomial identities] |
| pq_gradient | numerical | | gradients |
| pq_gradient_adjoint | numerical | | adjoint gradients |
| pq_gradient_chain | numerical | | chain-rule gradients |
| pq_gradient_shift | numerical | | parameter-shift gradients |
| pq_circuit | infrastructure | | circuit description |
| pq_custom_instruction | infrastructure | | instruction registry |
| pq_api | infrastructure | | public API |
| pq_app | infrastructure | | application |
| pq_sup | infrastructure | | supervisor |
| pq_backend | infrastructure | | backend selection |
| pq_convert | infrastructure | | format conversion |
| pq_core | infrastructure | | configuration |
| pq_job | infrastructure | | jobs |
| pq_job_sup | infrastructure | | job supervisor |
| pq_json | infrastructure | | JSON |
| pq_nif | infrastructure | | native functions |
| pq_node_registry | infrastructure | | nodes |
| pq_parallel | infrastructure | | parallel maps |
| pq_service | infrastructure | | JSON service |
| pq_simulator | infrastructure | | simulator front |
| pq_spec_cache | infrastructure | | caches |
| pq_state | infrastructure | | states |
| pq_task | infrastructure | | tasks |
| pq_telemetry | infrastructure | | telemetry |
| pq_worker | infrastructure | | workers |
| pq_worker_sup | infrastructure | | worker supervisor |
