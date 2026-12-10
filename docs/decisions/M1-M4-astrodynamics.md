# M1-M4: the astrodynamics of satellite-swarm-eagents' math inventory

Requested 10 December 2026 (REQUEST-2026-12-10-PQCF-math-inventory.md): every piece of math the satellite project and
its engine implement themselves, 166 functions in 13 areas, to be implemented once in PQCF with float and
arbitrary-precision paths and Lean certificates. Areas 3 and 4 were done in G1-G3.

## Modules

| phase | module | their functions (area) | what PQCF adds |
| --- | --- | --- | --- |
| M1 | `pq_vec3` | swarm_orbit vectors, swarm_geopotential matrices (1) | pq_mp versions; an accurate angle (atan2) |
| M1 | `pq_kepler` | swarm_orbit two-body (2) | μ as an argument; a pq_mp propagation; elements → state (`from_keplerian/2`) |
| M1 | `pq_zonal` | swarm_perturb zonal, J2, u_rate (3b) | any degree, exact at the poles (no 1 − u² division), pq_mp |
| M1 | `pq_timescales` | swarm_runs epoch (4b) | UTC, TAI, TT, UT1 with the IERS leap-second table; J2000 in TT (their epoch is 64 s off) |
| M1 | `pq_integrators` | swarm_perturb splitting, swarm_physics RK4 (6) | generic KDK and Yoshida with user drift and kick; RK4 in floats and pq_mp; adaptive Dormand-Prince 5(4); exact tableaux |
| M2 | `pq_relative` | swarm_relative, swarm_formation targets (8) | Schweighart-Sedwick J2 equations; the 6×6 matrix exponential; drift rate |
| M2 | `pq_approach` | swarm_conjunction, swarm_screen (11) | generic in the distance function; the radial band for unbound orbits too |
| M2 | `pq_roots` | swarm_avoid search, golden sections (8, 11, 12) | Brent's method |
| M2 | `pq_rocket` | swarm_avoid, sat_rules, sat_entity (12) | the exact burn duration; vis-viva exactly and to first order; Gauss's variational equations |
| M3 | `pq_linalg` | swarm_navfilter (9) | exact rational least squares (for certificates); Levenberg-Marquardt; covariance propagation; their normal streams |
| M3 | `pq_pc` | swarm_pc (10) | the Gaussian integral over the disc by quadrature (their formula is its small-body limit) |
| M3 | `pq_sun` | swarm_power (7) | the Sun and Moon from the Astronomical Almanac's formulas (theirs: a circle in the equator); the conical shadow with penumbra; solar flux |
| M3 | `pq_metrics` | ese_metrics, rms (13) | the bucket's bounds; Welford |
| M4 | `pq_atmosphere` | swarm_perturb drag, density (5) | the full table from sea level; drag in the rotating atmosphere; the band edges' jumps |

## Checks

- Their own formulas reproduce where they are kept: the circular orbit, the density bands, the drag kick, the Pc
  approximation, the RK4 and Yoshida steps, the helix targets.
- **Two-body propagation:** Curtis's Example 3.7; an ellipse and a hyperbola against pq_jet's 30-digit Taylor
  integration (1e-10 float, 1e-14 pq_mp); round trips of the elements.
- **Zonal terms:** J2's closed form; degrees 2..8 about a tilted axis against the numerical gradient of the potential.
- **Time:** TAI − UTC values; round trips through the leap second at the end of 2016; J2000 = 2000-01-01T11:58:55.816 UTC.
- **Integrators:** the measured orders (RK4: 16; Yoshida: 16 on halving the step); Dormand-Prince over ten periods of
  an oscillator to 1e-9.
- **Relative motion:**
  - HCW against two-body relative motion and against its own matrix exponential;
  - Schweighart-Sedwick without J2 is HCW;
  - the drift per orbit is −3π x_c.
- **Approach:** the closed-form segment minimum against brute force; closest approach of two orbits against a fine scan;
  the radial band against an orbit's radii.
- **Burns:** the burn duration against an RK4 integration of the mass flow; Gauss's da/dt against 2a² v·F / μ.
- **Least squares:**
  - the float QR against the exact solution, and singular systems detected;
  - Gauss-Newton and Levenberg-Marquardt on an exponential fit.
- **Collision probability:** the exact value 1 − exp(−R²/2σ²) for an isotropic covariance at zero miss (to 1e-12); the
  approximation's agreement for a small body; the required miss's threshold.
- **Sun:** the direction at the 2026 March equinox and June solstice (to 0.05°); the distance within [0.983, 1.017] au;
  the shadow fraction 1, 0 and continuous across the penumbra.

## Lean

In `examples/lean/certificates/`, all checked valid with lean-check on 10 December 2026:
- `vec3.lean`, `kepler.lean` and `integrators.lean`;
- `zonal.lean` (generated): the acceleration is the gradient of the potential for **every degree n** and any axis K.
  - The identity is linear in H_n = rⁿ P_n(u), and holds term by term for each (K·x)^k (r²)^j with k + 2j = n: the
    x_i terms cancel because 2j + k − n = 0.
  - Lean proves the term once and sums it by induction, with the formal partial derivative.
  - The instances n = 2..8 carry pq_zonal's Legendre coefficients.
  - The first version expanded each degree into monomials; at degrees 7 and 8 that exceeded the kernel's recursion
    depth.
- `astro.lean`: the RTN frame, the segment minimum, the radial band, golden section and bisection, Tsiolkovsky, HCW,
  drag's sign, the cylinder distance, and the normal equations of an exact least-squares solution.

The manifest lists them, and what is numerical.

## Speed (10 December 2026)

satellite-swarm-eagents' runs with the geopotential were about nine times slower than with J2: six field calls per
30 s step for every satellite, at 6.9 µs a call. Their image has no Rust, so the fast path is pure Erlang:

- **`pq_geopotential_unrolled`**, generated by `tools/gen_geopotential_unrolled.erl`: one straight-line function per
  degree.
  - Every recursion constant is a float literal, and the coefficients are unpacked by the function head's patterns.
    The compiler therefore emits float instructions throughout: in the degree-8 function, no generic arithmetic and
    13 stores of a float.
  - Each order's columns are computed just before the terms that use them.
  - The result: 1.34 µs a call at degree 8 (7.0 before; the benchmark loop's 0.06 µs subtracted), with the same
    results to 3e-16.
  - The remaining cost is about 1,300 float operations. A NIF would take the arithmetic to about 0.2 µs, but needs
    Rust in their image.
- **Degrees up to 10 only.** Degree 12 needs more than 2 GB to compile, and degree 16 more than 4 GB.
- **`pq_zonal:prepare/4`.** For J2 alone it uses the closed form about any axis, with float guards: 0.06 µs a call.
  Lean certifies that the closed form equals the general degree-2 term (`astro.lean`, `zonal_j2_closed_form`).

## M2 reference points

`pq_m2_reference_tests` covers satellite-swarm-eagents' M2 values: frame, RTN, curvilinear, HCW, PCO, centres,
targets, closest approach, the radial band, distances, the segment minimum, the search, and the burn figures. All
agree to 1e-15 except two:
- **The time of closest approach:** the distance is flat at its minimum, so the time is fixed only to about 1 µs; the
  miss agrees to 4e-11.
- **The radial band of an unbound orbit:** their perigee, 7,850,404 m, lies beyond the current radius of 6,978,137 m,
  for a state at perigee (v ⟂ r). PQCF gives h²/(μ(1 + e)), which is the current radius here.

Their formation bookkeeping stays in their code: errors, interpolation, re-referencing, separations and the Safety
Validator's rules. PQCF supplies the pieces.

## M3 reference points

`pq_m3_reference_tests` covers satellite-swarm-eagents' M3 values:
- `lsq`, `upper_solve`, `rtr_inv`, `householder`, `mat_mul`, the RTN covariances, the plane approximation of Pc, the
  required miss, the cylinder shadow, their seeded normal draws, RMS and eSE's buckets: all bit for bit.
- Gauss–Newton with their forward differences and per-parameter stopping: bit for bit.
- Their CW fit, rebuilt from `hcw` and `lsq`: to 1e-14.
- Their two-body fit with covariance: the state to 1e-9, the covariance to 3e-6 of its scale. The difference is the
  truncation error of forward differences with 1 m steps.

The exact Pc integral and their approximation agree for a 10 m body. At 150 m the approximation is high when the
encounter is centred (1.0 against 0.675), and low in the skewed case (0.105 against 0.166). Their circular Sun and
their power and thermal model stay theirs until they switch to `pq_sun`.

## The exact probability and required miss (11 December 2026)

**The bug.** satellite-swarm-eagents asked for the exact required miss. Checking `pc_plane` in their ranges first
showed that its 2-D Gauss–Legendre quadrature over the disc fails when the covariance is narrow against the
hard-body radius: σ_radial = 0.2 m against R = 100 m puts about 2 m between nodes. It gave 1.5e-15 for a true 5.8e-3.

**The new integral.** `pc_plane` integrates analytically across the minor axis of the covariance's eigenframe:
Φ((s − w)/σ₂) − Φ((−s − w)/σ₂), with s = √(R² − x²), computed with erfc and no cancellation. That leaves a 1-D
integral along the major axis.
- **Substitution:** x = R sin φ removes the square root's singularity at the edge.
- **Rule:** adaptive Gauss–Kronrod (7, 15) on pieces half a σ₁/R wide, over u ± 10σ₁.
- **Tolerance:** relative 1e-12, with an absolute floor of 1e-35. Integrands of probabilities around 1e-100 live in
  erfc's denormal range, where a relative test never settles.

**`required_miss_exact`.**
- **Why bisection is valid:** Pc decreases along every ray. The Gaussian convolved with the disc is log-concave
  (Prékopa) and symmetric.
- **Per direction:** doubling, then Brent's method on log Pc, then a step to the safe side.
- **Directions:** the major axis is the worst direction in every one of 135 cases: σ 1–5,000 m, axis ratios 0.2,
  0.6 and 0.95, radii 1–100 m, thresholds 1e-8 to 1e-2. The default therefore takes the major axis, checks 8 more
  directions, and searches only when one fails.

## Not done

- NRLMSISE-00 and JB2008 (a later phase, if needed).
- Gim-Alfriend's state transition matrix.
- The cross-track forcing term of Schweighart-Sedwick.
- A high-precision Sun and Moon (JPL ephemerides).
