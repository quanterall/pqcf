# G1-G3: the Earth's gravity field and orientation

Requested by satellite-swarm-eagents (FVLLMP), 9 December 2026: the math of its satellites' force model, implemented once
in PQCF, reusable, with a fast float path for the engine, an arbitrary-precision path for references, and Lean 4
certificates for the exact parts.

## Modules

| module | what | phase |
| --- | --- | --- |
| `pq_geopotential` | fully normalised Legendre functions P̄nm and derivatives (stable recurrences); exact normalisation factors; potential and Cartesian gradient by Cunningham's V/W recursions (Montenbruck and Gill, *Satellite Orbits*, 3.2.5: no singularity at the poles); a prepared fast path; a `pq_mp` path; the harmonic polynomials h_nm, g_nm (V_nm = R^(n+1) h_nm / r^(2n+1)) | G1 |
| `pq_frames` | R1, R2, R3, products, transposes; ERA, GMST (IAU 2006); precession IAU 1976 (Lieske et al. 1977) | G1 |
| `pq_icgem` | the ICGEM `.gfc` reader, icgem1.0 and 2.0, with the time-variable terms (gfct, trnd, acos, asin) | G1 |
| `pq_geopotential:jet_system/3`, `jacobi/3`, `jacobi_mp/4`; `pq_jet` lets | the motion in the Earth-fixed frame turning at ω (Coriolis and centrifugal terms polynomial) as a Taylor system whose V/W recursion is a straight-line program; the Jacobi integral | G2 |
| `pq_frames:prec06/1` | precession IAU 2006 (P03, Capitaine et al. 2003; IERS 2010, 5.40) | G2 |
| `pq_frames` | nutation IAU 2000A_R06 from the IERS 2010 tables (`priv/iers`, 1320 + 38 terms in longitude, 1037 + 19 in obliquity; a truncated series for speed), the equation of the equinoxes with its complementary terms, GST, frame bias, polar motion, the GCRS → ITRS matrix (equinox-based), and the reader of the IERS Earth orientation data (finals format) | G3 |

## Checks

- **The field:**
  - J2 alone equals its closed form to 1e-16;
  - degree and order 8 (random coefficients) equal the central-difference gradient of the potential, including over a pole;
  - the prepared path is identical to the map path, and the `pq_mp` path agrees to 1e-13 (N = 8 and 70);
  - the h_nm and g_nm are harmonic (their Laplacian is the zero polynomial).
- **Legendre functions:**
  - against closed forms;
  - their derivatives against central differences.
- **The frames, against the IAU SOFA library's published test values:**
  - ERA (to 2e-15);
  - GMST06 (4e-15);
  - GST with IAU 2000A_R06 nutation (1e-12);
  - Δψ and Δε of IAU 2000A_R06 (the IERS tables against SOFA's own series: 3e-13 and 1e-13 rad, under 0.1 microarcsecond).

  Every rotation and the GCRS → ITRS matrix are orthogonal with determinant 1, and IAU 1976 and 2006 precession agree
  to tens of milliarcseconds.
- **The EOP reader:** an excerpt of the IERS file, with interpolation (and leap seconds handled in UT1 − UTC).
- **The ICGEM reader:** both format versions, the time-variable terms at a given epoch, truncation, and errors.
- **The Taylor system (G2):**
  - the Jacobi integral is conserved to 1e-20 over 120 s at degree 8 (25-digit jets);
  - the jet trajectory equals a float RK4 with the fast field to nanometres.

## Speed (float path, prepared model, one core)

| degree and order | one acceleration |
| --- | --- |
| 8 | 6.3 µs |
| 20 | 34 µs |
| 70 | 0.49 ms |

The engine's load (100,000 satellites, 6 calls each per 30 s step, degree 8) is about 0.13 of a core.

## Lean 4 certificates

- `geopotential.lean` (318 theorems), from `examples/lean/generators/geo.erl`:
  1. Rodrigues's Legendre polynomials, differentiated m times, are the recurrence's, n, m ≤ 8;
  2. h_nm and g_nm are Re and Im of (x + iy)^m times r^(n−m) q_nm(z/r), n, m ≤ 8;
  3. for every term and component, r² ∂_i h − (2n+1) h x_i equals the Cunningham combination, for the C and S parts,
     n, m ≤ 8, with Lean's own formal partial derivative;
  4. the normalised recurrence's square-root coefficients, squared, are the ratios of the normalisation factors,
     n ≤ 70.
- `frames.lean`, from `examples/lean/generators/frames.erl`:
  - R1, R2, R3 are orthogonal with determinant 1 whenever c² + s² = 1;
  - the precession matrix's third row is (sin θ cos ζ, −sin θ sin ζ, cos θ);
  - the GMST and ERA constants equal those printed in the IERS file.

The nutation series is data (the IERS tables, stored unchanged); the SOFA comparison is its check.

Both are valid with lean-check (10 December 2026): `geopotential.lean` in 173 s and `frames.lean` in 4 s. The first
run of `frames.lean` left goals open in the rotations' proof script; the claims are unchanged.

## Not done

- The CIO-based transformation (X, Y, s), which the request does not need.
- The remaining requested two-body and relative-motion math (a separate request).
- A Rust path for degree 70 at engine scale: degree 8 is far below the budget in Erlang.
