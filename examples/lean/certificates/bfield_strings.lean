/-!
# Strings with a 2-form field and D-strings in backgrounds with Killing vectors

The algebra behind hep-th/0103154 and hep-th/0503026 (P. Bozhilov): `w = 2 lambda^0 T`, `l = lambda^1`, `l2 = lambda^2`.
-/
namespace BfieldStrings

/-- hep-th/0503026, (2.29): gamma^00 = -1, gamma^01 = l, gamma^11 = w^2 - l^2 have the determinant -w^2. -/
theorem lambda_determinant (w l : ℝ) : (-1) * (w ^ 2 - l ^ 2) - l ^ 2 = -w ^ 2 := by ring

/-- hep-th/0503026, equation of motion by lambda^m: in (2.13), the right side is -w L (h_mn L0 + h_an v) with h antisymmetric in its last two indices.
    With h_na = -h_an in its place, as printed, the result is another one unless L h_an v = 0. -/
theorem field_strength_sign (w L h v x : ℝ) (hw : w ≠ 0) :
    w * L * (h * v + x) = w * L * (-h * v + x) ↔ L * (h * v) = 0 := by
  constructor
  · intro e
    have : w * (2 * (L * (h * v))) = 0 := by linear_combination e
    rcases mul_eq_zero.mp this with h1 | h1
    · exact absurd h1 hw
    · linarith
  · intro e
    linear_combination 2 * w * e

/-- hep-th/0503026, (2.12), (2.14) and (2.15), two isometric coordinates: with the momenta p, the second constraint is L1.p = 0;
    the field b drops out because it is antisymmetric. c = gamma^00 v + gamma^0n L_n contracted with the metric. -/
theorem compatibility (k T b l0 l1 c0 c1 p0 p1 : ℝ) (hk : k ≠ 0)
    (h0 : p0 = -(k * c0 - T * (l1 * b))) (h1 : p1 = -(k * c1 - T * (l0 * -b))) :
    l0 * c0 + l1 * c1 = 0 ↔ l0 * p0 + l1 * p1 = 0 := by
  subst h0; subst h1
  constructor
  · intro e; linear_combination -k * e
  · intro e
    have : k * (l0 * c0 + l1 * c1) = 0 := by linear_combination -e
    exact (mul_eq_zero.mp this).resolve_left hk

/-- hep-th/0503026, (2.27) and (2.28) with two further coordinates: the first integrals solve the constraint (2.22). A = A_r - d_r f, v = the velocity of Y^r. -/
theorem first_integrals (gr g1 g2 U D1 D2 A v Er E1 E2 : ℝ) (hr : gr ≠ 0) (h1 : g1 ≠ 0) (h2 : g2 ≠ 0)
    (er : Er = gr * ((1 - 2) * U - (D1 / g1 + D2 / g2) - 2 * 2 * A * v)) (e1 : E1 = D1 + g1 * (U + 2 * A * v)) (e2 : E2 = D2 + g2 * (U + 2 * A * v)) :
    Er / gr + E1 / g1 + E2 / g2 = U := by
  subst er; subst e1; subst e2; field_simp; ring

/-- hep-th/0503026, (2.38) and (2.40), one isometric coordinate: its velocity at a fixed momentum turns g_MN v^M v^N into h v^2 + q^2/g. -/
theorem reduced_constraint (g m h v u q : ℝ) (hg : g ≠ 0) (hu : u = -(m * v + q) / g) :
    g * u ^ 2 + 2 * m * u * v + h * v ^ 2 = (h - m ^ 2 / g) * v ^ 2 + q ^ 2 / g := by
  subst hu; field_simp; ring

/-- hep-th/0103154, the induced metric: yy = g_MN y'^M y'^N = 0 and (8), cy + w cc = 0, give G_00 = (l^2 - w^2) G_11 and G_01 = l G_11. -/
theorem induced_metric (l w yy cy cc : ℝ) (h1 : yy = 0) (h2 : cy + w * cc = 0) :
    yy + 2 * (l + w) * cy + (l + w) ^ 2 * cc = (l ^ 2 - w ^ 2) * cc ∧ cy + (l + w) * cc = l * cc := by
  constructor
  · linear_combination h1 + 2 * (l + w) * h2
  · linear_combination h2

/-- hep-th/0103154, (30): the matrix gamma + omega of the D-string has the determinant -w^2, for every l2. -/
theorem dstring_determinant (w l l2 : ℝ) :
    (-1) * (-((l + l2) * (l - l2)) + w ^ 2) - (l - l2) * (l + l2) = -w ^ 2 := by ring

/-- hep-th/0103154, the D-string in AdS5: g_00 V_D as a polynomial in r. x = 1/R. -/
theorem ads5_potential (A c0 c2 b0 b2 c r x : ℝ) (hc : c ≠ 0) (hr : r ≠ 0) :
    -(1 + r ^ 2 * x ^ 2) * (A ^ 2 * (-(1 + r ^ 2 * x ^ 2) * c0 ^ 2 + r ^ 2 * c ^ 2 * c2 ^ 2) + b2 ^ 2 / (r ^ 2 * c ^ 2)) + b0 ^ 2 =
      (b0 ^ 2 - (b2 / c * x) ^ 2 + (A * c0) ^ 2) - (b2 / c) ^ 2 * (1 / r ^ 2) + A ^ 2 * (2 * (c0 * x) ^ 2 - (c * c2) ^ 2) * r ^ 2
        + (A * x) ^ 2 * ((c0 * x) ^ 2 - (c * c2) ^ 2) * r ^ 4 := by
  field_simp; ring

/-- hep-th/0103154, the black string metric for alpha = gamma = 0: g_00 g_99 - g_09^2 = -1/g_11. q = r_0^2/r^2. -/
theorem black_string (q x : ℝ) :
    (-1 + q * Real.cosh x ^ 2) * (1 + q * Real.sinh x ^ 2) - (q * (Real.cosh x * Real.sinh x)) ^ 2 = -(1 - q) := by
  linear_combination q * Real.cosh_sq x

/-- hep-th/0103154, the field of a fundamental string: with D = 1 + k/r^6, the flux r^7 D^2 dB/dr is constant for B = -1/D. -/
theorem string_flux (k r : ℝ) (hr : r ≠ 0) (hD : 1 + k / r ^ 6 ≠ 0) :
    HasDerivAt (fun x : ℝ => -(1 + k / x ^ 6)⁻¹) (-(6 * k) / (r ^ 7 * (1 + k / r ^ 6) ^ 2)) r := by
  have h6 : HasDerivAt (fun x : ℝ => x ^ 6) (6 * r ^ 5) r := by simpa using hasDerivAt_pow 6 r
  have hq : HasDerivAt (fun x : ℝ => 1 + k / x ^ 6) (-(k * (6 * r ^ 5)) / (r ^ 6) ^ 2) r := by
    have := ((hasDerivAt_const r k).div h6 (pow_ne_zero 6 hr)).const_add 1
    simpa using this
  have hi := (hq.inv hD).neg
  convert hi using 1
  field_simp

/-- hep-th/0103154, T = 0 at early times: tau = 3/(5 S) t^(5/3) gives t = (5 S tau/3)^(3/5); the factor 5/3 is under the power. -/
theorem early_time (S t tau : ℝ) (hS : 0 < S) (ht : 0 < t) (h : tau = 3 / (5 * S) * t ^ (5 / 3 : ℝ)) :
    (5 / 3 * S * tau) ^ (3 / 5 : ℝ) = t := by
  have e : 5 / 3 * S * tau = t ^ (5 / 3 : ℝ) := by subst h; field_simp
  rw [e, ← Real.rpow_mul ht.le]; norm_num

end BfieldStrings
