/-!
# Astrodynamics: the exact claims of phases M2-M4 of satellite-swarm-eagents' math inventory
(PQCF pq_relative, pq_approach, pq_roots, pq_rocket, pq_pc, pq_sun, pq_atmosphere, pq_linalg)
-/

namespace PqcfAstro

/-! ## Vectors in ℝ³ -/

def dot (a b : ℝ × ℝ × ℝ) : ℝ := a.1 * b.1 + a.2.1 * b.2.1 + a.2.2 * b.2.2
def cross (a b : ℝ × ℝ × ℝ) : ℝ × ℝ × ℝ :=
  (a.2.1 * b.2.2 - a.2.2 * b.2.1, a.2.2 * b.1 - a.1 * b.2.2, a.1 * b.2.1 - a.2.1 * b.1)
def comb (x y z : ℝ) (u v w : ℝ × ℝ × ℝ) : ℝ × ℝ × ℝ :=
  (x * u.1 + y * v.1 + z * w.1, x * u.2.1 + y * v.2.1 + z * w.2.1, x * u.2.2 + y * v.2.2 + z * w.2.2)

/-- the RTN triad (R, N × R, N) is orthonormal when R and N are unit vectors and perpendicular (pq_relative:frame/2) -/
theorem rtn_orthonormal (r n : ℝ × ℝ × ℝ) (hr : dot r r = 1) (hn : dot n n = 1) (hrn : dot r n = 0) :
    let t := cross n r
    dot t t = 1 ∧ dot t r = 0 ∧ dot t n = 0 := by
  intro t
  refine ⟨?_, ?_, ?_⟩
  · -- Lagrange: |n × r|² = |n|²|r|² − (n·r)²
    have : dot t t = dot n n * dot r r - dot n r ^ 2 := by simp only [t, dot, cross]; ring
    rw [this, hn, hr, show dot n r = dot r n by simp only [dot]; ring, hrn]; ring
  · simp only [t, dot, cross]; ring
  · simp only [t, dot, cross]; ring

/-- inertial → RTN → inertial: the components of x R + y T + z N in the orthonormal triad are x, y, z
(pq_relative:to_rtn/2 ∘ from_rtn/3 for the position; the velocity's w terms cancel the same way) -/
theorem rtn_roundtrip (u v w : ℝ × ℝ × ℝ) (x y z : ℝ)
    (hu : dot u u = 1) (hv : dot v v = 1) (hw : dot w w = 1) (huv : dot u v = 0) (huw : dot u w = 0) (hvw : dot v w = 0) :
    dot (comb x y z u v w) u = x ∧ dot (comb x y z u v w) v = y ∧ dot (comb x y z u v w) w = z := by
  have e1 : dot (comb x y z u v w) u = x * dot u u + y * dot u v + z * dot u w := by simp only [dot, comb]; ring
  have e2 : dot (comb x y z u v w) v = x * dot u v + y * dot v v + z * dot v w := by simp only [dot, comb]; ring
  have e3 : dot (comb x y z u v w) w = x * dot u w + y * dot v w + z * dot w w := by simp only [dot, comb]; ring
  refine ⟨?_, ?_, ?_⟩
  · rw [e1, hu, huv, huw]; ring
  · rw [e2, huv, hv, hvw]; ring
  · rw [e3, huw, hvw, hw]; ring

/-- the cylinder shadow's distance: |R − d S|² = |R|² − d² with d = R·S, S a unit vector (pq_sun:in_shadow_cylinder/3) -/
theorem cylinder_distance (r s : ℝ × ℝ × ℝ) (hs : dot s s = 1) :
    let d := dot r s
    dot (r.1 - d * s.1, r.2.1 - d * s.2.1, r.2.2 - d * s.2.2) (r.1 - d * s.1, r.2.1 - d * s.2.1, r.2.2 - d * s.2.2)
      = dot r r - d ^ 2 := by
  intro d
  have : dot (r.1 - d * s.1, r.2.1 - d * s.2.1, r.2.2 - d * s.2.2) (r.1 - d * s.1, r.2.1 - d * s.2.1, r.2.2 - d * s.2.2)
      = dot r r - 2 * d * dot r s + d ^ 2 * dot s s := by simp only [dot]; ring
  rw [this, hs]; simp only [d]; ring

/-- drag opposes the velocity relative to the air: a = −½ ρ B |v| v gives a·v = −½ ρ B |v|³ ≤ 0 (pq_atmosphere) -/
theorem drag_opposes (v : ℝ × ℝ × ℝ) (rho b : ℝ) (hrho : 0 ≤ rho) (hb : 0 ≤ b) :
    let k := -(1/2) * rho * b * Real.sqrt (dot v v)
    dot (k * v.1, k * v.2.1, k * v.2.2) v ≤ 0 := by
  intro k
  have hv : 0 ≤ dot v v := by simp only [dot]; nlinarith [mul_self_nonneg v.1, mul_self_nonneg v.2.1, mul_self_nonneg v.2.2]
  have : dot (k * v.1, k * v.2.1, k * v.2.2) v = k * dot v v := by simp only [dot]; ring
  rw [this]
  have : k ≤ 0 := by simp only [k]; have := Real.sqrt_nonneg (dot v v); nlinarith [mul_nonneg hrho hb]
  exact mul_nonpos_of_nonpos_of_nonneg this hv

/-- pq_zonal's prepared J2 path: the closed form −(3/2) μ J₂ Re² / r⁵ ((1 − 5 s²/r²) x + 2 s K), s = K·x, equals the
degree-2 term of the general formula −μ J₂ Re² r⁻⁴ (−3 P₂(u) x/r + P₂'(u) (K − u x/r)), u = s/r, P₂ = (3u² − 1)/2,
P₂' = 3u, componentwise (x one component of the position, k the same component of the axis) -/
theorem zonal_j2_closed_form (mu j2 re r s x k : ℝ) (hr : r ≠ 0) :
    (-(mu * j2 * re ^ 2) / r ^ 4) *
        (-3 * ((3 * (s / r) ^ 2 - 1) / 2) * (x / r) + 3 * (s / r) * (k - (s / r) * (x / r)))
      = (-(3 / 2) * mu * j2 * re ^ 2 / r ^ 5) * ((1 - 5 * s ^ 2 / r ^ 2) * x + 2 * s * k) := by
  field_simp
  ring

/-- pq_pc:required_miss/3 is exact for the approximation K exp(−d²/(2σ₁²)), K = R²/(2σ₁σ₂) (the density at the miss
along the major axis, where it decays slowest, times the disc's area): every miss d with d² ≥ 2σ₁² ln(K/Thr) gives at
most Thr -/
theorem required_miss_approx (r s1 s2 thr d : ℝ) (hs1 : 0 < s1) (hs2 : 0 < s2) (ht : 0 < thr)
    (hk : thr < r ^ 2 / (2 * s1 * s2)) (hd : 2 * s1 ^ 2 * Real.log (r ^ 2 / (2 * s1 * s2) / thr) ≤ d ^ 2) :
    r ^ 2 / (2 * s1 * s2) * Real.exp (-(d ^ 2) / (2 * s1 ^ 2)) ≤ thr := by
  set K := r ^ 2 / (2 * s1 * s2) with hK
  have hK0 : 0 < K := lt_trans ht hk
  have hs : 0 < 2 * s1 ^ 2 := by positivity
  have h1 : Real.log (K / thr) ≤ d ^ 2 / (2 * s1 ^ 2) := by
    rw [le_div_iff₀ hs]; linarith
  have h2 : Real.exp (-(d ^ 2) / (2 * s1 ^ 2)) ≤ thr / K := by
    have he : thr / K = Real.exp (-Real.log (K / thr)) := by
      rw [Real.exp_neg, Real.exp_log (div_pos hK0 ht)]; field_simp
    rw [he]
    apply Real.exp_le_exp.mpr
    rw [neg_div]
    linarith
  calc K * Real.exp (-(d ^ 2) / (2 * s1 ^ 2)) ≤ K * (thr / K) := mul_le_mul_of_nonneg_left h2 hK0.le
    _ = thr := by field_simp

/-! ## The closest approach of two linear motions (pq_approach:segments_min/4) -/

/-- f(t) = a t² + 2 b t + c (a = W·W ≥ 0, b = D0·W, c = D0·D0) is least on [0, 1] at clamp(−b/a, 0, 1) -/
theorem segment_min (a b c t : ℝ) (ha : 0 < a) (ht0 : 0 ≤ t) (ht1 : t ≤ 1) :
    let s := max 0 (min 1 (-b / a))
    a * s ^ 2 + 2 * b * s + c ≤ a * t ^ 2 + 2 * b * t + c := by
  intro s
  have key : ∀ u : ℝ, a * t ^ 2 + 2 * b * t - (a * u ^ 2 + 2 * b * u) = (t - u) * (a * (t + u) + 2 * b) := by intro u; ring
  rcases le_or_gt (-b / a) 0 with h0 | h0
  · -- s = 0: b ≥ 0
    have hs : s = 0 := by simp only [s]; rw [min_eq_right (by linarith)]; exact max_eq_left h0
    have hb : 0 ≤ b := by rw [div_le_iff₀ ha] at h0; linarith
    rw [hs]; nlinarith [key 0]
  · rcases le_or_gt (-b / a) 1 with h1 | h1
    · -- s = −b/a: f(t) − f(s) = a (t − s)²
      have hs : s = -b / a := by simp only [s]; rw [min_eq_right h1, max_eq_right h0.le]
      rw [hs]
      have : a * t ^ 2 + 2 * b * t + c - (a * (-b / a) ^ 2 + 2 * b * (-b / a) + c) = a * (t + b / a) ^ 2 := by
        field_simp; ring
      nlinarith [sq_nonneg (t + b / a)]
    · -- s = 1: b < −a
      have hs : s = 1 := by simp only [s]; rw [min_eq_left h1.le, max_eq_right (by norm_num)]
      have hb : b < -a := by rw [lt_div_iff₀ ha] at h1; linarith
      have hn : (0 : ℝ) ≤ -(a * (t + 1) + 2 * b) := by nlinarith [mul_le_mul_of_nonneg_left ht1 ha.le]
      rw [hs]; nlinarith [key 1, mul_nonneg (sub_nonneg.2 ht1) hn]

/-! ## The radial band contains the orbit (pq_approach:radial_band/3) -/

theorem radial_band (a e c : ℝ) (ha : 0 < a) (he0 : 0 ≤ e) (he1 : e < 1) (hc0 : -1 ≤ c) (hc1 : c ≤ 1) :
    a * (1 - e) ≤ a * (1 - e ^ 2) / (1 + e * c) ∧ a * (1 - e ^ 2) / (1 + e * c) ≤ a * (1 + e) := by
  have hd : 0 < 1 + e * c := by nlinarith
  -- a (1 − e²) − a (1 − e)(1 + e c) = a (1 − e) e (1 − c) and a (1 + e)(1 + e c) − a (1 − e²) = a (1 + e) e (1 + c)
  constructor
  · rw [le_div_iff₀ hd]
    nlinarith [mul_nonneg (mul_nonneg ha.le (sub_nonneg.2 he1.le)) (mul_nonneg he0 (sub_nonneg.2 hc1))]
  · rw [div_le_iff₀ hd]
    nlinarith [mul_nonneg (mul_nonneg ha.le (by linarith : (0 : ℝ) ≤ 1 + e)) (mul_nonneg he0 (by linarith : (0 : ℝ) ≤ 1 + c))]

/-! ## Search -/

/-- golden section keeps the minimiser: for f strictly decreasing before m and increasing after, f x1 < f x2 with
x1 < x2 puts m before x2 (the bracket [lo, x2] is kept); f x1 ≥ f x2 puts it after x1 -/
theorem golden_keeps (f : ℝ → ℝ) (m x1 x2 : ℝ) (hx : x1 < x2)
    (hdec : ∀ x y, x < y → y ≤ m → f y < f x) (hinc : ∀ x y, m ≤ x → x < y → f x < f y) :
    (f x1 < f x2 → m < x2) ∧ (f x2 ≤ f x1 → x1 < m) := by
  constructor
  · intro h; by_contra hm; push_neg at hm; exact absurd (hdec x1 x2 hx hm) (by linarith)
  · intro h; by_contra hm; push_neg at hm; exact absurd (hinc x1 x2 hm hx) (by linarith)

/-- one bisection step keeps F(hi) ≥ target and halves the bracket (pq_roots:bisect/5) -/
theorem bisect_step (F : ℝ → ℝ) (target lo hi : ℝ) (h : target ≤ F hi) :
    let mid := (lo + hi) / 2
    let next := if target ≤ F mid then (lo, mid) else (mid, hi)
    target ≤ F next.2 ∧ next.2 - next.1 = (hi - lo) / 2 := by
  intro mid next
  by_cases hm : target ≤ F mid
  · simp only [next, if_pos hm]; exact ⟨hm, by simp only [mid]; ring⟩
  · simp only [next, if_neg hm]; exact ⟨h, by simp only [mid]; ring⟩

/-! ## Burns (pq_rocket) -/

/-- Tsiolkovsky from the mass flow: v(t) = c ln(m0 / (m0 − q t)) has v'(t) = (q c) / (m0 − q t) = T / m(t) -/
theorem tsiolkovsky (c q m0 t : ℝ) (hm : 0 < m0 - q * t) (hm0 : 0 < m0) :
    HasDerivAt (fun s => c * Real.log (m0 / (m0 - q * s))) (q * c / (m0 - q * t)) t := by
  have h1 : HasDerivAt (fun s => m0 - q * s) (-q) t := by
    simpa using (hasDerivAt_id t).const_mul q |>.const_sub m0
  have h2 : HasDerivAt (fun s => m0 / (m0 - q * s)) ((0 * (m0 - q * t) - m0 * -q) / (m0 - q * t) ^ 2) t :=
    (hasDerivAt_const t m0).div h1 hm.ne'
  have h3 := (h2.log (div_pos hm0 hm).ne').const_mul c
  convert h3 using 1
  field_simp
  try ring

/-- the propellant for dv and the dv of a propellant are inverse: m0 (1 − exp(−dv/c)) and c ln(m0/(m0 − p)) -/
theorem rocket_inverse (m0 c dv : ℝ) (hc : 0 < c) (hm : 0 < m0) :
    c * Real.log (m0 / (m0 - m0 * (1 - Real.exp (-dv / c)))) = dv := by
  have : m0 - m0 * (1 - Real.exp (-dv / c)) = m0 * Real.exp (-dv / c) := by ring
  rw [this, div_mul_eq_div_div, div_self hm.ne', one_div, ← Real.exp_neg, Real.log_exp]
  field_simp

/-! ## HCW (pq_relative:hcw/3) satisfies its equations, with s = sin nt, c = cos nt (s' = n c, c' = −n s) -/

/-- the in-plane and cross-track equations x'' − 2n y' − 3n² x = 0, y'' + 2n x' = 0, z'' + n² z = 0 for the closed
form; the derivatives of the closed form are written with s' = n c, c' = −n s and checked to be its velocity and
acceleration -/
theorem hcw_equations (n x0 y0 z0 xd0 yd0 zd0 s c t : ℝ) (hn : n ≠ 0) :
    let X := (4 - 3 * c) * x0 + s / n * xd0 + 2 / n * (1 - c) * yd0
    let Xd := 3 * n * s * x0 + c * xd0 + 2 * s * yd0
    let Xdd := 3 * n ^ 2 * c * x0 - n * s * xd0 + 2 * n * c * yd0
    let Yd := 6 * n * (c - 1) * x0 - 2 * s * xd0 + (4 * c - 3) * yd0
    let Ydd := -6 * n ^ 2 * s * x0 - 2 * n * c * xd0 - 4 * n * s * yd0
    let Z := c * z0 + s / n * zd0
    let Zdd := -n ^ 2 * c * z0 - n * s * zd0
    -- d/dt of X with s' = n c, c' = −n s is Xd, and so on:
    (3 * n * s * x0 + (n * c) / n * xd0 + 2 / n * (n * s) * yd0 = Xd) ∧
    (Xdd - 2 * n * Yd - 3 * n ^ 2 * X = 0) ∧ (Ydd + 2 * n * Xd = 0) ∧ (Zdd + n ^ 2 * Z = 0) := by
  intro X Xd Xdd Yd Ydd Z Zdd
  refine ⟨?_, ?_, ?_, ?_⟩
  · simp only [Xd]; field_simp; try ring
  · simp only [Xdd, Yd, X]; field_simp; try ring
  · simp only [Ydd, Xd]; ring
  · simp only [Zdd, Z]; field_simp; try ring

/-! ## Estimation: the exact least-squares solution satisfies the normal equations (pq_linalg:lsq_exact/1, the
problem of pq_astro_m3_tests) -/

def A : List (List ℚ) := [[1, 2, 3], [2, -1, 1], [0, 3, -2], [1, 1, 1], [3, 0, 1]]
def b : List ℚ := [4, 0, 7, 2, -1]
def col (j : ℕ) : List ℚ := A.map (fun r => r.getD j 0)
def dotq (u v : List ℚ) : ℚ := (List.zipWith (· * ·) u v).sum
def mulv (x : List ℚ) : List ℚ := A.map (fun r => dotq r x)

/-- the solution pq_linalg:lsq_exact/1 computes for this problem, [359/2369, 4872/2369, −350/2369]: A'(A x − b) = 0 -/
theorem normal_equations :
    let x : List ℚ := [359 / 2369, 4872 / 2369, -350 / 2369]
    (List.range 3).map (fun j => dotq (col j) (List.zipWith (· - ·) (mulv x) b)) = [0, 0, 0] := by
  decide +kernel

end PqcfAstro
