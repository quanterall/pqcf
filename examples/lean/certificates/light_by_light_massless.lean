/-!
# Massless light-by-light scattering: exact angular integrals (arXiv:hep-ph/0611188, appendix)

Three entries of the published table of integrals, over 0 < x < 1 (the printed limits are -1 and +1), and the moments of
the powers of the logarithm they rest on.
-/

namespace PqcfLblMassless

open Set MeasureTheory intervalIntegral

/-- x log^n x is continuous for n ≤ 4, as a fourth-root substitution of x log x -/
theorem cont_mul_log_pow (n : ℕ) (hn : n ≤ 4) :
    ContinuousOn (fun x : ℝ => x * Real.log x ^ n) (Icc 0 1) := by
  have h : ContinuousOn
      (fun x : ℝ => 4 ^ n * (x ^ (1 / 4 : ℝ)) ^ (4 - n) * (x ^ (1 / 4 : ℝ) * Real.log (x ^ (1 / 4 : ℝ))) ^ n) (Icc 0 1) := by
    have c : Continuous (fun x : ℝ => x ^ (1 / 4 : ℝ)) := Real.continuous_rpow_const (by norm_num)
    exact ((continuous_const.mul (c.pow _)).mul ((Real.continuous_mul_log.comp c).pow n)).continuousOn
  refine h.congr ?_
  intro x hx
  rcases eq_or_lt_of_le hx.1 with h0 | h0
  · subst h0
    have z : (0 : ℝ) ^ (1 / 4 : ℝ) = 0 := Real.zero_rpow (by norm_num)
    rcases Nat.eq_zero_or_pos n with rfl | hp
    · simp [z]
    · simp [z, Nat.pos_iff_ne_zero.mp hp]
  · have e : (x ^ (1 / 4 : ℝ)) ^ 4 = x := by
      rw [← Real.rpow_natCast, ← Real.rpow_mul h0.le]; norm_num
    have l : Real.log (x ^ (1 / 4 : ℝ)) = 1 / 4 * Real.log x := Real.log_rpow h0 _
    have p : (x ^ (1 / 4 : ℝ)) ^ (4 - n) * (x ^ (1 / 4 : ℝ)) ^ n = x := by
      rw [← pow_add, Nat.sub_add_cancel hn, e]
    simp only [l]
    calc x * Real.log x ^ n
        = ((x ^ (1 / 4 : ℝ)) ^ (4 - n) * (x ^ (1 / 4 : ℝ)) ^ n) * Real.log x ^ n := by rw [p]
      _ = 4 ^ n * (x ^ (1 / 4 : ℝ)) ^ (4 - n) * (x ^ (1 / 4 : ℝ) * (1 / 4 * Real.log x)) ^ n := by
          rw [mul_pow, mul_pow, div_pow, one_pow]
          field_simp

/-- an antiderivative of x^k log^4 x -/
noncomputable def A4 (k : ℕ) (x : ℝ) : ℝ :=
  let c : ℝ := k + 1
  x ^ k * (x * Real.log x ^ 4 / c - 4 * (x * Real.log x ^ 3) / c ^ 2 + 12 * (x * Real.log x ^ 2) / c ^ 3
    - 24 * (x * Real.log x ^ 1) / c ^ 4 + 24 * (x * Real.log x ^ 0) / c ^ 5)

/-- an antiderivative of -x^k log^3 x -/
noncomputable def A3 (k : ℕ) (x : ℝ) : ℝ :=
  let c : ℝ := k + 1;
  -(x ^ k * (x * Real.log x ^ 3 / c - 3 * (x * Real.log x ^ 2) / c ^ 2 + 6 * (x * Real.log x ^ 1) / c ^ 3
    - 6 * (x * Real.log x ^ 0) / c ^ 4))

theorem A4_cont (k : ℕ) : ContinuousOn (A4 k) (Icc 0 1) := by
  unfold A4
  have h (n : ℕ) (hn : n ≤ 4) := cont_mul_log_pow n hn
  exact (continuousOn_id.pow k).mul
    (((((h 4 le_rfl).div_const _).sub ((continuousOn_const.mul (h 3 (by norm_num))).div_const _)).add
      ((continuousOn_const.mul (h 2 (by norm_num))).div_const _)).sub
      ((continuousOn_const.mul (h 1 (by norm_num))).div_const _) |>.add
      ((continuousOn_const.mul (h 0 (by norm_num))).div_const _))

theorem A3_cont (k : ℕ) : ContinuousOn (A3 k) (Icc 0 1) := by
  unfold A3
  have h (n : ℕ) (hn : n ≤ 4) := cont_mul_log_pow n hn
  exact ((continuousOn_id.pow k).mul
    (((((h 3 (by norm_num)).div_const _).sub ((continuousOn_const.mul (h 2 (by norm_num))).div_const _)).add
      ((continuousOn_const.mul (h 1 (by norm_num))).div_const _)).sub
      ((continuousOn_const.mul (h 0 (by norm_num))).div_const _))).neg

/-- the derivative of x^(k+1) log^n x -/
theorem term_deriv (k n : ℕ) (x : ℝ) (hx : 0 < x) :
    HasDerivAt (fun y : ℝ => y ^ (k + 1) * Real.log y ^ n)
      (((k : ℝ) + 1) * x ^ k * Real.log x ^ n + x ^ k * (n * Real.log x ^ (n - 1))) x := by
  have a := (hasDerivAt_pow (k + 1) x).mul ((Real.hasDerivAt_log hx.ne').pow n)
  convert a using 1
  have : x ^ (k + 1) = x ^ k * x := pow_succ x k
  push_cast
  rw [this]
  field_simp
  simp

theorem A4_deriv (k : ℕ) (x : ℝ) (hx : 0 < x) : HasDerivAt (A4 k) (x ^ k * Real.log x ^ 4) x := by
  have c : (k : ℝ) + 1 ≠ 0 := by positivity
  have t (n : ℕ) := term_deriv k n x hx
  have s := ((((t 4).div_const ((k : ℝ) + 1)).sub (((t 3).const_mul 4).div_const (((k : ℝ) + 1) ^ 2))).add
    (((t 2).const_mul 12).div_const (((k : ℝ) + 1) ^ 3))).sub
    (((t 1).const_mul 24).div_const (((k : ℝ) + 1) ^ 4)) |>.add
    (((t 0).const_mul 24).div_const (((k : ℝ) + 1) ^ 5))
  convert s using 1
  · funext y; simp only [A4, pow_succ, Pi.add_apply, Pi.sub_apply]; ring
  · norm_num; field_simp; ring

theorem A3_deriv (k : ℕ) (x : ℝ) (hx : 0 < x) : HasDerivAt (A3 k) (-(x ^ k * Real.log x ^ 3)) x := by
  have c : (k : ℝ) + 1 ≠ 0 := by positivity
  have t (n : ℕ) := term_deriv k n x hx
  have s := ((((t 3).div_const ((k : ℝ) + 1)).sub (((t 2).const_mul 3).div_const (((k : ℝ) + 1) ^ 2))).add
    (((t 1).const_mul 6).div_const (((k : ℝ) + 1) ^ 3))).sub
    (((t 0).const_mul 6).div_const (((k : ℝ) + 1) ^ 4)) |>.neg
  convert s using 1
  · funext y; simp only [A3, pow_succ, Pi.add_apply, Pi.sub_apply, Pi.neg_apply]; ring
  · norm_num; field_simp; ring

theorem int4 (k : ℕ) : IntervalIntegrable (fun x : ℝ => x ^ k * Real.log x ^ 4) volume 0 1 := by
  apply intervalIntegrable_deriv_of_nonneg (g := A4 k)
  · simpa using A4_cont k
  · intro x hx; exact A4_deriv k x (by simpa using hx.1)
  · intro x hx
    have : 0 < x := by simpa using hx.1
    positivity

theorem int3 (k : ℕ) : IntervalIntegrable (fun x : ℝ => x ^ k * Real.log x ^ 3) volume 0 1 := by
  have h : IntervalIntegrable (fun x : ℝ => -(x ^ k * Real.log x ^ 3)) volume 0 1 := by
    apply intervalIntegrable_deriv_of_nonneg (g := A3 k)
    · simpa using A3_cont k
    · intro x hx; exact A3_deriv k x (by simpa using hx.1)
    · intro x hx
      have h0 : 0 < x := by simpa using hx.1
      have h1 : x < 1 := by simpa using hx.2
      have l : Real.log x ≤ 0 := Real.log_nonpos h0.le h1.le
      have : Real.log x ^ 3 ≤ 0 := Odd.pow_nonpos (by decide) l
      have : 0 ≤ x ^ k * -(Real.log x ^ 3) := mul_nonneg (by positivity) (by linarith)
      linarith
  have g := h.neg
  have e : (-fun x : ℝ => -(x ^ k * Real.log x ^ 3)) = fun x => x ^ k * Real.log x ^ 3 := by
    funext x; simp
  rwa [e] at g

/-- ∫₀¹ x^k log⁴x dx = 24/(k+1)⁵ -/
theorem moment4 (k : ℕ) : ∫ x in (0 : ℝ)..1, x ^ k * Real.log x ^ 4 = 24 / ((k : ℝ) + 1) ^ 5 := by
  rw [integral_eq_sub_of_hasDerivAt_of_le zero_le_one (A4_cont k) (fun x hx => A4_deriv k x hx.1) (int4 k)]
  simp [A4]

/-- ∫₀¹ x^k log³x dx = -6/(k+1)⁴ -/
theorem moment3 (k : ℕ) : ∫ x in (0 : ℝ)..1, x ^ k * Real.log x ^ 3 = -6 / ((k : ℝ) + 1) ^ 4 := by
  have h := integral_eq_sub_of_hasDerivAt_of_le zero_le_one (A3_cont k) (fun x hx => A3_deriv k x hx.1) (int3 k).neg
  rw [intervalIntegral.integral_neg] at h
  have e : A3 k 1 - A3 k 0 = 6 / ((k : ℝ) + 1) ^ 4 := by simp [A3]
  rw [e] at h
  rw [neg_div]; linarith

/-- the entry with ln⁴(1 - x) -/
theorem entry_log4 :
    ∫ x in (0 : ℝ)..1, Real.log (1 - x) ^ 4 * (1 - 2 * x + 4 * x ^ 2 - 4 * x ^ 3 + 2 * x ^ 4) = 184815041 / 8100000 := by
  have s := intervalIntegral.integral_comp_sub_left (a := 0) (b := 1)
    (fun y : ℝ => Real.log y ^ 4 * (1 - 2 * (1 - y) + 4 * (1 - y) ^ 2 - 4 * (1 - y) ^ 3 + 2 * (1 - y) ^ 4)) 1
  simp only [sub_sub_cancel, sub_self, sub_zero] at s
  rw [s]
  have e : (fun y : ℝ => Real.log y ^ 4 * (1 - 2 * (1 - y) + 4 * (1 - y) ^ 2 - 4 * (1 - y) ^ 3 + 2 * (1 - y) ^ 4))
      = fun y => 1 * (y ^ 0 * Real.log y ^ 4) + (-2) * (y ^ 1 * Real.log y ^ 4) + 4 * (y ^ 2 * Real.log y ^ 4)
        + (-4) * (y ^ 3 * Real.log y ^ 4) + 2 * (y ^ 4 * Real.log y ^ 4) := by
    funext y; ring
  have i (c : ℝ) (k : ℕ) := (int4 k).const_mul c
  rw [e, integral_add ((((i 1 0).add (i (-2) 1)).add (i 4 2)).add (i (-4) 3)) (i 2 4),
    integral_add (((i 1 0).add (i (-2) 1)).add (i 4 2)) (i (-4) 3), integral_add ((i 1 0).add (i (-2) 1)) (i 4 2),
    integral_add (i 1 0) (i (-2) 1)]
  simp only [intervalIntegral.integral_const_mul, moment4]
  norm_num

/-- the entry with ln³(1 - x) -/
theorem entry_log3 :
    ∫ x in (0 : ℝ)..1, Real.log (1 - x) ^ 3 * (-4 + 8 * x - 12 * x ^ 2 + 8 * x ^ 3) = 331 / 144 := by
  have s := intervalIntegral.integral_comp_sub_left (a := 0) (b := 1)
    (fun y : ℝ => Real.log y ^ 3 * (-4 + 8 * (1 - y) - 12 * (1 - y) ^ 2 + 8 * (1 - y) ^ 3)) 1
  simp only [sub_sub_cancel, sub_self, sub_zero] at s
  rw [s]
  have e : (fun y : ℝ => Real.log y ^ 3 * (-4 + 8 * (1 - y) - 12 * (1 - y) ^ 2 + 8 * (1 - y) ^ 3))
      = fun y => 0 * (y ^ 0 * Real.log y ^ 3) + (-8) * (y ^ 1 * Real.log y ^ 3) + 12 * (y ^ 2 * Real.log y ^ 3)
        + (-8) * (y ^ 3 * Real.log y ^ 3) := by
    funext y; ring
  have i (c : ℝ) (k : ℕ) := (int3 k).const_mul c
  rw [e, integral_add (((i 0 0).add (i (-8) 1)).add (i 12 2)) (i (-8) 3),
    integral_add ((i 0 0).add (i (-8) 1)) (i 12 2), integral_add (i 0 0) (i (-8) 1)]
  simp only [intervalIntegral.integral_const_mul, moment3]
  norm_num

/-- the entry without logarithms -/
theorem entry_log0 :
    ∫ x in (0 : ℝ)..1, (Real.pi ^ 2 * (3 - 2 * x + 2 * x ^ 2) + 8
      + Real.pi ^ 4 * (1 / 4 - x + 2 * x ^ 2 - 2 * x ^ 3 + x ^ 4)) = 7 * Real.pi ^ 4 / 60 + 8 * Real.pi ^ 2 / 3 + 8 := by
  have d (x : ℝ) : HasDerivAt (fun y : ℝ => Real.pi ^ 2 * (3 * y - y ^ 2 + 2 * y ^ 3 / 3) + 8 * y
      + Real.pi ^ 4 * (y / 4 - y ^ 2 / 2 + 2 * y ^ 3 / 3 - y ^ 4 / 2 + y ^ 5 / 5))
      (Real.pi ^ 2 * (3 - 2 * x + 2 * x ^ 2) + 8 + Real.pi ^ 4 * (1 / 4 - x + 2 * x ^ 2 - 2 * x ^ 3 + x ^ 4)) x := by
    have p (n : ℕ) := hasDerivAt_pow n x
    have q := hasDerivAt_id x
    have s := ((((q.const_mul 3).sub (p 2)).add (((p 3).const_mul 2).div_const 3)).const_mul (Real.pi ^ 2)).add
      (q.const_mul 8) |>.add ((((((q.div_const 4).sub ((p 2).div_const 2)).add (((p 3).const_mul 2).div_const 3)).sub
      ((p 4).div_const 2)).add ((p 5).div_const 5)).const_mul (Real.pi ^ 4))
    convert s using 1
    · funext y; simp only [Pi.add_apply, Pi.sub_apply, id]
    · push_cast; ring
  rw [integral_eq_sub_of_hasDerivAt (fun x _ => d x) (Continuous.intervalIntegrable (by fun_prop) _ _)]
  norm_num; ring

end PqcfLblMassless
