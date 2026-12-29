/-!
# Light-by-light scattering: the form factors of arXiv:hep-ph/0611188 and the low-energy series of PQCF pq_lbl_low

s, t, u are the invariants, p is pi, i the imaginary unit, a = log(-t/s), b = log(-u/s). The form factors are linear in i, so the
identities hold for every i. The definitions follow the printed formulas term by term.
-/

namespace PqcfLbl

noncomputable def F1 (s t u p i a b : ℂ) : ℂ :=
  ((4)/(3))*(((3*i*p)/(s^2))+((i*p)/(s*t))+((i*p)/(s*u))+((p^2*u*t)/(2*s^4))-((3*p^2)/(4*s^2))+((1)/(s^2)))+((4)/(3))*(-((u*
  t)/(s^4))+((3)/(2*s^2)))*a*b+((4)/(3))*(-((3*i*p)/(2*s^2))-((4*i*p)/(s*u))-((i*p)/(u^2))-((t)/(s^3))+((1)/(s^2))+((1)/(s*
  u)))*a-((2)/(3))*(-((u*t)/(s^4))+((3)/(s^2))+((4)/(s*u))+((1)/(u^2)))*a^2+((4)/(3))*(-((3*i*p)/(2*s^2))-((4*i*p)/(s*t))-
  ((i*p)/(t^2))-((u)/(s^3))+((1)/(s^2))+((1)/(s*t)))*b-((2)/(3))*(-((u*t)/(s^4))+((3)/(s^2))+((4)/(s*t))+((1)/(t^2)))*b^2

noncomputable def F2 (s t u p i a b : ℂ) : ℂ :=
  ((4)/(3))*(((i*p)/(s*t))+((i*p)/(s*u))-((i*p*u)/(t^3))-((2*i*p)/(t^2))-((p^2)/(2*s^2))-((2*p^2)/(s*t))-((3*p^2)/(4*t^2))+
  ((1)/(t^2)))+((4)/(3))*(((1)/(s^2))+((4)/(s*t))+((3)/(2*t^2)))*a*b+((4)/(3))*(((4*i*p)/(s*t))+((4*i*p)/(s*u))-((3*i*p)/(2*
  t^2))-((i*p)/(u^2))+((1)/(s*u))-((3)/(t^2)))*a-((2)/(3))*(((1)/(s^2))-((4)/(s*u))+((3)/(t^2))+((1)/(u^2)))*a^2+((4)/(3))*
  (((i*p*s*u)/(t^4))-((3*i*p)/(2*t^2))+((1)/(s*t))-((u)/(t^3))+((1)/(t^2)))*b-((2)/(3))*(((1)/(s^2))+((4)/(s*t))+
  ((u^2)/(t^4))+((u)/(t^3))+((3)/(t^2)))*b^2

noncomputable def F3 (s t u p i a b : ℂ) : ℂ :=
  ((4)/(3))*(((i*p)/(s*t))+((i*p)/(s*u))-((i*p*t)/(u^3))-((2*i*p)/(u^2))-((p^2)/(2*s^2))-((2*p^2)/(s*u))-((3*p^2)/(4*u^2))+
  ((1)/(u^2)))+((4)/(3))*(((1)/(s^2))+((4)/(s*u))+((3)/(2*u^2)))*a*b+((4)/(3))*(((4*i*p)/(s*t))+((4*i*p)/(s*u))-((3*i*p)/(2*
  u^2))-((i*p)/(t^2))+((1)/(s*t))-((3)/(u^2)))*b-((2)/(3))*(((1)/(s^2))-((4)/(s*t))+((3)/(u^2))+((1)/(t^2)))*b^2+((4)/(3))*(-
  ((i*p*t)/(u^3))-((i*p*t^2)/(u^4))-((3*i*p)/(2*u^2))+((1)/(s*u))-((t)/(u^3))+((1)/(u^2)))*a-((2)/(3))*(((1)/(s^2))+((4)/(s*
  u))+((t^2)/(u^4))+((t)/(u^3))+((3)/(u^2)))*a^2

noncomputable def F5 (s t u p i a b : ℂ) : ℂ :=
  -((4)/(3))*(((3*i*p)/(s^2))+((2*i*p)/(s*t))+((2*i*p)/(s*u))+((p^2*t^2)/(2*s^4))+((p^2*t)/(2*s^3))-((1)/(s^2)))+((4)/(3))*
  (((t^2)/(s^4))+((t)/(s^3)))*a*b+((4)/(3))*(((3*i*p)/(2*s^2))+((7*i*p)/(2*s*u))+((2*i*p)/(u^2))-((t)/(s^3))-((2)/(s^2))-
  ((2)/(s*u)))*a-((2)/(3))*(((t^2)/(s^4))+((t)/(s^3))-((3)/(2*s^2))-((7)/(2*s*u))-((2)/(u^2)))*a^2+((4)/(3))*(((3*i*p)/(2*
  s^2))+((7*i*p)/(2*s*t))+((2*i*p)/(t^2))+((t)/(s^3))-((1)/(s^2))-((2)/(s*t)))*b-((2)/(3))*(((t^2)/(s^4))+((t)/(s^3))-
  ((3)/(2*s^2))-((7)/(2*s*t))-((2)/(t^2)))*b^2

noncomputable def F7 (s t u p i a b : ℂ) : ℂ :=
  -((4)/(3))*(((i*p)/(s*t))+((i*p)/(s*u))+((2*i*p)/(u^2))+((p^2*t)/(s^3))+((3*p^2)/(4*s^2))-((1)/(s*u)))+((4)/(3))*(((2*
  t)/(s^3))+((3)/(2*s^2)))*a*b-((4)/(3))*(((2*i*p*t)/(u^3))+((3*i*p)/(2*u^2))+((2)/(s^2))+((1)/(s*u))+((2)/(u^2)))*a-
  ((4)/(3))*(((t)/(s^3))+((3)/(4*s^2))+((t)/(u^3))+((3)/(4*u^2)))*a^2+((4)/(3))*(((i*p)/(t^2))+((2)/(s^2))-((1)/(s*t)))*b-
  ((4)/(3))*(((t)/(s^3))+((3)/(4*s^2))-((1)/(2*t^2)))*b^2

noncomputable def F9 (s t u p i a b : ℂ) : ℂ :=
  -((4)/(3))*(((2*i*p)/(s*t))+((2*i*p)/(s*u))+((i*p)/(u^2))-((p^2*t)/(s^3))+((3*p^2)/(4*s^2))+((3*p^2)/(4*s*u))+((1)/(s*u)))+
  ((4)/(3))*(-((2*t)/(s^3))+((3)/(2*s^2))+((3)/(2*s*u)))*a*b+((4)/(3))*(-((i*p*t)/(u^3))+((2)/(s^2))+((1)/(s*u))-
  ((1)/(u^2)))*a-((4)/(3))*(-((t)/(s^3))+((3)/(4*s^2))+((3)/(4*s*u))+((t)/(2*u^3)))*a^2-((4)/(3))*(((3*i*p)/(2*s*t))+((3*i*
  p)/(2*s*u))-((2*i*p)/(t^2))+((2)/(s^2))+((2)/(s*t))+((3)/(s*u)))*b-((4)/(3))*(-((t)/(s^3))+((3)/(4*s^2))+((3)/(4*s*t))+
  ((3)/(2*s*u))-((1)/(t^2)))*b^2

noncomputable def F10 (s t u p i a b : ℂ) : ℂ :=
  4*(((i*p)/(s^2))+((i*p)/(s*t))+((i*p)/(s*u))-((p^2*t^2)/(2*s^4))-((p^2*t)/(2*s^3))-((p^2)/(4*s^2))-((2)/(s^2)))+4*
  (((t^2)/(s^4))+((t)/(s^3))+((1)/(2*s^2)))*a*b-4*(((i*p)/(2*s^2))+((i*p)/(s*u))+((i*p)/(u^2))+((t)/(s^3))-((1)/(s*u)))*a-2*
  (((t^2)/(s^4))+((t)/(s^3))+((1)/(s^2))+((1)/(s*u))+((1)/(u^2)))*a^2-4*(((i*p)/(2*s^2))+((i*p)/(s*t))+((i*p)/(t^2))+
  ((u)/(s^3))-((1)/(s*t)))*b-2*(((t^2)/(s^4))+((t)/(s^3))+((1)/(s^2))+((1)/(s*t))+((1)/(t^2)))*b^2

/-- ++++ of massless fermions is one -/
theorem pppp (s t u p i a b : ℂ) (hs : s ≠ 0) (ht : t ≠ 0) (hu : u ≠ 0) (h : s = -t - u) :
    1 / 4 * (s ^ 2 * (F1 s t u p i a b) + t ^ 2 * (F2 s t u p i a b) + u ^ 2 * (F3 s t u p i a b) + 2 * s ^ 2 * (F5 s t u p i a b) + 2 * s * u * (F7 s t u p i a b) - 2 * s * u * (F9 s t u p i a b)
      + s ^ 2 * (F10 s t u p i a b)) =
      1 := by
  have h2 : -t - u ≠ 0 := h ▸ hs
  subst h
  simp only [F1, F2, F3, F5, F7, F9, F10]
  field_simp
  ring

/-- +++- is one -/
theorem pppm (s t u p i a b : ℂ) (hs : s ≠ 0) (ht : t ≠ 0) (hu : u ≠ 0) (h : s = -t - u) :
    1 / 4 * (-s ^ 2 * (F5 s t u p i a b) - s * u * (F7 s t u p i a b) + s * u * (F9 s t u p i a b) - s ^ 2 * (F10 s t u p i a b)) =
      1 := by
  have h2 : -t - u ≠ 0 := h ▸ hs
  subst h
  simp only [F1, F2, F3, F5, F7, F9, F10]
  field_simp
  ring

/-- +-+- -/
theorem pmpm (s t u p i a b : ℂ) (hs : s ≠ 0) (ht : t ≠ 0) (hu : u ≠ 0) (h : s = -t - u) :
    1 / 4 * (u ^ 2 * (F3 s t u p i a b) - 2 * s * u * (F9 s t u p i a b) + s ^ 2 * (F10 s t u p i a b)) =
      -1 - i * p * ((t - s) / u) - ((1 + i * p) * ((t - s) / u) + 2 * i * p * (t / u) ^ 2) * a
        - (1 / 2 - s * t / u ^ 2) * a ^ 2 := by
  have h2 : -t - u ≠ 0 := h ▸ hs
  subst h
  simp only [F1, F2, F3, F5, F7, F9, F10]
  field_simp
  ring

/-- +--+ -/
theorem pmmp (s t u p i a b : ℂ) (hs : s ≠ 0) (ht : t ≠ 0) (hu : u ≠ 0) (h : s = -t - u) :
    1 / 4 * (t ^ 2 * (F2 s t u p i a b) + 2 * s * u * (F7 s t u p i a b) + s ^ 2 * (F10 s t u p i a b)) =
      -1 - i * p * ((u - s) / t) - ((1 + i * p) * ((u - s) / t) + 2 * i * p * (u / t) ^ 2) * b
        - (1 / 2 - s * u / t ^ 2) * b ^ 2 := by
  have h2 : -t - u ≠ 0 := h ▸ hs
  subst h
  simp only [F1, F2, F3, F5, F7, F9, F10]
  field_simp
  ring

/-- ++-- -/
theorem ppmm (s t u p i a b : ℂ) (hs : s ≠ 0) (ht : t ≠ 0) (hu : u ≠ 0) (h : s = -t - u) :
    1 / 4 * s ^ 2 * ((F1 s t u p i a b) + 2 * (F5 s t u p i a b) + (F10 s t u p i a b)) =
      -1 + (t - u) / s * (b - a) - (1 / 2 - u * t / s ^ 2) * ((b - a) ^ 2 + p ^ 2) := by
  have h2 : -t - u ≠ 0 := h ▸ hs
  subst h
  simp only [F1, F2, F3, F5, F7, F9, F10]
  field_simp
  ring

/-- the last integral of the table with an integrand without logarithms: the limits are 0 and 1 -/
theorem table_limits : ∫ x in (0 : ℝ)..1, (Real.pi ^ 2 * (3 - 2 * x + 2 * x ^ 2) + 8 + Real.pi ^ 4 * (1 / 4 - x + 2 * x ^ 2 - 2 * x ^ 3 + x ^ 4)) = 7 * Real.pi ^ 4 / 60 + 8 * Real.pi ^ 2 / 3 + 8 := by
  have h : ∀ x : ℝ, HasDerivAt (fun x : ℝ => Real.pi ^ 2 * (3 * x - x ^ 2 + 2 / 3 * x ^ 3) + 8 * x + Real.pi ^ 4 * (1 / 4 * x - x ^ 2 / 2 + 2 / 3 * x ^ 3 - x ^ 4 / 2 + x ^ 5 / 5))
      (Real.pi ^ 2 * (3 - 2 * x + 2 * x ^ 2) + 8 + Real.pi ^ 4 * (1 / 4 - x + 2 * x ^ 2 - 2 * x ^ 3 + x ^ 4)) x := by
    intro x
    have h1 := hasDerivAt_id' x
    have h2 := hasDerivAt_pow 2 x
    have h3 := hasDerivAt_pow 3 x
    have h4 := hasDerivAt_pow 4 x
    have h5 := hasDerivAt_pow 5 x
    have k := ((((h1.const_mul 3).sub h2).add (h3.const_mul (2 / 3))).const_mul (Real.pi ^ 2)).add (h1.const_mul 8) |>.add
      (((((h1.const_mul (1 / 4)).sub (h2.div_const 2)).add (h3.const_mul (2 / 3))).sub (h4.div_const 2)).add (h5.div_const 5) |>.const_mul (Real.pi ^ 4))
    exact k.congr_deriv (by first | (push_cast; ring) | (norm_num; ring) | (norm_num; ring_nf))
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt (fun x _ => h x) (Continuous.intervalIntegrable (by fun_prop) _ _)]
  first | ring | (norm_num; ring)

/-- at low energy the squared amplitudes 11/45 s^2, 11/45 t^2, 11/45 u^2 and (s^2 + t^2 + u^2)/15 of a fermion add up to the known 139 -/
theorem euler_heisenberg (s t u : ℝ) (h : s + t + u = 0) :
    (11 / 45 * s ^ 2) ^ 2 + (11 / 45 * t ^ 2) ^ 2 + (11 / 45 * u ^ 2) ^ 2 + ((s ^ 2 + t ^ 2 + u ^ 2) / 15) ^ 2 = 139 / 4050 * (s ^ 2 + t ^ 2 + u ^ 2) ^ 2 := by
  have hu : u = -s - t := by linarith
  subst hu
  ring

end PqcfLbl
