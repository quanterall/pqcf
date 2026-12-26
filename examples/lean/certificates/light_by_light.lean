/-!
# Light-by-light scattering at a photon collider (PQCF pq_compton, pq_lbl)

The back-scattered photon spectrum has norm 1 and physical polarisations; the amplitudes are symmetric and free of the
loop integrals' divergence; the box's cancellation-free differences and the laboratory cut in rapidities are exact; the
low-energy (Euler-Heisenberg) amplitudes give the coefficient 139. The loop integrals and the cross sections themselves
are numerical (double precision), checked in test/pq_lbl_tests.erl.
-/

namespace PqcfLbl

/-! ## The spectrum: a = x0 = 4 E ω0 / m², r = x / (a (1 - x)) -/

noncomputable def r (a x : ℝ) : ℝ := x * (1 - x)⁻¹ / a
noncomputable def f0 (a x : ℝ) : ℝ := (1 - x)⁻¹ + 1 - x - 4 * r a x * (1 - r a x)
noncomputable def f1 (a x : ℝ) : ℝ := a * r a x * (1 - 2 * r a x) * (2 - x)
noncomputable def f3 (a x : ℝ) : ℝ := (1 - 2 * r a x) * ((1 - x)⁻¹ + 1 - x)
noncomputable def D0 (a : ℝ) : ℝ :=
  (1 - 4 / a - 8 / a ^ 2) * Real.log (1 + a) + 1 / 2 + 8 / a - 1 / (2 * (1 + a) ^ 2)
noncomputable def D1 (a : ℝ) : ℝ :=
  (1 + 2 / a) * Real.log (1 + a) - 5 / 2 + 1 / (1 + a) - 1 / (2 * (1 + a) ^ 2)

/-- an antiderivative of f0 + p f1 -/
noncomputable def G (a p x : ℝ) : ℝ :=
  -Real.log (1 - x) + x - x ^ 2 / 2 + 4 / a * (x + Real.log (1 - x))
    + 4 / a ^ 2 * ((1 - x)⁻¹ + 2 * Real.log (1 - x) + x)
    + p * (-Real.log (1 - x) - x + x ^ 2 / 2 - 2 / a * ((1 - x)⁻¹ + Real.log (1 - x) - x ^ 2 / 2))

theorem G_deriv (a p x : ℝ) (ha : 0 < a) (hx : x < 1) :
    HasDerivAt (G a p) (f0 a x + p * f1 a x) x := by
  have h : (1 : ℝ) - x ≠ 0 := by linarith
  have ha' : a ≠ 0 := ha.ne'
  have h1 : HasDerivAt (fun y : ℝ => 1 - y) (-1) x := by simpa using (hasDerivAt_id x).const_sub 1
  have hl : HasDerivAt (fun y : ℝ => Real.log (1 - y)) (-1 / (1 - x)) x := h1.log h
  have hi : HasDerivAt (fun y : ℝ => (1 - y)⁻¹) (-(-1) / (1 - x) ^ 2) x := h1.inv h
  have hid : HasDerivAt (fun y : ℝ => y) 1 x := hasDerivAt_id x
  have hs : HasDerivAt (fun y : ℝ => y ^ 2 / 2) x x := by
    have := (hid.pow 2).div_const 2
    convert this using 1
    simp
  have t1 := ((hl.neg.add hid).sub hs).add ((hid.add hl).const_mul (4 / a))
  have t2 := t1.add (((hi.add (hl.const_mul 2)).add hid).const_mul (4 / a ^ 2))
  have t3 := t2.add ((((hl.neg.sub hid).add hs).sub (((hi.add hl).sub hs).const_mul (2 / a))).const_mul p)
  have e : f0 a x + p * f1 a x = -(-1 / (1 - x)) + 1 - x + 4 / a * (1 + -1 / (1 - x))
      + 4 / a ^ 2 * (-(-1) / (1 - x) ^ 2 + 2 * (-1 / (1 - x)) + 1)
      + p * (-(-1 / (1 - x)) - 1 + x - 2 / a * (-(-1) / (1 - x) ^ 2 + -1 / (1 - x) - x)) := by
    unfold f0 f1 r
    field_simp
    ring
  rw [e]
  exact t3

/-- dN/dx = (f0 + Pe Pγ f1) / (D0 + Pe Pγ D1) integrates to 1 over 0 ≤ x ≤ x0/(1 + x0): the integral of the numerator
is the denominator, for every x0 > 0 and p = Pe Pγ -/
theorem spectrum_norm (a p : ℝ) (ha : 0 < a) :
    ∫ x in (0 : ℝ)..(a / (1 + a)), (f0 a x + p * f1 a x) = D0 a + p * D1 a := by
  have h1a : (0 : ℝ) < 1 + a := by linarith
  have hb : a / (1 + a) < 1 := by rw [div_lt_one h1a]; linarith
  have hb0 : 0 ≤ a / (1 + a) := by positivity
  have hlt : ∀ x ∈ Set.uIcc (0 : ℝ) (a / (1 + a)), x < 1 := by
    intro x hx
    rw [Set.uIcc_of_le hb0] at hx
    exact lt_of_le_of_lt hx.2 hb
  have hinv : ContinuousOn (fun x : ℝ => (1 - x)⁻¹) (Set.uIcc (0 : ℝ) (a / (1 + a))) :=
    (continuousOn_const.sub continuousOn_id).inv₀ (fun x hx => by have := hlt x hx; exact (sub_pos.mpr this).ne')
  have hr : ContinuousOn (fun x : ℝ => r a x) (Set.uIcc (0 : ℝ) (a / (1 + a))) :=
    (continuousOn_id.mul hinv).div_const a
  have hc : ContinuousOn (fun x : ℝ => f0 a x + p * f1 a x) (Set.uIcc (0 : ℝ) (a / (1 + a))) := by
    have c0 : ContinuousOn (fun x : ℝ => f0 a x) (Set.uIcc (0 : ℝ) (a / (1 + a))) :=
      ((hinv.add continuousOn_const).sub continuousOn_id).sub
        ((continuousOn_const.mul hr).mul (continuousOn_const.sub hr))
    have c1 : ContinuousOn (fun x : ℝ => f1 a x) (Set.uIcc (0 : ℝ) (a / (1 + a))) :=
      ((continuousOn_const.mul hr).mul (continuousOn_const.sub (continuousOn_const.mul hr))).mul
        (continuousOn_const.sub continuousOn_id)
    exact c0.add (continuousOn_const.mul c1)
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt (fun x hx => G_deriv a p x ha (hlt x hx)) hc.intervalIntegrable]
  have e : 1 - a / (1 + a) = (1 + a)⁻¹ := by field_simp; ring
  unfold G D0 D1
  rw [e, Real.log_inv]
  simp only [sub_zero, Real.log_one, inv_one, inv_inv]
  field_simp
  ring

/-- r runs from 0 to 1 over the spectrum -/
theorem r_range (a x : ℝ) (ha : 0 < a) (h0 : 0 ≤ x) (hx : x ≤ a / (1 + a)) : 0 ≤ r a x ∧ r a x ≤ 1 := by
  have h1a : (0 : ℝ) < 1 + a := by linarith
  have hx' : x * (1 + a) ≤ a := (le_div_iff₀ h1a).mp hx
  have h1 : 0 < 1 - x := by nlinarith
  have e : r a x = x / (a * (1 - x)) := by unfold r; field_simp
  rw [e]
  refine ⟨by positivity, ?_⟩
  rw [div_le_one (by positivity)]
  nlinarith

/-- the unpolarised spectrum is positive -/
theorem f0_pos (a x : ℝ) (hx : x < 1) : 0 < f0 a x := by
  have h : 0 < 1 - x := by linarith
  have e : f0 a x = x ^ 2 * (1 - x)⁻¹ + 1 + (1 - 2 * r a x) ^ 2 := by
    have : (1 - x)⁻¹ + 1 - x - 2 = x ^ 2 * (1 - x)⁻¹ := by field_simp; ring
    unfold f0
    linear_combination this
  rw [e]
  positivity

/-- with unpolarised electrons the photons' Stokes parameters are physical: |ξ2| ≤ 1 for a circular laser and
0 ≤ ξ3 ≤ 1 for a linear one -/
theorem stokes_physical (a x : ℝ) (ha : 0 < a) (h0 : 0 ≤ x) (hx : x ≤ a / (1 + a)) :
    |f3 a x| ≤ f0 a x ∧ 0 ≤ 2 * r a x ^ 2 ∧ 2 * r a x ^ 2 ≤ f0 a x := by
  obtain ⟨r0, r1⟩ := r_range a x ha h0 hx
  have hx1 : x < 1 := lt_of_le_of_lt hx (by rw [div_lt_one (by linarith)]; linarith)
  have h : 0 < 1 - x := by linarith
  have hS : 2 ≤ (1 - x)⁻¹ + 1 - x := by
    have : (1 - x)⁻¹ + 1 - x - 2 = x ^ 2 * (1 - x)⁻¹ := by field_simp; ring
    have : 0 ≤ x ^ 2 * (1 - x)⁻¹ := by positivity
    linarith
  unfold f3 f0
  refine ⟨abs_le.mpr ⟨?_, ?_⟩, by positivity, ?_⟩
  · nlinarith [mul_nonneg (sub_nonneg.mpr r1) (sub_nonneg.mpr hS), mul_nonneg (sub_nonneg.mpr r1) (sub_nonneg.mpr r1)]
  · nlinarith [mul_nonneg r0 (sub_nonneg.mpr hS), mul_nonneg r0 r0]
  · nlinarith [sq_nonneg (1 - r a x)]

/-- the hardest photons have the opposite helicity to the laser's: r = 1 and f3 = -f0 at x = x0/(1 + x0) -/
theorem endpoint_helicity (a : ℝ) (ha : 0 < a) :
    r a (a / (1 + a)) = 1 ∧ f3 a (a / (1 + a)) = -f0 a (a / (1 + a)) := by
  have h1a : (1 : ℝ) + a ≠ 0 := by linarith
  have e : 1 - a / (1 + a) = (1 + a)⁻¹ := by field_simp; ring
  have hr : r a (a / (1 + a)) = 1 := by unfold r; rw [e, inv_inv]; field_simp
  refine ⟨hr, ?_⟩
  unfold f3 f0
  rw [hr]; ring

/-! ## The amplitudes, with the loop integrals as arbitrary symmetric numbers -/

/-- F++++ of the W loop over α², m the squared mass -/
noncomputable def wPPPP (m s t u Bt Bu Ct Cu Dst Dsu Dtu : ℂ) : ℂ :=
  12 - 12 * (1 + 2 * u / s) * Bu - 12 * (1 + 2 * t / s) * Bt + 24 * m * t * u / s * Dtu
    + 16 * (1 - 3 * m / (2 * s) - 3 * t * u / (4 * s ^ 2)) * (2 * t * Ct + 2 * u * Cu - t * u * Dtu)
    + 8 * (s - m) * (s - 3 * m) * (Dst + Dsu + Dtu)

/-- F++++ of a unit-charge fermion loop over α² -/
noncomputable def fPPPP (m s t u Bt Bu Ct Cu Dst Dsu Dtu : ℂ) : ℂ :=
  -8 + 8 * (1 + 2 * u / s) * Bu + 8 * (1 + 2 * t / s) * Bt
    - 8 * ((t ^ 2 + u ^ 2) / s ^ 2 - 4 * m / s) * (t * Ct + u * Cu) + 8 * m * (s - 2 * m) * (Dst + Dsu)
    - 4 * (4 * m ^ 2 - (2 * s * m + t * u) * ((t ^ 2 + u ^ 2) / s ^ 2) + 4 * m * t * u / s) * Dtu

/-- F+++- of the W loop over α² -/
noncomputable def wPPPM (m s t u Cs Ct Cu Dst Dsu Dtu : ℂ) : ℂ :=
  -12 + 24 * m ^ 2 * (Dst + Dsu + Dtu) + 12 * m * s * t * u * (Dst / u ^ 2 + Dsu / t ^ 2 + Dtu / s ^ 2)
    - 24 * m * (1 / s + 1 / t + 1 / u) * (t * Ct + u * Cu + s * Cs)

/-- Bose symmetry of the final photons: exchanging t and u changes nothing -/
theorem bose (m s t u Bt Bu Ct Cu Dst Dsu Dtu : ℂ) :
    wPPPP m s t u Bt Bu Ct Cu Dst Dsu Dtu = wPPPP m s u t Bu Bt Cu Ct Dsu Dst Dtu ∧
    fPPPP m s t u Bt Bu Ct Cu Dst Dsu Dtu = fPPPP m s u t Bu Bt Cu Ct Dsu Dst Dtu := by
  constructor
  · unfold wPPPP; ring
  · unfold fPPPP; ring

/-- F+++- is symmetric in all three invariants -/
theorem crossing (m s t u Cs Ct Cu Dst Dsu Dtu : ℂ) :
    wPPPM m s t u Cs Ct Cu Dst Dsu Dtu = wPPPM m s u t Cs Cu Ct Dsu Dst Dtu ∧
    wPPPM m s t u Cs Ct Cu Dst Dsu Dtu = wPPPM m t s u Ct Cs Cu Dst Dtu Dsu := by
  constructor <;> (unfold wPPPM; ring)

/-- a common shift of every B0 (its divergence, or a change of the scale μ) drops out -/
theorem finite (m s t u Bt Bu Ct Cu Dst Dsu Dtu δ : ℂ) (hs : s ≠ 0) (h : s + t + u = 0) :
    wPPPP m s t u (Bt + δ) (Bu + δ) Ct Cu Dst Dsu Dtu = wPPPP m s t u Bt Bu Ct Cu Dst Dsu Dtu ∧
    fPPPP m s t u (Bt + δ) (Bu + δ) Ct Cu Dst Dsu Dtu = fPPPP m s t u Bt Bu Ct Cu Dst Dsu Dtu := by
  have k : (1 + 2 * u / s) + (1 + 2 * t / s) = 0 := by
    field_simp
    linear_combination 2 * h
  constructor
  · unfold wPPPP; linear_combination (-12 * δ) * k
  · unfold fPPPP; linear_combination (8 * δ) * k

/-- the differences in the box integral, without the subtraction: b = b(s), c = b(t), q the box's root -/
theorem box_differences (b c q xs xt : ℂ) (hb : b ^ 2 = 1 - xs) (hc : c ^ 2 = 1 - xt) (hq : q ^ 2 = 1 - xs - xt)
    (h1 : b + 1 ≠ 0) (h2 : q + b ≠ 0) (h3 : q + c ≠ 0) :
    b - 1 = -(xs / (b + 1)) ∧ q - b = -(xt / (q + b)) ∧ q - c = -(xs / (q + c)) := by
  refine ⟨?_, ?_, ?_⟩
  · field_simp; linear_combination hb
  · field_simp; linear_combination hq - hb
  · field_simp; linear_combination hq - hc

/-! ## The laboratory cut and the low-energy limit -/

/-- both photons within |rapidity| < Y, at η + y and η - y, is |y| + |η| < Y -/
theorem lab_cut (η y Y : ℝ) : (|η + y| < Y ∧ |η - y| < Y) ↔ |y| + |η| < Y := by
  rw [abs_lt, abs_lt]
  constructor
  · rintro ⟨⟨h1, h2⟩, h3, h4⟩
    rcases abs_cases y with ⟨hy, _⟩ | ⟨hy, _⟩ <;> rcases abs_cases η with ⟨he, _⟩ | ⟨he, _⟩ <;> rw [hy, he] <;> linarith
  · intro h
    have a1 := le_abs_self y
    have a2 := neg_abs_le y
    have a3 := le_abs_self η
    have a4 := neg_abs_le η
    refine ⟨⟨?_, ?_⟩, ?_, ?_⟩ <;> linarith

/-- far below a unit-charge fermion's mass (units α²/m⁴): F++++ = 11 s²/45, F+-+- = 11 u²/45, F+--+ = 11 t²/45,
F++-- = -(s² + t² + u²)/15, F+++- = 0, so the sum over the final helicities for ++ and +- is 139 (s² + t² + u²)²/4050 -/
theorem euler_heisenberg (s t u : ℝ) (h : s + t + u = 0) :
    (11 / 45 * s ^ 2) ^ 2 + (-(s ^ 2 + t ^ 2 + u ^ 2) / 15) ^ 2 + (11 / 45 * u ^ 2) ^ 2 + (11 / 45 * t ^ 2) ^ 2
      = 139 / 4050 * (s ^ 2 + t ^ 2 + u ^ 2) ^ 2 := by
  have hu : u = -s - t := by linarith
  subst hu
  ring

end PqcfLbl
