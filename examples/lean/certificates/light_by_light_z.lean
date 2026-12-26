/-!
# γγ → γZ (PQCF pq_lbl_z, pq_loop64, pq_lbl)

The simplifications pq_lbl_z makes to the published amplitudes (arXiv:hep-ph/9904450) are exact: the fermion loops'
spurious pole at MZ² = 6 m² cancels; the sign corrected in F+-+0 is the one that lets a heavy loop decouple; the box's
cancellation-free differences with one massive leg; the laboratory cut on a massive particle as a rapidity interval.
Here m is the loop's squared mass, P = MZ², s1 = s - P, t1 = t - P, u1 = u - P. The loop integrals E, F are arbitrary
numbers; their values, and the cross sections, are numerical (test/pq_lbl_z_tests.erl).
-/

namespace PqcfLblZ

/-- F++++: x (gauge part) - x (s1/s) G, x = 4m/(P - 6m), has no pole at P = 6m -/
theorem fermion_pppp (m P s s1 E F : ℂ) (hm : m ≠ 0) (hs : s ≠ 0) (h : P - 6 * m ≠ 0) :
    4 * m / (P - 6 * m) * (16 * s1 / s * E + 4 * (2 * (s - 4 * m) * s1 - m * (P - 6 * m)) * F)
      - 4 * m / (P - 6 * m) * s1 / s * ((10 * m + P) / m * E + 2 * s * (4 * s - 10 * m - P) * F)
      = -4 * s1 / s * E + 8 * m * (s1 - 2 * m) * F := by
  obtain ⟨k, rfl⟩ : ∃ k, P = k + 6 * m := ⟨P - 6 * m, by ring⟩
  simp only [add_sub_cancel_right] at h ⊢
  field_simp
  ring

/-- F+-+- -/
theorem fermion_pmpm (m P s u s1 E F : ℂ) (hm : m ≠ 0) (hs : s1 ≠ 0) (h : P - 6 * m ≠ 0) :
    4 * m / (P - 6 * m) * (16 * s / s1 * E + 4 * (2 * s * u * (u - 4 * m) / s1 - m * (P - 6 * m)) * F)
      - 4 * m / (P - 6 * m) * s / s1 * ((10 * m + P) / m * E + 2 * u * (4 * u - 10 * m - P) * F)
      = -4 * s / s1 * E + 8 * m * (s * u / s1 - 2 * m) * F := by
  obtain ⟨k, rfl⟩ : ∃ k, P = k + 6 * m := ⟨P - 6 * m, by ring⟩
  simp only [add_sub_cancel_right] at h ⊢
  field_simp
  ring

/-- F+--- -/
theorem fermion_pmmm (m P t u s1 E F : ℂ) (hm : m ≠ 0) (hs : s1 ≠ 0) (ht : t ≠ 0) (h : P - 6 * m ≠ 0) :
    4 * m / (P - 6 * m) * (8 * P * u / (s1 * t) * (2 * E - t * (4 * m - t) * F))
      - 4 * m / (P - 6 * m) * u * P / (s1 * t) * ((10 * m + P) / m * E + 2 * t * (4 * t - 10 * m - P) * F)
      = P * u / (s1 * t) * (-4 * E + 8 * m * t * F) := by
  obtain ⟨k, rfl⟩ : ∃ k, P = k + 6 * m := ⟨P - 6 * m, by ring⟩
  simp only [add_sub_cancel_right] at h ⊢
  field_simp
  ring

/-- F+-+0 over √2 pt MZ, with the published √(2ts/u) read as √2 pt s/u -/
theorem fermion_pmp0 (m P s u s1 E F : ℂ) (hm : m ≠ 0) (hs : s1 ≠ 0) (hu : u ≠ 0) (h : P - 6 * m ≠ 0) :
    4 * m / (P - 6 * m) * (8 * s / s1 * ((u - 4 * m) * F + 2 * E / u))
      - 4 * m / (P - 6 * m) / s1 * (s / u) * ((10 * m + P) / m * E + 2 * u * (4 * u - 10 * m - P) * F)
      = s / (s1 * u) * (-4 * E + 8 * m * u * F) := by
  obtain ⟨k, rfl⟩ : ∃ k, P = k + 6 * m := ⟨P - 6 * m, by ring⟩
  simp only [add_sub_cancel_right] at h ⊢
  field_simp
  ring

/-- the common bracket's weight for a fermion: x · 2 (P/m - 6) = 8 -/
theorem fermion_bracket (m P : ℂ) (hm : m ≠ 0) (h : P - 6 * m ≠ 0) :
    4 * m / (P - 6 * m) * (2 * (P / m - 6)) = 8 := by
  obtain ⟨k, rfl⟩ : ∃ k, P = k + 6 * m := ⟨P - 6 * m, by ring⟩
  simp only [add_sub_cancel_right] at h ⊢
  field_simp
  ring

/-- F+-+0's bracket for a heavy loop, where m C0 and m CZ tend to -1/2 and the other integrals' terms to 0. What is left
is `lead σ`, σ the sign of the C0(u) term -/
noncomputable def lead (σ P s t u : ℂ) : ℂ :=
  2 / (s - P) * (-1 / 2) + σ * (2 / (s - P) * (-1 / 2)) - 2 * s / (u * t) * (-1 / 2)
    + 2 * (u - P) / ((s - P) * t) * (-1 / 2) + 2 / (s - P) * ((t - P) / u - 2 * u / (t - P)) * (-1 / 2)
    + 2 * s / ((s - P) * (t - P))

/-- with the minus sign it vanishes: the heavy loop decouples -/
theorem decouples (P s t u : ℂ) (h : s + t + u = P) (ht : t ≠ 0) (hu : u ≠ 0) (hs : s - P ≠ 0) (h1 : t - P ≠ 0) :
    lead (-1) P s t u = 0 := by
  subst h
  unfold lead
  field_simp
  ring

/-- with the published plus sign it does not: -2/(s - MZ²) is left, whatever the kinematics -/
theorem published_sign (P s t u : ℂ) (h : s + t + u = P) (ht : t ≠ 0) (hu : u ≠ 0) (hs : s - P ≠ 0) (h1 : t - P ≠ 0) :
    lead 1 P s t u = -2 / (s - P) ∧ lead 1 P s t u ≠ 0 := by
  have e : lead 1 P s t u = lead (-1) P s t u - 2 / (s - P) := by unfold lead; ring
  rw [decouples P s t u h ht hu hs h1] at e
  have e' : lead 1 P s t u = -2 / (s - P) := by rw [e]; ring
  exact ⟨e', by rw [e']; exact div_ne_zero (by norm_num) hs⟩

/-- q² - b(v)² for the box with one massive leg, u = P - s - t: no difference of nearly equal numbers is left -/
theorem box_differences (m P s t : ℂ) (hs : s ≠ 0) (ht : t ≠ 0) (hP : P ≠ 0) :
    let q2 := 1 + 4 * m * (P - s - t) / (s * t)
    q2 - (1 - 4 * m / s) = 4 * m * (P - s) / (s * t) ∧
    q2 - (1 - 4 * m / t) = 4 * m * (P - t) / (s * t) ∧
    q2 - (1 - 4 * m / P) = 4 * m * (P - s) * (P - t) / (s * t * P) := by
  intro q2
  refine ⟨?_, ?_, ?_⟩ <;> (simp only [q2]; field_simp; ring)

/-- the cut |pz| < pt sinh Y on a particle with pz = mT sinh z is |z| < arsinh(pt sinh Y / mT) -/
theorem lab_cut (mT a z : ℝ) (hm : 0 < mT) : |mT * Real.sinh z| < a ↔ |z| < Real.arsinh (a / mT) := by
  have k : ∀ w : ℝ, w < Real.arsinh (a / mT) ↔ mT * Real.sinh w < a := by
    intro w
    rw [← Real.sinh_lt_sinh, Real.sinh_arsinh, lt_div_iff₀ hm, mul_comm]
  rw [abs_lt, abs_lt]
  constructor
  · rintro ⟨h1, h2⟩
    refine ⟨?_, (k z).mpr h2⟩
    have := (k (-z)).mpr (by rw [Real.sinh_neg]; linarith)
    linarith
  · rintro ⟨h1, h2⟩
    refine ⟨?_, (k z).mp h2⟩
    have := (k (-z)).mp (by linarith)
    rw [Real.sinh_neg] at this
    linarith

end PqcfLblZ
