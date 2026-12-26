/-!
# Electron-to-photon conversion event by event (PQCF pq_photon_collider)

In a weak laser field the rate and the helicities of the simulation are the closed forms of pq_compton; the rate is never
negative and never above the bound used for the rejection; the scattered electron's helicity lies between -1 and 1. The
helicity part of the total cross section as programmed in CAIN 2.4.2 differs from the integral of the spectrum by
(1 - a) / (2 (1 + a)). The rates themselves (Bessel functions, strong fields) are numerical, checked in
test/pq_photon_collider_tests.erl and comparison/cain.
-/

namespace PqcfPhotonCollider

/-! ## One laser photon, weak field: v = x / (1 - x), r = v / a, a = 4 E ω0 / m² -/

noncomputable def F1 (v r : ℝ) : ℝ := (1 + v ^ 2 / (2 * (1 + v))) / 2 - r * (1 - r)
noncomputable def F2 (v r : ℝ) : ℝ := (1 / 2 - r) * (v * (1 + v / 2) / (1 + v))
noncomputable def F3 (v r : ℝ) : ℝ := (1 / 2 - r) * (1 + v ^ 2 / (2 * (1 + v)))
noncomputable def F4 (v r : ℝ) : ℝ := v * (1 + v / 2) / (2 * (1 + v)) - v / (1 + v) * (r * (1 - r))
noncomputable def F5 (v r : ℝ) : ℝ := -(v ^ 2 / (1 + v) * (r * (1 - r)))

/-- pq_compton's f0, f1, f3, f2 are 4 F1, 4 F2, 4 F3, 4 F4 -/
theorem weak_field (a x : ℝ) (ha : a ≠ 0) (hx : x < 1) :
    4 * F1 (x / (1 - x)) (x / (a * (1 - x)))
        = 1 / (1 - x) + 1 - x - 4 * (x / (a * (1 - x))) * (1 - x / (a * (1 - x))) ∧
    4 * F2 (x / (1 - x)) (x / (a * (1 - x)))
        = a * (x / (a * (1 - x))) * (1 - 2 * (x / (a * (1 - x)))) * (2 - x) ∧
    4 * F3 (x / (1 - x)) (x / (a * (1 - x)))
        = (1 - 2 * (x / (a * (1 - x)))) * (1 / (1 - x) + 1 - x) ∧
    4 * F4 (x / (1 - x)) (x / (a * (1 - x)))
        = a * (x / (a * (1 - x))) * (1 + (1 - x) * (1 - 2 * (x / (a * (1 - x)))) ^ 2) := by
  have h : (1 : ℝ) - x ≠ 0 := by linarith
  have e : (1 : ℝ) + x / (1 - x) = 1 / (1 - x) := by field_simp; ring
  unfold F1 F2 F3 F4
  rw [e]
  refine ⟨?_, ?_, ?_, ?_⟩ <;> field_simp <;> ring

/-- the rate for electron and laser helicities with product h = ±1 is not negative and the scattered electron's
helicity lies in [-1, 1]: both spin states' rates, (rate ± he (F1 + F5) ± ...)/2, are not negative -/
theorem spin_rates (v r h : ℝ) (hv : 0 ≤ v) (h0 : 0 ≤ r) (h1 : r ≤ 1) (hh : h ^ 2 = 1) :
    0 ≤ (F1 v r + h * F2 v r) + (F1 v r + F5 v r + h * F2 v r) ∧
    0 ≤ (F1 v r + h * F2 v r) - (F1 v r + F5 v r + h * F2 v r) := by
  have p : 0 < 1 + v := by linarith
  have w : 0 ≤ r * (1 - r) := mul_nonneg h0 (by linarith)
  constructor
  · have e : (F1 v r + h * F2 v r) + (F1 v r + F5 v r + h * F2 v r)
        = (v * (v + 2) * (1 + h * (1 - 2 * r)) ^ 2 + 2 * (1 + (1 - 2 * r) ^ 2)) / (4 * (1 + v))
          + v * (v + 2) * (1 - h ^ 2) * (1 - 2 * r) ^ 2 / (4 * (1 + v)) := by
      unfold F1 F2 F5
      field_simp
      ring
    rw [e, hh]
    have : 0 ≤ v * (v + 2) := by positivity
    have : 0 ≤ (v * (v + 2) * (1 + h * (1 - 2 * r)) ^ 2 + 2 * (1 + (1 - 2 * r) ^ 2)) / (4 * (1 + v)) := by positivity
    simpa using this
  · have e : (F1 v r + h * F2 v r) - (F1 v r + F5 v r + h * F2 v r) = v ^ 2 / (1 + v) * (r * (1 - r)) := by
      unfold F5; ring
    rw [e]
    positivity

/-- the rejection's bound: 4 (F1 + h F2) / (1 + v) ≤ 2 for every energy and helicity -/
theorem rate_bound (v r h : ℝ) (hv : 0 ≤ v) (h0 : 0 ≤ r) (h1 : r ≤ 1) (hl : -1 ≤ h) (hu : h ≤ 1) :
    4 * (F1 v r + h * F2 v r) / (1 + v) ≤ 2 := by
  have p : 0 < 1 + v := by linarith
  have w : 0 ≤ r * (1 - r) := mul_nonneg h0 (by linarith)
  have hs : h * (1 - 2 * r) ≤ 1 := by
    have : |h * (1 - 2 * r)| ≤ 1 := by
      rw [abs_mul]
      exact mul_le_one₀ (abs_le.mpr ⟨hl, hu⟩) (abs_nonneg _) (abs_le.mpr ⟨by linarith, by linarith⟩)
    exact (abs_le.mp this).2
  have e : 2 - 4 * (F1 v r + h * F2 v r) / (1 + v)
      = (v * (v + 2) * (1 - h * (1 - 2 * r)) + 4 * (1 + v) * (r * (1 - r))) / (1 + v) ^ 2 := by
    unfold F1 F2
    field_simp
    ring
  have : 0 ≤ (v * (v + 2) * (1 - h * (1 - 2 * r)) + 4 * (1 + v) * (r * (1 - r))) / (1 + v) ^ 2 := by
    have : 0 ≤ 1 - h * (1 - 2 * r) := by linarith
    positivity
  linarith

/-! ## The total cross section's helicity part -/

/-- the integral of f1 (light_by_light.lean, spectrum_norm) -/
noncomputable def D1 (a : ℝ) : ℝ :=
  (1 + 2 / a) * Real.log (1 + a) - 5 / 2 + 1 / (1 + a) - 1 / (2 * (1 + a) ^ 2)
/-- the same as programmed in CAIN 2.4.2, lncpgn.f (WINT1), times -2 log (1 + a) -/
noncomputable def cain (a : ℝ) : ℝ := (1 + 2 / a) * Real.log (1 + a) - 2 - 1 / (2 * (1 + a) ^ 2)

theorem cain_difference (a : ℝ) (ha : 0 < a) : D1 a - cain a = (1 - a) / (2 * (1 + a)) := by
  have : (1 : ℝ) + a ≠ 0 := by linarith
  unfold D1 cain
  field_simp
  ring

theorem cain_equal_iff (a : ℝ) (ha : 0 < a) : D1 a = cain a ↔ a = 1 := by
  have p : (0 : ℝ) < 2 * (1 + a) := by linarith
  rw [← sub_eq_zero, cain_difference a ha, div_eq_zero_iff]
  constructor
  · rintro (h | h) <;> linarith
  · intro h; left; linarith

end PqcfPhotonCollider
