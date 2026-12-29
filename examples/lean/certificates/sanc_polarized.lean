/-!
# Z production by polarized protons (PQCF pq_dy_zpol), for the comparison with arXiv:2211.03561 and arXiv:2212.05292
-/

namespace PqcfSancPolarized

/-- the sums without polarization, with the first, the second and both protons polarized, from the four cross sections, and back:
the cross section of the helicities p and q is none + p first + q second + p q both -/
theorem components (pp pm mp mm : ℝ) :
    let none := (pp + pm + mp + mm) / 4
    let first := (pp + pm - mp - mm) / 4
    let second := (pp - pm + mp - mm) / 4
    let both := (pp - pm - mp + mm) / 4
    none + first + second + both = pp ∧ none + first - second - both = pm ∧
      none - first + second - both = mp ∧ none - first - second + both = mm := by
  intro none first second both
  refine ⟨?_, ?_, ?_, ?_⟩ <;> simp only [none, first, second, both] <;> ring

/-- densities of the helicities + and -, f = f+ + f- and d = f+ - f-: the four products of a polarized pair of partons, averaged over the protons' helicities -/
theorem densities (f d g e : ℝ) :
    (f + d) / 2 * ((g + e) / 2) + (f - d) / 2 * ((g - e) / 2) = (f * g + d * e) / 2 ∧
      (f + d) / 2 * ((g - e) / 2) + (f - d) / 2 * ((g + e) / 2) = (f * g - d * e) / 2 := by
  constructor <;> ring

/-- a photon that flips the helicity with the probability w, among k in all: the sum of the helicities gets k, their difference k - 2 w -/
theorem flip (k w : ℝ) : (k - w) + w = k ∧ (k - w) - w = k - 2 * w := by
  constructor <;> ring

/-- if every quark and antiquark has the helicity of its proton, equal helicities of the protons give nothing at the lowest order -/
theorem equal_helicities (l r : ℝ) :
    let none := (l + r) / 4
    let quark := (r - l) / 4
    let anti := (l - r) / 4
    let both := -(l + r) / 4
    none + quark + anti + both = 0 := by
  intro none quark anti both
  simp only [none, quark, anti, both]
  ring

/-- the relative correction of an asymmetry from those of its numerator and denominator -/
theorem asymmetry (s f a b : ℝ) (hs : s ≠ 0) (hf : f ≠ 0) (hb : 1 + b ≠ 0) :
    (f * (1 + a) / (s * (1 + b))) / (f / s) - 1 = (a - b) / (1 + b) := by
  field_simp
  ring

/-- an asymmetry of positive cross sections lies between - 1 and 1 -/
theorem bounded (p m : ℝ) (hp : 0 ≤ p) (hm : 0 ≤ m) (h : 0 < p + m) : |(p - m) / (p + m)| ≤ 1 := by
  rw [abs_div, abs_of_pos h, div_le_one h]
  exact abs_le.mpr ⟨by linarith, by linarith⟩

end PqcfSancPolarized
