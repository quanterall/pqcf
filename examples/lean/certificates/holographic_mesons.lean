/-!
# Mesons in holographic models: identities behind arXiv:hep-ph/0602229, arXiv:hep-ph/0501128 and arXiv:hep-th/0412141
-/

namespace PqcfHolographicMesons

/-! ## The soft wall, arXiv:hep-ph/0602229 -/

/-- the potential B'^2/4 - B''/2 for B = z^2 + (2 S - 1) log z -/
theorem soft_potential (S z : ℝ) (hz : z ≠ 0) :
    (2 * z + (2 * S - 1) / z) ^ 2 / 4 - (2 - (2 * S - 1) / z ^ 2) / 2 = z ^ 2 + 2 * (S - 1) + (S ^ 2 - 1 / 4) / z ^ 2 := by
  field_simp
  ring

/-- the levels 4 n + 2 m + 2 of the oscillator with m = S, shifted by 2 (S - 1) -/
theorem soft_levels (n S : ℝ) : 4 * n + 2 * S + 2 + 2 * (S - 1) = 4 * (n + S) := by ring

/-- the mass term of a field of spin S in pure AdS that leaves only derivatives of the rescaled field -/
theorem soft_mass (S M2 : ℝ) (h : (S - 2) ^ 2 + S + M2 - (S - 2) * (1 + (2 * S - 1)) = 0) : M2 = S ^ 2 - S - 4 := by linarith

/-- the ratio of decay constant and mass does not depend on n -/
theorem soft_ratio (n g : ℝ) (hg : g ≠ 0) (hn : n + 1 ≠ 0) : 8 * (n + 1) / g / (4 * (n + 1)) = 2 / g := by
  field_simp
  ring

/-- the integral over the classical oscillation is pi / 2: the distance of the levels is 2 pi / integral = 4, not pi / integral = 2 -/
theorem soft_distance : 2 * Real.pi / (Real.pi / 2) = 4 ∧ Real.pi / (Real.pi / 2) = 2 := by
  have h := Real.pi_ne_zero
  constructor <;> field_simp <;> ring

/-- from the quantisation of the action J(E(n)) = pi (n + 1/2) with J' = I / 2 -/
theorem soft_quantisation (I dE : ℝ) (hI : I ≠ 0) (h : I / 2 * dE = Real.pi) : dE = 2 * Real.pi / I := by
  field_simp
  linarith

/-! ## The hard wall, arXiv:hep-ph/0501128 -/

/-- without quark mass the pion's equations are solved by pi = -1: w = pi - phi = -A, and w' = -phi' -/
theorem hard_pion (u y q g h : ℝ) (hq : q = 0) : u * y * (q ^ 2 / (g ^ 2 * h ^ 2) - 1) = -(u * y) := by
  subst hq
  ring

/-- the derivative of A A'/u is the density of the pion's norm times g^2, by the equation (A'/u)' = g^2 h^2 A / u -/
theorem hard_norm (A dA y dy g h u : ℝ) (h1 : dA = u * y) (h2 : dy = g ^ 2 * h ^ 2 * A / u) :
    dA * y + A * dy = u * y ^ 2 + g ^ 2 * (h ^ 2 * A ^ 2 / u) := by
  rw [h1, h2]
  ring

/-- the rms errors of the paper's table: between 15.3 and 15.5 per cent for model A, 8.5 and 8.7 for model B -/
theorem hard_rms :
    let e := fun x y : ℚ => (x / y - 1) ^ 2
    let a := (e 1363 1230 + e 329 345 + e 486 433 + e (448 / 100) (603 / 100)) / 4
    let b := (e 141 (1396 / 10) + e 832 (7758 / 10) + e 1220 1230 + e 84 (924 / 10) + e 353 345 + e 440 433 + e (529 / 100) (603 / 100)) / 4
    (153 / 1000) ^ 2 < a ∧ a < (155 / 1000) ^ 2 ∧ (85 / 1000) ^ 2 < b ∧ b < (87 / 1000) ^ 2 := by
  norm_num

/-! ## The model of Sakai and Sugimoto, arXiv:hep-th/0412141 -/

/-- the expansion of the vector mesons' wave function at infinity, from the recursion (4.10) -/
theorem sakai_vectors (l a1 a2 a3 : ℝ)
    (h1 : 4 / 9 * a1 + 2 / 3 * a1 + l = 0) (h2 : 16 / 9 * a2 + 2 / 3 * (2 * a2) + l * a1 = 0)
    (h3 : 4 * a3 + 2 / 3 * (3 * a3) + 2 + l * a2 = 0) :
    a1 = -(9 / 10) * l ∧ a2 = 81 / 280 * l ^ 2 ∧ a3 = -(1 / 3) - 27 / 560 * l ^ 3 := by
  have e1 : a1 = -(9 / 10) * l := by linarith
  have e2 : a2 = 81 / 280 * l ^ 2 := by subst e1; linarith
  refine ⟨e1, e2, ?_⟩
  subst e2
  linarith

/-- the same for the scalar mesons -/
theorem sakai_scalars (l b1 b2 b3 : ℝ)
    (h1 : 4 / 9 * b1 + 2 / 3 * (3 * b1) + l = 0) (h2 : 16 / 9 * b2 + 2 / 3 * (2 * (3 * b2)) + l * b1 = 0)
    (h3 : 4 * b3 + 2 / 3 * (3 * (3 * b3)) + 6 + l * b2 = 0) :
    b1 = -(9 / 22) * l ∧ b2 = 81 / 1144 * l ^ 2 ∧ b3 = -(3 / 5) - 81 / 11440 * l ^ 3 := by
  have e1 : b1 = -(9 / 22) * l := by linarith
  have e2 : b2 = 81 / 1144 * l ^ 2 := by subst e1; linarith
  refine ⟨e1, e2, ?_⟩
  subst e2
  linarith

/-- the pion's decay constant: 4 T A with T = M N / (108 pi^3 l^2), A = 9 U / (4 pi), U = 2 G M l^2 / 9, G the 't Hooft coupling -/
theorem sakai_pion (M N G l : ℝ) (hl : l ≠ 0) :
    4 * (M * N / (108 * Real.pi ^ 3 * l ^ 2)) * (9 * (2 / 9 * G * M * l ^ 2) / (4 * Real.pi)) = G * M ^ 2 * N / (54 * Real.pi ^ 4) := by
  have h := Real.pi_ne_zero
  field_simp
  ring

/-- the Skyrme parameter: 1 / (32 T B) with B = R^3 b / (2 pi^4), R^3 = G l^2 / (2 M) -/
theorem sakai_skyrme (M N G l b : ℝ) (hl : l ≠ 0) (hM : M ≠ 0) (hN : N ≠ 0) (hG : G ≠ 0) (hb : b ≠ 0) :
    1 / (32 * (M * N / (108 * Real.pi ^ 3 * l ^ 2)) * (G * l ^ 2 / (2 * M) * b / (2 * Real.pi ^ 4))) = 27 * Real.pi ^ 7 / (2 * b) / (G * N) := by
  have h := Real.pi_ne_zero
  field_simp
  ring

/-- the baryon mass: V4 R^3 U / ((2 pi)^4 l^5 s) with V4 = 8 pi^2 / 3, R^3 = pi s N l^3, U = 2 G M l^2 / 9 -/
theorem sakai_baryon (M N G l s : ℝ) (hl : l ≠ 0) (hs : s ≠ 0) :
    8 * Real.pi ^ 2 / 3 * (Real.pi * s * N * l ^ 3) * (2 / 9 * G * M * l ^ 2) / ((2 * Real.pi) ^ 4 * l ^ 5 * s) = M * G * N / (27 * Real.pi) := by
  have h := Real.pi_ne_zero
  field_simp
  ring

/-- the KSRF combination: m^2 a^2 f^2 with m^2 = L M^2, a^2 = 27 pi^5 I^2 / (2 M^4 N G), f^2 = G M^2 N / (54 pi^4) -/
theorem sakai_ksrf (L M N G I : ℝ) (hM : M ≠ 0) (hN : N ≠ 0) (hG : G ≠ 0) :
    L * M ^ 2 * (27 * Real.pi ^ 5 * I ^ 2 / (2 * M ^ 4 * N * G)) * (G * M ^ 2 * N / (54 * Real.pi ^ 4)) = Real.pi / 4 * I ^ 2 * L := by
  have h := Real.pi_ne_zero
  field_simp
  ring

/-- the square of the coupling (5.45), pi (3 pi)^(3/2) / sqrt 2, is 27 pi^5 / 2, and that of (5.44), (6 pi)^(3/2), is 216 pi^3 -/
theorem sakai_squares : Real.pi ^ 2 * (3 * Real.pi) ^ 3 / 2 = 27 * Real.pi ^ 5 / 2 ∧ (6 * Real.pi) ^ 3 = 216 * Real.pi ^ 3 := by
  constructor <;> ring

end PqcfHolographicMesons
