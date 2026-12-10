/-!
# Zonal terms about any axis: the acceleration is the gradient of the potential (PQCF pq_zonal, phase M1 of
# satellite-swarm-eagents' math inventory; written by examples/lean/generators/zonal.erl)

Variables: x, y, z = v 0, v 1, v 2; the axis K = v 3, v 4, v 5 (any vector). For every n, every H = Σ p (K·x)^k (r²)^j
with k + 2j = n, G = Σ k p (K·x)^(k−1) (r²)^j, and each component i:
r² ∂_i H − (2n+1) H x_i = −(n+1) H x_i + G (r² K_i − (K·x) x_i).
With H = rⁿ P_n(u) and G = rⁿ⁻¹ P_n'(u) this is pq_zonal's acceleration = the gradient of its potential.
-/

set_option maxHeartbeats 0

namespace PqcfZonal

open PqcfCert

/-- the formal partial derivative (sum, Leibniz and power rules) -/
def dE (i : ℕ) : E → E
  | .c _ => .c 0
  | .v j => if j = i then .c 1 else .c 0
  | .add a b => .add (dE i a) (dE i b)
  | .mul a b => .add (.mul (dE i a) b) (.mul a (dE i b))
  | .pow _ 0 => .c 0
  | .pow a (k + 1) => .mul (.mul (.c (k + 1)) (.pow a k)) (dE i a)

/-- K·x and r² -/
def Kx : E := .add (.add (.mul (.v 3) (.v 0)) (.mul (.v 4) (.v 1))) (.mul (.v 5) (.v 2))
def R2 : E := .add (.add (.pow (.v 0) 2) (.pow (.v 1) 2)) (.pow (.v 2) 2)
def T (k j : ℕ) : E := .mul (.pow Kx k) (.pow R2 j)

/-- H and G from a list of terms (p, k, j) -/
def H : List (ℤ × ℕ × ℕ) → E
  | [] => .c 0
  | (p, k, j) :: l => .add (.mul (.c p) (T k j)) (H l)
def G : List (ℤ × ℕ × ℕ) → E
  | [] => .c 0
  | (p, k, j) :: l => .add (.mul (.c (p * k)) (.mul (.pow Kx (k - 1)) (.pow R2 j))) (G l)

/-- the two sides, times r^(2n+3) -/
def lhs (n : ℕ) (h : E) (i : ℕ) : E := .add (.mul R2 (dE i h)) (.mul (.c (-(2 * n + 1))) (.mul h (.v i)))
def rhs (n : ℕ) (h g : E) (i : ℕ) : E :=
  .add (.mul (.c (-(n + 1))) (.mul h (.v i))) (.mul g (.add (.mul R2 (.v (i + 3))) (.mul (.c (-1)) (.mul Kx (.v i)))))

section
variable {R : Type*} [CommRing R] (ρ : ℕ → R)

theorem dE_Kx (i : ℕ) (hi : i < 3) : eval ρ (dE i Kx) = ρ (i + 3) := by
  interval_cases i <;> simp [dE, Kx, eval]

theorem dE_R2 (i : ℕ) (hi : i < 3) : eval ρ (dE i R2) = 2 * ρ i := by
  interval_cases i <;> simp [dE, R2, eval] <;> ring

/-- one term: holds because 2j + k − n = 0 -/
theorem term (i : ℕ) (hi : i < 3) (k j : ℕ) :
    eval ρ R2 * eval ρ (dE i (T k j)) - (2 * ((k : R) + 2 * j) + 1) * eval ρ (T k j) * ρ i
      = -(((k : R) + 2 * j) + 1) * eval ρ (T k j) * ρ i
        + (k * eval ρ Kx ^ (k - 1) * eval ρ R2 ^ j) * (eval ρ R2 * ρ (i + 3) - eval ρ Kx * ρ i) := by
  rcases k with _ | k <;> rcases j with _ | j <;>
    simp [T, dE, eval, dE_Kx ρ i hi, dE_R2 ρ i hi] <;> ring

/-- every degree n, every list of terms with k + 2j = n: the sum, by induction -/
theorem gradient (n : ℕ) (l : List (ℤ × ℕ × ℕ)) (hl : ∀ t ∈ l, t.2.1 + 2 * t.2.2 = n) (i : ℕ) (hi : i < 3) :
    eval ρ (lhs n (H l) i) = eval ρ (rhs n (H l) (G l) i) := by
  induction l with
  | nil => simp [lhs, rhs, H, G, dE, eval]
  | cons t l ih =>
    obtain ⟨p, k, j⟩ := t
    have hn : k + 2 * j = n := hl (p, k, j) (by simp)
    have ih' := ih (fun t ht => hl t (by simp [ht]))
    have ht := term ρ i hi k j
    subst hn
    simp only [lhs, rhs, H, G, dE, eval] at ih' ⊢
    push_cast at ih' ht ⊢
    linear_combination ih' + (p : R) * ht

end

/-- n = 2: 2 H_2 with P_2's coefficients (p_k, k, j) -/
theorem gradient_2 (ρ : ℕ → ℚ) (i : ℕ) (hi : i < 3) :
    eval ρ (lhs 2 (H [(-1, 0, 1), (3, 2, 0)]) i) = eval ρ (rhs 2 (H [(-1, 0, 1), (3, 2, 0)]) (G [(-1, 0, 1), (3, 2, 0)]) i) :=
  gradient ρ 2 _ (by decide) i hi

/-- n = 3: 2 H_3 with P_3's coefficients (p_k, k, j) -/
theorem gradient_3 (ρ : ℕ → ℚ) (i : ℕ) (hi : i < 3) :
    eval ρ (lhs 3 (H [(-3, 1, 1), (5, 3, 0)]) i) = eval ρ (rhs 3 (H [(-3, 1, 1), (5, 3, 0)]) (G [(-3, 1, 1), (5, 3, 0)]) i) :=
  gradient ρ 3 _ (by decide) i hi

/-- n = 4: 8 H_4 with P_4's coefficients (p_k, k, j) -/
theorem gradient_4 (ρ : ℕ → ℚ) (i : ℕ) (hi : i < 3) :
    eval ρ (lhs 4 (H [(3, 0, 2), (-30, 2, 1), (35, 4, 0)]) i) = eval ρ (rhs 4 (H [(3, 0, 2), (-30, 2, 1), (35, 4, 0)]) (G [(3, 0, 2), (-30, 2, 1), (35, 4, 0)]) i) :=
  gradient ρ 4 _ (by decide) i hi

/-- n = 5: 8 H_5 with P_5's coefficients (p_k, k, j) -/
theorem gradient_5 (ρ : ℕ → ℚ) (i : ℕ) (hi : i < 3) :
    eval ρ (lhs 5 (H [(15, 1, 2), (-70, 3, 1), (63, 5, 0)]) i) = eval ρ (rhs 5 (H [(15, 1, 2), (-70, 3, 1), (63, 5, 0)]) (G [(15, 1, 2), (-70, 3, 1), (63, 5, 0)]) i) :=
  gradient ρ 5 _ (by decide) i hi

/-- n = 6: 16 H_6 with P_6's coefficients (p_k, k, j) -/
theorem gradient_6 (ρ : ℕ → ℚ) (i : ℕ) (hi : i < 3) :
    eval ρ (lhs 6 (H [(-5, 0, 3), (105, 2, 2), (-315, 4, 1), (231, 6, 0)]) i) = eval ρ (rhs 6 (H [(-5, 0, 3), (105, 2, 2), (-315, 4, 1), (231, 6, 0)]) (G [(-5, 0, 3), (105, 2, 2), (-315, 4, 1), (231, 6, 0)]) i) :=
  gradient ρ 6 _ (by decide) i hi

/-- n = 7: 16 H_7 with P_7's coefficients (p_k, k, j) -/
theorem gradient_7 (ρ : ℕ → ℚ) (i : ℕ) (hi : i < 3) :
    eval ρ (lhs 7 (H [(-35, 1, 3), (315, 3, 2), (-693, 5, 1), (429, 7, 0)]) i) = eval ρ (rhs 7 (H [(-35, 1, 3), (315, 3, 2), (-693, 5, 1), (429, 7, 0)]) (G [(-35, 1, 3), (315, 3, 2), (-693, 5, 1), (429, 7, 0)]) i) :=
  gradient ρ 7 _ (by decide) i hi

/-- n = 8: 128 H_8 with P_8's coefficients (p_k, k, j) -/
theorem gradient_8 (ρ : ℕ → ℚ) (i : ℕ) (hi : i < 3) :
    eval ρ (lhs 8 (H [(35, 0, 4), (-1260, 2, 3), (6930, 4, 2), (-12012, 6, 1), (6435, 8, 0)]) i) = eval ρ (rhs 8 (H [(35, 0, 4), (-1260, 2, 3), (6930, 4, 2), (-12012, 6, 1), (6435, 8, 0)]) (G [(35, 0, 4), (-1260, 2, 3), (6930, 4, 2), (-12012, 6, 1), (6435, 8, 0)]) i) :=
  gradient ρ 8 _ (by decide) i hi

end PqcfZonal
