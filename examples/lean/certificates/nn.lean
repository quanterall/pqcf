/-!
# Physics-structured networks and the port-Hamiltonian optimiser (PQCF pq_nn, pq_optimise; decision record NN1)

For any energy H, so for any parameters of the network: `pqcf_nn_hamiltonian`, H is constant along q' = ∂H/∂p,
p' = -∂H/∂q; `pqcf_nn_port_hamiltonian`, with -r ∂H/∂p added to p', dH/dt = -Σ r_i (∂H/∂p_i)², which is ≤ 0 for r ≥ 0.
The hypothesis `hH` is the chain rule along the trajectory. `pqcf_nn_heavy_ball`: consecutive steps of the splitting
q' = w, w' = -g - b w differ by β times the step before minus h² (1 + β)/2 times the gradient.
-/
open Finset

theorem pqcf_nn_hamiltonian {n : ℕ} (H : ℝ → ℝ) (Hq Hp : ℝ → Fin n → ℝ) (dq dp : ℝ → Fin n → ℝ)
    (hH : ∀ t, HasDerivAt H (∑ i, (Hq t i * dq t i + Hp t i * dp t i)) t)
    (hq : ∀ t i, dq t i = Hp t i) (hp : ∀ t i, dp t i = -Hq t i) (s t : ℝ) : H s = H t := by
  have h0 : ∀ t, HasDerivAt H 0 t := fun t => by
    refine (hH t).congr_deriv (sum_eq_zero fun i _ => ?_)
    rw [hq, hp]; ring
  exact is_const_of_deriv_eq_zero (fun t => (h0 t).differentiableAt) (fun t => (h0 t).deriv) s t

theorem pqcf_nn_port_hamiltonian {n : ℕ} (H : ℝ → ℝ) (Hq Hp : ℝ → Fin n → ℝ) (dq dp : ℝ → Fin n → ℝ) (r : Fin n → ℝ)
    (hH : ∀ t, HasDerivAt H (∑ i, (Hq t i * dq t i + Hp t i * dp t i)) t)
    (hq : ∀ t i, dq t i = Hp t i) (hp : ∀ t i, dp t i = -Hq t i - r i * Hp t i) (t : ℝ) :
    HasDerivAt H (-∑ i, r i * Hp t i ^ 2) t := by
  refine (hH t).congr_deriv ?_
  rw [← sum_neg_distrib]
  refine sum_congr rfl fun i _ => ?_
  rw [hq, hp]; ring

theorem pqcf_nn_port_hamiltonian_decreases {n : ℕ} (r p : Fin n → ℝ) (hr : ∀ i, 0 ≤ r i) :
    -∑ i, r i * p i ^ 2 ≤ 0 :=
  neg_nonpos.mpr (sum_nonneg fun i _ => mul_nonneg (hr i) (sq_nonneg _))

/-- w: the momentum after a step's first kick; w' = β w - h g is the next one, g the gradient at the point between. -/
theorem pqcf_nn_heavy_ball (h β w g : ℝ) :
    h / 2 * ((β * w - h * g) + β * (β * w - h * g)) = β * (h / 2 * (w + β * w)) - h ^ 2 * (1 + β) / 2 * g := by ring
