/-!
# Additional lepton pairs in Z -> l- l+ (PQCF pq_pair_emission), for the comparison with arXiv:1706.05571
-/

namespace PqcfSancPairs

/-- the lepton's denominators after a virtual photon of momentum q, pp = p.p = m^2, pq = p.q, qq = q.q -/
theorem denominators (m pp pq qq : ℝ) (h : pp = m ^ 2) :
    (pp + 2 * pq + qq) - m ^ 2 = 2 * pq + qq ∧ (pp - 2 * pq + qq) - m ^ 2 = qq - 2 * pq := by
  constructor <;> rw [h] <;> ring

/-- the factorized current (2 p1 - a q) / (a qq - 2 p1.q) - (2 p2 - a q) / (a qq - 2 p2.q) is conserved: its product with q vanishes -/
theorem conserved (a x y qq : ℝ) (hx : a * qq - 2 * x ≠ 0) (hy : a * qq - 2 * y ≠ 0) :
    (2 * x - a * qq) / (a * qq - 2 * x) - (2 * y - a * qq) / (a * qq - 2 * y) = 0 := by
  have h1 : (2 * x - a * qq) / (a * qq - 2 * x) = -1 := by
    rw [div_eq_iff hx]; ring
  have h2 : (2 * y - a * qq) / (a * qq - 2 * y) = -1 := by
    rw [div_eq_iff hy]; ring
  rw [h1, h2]; ring

/-- the squared mass of the lepton pair, W the mass before, E the energy and k the squared mass of the additional pair in the rest frame:
the greatest k for the mass W - D is D^2, and it has the energy D -/
theorem greatest (W D E k : ℝ) (hW : W ≠ 0) (h : (W - D) ^ 2 = W ^ 2 + k - 2 * W * E) (hk : k = D ^ 2) : E = D := by
  have h1 : 2 * W * (E - D) = 0 := by rw [hk] at h; linarith [h, sq_nonneg W, mul_comm W D, (by ring : (W - D) ^ 2 = W ^ 2 - 2 * W * D + D ^ 2)]
  have h2 : E - D = 0 := by
    rcases mul_eq_zero.mp h1 with h3 | h3
    · exact absurd h3 (mul_ne_zero two_ne_zero hW)
    · exact h3
  linarith

/-- a limit E of the pair's energy is a limit of its squared mass k -/
theorem limit (W Q E k : ℝ) (hW : 0 < W) : (W ^ 2 + k - Q) / (2 * W) ≤ E ↔ k ≤ 2 * W * E - W ^ 2 + Q := by
  rw [div_le_iff₀ (by linarith)]
  constructor <;> intro h <;> linarith

/-- the splitting function (1 + x^2) / (1 - x) and its integral from 0 to x, - 2 log (1 - x) - x - x^2 / 2 -/
theorem splitting (x : ℝ) (hx : 1 - x ≠ 0) : (1 + x ^ 2) / (1 - x) = 2 / (1 - x) - 1 - x := by
  field_simp
  ring

/-- the sum over the spins of the additional pair, for a conserved current S: with q = q1 + q2 and S.q = 0 it is a square and the mass term;
s1 = S.q1, s2 = S.q2, ss = S.S, and it is not negative for a spacelike current whose component along q1 is at most the momentum in the pair's rest frame -/
theorem spins (s1 s2 ss k b : ℝ) (h : s1 + s2 = 0) (hk : 0 < k) (hs : ss ≤ 0) (hb : b ^ 2 ≤ 1) (hc : s1 ^ 2 ≤ -ss * k * b ^ 2 / 4) :
    2 * s1 * s2 - ss * k / 2 = -2 * s1 ^ 2 - ss * k / 2 ∧ 0 ≤ 2 * s1 * s2 - ss * k / 2 := by
  have e : s2 = -s1 := by linarith
  have p : 0 ≤ -ss * k := mul_nonneg (by linarith) hk.le
  have t : -ss * k * b ^ 2 ≤ -ss * k := by nlinarith
  subst e
  constructor
  · ring
  · nlinarith

end PqcfSancPairs
