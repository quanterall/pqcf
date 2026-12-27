/-!
# The soft box and the subtracted J functions (PQCF pq_oneloop:soft_box, pq_jfun): the algebra of the Feynman parameters, the subtraction
of the two poles, the inverted relation of arXiv:1411.6845 and the exchange of its rows
-/

namespace PqcfJfun

/-- the denominator as a quadratic in c, its value at c = 1 and its discriminant e^2 - 4 r m -/
theorem denominator (r e m c : ℝ) :
    ((1 - c) ^ 2 * r + c * (1 - c) * e + c ^ 2 * m = r + (e - 2 * r) * c + (r - e + m) * c ^ 2) ∧
    (r + (e - 2 * r) + (r - e + m) = m) ∧ ((e - 2 * r) ^ 2 - 4 * (r - e + m) * r = e ^ 2 - 4 * r * m) := by
  refine ⟨?_, ?_, ?_⟩ <;> ring

/-- the argument of the logarithm without the difference e - d, d the root of the discriminant -/
theorem log_argument (r e m d : ℝ) (hd : d ^ 2 = e ^ 2 - 4 * r * m) (h : e - d ≠ 0) (hr : r ≠ 0) (hm : m ≠ 0) :
    (e + d) / (e - d) = (e + d) ^ 2 / (4 * (r * m)) := by
  have h4 : 4 * (r * m) = (e + d) * (e - d) := by linarith [mul_comm r m, sq_nonneg d, (by ring : (e + d) * (e - d) = e ^ 2 - d ^ 2)]
  have h5 : e + d ≠ 0 := by
    intro h0
    rw [h0, zero_mul] at h4
    exact (mul_ne_zero (by norm_num) (mul_ne_zero hr hm)) h4
  rw [h4]
  field_simp

/-- with the zeros v1 and v2 the subtracted line meets the bracket at both, and its integral splits into two simple poles -/
theorem two_poles (v v1 v2 n1 n2 : ℝ) (h : v2 - v1 ≠ 0) (h1 : v - v1 ≠ 0) (h2 : v - v2 ≠ 0) :
    (n1 + (n2 - n1) * ((v2 - v1) / (v2 - v1)) = n2) ∧
    (n1 + (n2 - n1) * ((v - v1) / (v2 - v1))) / ((v - v1) * (v - v2)) = (n1 / (v - v1) - n2 / (v - v2)) / (v1 - v2) := by
  have h3 : v1 - v2 ≠ 0 := by
    intro h0
    apply h
    linarith
  constructor
  · rw [div_self h]
    ring
  · field_simp
    ring

/-- the definition of the subtracted function solved for the box: J enters with a plus sign, and with the printed minus only for J = 0 -/
theorem inverted (j d0 c0 x : ℝ) (h : j = d0 - c0 - x) : (d0 = c0 + j + x) ∧ (d0 = c0 - j + x → j = 0) := by
  constructor
  · linarith
  · intro h1
    linarith

/-- T^2 and U^2 in the centre-of-mass system: their sum, and cos -> -cos exchanges them -/
theorem invariants (s m c : ℝ) :
    ((s - m) * (1 - c) / 2 + (s - m) * (1 + c) / 2 = s - m) ∧ ((s - m) * (1 - -c) / 2 = (s - m) * (1 + c) / 2) := by
  constructor <;> ring

/-- J(T6) and J(T6') of the paper's closed form, a = l^2(M/U)/2, b = l^2((M+T)/U), z = 3 zeta(2): one common denominator -/
theorem t6_sum (a b z p q : ℝ) (hp : p ≠ 0) (hq : q ≠ 0) :
    (a + z) / p + (a - b - z) / q = ((a + z) * q + (a - b - z) * p) / (p * q) := by
  field_simp

end PqcfJfun
