/-!
# Integrator tableaux and Yoshida's composition (PQCF pq_integrators, phase M1 of satellite-swarm-eagents' math
# inventory)

The Butcher tableaux pq_integrators:tableau/1 exports, checked against the order conditions (J. C. Butcher, Numerical
Methods for Ordinary Differential Equations): RK4 to order 4; Dormand-Prince's 5th-order weights to order 5 and its
embedded 4th-order weights to order 4; the row sums c_i = Σ_j a_ij. And Yoshida's weights w1 = 1/(2 − 2^(1/3)),
w0 = −2^(1/3)/(2 − 2^(1/3)): w0 + 2 w1 = 1 and w0³ + 2 w1³ = 0, from c³ = 2 alone.
-/

namespace PqcfIntegrators

/-- a tableau: A (lower triangle, as full rows), b, c -/
structure Tab where
  a : List (List ℚ)
  b : List ℚ
  c : List ℚ

def get (l : List ℚ) (i : ℕ) : ℚ := l.getD i 0
def aij (t : Tab) (i j : ℕ) : ℚ := get (t.a.getD i []) j
def s (t : Tab) : ℕ := t.b.length
def sum (n : ℕ) (f : ℕ → ℚ) : ℚ := ((List.range n).map f).sum

/-- the order conditions up to order 5 (the 17 rooted trees) -/
def conds (t : Tab) : List ℚ :=
  let n := s t
  let b := get t.b
  let c := get t.c
  let a := aij t
  let ac := fun i => sum n (fun j => a i j * c j)                -- Σ_j a_ij c_j
  let ac2 := fun i => sum n (fun j => a i j * c j ^ 2)
  let aac := fun i => sum n (fun j => a i j * ac j)
  let ac3 := fun i => sum n (fun j => a i j * c j ^ 3)
  let acac := fun i => sum n (fun j => a i j * c j * ac j)
  let aac2 := fun i => sum n (fun j => a i j * ac2 j)
  let aaac := fun i => sum n (fun j => a i j * aac j)
  [sum n b - 1,
   sum n (fun i => b i * c i) - 1/2,
   sum n (fun i => b i * c i ^ 2) - 1/3, sum n (fun i => b i * ac i) - 1/6,
   sum n (fun i => b i * c i ^ 3) - 1/4, sum n (fun i => b i * c i * ac i) - 1/8,
   sum n (fun i => b i * ac2 i) - 1/12, sum n (fun i => b i * aac i) - 1/24,
   sum n (fun i => b i * c i ^ 4) - 1/5, sum n (fun i => b i * c i ^ 2 * ac i) - 1/10,
   sum n (fun i => b i * c i * ac2 i) - 1/15, sum n (fun i => b i * c i * aac i) - 1/30,
   sum n (fun i => b i * ac i ^ 2) - 1/20, sum n (fun i => b i * ac3 i) - 1/20,
   sum n (fun i => b i * acac i) - 1/40, sum n (fun i => b i * aac2 i) - 1/60,
   sum n (fun i => b i * aaac i) - 1/120]

def rowSums (t : Tab) : List ℚ := (List.range (s t)).map (fun i => sum (s t) (fun j => aij t i j) - get t.c i)

def rk4 : Tab := ⟨[[], [1/2], [0, 1/2], [0, 0, 1]], [1/6, 1/3, 1/3, 1/6], [0, 1/2, 1/2, 1]⟩

def dpA : List (List ℚ) :=
  [[], [1/5], [3/40, 9/40], [44/45, -56/15, 32/9], [19372/6561, -25360/2187, 64448/6561, -212/729],
   [9017/3168, -355/33, 46732/5247, 49/176, -5103/18656], [35/384, 0, 500/1113, 125/192, -2187/6784, 11/84]]
def dpC : List ℚ := [0, 1/5, 3/10, 4/5, 8/9, 1, 1]
def dp5 : Tab := ⟨dpA, [35/384, 0, 500/1113, 125/192, -2187/6784, 11/84, 0], dpC⟩
def dp4 : Tab := ⟨dpA, [5179/57600, 0, 7571/16695, 393/640, -92097/339200, 187/2100, 1/40], dpC⟩

theorem rk4_order4 : (conds rk4).take 8 = List.replicate 8 0 ∧ rowSums rk4 = List.replicate 4 0 := by decide +kernel
theorem dopri_order5 : conds dp5 = List.replicate 17 0 ∧ rowSums dp5 = List.replicate 7 0 := by decide +kernel
theorem dopri_embedded_order4 : (conds dp4).take 8 = List.replicate 8 0 := by decide +kernel
/-- the embedded weights are not of order 5 (else there would be no error estimate) -/
theorem dopri_embedded_not5 : conds dp4 ≠ List.replicate 17 0 := by decide +kernel

/-- Yoshida's fourth-order composition: with c³ = 2 (c = 2^(1/3)) and c ≠ 2 -/
theorem yoshida (c : ℝ) (hc : c ^ 3 = 2) (h2 : (2 : ℝ) - c ≠ 0) :
    let w1 := 1 / (2 - c); let w0 := -c / (2 - c)
    w0 + 2 * w1 = 1 ∧ w0 ^ 3 + 2 * w1 ^ 3 = 0 := by
  constructor
  · field_simp; ring
  · field_simp; rw [show (-c) ^ 3 = -(c ^ 3) by ring, hc]; ring

end PqcfIntegrators
