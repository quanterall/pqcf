/-!
# Central charges and critical dimensions (PQCF pq_worldsheet, plan BR7; certification L1)

The c-number of [L_m, L_-m] for a free bc or βγ system of weight λ is a finite sum of double contractions
(pq_worldsheet:dc/3). It is recomputed here in Lean's kernel, by the same definition, and equals (c/12)(m³ − m)
with the published central charges; from them the critical dimensions 26 and 10 follow.
-/

namespace PqcfWorldsheet

/-- the modes n ∈ ℤ − λ in a window of radius r, as rationals -/
def modes (lam : ℚ) (r : ℕ) : List ℚ :=
  (List.range (2 * r + 1)).map (fun i => (i : ℚ) - r + (- lam - ⌊- lam⌋))

/-- ⟨⟨L_m L_n⟩⟩ for a bc (sign 1) or βγ (sign −1) system of weight λ: Σ_{p,r} ⟨b_p c_s⟩⟨c_q b_r⟩ (λm − p)(λn − r),
q = m − p, s = n − r; b_p kills the vacuum for p > −λ, c_q for q > λ − 1 -/
def dc (sign : ℚ) (lam : ℚ) (m n : ℤ) : ℚ :=
  let ms := modes lam (Int.natAbs m + Int.natAbs n + 3)
  (ms.map (fun p => (ms.map (fun r =>
      let q := (m : ℚ) - p
      let s := (n : ℚ) - r
      if p + s = 0 ∧ p > -lam ∧ q + r = 0 ∧ q > lam - 1 then sign * ((lam * m - p) * (lam * n - r)) else 0)).sum)).sum

/-- the c-number of [L_m, L_-m] -/
def central (sign lam : ℚ) (m : ℤ) : ℚ := dc sign lam m (-m) - dc sign lam (-m) m

/-- c from m = 2: A(2) = (c/12) * 6 -/
def c2 (sign lam : ℚ) : ℚ := central sign lam 2 * 2

/-- the free boson: ⟨⟨L_m L_n⟩⟩ = (1/4) Σ_{k,l} (⟨a_{m−k} a_{n−l}⟩⟨a_k a_l⟩ + ⟨a_{m−k} a_l⟩⟨a_k a_{n−l}⟩) -/
def ct (x y : ℤ) : ℚ := if x > 0 ∧ x + y = 0 then x else 0
def dcBoson (m n : ℤ) : ℚ :=
  let r : ℕ := Int.natAbs m + Int.natAbs n + 2
  let ks := (List.range (2 * r + 1)).map (fun i => (i : ℤ) - r)
  (ks.map (fun k => (ks.map (fun l => ct (m - k) (n - l) * ct k l + ct (m - k) l * ct k (n - l))).sum)).sum / 4
def cBoson : ℚ := (dcBoson 2 (-2) - dcBoson (-2) 2) * 2

theorem boson : cBoson = 1 := by decide +kernel
theorem bc_ghosts : c2 1 2 = -26 := by decide +kernel
theorem betagamma_ghosts : c2 (-1) (3/2) = 11 := by decide +kernel
theorem complex_fermion : c2 1 (1/2) = 1 := by decide +kernel
/-- the m = 3 and m = 4 commutators agree with (c/12)(m³ − m) -/
theorem bc_cubic : central 1 2 3 = -26 / 12 * 24 ∧ central 1 2 4 = -26 / 12 * 60 := by decide +kernel

/-- critical dimensions: D c_boson + c_bc = 0 and D (c_boson + c_fermion/2) + c_bc + c_βγ = 0 -/
theorem bosonic_string : 26 * cBoson + c2 1 2 = 0 := by decide +kernel
theorem superstring : 10 * (cBoson + c2 1 (1/2) / 2) + c2 1 2 + c2 (-1) (3/2) = 0 := by decide +kernel

/-! The Gaussian matrix model: ⟨tr M^(2k)⟩ as a polynomial in N, coefficient lists [c_0, c_1, ..] of N^j.
By the Harer-Zagier recursion, and by counting the faces of every Wick pairing of 2k half-edges around a vertex. -/

def polyAdd (a b : List ℕ) : List ℕ :=
  (List.range (max a.length b.length)).map (fun i => a.getD i 0 + b.getD i 0)

/-- (k+1) C_k = (4k − 2) N C_(k−1) + (k−1)(2k−1)(2k−3) C_(k−2), C_0 = N, C_1 = N² -/
def hz : ℕ → List ℕ
  | 0 => [0, 1]
  | 1 => [0, 0, 1]
  | k + 2 =>
    let a := (0 :: hz (k + 1)).map (· * (4 * (k + 2) - 2))
    let b := (hz k).map (· * ((k + 1) * (2 * (k + 2) - 1) * (2 * (k + 2) - 3)))
    (polyAdd a b).map (· / (k + 3))

/-- all pairings of a list (each as a list of pairs); fuel = the list's length bounds the recursion -/
def pairingsF : ℕ → List ℕ → List (List (ℕ × ℕ))
  | _, [] => [[]]
  | 0, _ => []
  | f + 1, a :: rest => rest.flatMap (fun b => (pairingsF f (rest.erase b)).map (fun p => (a, b) :: p))

def pairings (l : List ℕ) : List (List (ℕ × ℕ)) := pairingsF l.length l

def partner (p : List (ℕ × ℕ)) (i : ℕ) : ℕ :=
  match p.find? (fun ab => ab.1 = i ∨ ab.2 = i) with
  | some (a, b) => if a = i then b else a
  | none => i

/-- the faces of a pairing: the cycles of i ↦ partner(i) + 1 (mod 2k) on 0 .. 2k−1 -/
def faces (k : ℕ) (p : List (ℕ × ℕ)) : ℕ :=
  let f := fun i => (partner p i + 1) % (2 * k)
  let orbit := fun s => (List.range (2 * k)).foldl (fun (acc : List ℕ × ℕ) _ =>
      let x := f acc.2; if x ∈ acc.1 then acc else (x :: acc.1, x)) ([s], s)
  ((List.range (2 * k)).foldl (fun (acc : List ℕ × ℕ) i =>
      if i ∈ acc.1 then acc else (acc.1 ++ (orbit i).1, acc.2 + 1)) ([], 0)).2

def ribbons (k : ℕ) : List ℕ :=
  (pairings (List.range (2 * k))).foldl (fun acc p =>
    let j := faces k p; polyAdd acc ((List.replicate j 0) ++ [1])) []

theorem harer_zagier_equals_ribbons : ∀ k ∈ [1, 2, 3, 4], hz k = ribbons k := by decide +kernel
theorem planar_catalan : (List.range 8).map (fun k => (hz (k + 1)).getD (k + 2) 0) = [1, 2, 5, 14, 42, 132, 429, 1430] := by
  decide +kernel

end PqcfWorldsheet
