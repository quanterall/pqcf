namespace PqcfDecoding

/-- an edge of the decoding graph: its two ends and its weight; the vertex n is the boundary -/
abbrev Edge := ℕ × ℕ × ℕ

/-- how often the edges J meet the vertex x -/
def degree (J : List Edge) (x : ℕ) : ℕ :=
  (J.map fun e => (if e.1 = x then 1 else 0) + (if e.2.1 = x then 1 else 0)).sum
def weight (J : List Edge) : ℕ := (J.map fun e => e.2.2).sum
/-- J explains the syndrome T: every detector x < n is met an odd number of times exactly if it is in T -/
def Corrects (n : ℕ) (T : List ℕ) (J : List Edge) : Prop :=
  ∀ x < n, degree J x % 2 = if x ∈ T then 1 else 0
instance (n : ℕ) (T : List ℕ) (J : List Edge) : Decidable (Corrects n T J) := by unfold Corrects; infer_instance

/-- membership, in a form that Lean's kernel computes quickly -/
def mem (x : ℕ) : List ℕ → Bool
  | [] => false
  | y :: S => Nat.beq x y || mem x S
theorem mem_eq (x : ℕ) (S : List ℕ) : mem x S = decide (x ∈ S) := by
  induction S with
  | nil => simp [mem]
  | cons y S ih =>
    have b : Nat.beq x y = decide (x = y) := by
      cases h : Nat.beq x y with
      | false => exact (decide_eq_false (Nat.ne_of_beq_eq_false h)).symm
      | true => exact (decide_eq_true (Nat.eq_of_beq_eq_true h)).symm
    show (Nat.beq x y || mem x S) = decide (x ∈ y :: S)
    rw [b, ih, ← Bool.decide_or]
    simp only [List.mem_cons]

def crosses (S : List ℕ) (e : Edge) : Bool := mem e.1 S != mem e.2.1 S
def crossings (S : List ℕ) (J : List Edge) : ℕ := (J.map fun e => if crosses S e then 1 else 0).sum
/-- the numbers of the cuts that the edge leaves -/
def load (C : List (ℕ × List ℕ)) (e : Edge) : ℕ := (C.map fun c => if crosses c.2 e then c.1 else 0).sum
/-- a set of detectors with an odd number of those in T -/
def oddCut (n : ℕ) (T S : List ℕ) : Bool :=
  S.all (fun x => decide (x < n)) && decide S.Nodup && decide ((S.map fun x => if x ∈ T then 1 else 0).sum % 2 = 1)
def packing (n : ℕ) (T : List ℕ) (G : List Edge) (C : List (ℕ × List ℕ)) : Bool :=
  C.all (fun c => oddCut n T c.2) && G.all (fun e => Nat.ble (load C e) (2 * e.2.2))

theorem sum_ite_eq (a : ℕ) (S : List ℕ) (h : S.Nodup) :
    (S.map fun x => if a = x then 1 else 0).sum = if a ∈ S then 1 else 0 := by
  induction S with
  | nil => simp
  | cons b S ih =>
    have hb := (List.nodup_cons.mp h).1
    have i := ih (List.nodup_cons.mp h).2
    simp only [List.map_cons, List.sum_cons, i, List.mem_cons]
    by_cases e : a = b
    · subst e; simp [hb]
    · simp [e]

theorem sum_degree (S : List ℕ) (h : S.Nodup) (J : List Edge) :
    (S.map fun x => degree J x).sum % 2 = crossings S J % 2 := by
  induction J with
  | nil => simp [degree, crossings]
  | cons e J ih =>
    have d : (S.map fun x => degree (e :: J) x).sum
        = ((S.map fun x => if e.1 = x then 1 else 0).sum + (S.map fun x => if e.2.1 = x then 1 else 0).sum)
          + (S.map fun x => degree J x).sum := by
      rw [← List.sum_map_add, ← List.sum_map_add]
      simp [degree]
    have c : crossings S (e :: J) = (if crosses S e then 1 else 0) + crossings S J := by simp [crossings]
    rw [d, c, sum_ite_eq _ _ h, sum_ite_eq _ _ h, Nat.add_mod, ih, ← Nat.add_mod]
    unfold crosses
    rw [mem_eq, mem_eq]
    by_cases p : e.1 ∈ S <;> by_cases q : e.2.1 ∈ S <;> simp [p, q] <;> omega

theorem sum_mod (S : List ℕ) (f g : ℕ → ℕ) (h : ∀ x ∈ S, f x % 2 = g x % 2) :
    (S.map f).sum % 2 = (S.map g).sum % 2 := by
  induction S with
  | nil => rfl
  | cons a S ih =>
    have h1 := h a (by simp)
    have h2 := ih fun x hx => h x (by simp [hx])
    simp only [List.map_cons, List.sum_cons]
    omega

/-- every correction leaves an odd cut -/
theorem crossed (n : ℕ) (T S : List ℕ) (J : List Edge) (hS : oddCut n T S = true) (hJ : Corrects n T J) :
    1 ≤ crossings S J := by
  simp only [oddCut, Bool.and_eq_true, List.all_eq_true, decide_eq_true_eq] at hS
  obtain ⟨⟨h1, h2⟩, h3⟩ := hS
  have a := sum_degree S h2 J
  have b := sum_mod S (fun x => degree J x) (fun x => if x ∈ T then 1 else 0) (fun x hx => by
    have := hJ x (h1 x hx)
    simp only [this]
    split <;> rfl)
  omega

theorem load_sum (C : List (ℕ × List ℕ)) (J : List Edge) :
    (C.map fun c => c.1 * crossings c.2 J).sum = (J.map fun e => load C e).sum := by
  induction J with
  | nil => simp [crossings]
  | cons e J ih =>
    rw [List.map_cons, List.sum_cons, ← ih]
    unfold load
    rw [← List.sum_map_add]
    congr 1
    apply List.map_congr_left
    intro c _
    simp only [crossings, List.map_cons, List.sum_cons]
    split <;> ring

/-- weak duality: a packing of odd cuts bounds the weight of every correction made of the graph's edges -/
theorem bound (n : ℕ) (T : List ℕ) (G : List Edge) (C : List (ℕ × List ℕ)) (h : packing n T G C = true)
    (J : List Edge) (hG : ∀ e ∈ J, e ∈ G) (hJ : Corrects n T J) : (C.map fun c => c.1).sum ≤ 2 * weight J := by
  simp only [packing, Bool.and_eq_true, List.all_eq_true, Nat.ble_eq] at h
  obtain ⟨h1, h2⟩ := h
  calc (C.map fun c => c.1).sum ≤ (C.map fun c => c.1 * crossings c.2 J).sum := by
        apply List.sum_le_sum
        intro c hc
        exact Nat.le_mul_of_pos_right _ (crossed n T c.2 J (h1 c hc) hJ)
    _ = (J.map fun e => load C e).sum := load_sum C J
    _ ≤ (J.map fun e => 2 * e.2.2).sum := List.sum_le_sum fun e he => h2 e (hG e he)
    _ = 2 * weight J := by unfold weight; rw [← List.sum_map_mul_left]
