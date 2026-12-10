%% Writes examples/lean/certificates/zonal.lean: pq_zonal's acceleration is the gradient of its potential, for every
%% degree n and any axis K (phase M1 of satellite-swarm-eagents' math inventory). With u = (K . x)/r,
%%   r^-(n+1) P_n(u) = H_n / r^(2n+1),  H_n = r^n P_n(u) = sum_k p_k (K . x)^k (r^2)^j,  k + 2j = n   (a polynomial),
%%   r^(n-1) P_n'(u) = G_n = sum_k k p_k (K . x)^(k-1) (r^2)^j,
%% and pq_zonal's formula grad(r^-(n+1) P_n(u)) = r^-(n+2) (-(n+1) P_n(u) r^ + P_n'(u) (K - u r^)) is, times r^(2n+3),
%%   r^2 d_i H_n - (2n+1) H_n x_i = -(n+1) H_n x_i + G_n (r^2 K_i - (K . x) x_i).
%% The identity is linear in H_n, and holds term by term whenever k + 2j = n (the x_i terms cancel since
%% 2j + k - n = 0), so Lean proves it once for all n and all coefficients, with the formal partial derivative; the
%% instances n = 2 .. 8 carry pq_zonal's Legendre coefficients (times the common denominator).
%% (An earlier version expanded each degree into monomials; degrees 7 and 8 exceeded the kernel's recursion depth.)
%% Run as geo.erl.
-module(zonal).
-export([write/1]).

write(Dir) ->
    ok = file:write_file(filename:join(Dir, "zonal.lean"), unicode:characters_to_binary(source())).

source() ->
    Insts = [begin
                 P = legendre(N),
                 D = lists:foldl(fun(C, A) -> lcm(A, element(2, qq(C))) end, 1, P),
                 L0 = [["(", integer_to_list(element(1, qq(qmul(C, {D, 1})))), ", ", integer_to_list(K), ", ",
                       integer_to_list((N - K) div 2), ")"] || {K, C} <- lists:enumerate(0, P), C =/= 0],
                 Ls = ["[", lists:join(", ", L0), "]"],
                 ["/-- n = ", integer_to_list(N), ": ", integer_to_list(D), " H_", integer_to_list(N),
                  " with P_", integer_to_list(N), "'s coefficients (p_k, k, j) -/
",
                  "theorem gradient_", integer_to_list(N), " (ρ : ℕ → ℚ) (i : ℕ) (hi : i < 3) :
",
                  "    eval ρ (lhs ", integer_to_list(N), " (H ", Ls, ") i) = ",
                  "eval ρ (rhs ", integer_to_list(N), " (H ", Ls, ") (G ", Ls, ") i) :=
",
                  "  gradient ρ ", integer_to_list(N), " _ (by decide) i hi

"]
             end || N <- lists:seq(2, 8)],
    ["/-!\n# Zonal terms about any axis: the acceleration is the gradient of the potential (PQCF pq_zonal, phase M1 of\n",
     "# satellite-swarm-eagents' math inventory; written by examples/lean/generators/zonal.erl)\n\n",
     "Variables: x, y, z = v 0, v 1, v 2; the axis K = v 3, v 4, v 5 (any vector). For every n, every H = Σ p (K·x)^k (r²)^j\n",
     "with k + 2j = n, G = Σ k p (K·x)^(k−1) (r²)^j, and each component i:\n",
     "r² ∂_i H − (2n+1) H x_i = −(n+1) H x_i + G (r² K_i − (K·x) x_i).\n",
     "With H = rⁿ P_n(u) and G = rⁿ⁻¹ P_n'(u) this is pq_zonal's acceleration = the gradient of its potential.\n-/\n\n",
     "set_option maxHeartbeats 0\n\nnamespace PqcfZonal\n\nopen PqcfCert\n\n",
     "/-- the formal partial derivative (sum, Leibniz and power rules) -/\n",
     "def dE (i : ℕ) : E → E\n  | .c _ => .c 0\n  | .v j => if j = i then .c 1 else .c 0\n",
     "  | .add a b => .add (dE i a) (dE i b)\n  | .mul a b => .add (.mul (dE i a) b) (.mul a (dE i b))\n",
     "  | .pow _ 0 => .c 0\n  | .pow a (k + 1) => .mul (.mul (.c (k + 1)) (.pow a k)) (dE i a)\n\n",
     "/-- K·x and r² -/\n",
     "def Kx : E := .add (.add (.mul (.v 3) (.v 0)) (.mul (.v 4) (.v 1))) (.mul (.v 5) (.v 2))\n",
     "def R2 : E := .add (.add (.pow (.v 0) 2) (.pow (.v 1) 2)) (.pow (.v 2) 2)\n",
     "def T (k j : ℕ) : E := .mul (.pow Kx k) (.pow R2 j)\n\n",
     "/-- H and G from a list of terms (p, k, j) -/\n",
     "def H : List (ℤ × ℕ × ℕ) → E\n  | [] => .c 0\n  | (p, k, j) :: l => .add (.mul (.c p) (T k j)) (H l)\n",
     "def G : List (ℤ × ℕ × ℕ) → E\n  | [] => .c 0\n",
     "  | (p, k, j) :: l => .add (.mul (.c (p * k)) (.mul (.pow Kx (k - 1)) (.pow R2 j))) (G l)\n\n",
     "/-- the two sides, times r^(2n+3) -/\n",
     "def lhs (n : ℕ) (h : E) (i : ℕ) : E := .add (.mul R2 (dE i h)) (.mul (.c (-(2 * n + 1))) (.mul h (.v i)))\n",
     "def rhs (n : ℕ) (h g : E) (i : ℕ) : E :=\n",
     "  .add (.mul (.c (-(n + 1))) (.mul h (.v i))) (.mul g (.add (.mul R2 (.v (i + 3))) (.mul (.c (-1)) (.mul Kx (.v i)))))\n\n",
     "section\nvariable {R : Type*} [CommRing R] (ρ : ℕ → R)\n\n",
     "theorem dE_Kx (i : ℕ) (hi : i < 3) : eval ρ (dE i Kx) = ρ (i + 3) := by\n",
     "  interval_cases i <;> simp [dE, Kx, eval]\n\n",
     "theorem dE_R2 (i : ℕ) (hi : i < 3) : eval ρ (dE i R2) = 2 * ρ i := by\n",
     "  interval_cases i <;> simp [dE, R2, eval] <;> ring\n\n",
     "/-- one term: holds because 2j + k − n = 0 -/\n",
     "theorem term (i : ℕ) (hi : i < 3) (k j : ℕ) :\n",
     "    eval ρ R2 * eval ρ (dE i (T k j)) - (2 * ((k : R) + 2 * j) + 1) * eval ρ (T k j) * ρ i\n",
     "      = -(((k : R) + 2 * j) + 1) * eval ρ (T k j) * ρ i\n",
     "        + (k * eval ρ Kx ^ (k - 1) * eval ρ R2 ^ j) * (eval ρ R2 * ρ (i + 3) - eval ρ Kx * ρ i) := by\n",
     "  rcases k with _ | k <;> rcases j with _ | j <;>\n",
     "    simp [T, dE, eval, dE_Kx ρ i hi, dE_R2 ρ i hi] <;> ring\n\n",
     "/-- every degree n, every list of terms with k + 2j = n: the sum, by induction -/\n",
     "theorem gradient (n : ℕ) (l : List (ℤ × ℕ × ℕ)) (hl : ∀ t ∈ l, t.2.1 + 2 * t.2.2 = n) (i : ℕ) (hi : i < 3) :\n",
     "    eval ρ (lhs n (H l) i) = eval ρ (rhs n (H l) (G l) i) := by\n",
     "  induction l with\n",
     "  | nil => simp [lhs, rhs, H, G, dE, eval]\n",
     "  | cons t l ih =>\n",
     "    obtain ⟨p, k, j⟩ := t\n",
     "    have hn : k + 2 * j = n := hl (p, k, j) (by simp)\n",
     "    have ih' := ih (fun t ht => hl t (by simp [ht]))\n",
     "    have ht := term ρ i hi k j\n",
     "    subst hn\n",
     "    simp only [lhs, rhs, H, G, dE, eval] at ih' ⊢\n",
     "    push_cast at ih' ht ⊢\n",
     "    linear_combination ih' + (p : R) * ht\n\n",
     "end\n\n", Insts, "end PqcfZonal\n"].

%% P_n's coefficients [p_0 .. p_n] (rationals) by (k+1) P_(k+1) = (2k+1) u P_k - k P_(k-1)
legendre(N) ->
    {Ps, _} = lists:foldl(fun(Kk, {[Pk, Pk1 | _] = Acc, _}) ->
                                  Up = [0 | [qmul({2 * Kk + 1, 1}, C) || C <- Pk]],
                                  Next = [qdiv(qsub(at(Up, I), qmul({Kk, 1}, at(Pk1, I))), {Kk + 1, 1}) || I <- lists:seq(0, Kk + 1)],
                                  {[Next | Acc], ok}
                          end, {[[0, 1], [1]], ok}, lists:seq(1, N - 1)),
    hd(Ps).

at(L, I) when I < length(L) -> lists:nth(I + 1, L);
at(_, _) -> 0.
qq(A) when is_integer(A) -> {A, 1};
qq(Q) -> Q.
norm({A, B}) -> G = gcd(abs(A), B), case B div G of 1 -> A div G; D -> {A div G, D} end.
qadd(X, Y) -> {A, B} = qq(X), {C, D} = qq(Y), norm({A * D + C * B, B * D}).
qsub(X, Y) -> {C, D} = qq(Y), qadd(X, {-C, D}).
qmul(X, Y) -> {A, B} = qq(X), {C, D} = qq(Y), norm({A * C, B * D}).
qdiv(X, Y) -> {A, B} = qq(X), {C, D} = qq(Y), norm(case B * C < 0 of true -> {-A * D, -B * C}; false -> {A * D, B * C} end).
gcd(A, 0) -> max(A, 1);
gcd(A, B) -> gcd(B, A rem B).
lcm(A, B) -> A * B div gcd(A, B).
