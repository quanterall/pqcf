%% Writes examples/lean/certificates/zonal.lean: pq_zonal's acceleration is the gradient of its potential, for degrees
%% 2 .. 8 and any axis K (phase M1 of satellite-swarm-eagents' math inventory). With u = (K . x)/r,
%%   r^-(n+1) P_n(u) = H_n / r^(2n+1),  H_n = r^n P_n(u) = sum_k p_k (K . x)^k (r^2)^((n-k)/2)   (a polynomial),
%%   r^(n-1) P_n'(u) = G_n = sum_k k p_k (K . x)^(k-1) (r^2)^((n-k)/2),
%% and pq_zonal's formula grad(r^-(n+1) P_n(u)) = r^-(n+2) (-(n+1) P_n(u) r^ + P_n'(u) (K - u r^)) is, times r^(2n+3),
%%   r^2 d_i H_n - (2n+1) H_n x_i = -(n+1) H_n x_i + G_n (r^2 K_i - (K . x) x_i)
%% a polynomial identity in x, y, z, K_x, K_y, K_z (no |K| = 1 needed), checked with Lean's formal partial derivative.
%% Run as geo.erl.
-module(zonal).
-export([write/1]).

write(Dir) ->
    ok = file:write_file(filename:join(Dir, "zonal.lean"), unicode:characters_to_binary(source())).

source() ->
    Ix = #{x => 0, y => 1, z => 2, kx => 3, ky => 4, kz => 5},
    X = [{sym, x}, {sym, y}, {sym, z}], K = [{sym, kx}, {sym, ky}, {sym, kz}],
    R2 = {add, [{pow, V, 2} || V <- X]},
    Kx = {add, [{mul, [A, B]} || {A, B} <- lists:zip(K, X)]},
    Thms = [begin
                P = legendre(N),
                H = {add, [{mul, [rat(C), {pow, Kx, Kk}, {pow, R2, (N - Kk) div 2}]} || {Kk, C} <- lists:enumerate(0, P), C =/= 0]},
                G = {add, [{mul, [rat(qmul({Kk, 1}, C)), {pow, Kx, Kk - 1}, {pow, R2, (N - Kk) div 2}]}
                           || {Kk, C} <- lists:enumerate(0, P), C =/= 0, Kk > 0]},
                [begin
                     Xi = lists:nth(I + 1, X), Ki = lists:nth(I + 1, K),
                     Rhs = {add, [{mul, [-(N + 1), H, Xi]}, {mul, [G, {add, [{mul, [R2, Ki]}, {mul, [-1, Kx, Xi]}]}]}]},
                     D = lcm_den({add, [H, Rhs]}),
                     Hs = term(scale(H, D), Ix),
                     Lhs = ["(.add (.mul (", term(R2, Ix), ") (dE ", integer_to_list(I), " (", Hs, "))) (.mul (.c (",
                            integer_to_list(-(2 * N + 1)), ")) (.mul (", Hs, ") (", term(Xi, Ix), "))))"],
                     ["theorem gradient_", integer_to_list(N), "_", integer_to_list(I), " (ρ : ℕ → ℚ) : eval ρ ", Lhs,
                      " = eval ρ (", term(scale(Rhs, D), Ix), ") :=\n  cert2 _ _ (by decide +kernel) ρ\n\n"]
                 end || I <- [0, 1, 2]]
            end || N <- lists:seq(2, 8)],
    ["/-!\n# Zonal terms about any axis: the acceleration is the gradient of the potential (PQCF pq_zonal, phase M1 of\n",
     "# satellite-swarm-eagents' math inventory; written by examples/lean/generators/zonal.erl)\n\n",
     "Variables: x, y, z = v 0, v 1, v 2; the axis K = v 3, v 4, v 5 (any vector). For n = 2 .. 8 and each component i:\n",
     "r² ∂_i H_n − (2n+1) H_n x_i = −(n+1) H_n x_i + G_n (r² K_i − (K·x) x_i), H_n = rⁿ P_n(u), G_n = rⁿ⁻¹ P_n'(u).\n-/\n\n",
     "set_option maxHeartbeats 0\n\nnamespace PqcfZonal\n\nopen PqcfCert\n\n",
     "/-- the formal partial derivative (sum, Leibniz and power rules) -/\n",
     "def dE (i : ℕ) : E → E\n  | .c _ => .c 0\n  | .v j => if j = i then .c 1 else .c 0\n",
     "  | .add a b => .add (dE i a) (dE i b)\n  | .mul a b => .add (.mul (dE i a) b) (.mul a (dE i b))\n",
     "  | .pow _ 0 => .c 0\n  | .pow a (k + 1) => .mul (.mul (.c (k + 1)) (.pow a k)) (dE i a)\n\n",
     Thms, "end PqcfZonal\n"].

%% P_n's coefficients [p_0 .. p_n] (rationals) by (k+1) P_(k+1) = (2k+1) u P_k - k P_(k-1)
legendre(N) ->
    {Ps, _} = lists:foldl(fun(Kk, {[Pk, Pk1 | _] = Acc, _}) ->
                                  Up = [0 | [qmul({2 * Kk + 1, 1}, C) || C <- Pk]],
                                  Next = [qdiv(qsub(at(Up, I), qmul({Kk, 1}, at(Pk1, I))), {Kk + 1, 1}) || I <- lists:seq(0, Kk + 1)],
                                  {[Next | Acc], ok}
                          end, {[[0, 1], [1]], ok}, lists:seq(1, N - 1)),
    hd(Ps).

term(E, Ix) -> pq_lean:cert_term(E, Ix).
scale(E, D) -> {ok, C} = pq_symbolic:canonicalise({mul, [D, E]}), C.
lcm_den(E) -> {ok, C} = pq_symbolic:canonicalise(E), dens(C, 1).
dens({rat, _, D}, A) -> lcm(A, D);
dens(T, A) when is_tuple(T) -> lists:foldl(fun dens/2, A, tuple_to_list(T));
dens(L, A) when is_list(L) -> lists:foldl(fun dens/2, A, L);
dens(_, A) -> A.
rat({A, B}) -> {rat, A, B};
rat(A) -> A.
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
