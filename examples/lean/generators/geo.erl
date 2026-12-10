%% Writes examples/lean/certificates/geopotential.lean: the certificates of pq_geopotential (request from
%% satellite-swarm-eagents, phase G1) for n, m =< 8 (and the normalised recurrence's coefficients for n =< 70):
%%   1. Rodrigues -> q_nm: d^m/dt^m of P_n = (1/(2^n n!)) d^n/dt^n (t^2 - 1)^n equals the recurrence's q_nm
%%      (q_mm = (2m-1)!!, q_nm = ((2n-1) t q_(n-1,m) - (n+m-1) q_(n-2,m)) / (n-m)), recomputed in Lean over coefficient lists;
%%   2. Legendre -> h, g: h_nm = Re(x + iy)^m * Q_nm and g_nm = Im(x + iy)^m * Q_nm, Q_nm = r^(n-m) q_nm(z/r) written in
%%      z and r^2 = x^2 + y^2 + z^2 (polynomial identities);
%%   3. the gradient: for each term, r^2 d(h)/dx_i - (2n+1) h x_i equals the Cunningham combination of the degree n+1
%%      polynomials (Montenbruck and Gill 3.33), for the C and the S parts and each component (polynomial identities with
%%      Lean's own formal partial derivative);
%%   4. the normalised recurrence: the squares of its square-root coefficients equal the ratios of the normalisation
%%      factors N_nm^2 = (2 - delta_0m)(2n+1)(n-m)!/(n+m)!, n =< 70 (exact rationals).
%% Run from the repository root (pq compiled):
%%   erlc -o /tmp examples/lean/generators/geo.erl && erl -noshell -pa _build/default/lib/*/ebin -pa /tmp \
%%     -eval 'geo:write("examples/lean/certificates"), halt().'
-module(geo).
-export([write/1]).

-define(N, 8).

write(Dir) ->
    ok = file:write_file(filename:join(Dir, "geopotential.lean"), unicode:characters_to_binary(source())).

source() ->
    H = pq_geopotential:harmonic_polys(?N + 1),
    Q = q_polys(?N),
    ["/-!\n# The Earth's gravity field: Legendre functions, the harmonic polynomials and the gradient\n",
     "(PQCF pq_geopotential, phase G1 of the request from satellite-swarm-eagents; written by\n",
     "examples/lean/generators/geo.erl)\n\n",
     "V_nm + i W_nm = (R/r)^(n+1) P_nm(sin φ) e^(imλ) = R^(n+1) (h_nm + i g_nm) / r^(2n+1). Certified for n, m ≤ 8:\n",
     "the recurrence's Legendre polynomials are Rodrigues's (1), h and g are the Legendre functions in Cartesian form (2),\n",
     "and the Cunningham recursion's acceleration is the gradient of each term of the potential (3); and for n ≤ 70 the\n",
     "normalised recurrence's coefficients (4).\n-/\n\n",
     "set_option maxHeartbeats 0\n\nnamespace PqcfGeo\n\nopen PqcfCert\n\n",
     part1(Q), part4(), dE_def(), part2(H, Q), part3(H),
     "end PqcfGeo\n"].

%%% 1. Rodrigues against the recurrence, over coefficient lists

%% q_nm as coefficient lists [c_0, c_1, ..] of t (rationals)
q_polys(N) ->
    lists:foldl(fun(M, Acc) ->
                        Qmm = [dfact(2 * M - 1)],
                        A1 = Acc#{{M, M} => Qmm},
                        lists:foldl(fun(Nn, A) ->
                                            P1 = maps:get({Nn - 1, M}, A), P2 = maps:get({Nn - 2, M}, A, []),
                                            Tp = [0 | [qmul(C, {2 * Nn - 1, 1}) || C <- P1]],
                                            A#{{Nn, M} => trim([qdiv(qsub(at(Tp, I), qmul(at(P2, I), {Nn + M - 1, 1})), {Nn - M, 1})
                                                                || I <- lists:seq(0, max(length(Tp), length(P2)) - 1)])}
                                    end, A1, lists:seq(M + 1, N))
                end, #{}, lists:seq(0, N)).

part1(Q) ->
    Pairs = [{N, M} || N <- lists:seq(0, ?N), M <- lists:seq(0, N)],
    ["/-! ## 1. Rodrigues's formula against the recurrence (coefficient lists over ℚ) -/\n\n",
     "def trim (p : List ℚ) : List ℚ := (p.reverse.dropWhile (· = 0)).reverse\n",
     "def padd (p q : List ℚ) : List ℚ := (List.range (max p.length q.length)).map (fun i => p.getD i 0 + q.getD i 0)\n",
     "def pmul (p q : List ℚ) : List ℚ :=\n",
     "  (List.range (p.length + q.length - 1)).map (fun k => ((List.range (k + 1)).map (fun i => p.getD i 0 * q.getD (k - i) 0)).sum)\n",
     "def ppow (p : List ℚ) : ℕ → List ℚ\n  | 0 => [1]\n  | k + 1 => pmul p (ppow p k)\n",
     "def pder (p : List ℚ) : List ℚ := (List.range (p.length - 1)).map (fun i => ((i + 1 : ℕ) : ℚ) * p.getD (i + 1) 0)\n",
     "def pders (p : List ℚ) : ℕ → List ℚ\n  | 0 => p\n  | k + 1 => pder (pders p k)\n",
     "/-- Rodrigues: P_n = (1 / (2^n n!)) dⁿ/dtⁿ (t² − 1)ⁿ -/\n",
     "def rodrigues (n : ℕ) : List ℚ := (pders (ppow [-1, 0, 1] n) n).map (· / ((2 ^ n * n.factorial : ℕ) : ℚ))\n",
     "/-- the recurrence's q_nm, as pq_geopotential's polynomial form computes them -/\n",
     "def q : ℕ → ℕ → List ℚ\n",
     [["  | ", integer_to_list(N), ", ", integer_to_list(M), " => ", qlist(maps:get({N, M}, Q)), "\n"] || {N, M} <- Pairs],
     "  | _, _ => []\n\n",
     "theorem rodrigues_eq_recurrence : ∀ nm ∈ ", pairs_lean(Pairs), ",\n",
     "    trim (pders (rodrigues nm.1) nm.2) = q nm.1 nm.2 := by decide +kernel\n\n"].

%%% 4. The normalised recurrence's coefficients

part4() ->
    ["/-! ## 4. The normalised recurrence: its square-root coefficients squared are ratios of normalisation factors -/\n\n",
     "/-- N_nm² = (2 − δ₀ₘ)(2n+1)(n−m)!/(n+m)! -/\n",
     "def nsq (n m : ℕ) : ℚ := ((if m = 0 then 1 else 2) * (2 * n + 1) * (n - m).factorial : ℕ) / ((n + m).factorial : ℕ)\n\n",
     "/-- P̄_nm = a T P̄_(n−1,m) − b P̄_(n−2,m) with a² = (2n−1)(2n+1)/((n−m)(n+m)) and\n",
     "b² = (2n+1)(n+m−1)(n−m−1)/((n−m)(n+m)(2n−3)) is P_nm = ((2n−1) t P_(n−1,m) − (n+m−1) P_(n−2,m))/(n−m) normalised:\n",
     "a = (N_nm/N_(n−1,m)) (2n−1)/(n−m), b = (N_nm/N_(n−2,m)) (n+m−1)/(n−m); n ≤ 70 -/\n",
     "theorem normalised_recurrence :\n",
     "    ∀ n ∈ List.range 71, ∀ m ∈ List.range 71, m + 2 ≤ n →\n",
     "      (nsq n m / nsq (n - 1) m) * ((2 * n - 1 : ℕ) / (n - m : ℕ) : ℚ) ^ 2 = ((2 * n - 1) * (2 * n + 1) : ℕ) / ((n - m) * (n + m) : ℕ) ∧\n",
     "      (nsq n m / nsq (n - 2) m) * ((n + m - 1 : ℕ) / (n - m : ℕ) : ℚ) ^ 2 =\n",
     "        ((2 * n + 1) * (n + m - 1) * (n - m - 1) : ℕ) / ((n - m) * (n + m) * (2 * n - 3) : ℕ) := by decide +kernel\n\n",
     "/-- the sectorial and first off-sectorial steps: P̄_11 = √3 u, P̄_mm = √((2m+1)/(2m)) u P̄_(m−1,m−1),\n",
     "P̄_(m+1,m) = √(2m+3) t P̄_mm, from P_mm = (2m−1) u P_(m−1,m−1) and P_(m+1,m) = (2m+1) t P_mm -/\n",
     "theorem normalised_sectorial :\n",
     "    nsq 1 1 / nsq 0 0 = 3 ∧\n",
     "    (∀ m ∈ List.range 71, 2 ≤ m → nsq m m / nsq (m - 1) (m - 1) * ((2 * m - 1 : ℕ) : ℚ) ^ 2 = ((2 * m + 1 : ℕ) : ℚ) / ((2 * m : ℕ) : ℚ)) ∧\n",
     "    (∀ m ∈ List.range 70, nsq (m + 1) m / nsq m m * ((2 * m + 1 : ℕ) : ℚ) ^ 2 = ((2 * m + 3 : ℕ) : ℚ)) := by decide +kernel\n\n"].

%%% The formal partial derivative of a PqcfCert expression

dE_def() ->
    ["/-! The formal partial derivative of a polynomial expression in variable i: the sum, Leibniz and power rules\n",
     "(for polynomials the formal derivative is the derivative) -/\n\n",
     "def dE (i : ℕ) : E → E\n",
     "  | .c _ => .c 0\n",
     "  | .v j => if j = i then .c 1 else .c 0\n",
     "  | .add a b => .add (dE i a) (dE i b)\n",
     "  | .mul a b => .add (.mul (dE i a) b) (.mul a (dE i b))\n",
     "  | .pow _ 0 => .c 0\n",
     "  | .pow a (k + 1) => .mul (.mul (.c (k + 1)) (.pow a k)) (dE i a)\n\n"].

%%% 2. h, g against the Legendre polynomials

part2(H, Q) ->
    X = {sym, x}, Y = {sym, y}, Z = {sym, z},
    R2 = {add, [{pow, X, 2}, {pow, Y, 2}, {pow, Z, 2}]},
    Thms = [begin
                {Hp, Gp} = maps:get({N, M}, H),
                Qnm = maps:get({N, M}, Q),
                % Q_nm = sum_k q_k z^k (r^2)^((n-m-k)/2), only k of the parity of n - m
                Qh = {add, [{mul, [rat(C), {pow, Z, K}, {pow, R2, (N - M - K) div 2}]}
                            || {K, C} <- lists:enumerate(0, Qnm), C =/= 0, C =/= {0, 1}]},
                Re = {add, [{mul, [binom(M, J) * sgn(J div 2), {pow, X, M - J}, {pow, Y, J}]} || J <- lists:seq(0, M, 2)]},
                Im = {add, [{mul, [binom(M, J) * sgn((J - 1) div 2), {pow, X, M - J}, {pow, Y, J}]} || J <- lists:seq(1, M, 2)]},
                Name = io_lib:format("legendre_~b_~b", [N, M]),
                [ident(Name ++ "_h", poly_ast(Hp), {mul, [Re, Qh]}),
                 case M of 0 -> []; _ -> ident(Name ++ "_g", poly_ast(Gp), {mul, [Im, Qh]}) end]
            end || N <- lists:seq(0, ?N), M <- lists:seq(0, N)],
    ["/-! ## 2. h_nm = Re(x + iy)^m Q_nm, g_nm = Im(x + iy)^m Q_nm, Q_nm(z, r²) = rⁿ⁻ᵐ q_nm(z/r)\n",
     "(variables: x = v 0, y = v 1, z = v 2) -/\n\n", Thms].

%%% 3. The gradient

part3(H) ->
    X = {sym, x}, Y = {sym, y}, Z = {sym, z},
    R2 = {add, [{pow, X, 2}, {pow, Y, 2}, {pow, Z, 2}]},
    Xs = [X, Y, Z],
    Get = fun(N, M, Which) -> case maps:find({N, M}, H) of
                                  {ok, {Hp, Gp}} -> poly_ast(case Which of h -> Hp; g -> Gp end);
                                  error -> 0
                              end end,
    Thms = [begin
                F = fact(N - M + 2) div fact(N - M),
                Hn = fun(K) -> Get(N + 1, K, h) end, Gn = fun(K) -> Get(N + 1, K, g) end,
                Half = {rat, 1, 2},
                % the C part (the term C h) and the S part (S g): Montenbruck and Gill 3.33 without GM/R^2
                {Cx, Cy, Cz} = case M of
                                   0 -> {{mul, [-1, Hn(1)]}, {mul, [-1, Gn(1)]}, {mul, [-(N + 1), Hn(0)]}};
                                   _ -> {{mul, [Half, {add, [{mul, [-1, Hn(M + 1)]}, {mul, [F, Hn(M - 1)]}]}]},
                                         {mul, [Half, {add, [{mul, [-1, Gn(M + 1)]}, {mul, [-F, Gn(M - 1)]}]}]},
                                         {mul, [-(N - M + 1), Hn(M)]}}
                               end,
                {Sx, Sy, Sz} = {{mul, [Half, {add, [{mul, [-1, Gn(M + 1)]}, {mul, [F, Gn(M - 1)]}]}]},
                                {mul, [Half, {add, [Hn(M + 1), {mul, [F, Hn(M - 1)]}]}]},
                                {mul, [-(N - M + 1), Gn(M)]}},
                Name = io_lib:format("gradient_~b_~b", [N, M]),
                Hnm = Get(N, M, h), Gnm = Get(N, M, g),
                [[grad_ident(lists:flatten(Name ++ "_C_" ++ Ax), Hnm, I, N, Xs, R2, Rhs)
                  || {I, Ax, Rhs} <- [{0, "x", Cx}, {1, "y", Cy}, {2, "z", Cz}]],
                 case M of
                     0 -> [];
                     _ -> [grad_ident(lists:flatten(Name ++ "_S_" ++ Ax), Gnm, I, N, Xs, R2, Rhs)
                           || {I, Ax, Rhs} <- [{0, "x", Sx}, {1, "y", Sy}, {2, "z", Sz}]]
                 end]
            end || N <- lists:seq(0, ?N), M <- lists:seq(0, N), N =/= 1],
    ["/-! ## 3. The gradient: r² ∂_i h − (2n+1) h x_i = the Cunningham combination (both sides times their common\n",
     "denominator, so that the coefficients are integers) -/\n\n", Thms].

%% r^2 dE i P - (2n+1) P x_i = Rhs, scaled to integer coefficients
grad_ident(Name, P, I, N, Xs, R2, Rhs) ->
    D = lcm_den(Rhs),
    Ix = #{x => 0, y => 1, z => 2},
    Pt = term(scale(P, D), Ix),
    Lhs = ["(.add (.mul (", term(R2, Ix), ") (dE ", integer_to_list(I), " (", Pt, "))) (.mul (.c (", integer_to_list(-(2 * N + 1)),
           ")) (.mul (", Pt, ") (", term(lists:nth(I + 1, Xs), Ix), "))))"],
    ["theorem ", Name, " (ρ : ℕ → ℚ) : eval ρ ", Lhs, " = eval ρ (", term(scale(Rhs, D), Ix), ") :=\n",
     "  cert2 _ _ (by decide +kernel) ρ\n\n"].

ident(Name, L, R) ->
    D = lcm(lcm_den(L), lcm_den(R)),
    Ix = #{x => 0, y => 1, z => 2},
    ["theorem ", Name, " (ρ : ℕ → ℚ) : eval ρ (", term(scale(L, D), Ix), ") = eval ρ (", term(scale(R, D), Ix), ") :=\n",
     "  cert2 _ _ (by decide +kernel) ρ\n\n"].

%% an expression times D, canonicalised, as a PqcfCert term (integer coefficients)
scale(E, D) -> {ok, C} = pq_symbolic:canonicalise({mul, [D, E]}), C.
term(E, Ix) -> pq_lean:cert_term(E, Ix).

%% the lcm of the denominators of the rationals in a canonical expression
lcm_den(E) -> {ok, C} = pq_symbolic:canonicalise(E), dens(C, 1).
dens({rat, _, D}, A) -> lcm(A, D);
dens(T, A) when is_tuple(T) -> lists:foldl(fun dens/2, A, tuple_to_list(T));
dens(L, A) when is_list(L) -> lists:foldl(fun dens/2, A, L);
dens(_, A) -> A.

poly_ast(P) when map_size(P) =:= 0 -> 0;
poly_ast(P) -> {ok, C} = pq_symbolic:canonicalise(pq_sym_gcd:to_ast(P, [x, y, z])), C.

rat({A, B}) -> {rat, A, B};
rat(A) -> A.

qlist(L) -> ["[", lists:join(", ", [case C of {A, B} -> ["(", integer_to_list(A), " / ", integer_to_list(B), " : ℚ)"];
                                         _ -> ["(", integer_to_list(C), " : ℚ)"] end || C <- L]), "]"].
pairs_lean(Ps) -> ["[", lists:join(", ", [["(", integer_to_list(N), ", ", integer_to_list(M), ")"] || {N, M} <- Ps]), "]"].

trim(L) -> lists:reverse(lists:dropwhile(fun(C) -> C =:= 0 orelse C =:= {0, 1} end, lists:reverse([norm(C) || C <- L]))).
norm({A, B}) -> case qn({A, B}) of {X, 1} -> X; Q -> Q end;
norm(A) -> A.
at(L, I) when I < length(L) -> lists:nth(I + 1, L);
at(_, _) -> 0.
dfact(K) when K =< 1 -> 1;
dfact(K) -> K * dfact(K - 2).
fact(0) -> 1;
fact(N) -> N * fact(N - 1).
binom(N, K) -> fact(N) div (fact(K) * fact(N - K)).
sgn(K) -> case K rem 2 of 0 -> 1; _ -> -1 end.
qq(A) when is_integer(A) -> {A, 1};
qq(Q) -> Q.
qn({A, B}) when B < 0 -> qn({-A, -B});
qn({A, B}) -> G = max(1, gcd(abs(A), B)), {A div G, B div G}.
qadd(X, Y) -> {A, B} = qq(X), {C, D} = qq(Y), norm({A * D + C * B, B * D}).
qsub(X, Y) -> {C, D} = qq(Y), qadd(X, {-C, D}).
qmul(X, Y) -> {A, B} = qq(X), {C, D} = qq(Y), norm({A * C, B * D}).
qdiv(X, Y) -> {A, B} = qq(X), {C, D} = qq(Y), norm({A * D, B * C}).
gcd(A, 0) -> A;
gcd(A, B) -> gcd(B, A rem B).
lcm(A, B) -> A * B div gcd(A, B).
