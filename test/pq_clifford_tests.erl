%% pq_clifford (plan "brane theory and M-theory", BR2): the symbolic Clifford product against explicit gamma matrices.
-module(pq_clifford_tests).
-include_lib("eunit/include/eunit.hrl").

%% Explicit 4 x 4 gamma matrices for D = 5, signature (-, +, +, +, +), as tensor products of Pauli matrices with
%% Gaussian-integer entries {Re, Im}: every product of two blades of the symbolic algebra equals the matrix product.
-define(I2, [[{1, 0}, {0, 0}], [{0, 0}, {1, 0}]]).
-define(SX, [[{0, 0}, {1, 0}], [{1, 0}, {0, 0}]]).
-define(SY, [[{0, 0}, {0, -1}], [{0, 1}, {0, 0}]]).
-define(SZ, [[{1, 0}, {0, 0}], [{0, 0}, {-1, 0}]]).

cmul({A, B}, {C, D}) -> {A * C - B * D, A * D + B * C}.
cadd({A, B}, {C, D}) -> {A + C, B + D}.
kron(X, Y) -> [[cmul(A, B) || A <- Rx, B <- Ry] || Rx <- X, Ry <- Y].
mmul(X, Y) ->
    Cols = transpose(Y),
    [[lists:foldl(fun({A, B}, S) -> cadd(S, cmul(A, B)) end, {0, 0}, lists:zip(R, C)) || C <- Cols] || R <- X].
transpose([[] | _]) -> [];
transpose(M) -> [[hd(R) || R <- M] | transpose([tl(R) || R <- M])].
mscale(C, M) -> [[cmul(C, E) || E <- R] || R <- M].
ident(N) -> [[case I of J -> {1, 0}; _ -> {0, 0} end || J <- lists:seq(1, N)] || I <- lists:seq(1, N)].

%% Γ^1 = i σx ⊗ 1 (squares to -1), Γ^2 = σy ⊗ 1, Γ^3 = σz ⊗ σx, Γ^4 = σz ⊗ σy, Γ^5 = σz ⊗ σz
gammas() ->
    [mscale({0, 1}, kron(?SX, ?I2)), kron(?SY, ?I2), kron(?SZ, ?SX), kron(?SZ, ?SY), kron(?SZ, ?SZ)].

blade_matrix(Gs, B) -> lists:foldl(fun(I, M) -> mmul(M, lists:nth(I, Gs)) end, ident(4), B).

subsets(L) -> lists:foldr(fun(X, Acc) -> Acc ++ [[X | S] || S <- Acc] end, [[]], L).

product_test() ->
    Sig = [-1, 1, 1, 1, 1],
    Alg = pq_clifford:new(Sig, 1),
    Gs = gammas(),
    % the matrices satisfy {Γ^a, Γ^b} = 2 η^ab
    [?assertEqual(mscale({2 * case A of B -> lists:nth(A, Sig); _ -> 0 end, 0}, ident(4)),
                  [[cadd(X, Y) || {X, Y} <- lists:zip(R1, R2)] || {R1, R2} <- lists:zip(mmul(lists:nth(A, Gs), lists:nth(B, Gs)), mmul(lists:nth(B, Gs), lists:nth(A, Gs)))])
     || A <- lists:seq(1, 5), B <- lists:seq(1, 5)],
    Blades = subsets(lists:seq(1, 5)),
    [begin
         P = pq_clifford:mul(Alg, pq_clifford:gamma(Alg, A), pq_clifford:gamma(Alg, B)),
         [{K, C}] = maps:to_list(P),
         S = case C of #{[] := {#{[0] := 1}, _}} -> 1; #{[] := {#{[0] := -1}, _}} -> -1 end,
         ?assertEqual(blade_matrix(Gs, A ++ B), mscale({S, 0}, blade_matrix(Gs, K)))
     end || A <- Blades, B <- Blades].

%% eleven dimensions, Lorentzian: the top blade squares to 1 and is identified with 1; a three-index projector has
%% rank 16 of the 32 spinor components, two commuting ones 8
eleven_test() ->
    Alg = pq_clifford:new([-1 | lists:duplicate(10, 1)], 1, #{odd => identify}),
    ?assertEqual(32, pq_clifford:spinor_dim(Alg)),
    ?assert(pq_clifford:equal(pq_clifford:gamma(Alg, lists:seq(1, 11)), pq_clifford:one(Alg))),
    P = pq_clifford:projector(Alg, {1, [1, 2, 3]}),
    ?assert(pq_clifford:equal(pq_clifford:mul(Alg, P, P), P)),
    ?assertEqual(pq_radfun:const(16, 1), pq_clifford:trace(Alg, P)),
    % M2 along 1,2,3 and M5 along 1,2,4,5,6,7 (sharing a string): they commute, together 1/4 of the 32
    Q = pq_clifford:projector(Alg, {1, [1, 2, 4, 5, 6, 7]}),
    ?assert(pq_clifford:equal(pq_clifford:mul(Alg, P, Q), pq_clifford:mul(Alg, Q, P))),
    ?assertEqual(pq_radfun:const(8, 1), pq_clifford:trace(Alg, pq_clifford:mul(Alg, P, Q))),
    % Γ^(1 2) squares to 1 only with the time direction in it... (Γ^23)^2 = -1: not a projector
    ?assertThrow({clifford, {not_an_involution, [2, 3]}}, pq_clifford:projector(Alg, {1, [2, 3]})).
