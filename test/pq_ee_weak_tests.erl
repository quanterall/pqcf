%% Weak corrections to e- e+ -> gamma gamma (pq_ee_weak): the poles, the integrals against direct integration, the decoupling of
%% heavy bosons and SANC's table
-module(pq_ee_weak_tests).
-include_lib("eunit/include/eunit.hrl").

poles_test() ->
    [begin
         {A, C} = pq_ee_weak:poles(B, S, -F * S), ?assert(abs(A) < 1.0e-10), ?assert(abs(C) < 1.0e-10)
     end || B <- [z, w], S <- [0.5, 2.0, 7.5, 40.0, 150.0], F <- [0.1, 0.5, 0.8]].

%% the photons are identical
bose_test() ->
    [?assert(abs(pq_ee_weak:v(B, S, T) - pq_ee_weak:v(B, S, -S - T)) < 1.0e-9) || B <- [z, w], {S, T} <- [{8.0, -2.0}, {2.0, -0.5}]].

%% the box below threshold: int_0^1 y dy int_0^1 du / ((1 - (1 - y) t)(1 - y^2 u (1 - u) s)), midpoint rule
box_test() ->
    N = 200,
    [begin
         I = lists:sum([begin Y = (J - 0.5) / N, U = (K - 0.5) / N, Y / ((1 - (1 - Y) * T) * (1 - Y * Y * U * (1 - U) * S)) end
                        || J <- lists:seq(1, N), K <- lists:seq(1, N)]) / (N * N),
         ?assert(abs(pq_ee_weak:box(S, T) / I - 1) < 1.0e-4)
     end || {S, T} <- [{1.0, -0.5}, {3.0, -2.0}]].

%% the dilogarithms against Simpson's rule with 40000 steps, up to s = 155, t = -147 (1 TeV, cos theta = -0.9)
cosh_test() ->
    [begin
         A = 1 - T, R = 2 * T / math:sqrt(S), P = math:acosh(math:sqrt(S) / 2), N = 40000, H = P / N,
         I = H / 3 * lists:sum([(if J =:= 0; J =:= N -> 1; true -> 2 + 2 * (J rem 2) end) * J * H / (A + R * math:cosh(J * H)) || J <- lists:seq(0, N)]),
         ?assert(abs(pq_ee_weak:cosh_integral(A, R, P) / I - 1) < 1.0e-9)
     end || {S, T} <- [{4.5, -1.0}, {10.0, -0.5}, {155.0, -7.0}, {155.0, -147.0}]].

%% far below the boson's mass the correction is of the order s / m^2: no constant and no logarithm survives with alpha(0)
decoupling_test() ->
    [begin
         A = pq_ee_weak:v(B, 0.04, -0.012), C = pq_ee_weak:v(B, 0.01, -0.003), ?assert(abs(A) < 0.1), ?assert(abs(C) < 0.45 * abs(A))
     end || B <- [z, w]].

%% the unpolarised column of arXiv:2211.11467, per cent, printed with the error 0.01
published_test_() ->
    [{timeout, 60, ?_assert(abs(pq_ee_weak:delta(gamma_gamma, E, {0, 0}) - X) < 0.0151)} || {E, X} <- [{250, -0.32}, {500, -2.01}, {1000, -5.14}]].

%% a right-handed electron has only the Z's part
helicities_test_() ->
    {timeout, 60, fun() ->
        #{z := {Zl, Zr}, w := W} = pq_ee_weak:parts(500, #{}), #{'-+' := L, '+-' := R} = pq_ee_weak:helicity_deltas(500, #{}),
        ?assertEqual({Zl + W, Zr}, {L, R}), {Gl, Gr, _} = pq_ee_born:couplings(pq_ee_born:parameters()),
        ?assert(abs(Zl / Zr - Gl * Gl / (Gr * Gr)) < 1.0e-12), ?assert(abs(pq_ee_weak:delta(gamma_gamma, 500, {1, -1}) - R) < 1.0e-12) end}.

refused_test() ->
    ?assertError({pq_ee_weak, {not_physical, _, _}}, pq_ee_weak:v(z, 8.0, 1.0)), ?assertError({pq_ee_weak, {cos_max, _}}, pq_ee_weak:parts(500, #{cos_max => 1.0})).
