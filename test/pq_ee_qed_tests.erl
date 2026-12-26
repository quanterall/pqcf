%% QED corrections to e- e+ -> two neutral bosons (pq_ee_qed): the cancellation of the poles, the known two-photon result, the
%% triangle against its integral, omega, and SANC's tables
-module(pq_ee_qed_tests).
-include_lib("eunit/include/eunit.hrl").

-define(PI, 3.141592653589793).

poles_test() ->
    [begin
         {A, B} = pq_ee_qed:poles(S, F * (M1 + M2 - S), M1, M2),
         ?assert(abs(A) < 1.0e-11), ?assert(abs(B) < 1.0e-11)
     end || {M1, M2} <- [{0, 0}, {0, 1}, {1, 1}], S <- [7.5, 30.0, 120.0], F <- [0.2, 0.45, 0.7]].

%% K for two photons in closed form; it does not depend on the unit of mass
two_photons_test() ->
    [begin
         W = (1 - C) / 2, V = 1 - W, A = fun(X, Y) -> L = math:log(X), (1 + X / Y + Y / (2 * X)) * L * L + (1 + 3 * Y / (2 * X)) * L end,
         K = ?PI * ?PI / 3 + (1 - C * C) / (2 * (1 + C * C)) * (A(W, V) + A(V, W)),
         ?assert(abs(pq_ee_qed:k(S, -S * W, 0, 0) - K) < 1.0e-9)
     end || S <- [4.0, 64.0], C <- [-0.75, 0.0, 0.5, 0.875]].

%% the same function for the bosons in either order
exchange_test() ->
    [?assert(abs(pq_ee_qed:k(S, T, M1, M2) - pq_ee_qed:k(S, M1 + M2 - S - T, M1, M2)) < 1.0e-10)
     || {M1, M2} <- [{0, 1}, {1, 1}], {S, T} <- [{8.0, -2.0}, {32.0, -5.0}]].

%% -int_0^1 dx log(x (1-x) s) / (1 - x (1-x) s) = 2 int over half the range, x = y^4 / 2: the end is smooth enough for Simpson
triangle_test() ->
    [begin
         F = fun(Y) when Y == 0 -> 0.0;
                (Y) -> X = Y * Y * Y * Y / 2, A = X * (1 - X) * S, D = 1 - A,
                       G = if abs(D) < 1.0e-6 -> 1 + D / 2; true -> -math:log(A) / D end, 2 * G * 2 * Y * Y * Y end,
         N = 4000, I = lists:sum([(if J =:= 0; J =:= N -> 1; true -> 2 + 2 * (J rem 2) end) * F(J / N) || J <- lists:seq(0, N)]) / (3 * N),
         ?assert(abs(pq_ee_qed:triangle(S) / I - 1) < 1.0e-8)
     end || S <- [5.0, 8.0, 30.0, 120.0]].

%% the Born cross section inside is pq_ee_born's
born_test() ->
    [begin
         #{born := B} = pq_ee_qed:soft_virtual(P, 500, #{omega => 0.025, cos_max => C}), R = pq_ee_born:helicity_totals(P, 500, #{cos_max => C}),
         [?assert(abs(maps:get(K, B) / maps:get(K, R) - 1) < 1.0e-6) || K <- ['-+', '+-']]
     end || {P, C} <- [{gamma_gamma, 0.9}, {gamma_z, 0.9}, {z_z, 1.0}]].

%% the photon energy that separates soft from hard drops out
omega_test_() ->
    {timeout, 120, fun() ->
        O = #{points => 4000, cos_max => 1.0}, D = fun(W) -> pq_ee_qed:delta(z_z, 250, {-1, 1}, O#{omega => W}) end,
        {A, Da} = D(0.0125), {B, Db} = D(0.125), ?assert(abs(A - B) < 4 * math:sqrt(Da * Da + Db * Db)), ?assert(Da < 0.5) end}.

%% per cent; tolerance four Monte Carlo errors and SANC's last digit
published_test_() ->
    [{timeout, 120, fun() ->
         {D, Err} = pq_ee_qed:delta(P, E, {-1, 1}, #{points => N, cos_max => C}),
         ?assert(Err < 1.0), ?assert(abs(D - X) < 4 * Err + 0.02) end}
     || {P, E, C, N, X} <- [{z_z, 250, 1.0, 8000, -1.39}, {z_z, 500, 1.0, 8000, 9.32}, {gamma_z, 250, 0.9, 20000, 7.50}]].

refused_test() ->
    ?assertError({pq_ee_qed, {not_physical, _, _}}, pq_ee_qed:k(8.0, 1.0, 0, 0)).
