%% pq_qed_ll: powers y^n far from a threshold, where the operators have closed eigenvalues, the first order against the radiator of
%% pq_ee_qed's kind, and the published corrections to e+ e- -> Z H
-module(pq_qed_ll_tests).
-include_lib("eunit/include/eunit.hrl").

near(A, B, Eps) -> ?assert(abs(A - B) < Eps).

%% P y^n = (3/2 - H_n - H_(n+2)) y^n, R y^n = P_eg(n) P_ge(n) y^n; a threshold at y0 cuts off what is of order y0^n
powers_test() ->
    H = fun(N) -> lists:sum([1 / K || K <- lists:seq(1, N)]) end,
    [begin
         #{photons := [P1, P2, P3], r := R, pr := Pr} = pq_qed_ll:moments(fun(Y) -> math:pow(Y, N) end, 1.0e-7, #{order => 3, nodes => 96, gauss => 64}),
         G = 1.5 - H(N) - H(N + 2), Rn = (1 / (N + 1) - 2 / (N + 2) + 2 / (N + 3)) * (2 / N - 2 / (N + 1) + 1 / (N + 2)),
         near(P1, G, 1.0e-5), near(P2, G * G, 1.0e-4), near(P3, G * G * G, 1.0e-3), near(R, Rn, 1.0e-5), near(Pr, G * Rn, 1.0e-4)
     end || N <- [2, 3, 5]].

%% P f at y = 1 by a plain sum over the energy of the photon
first_order_test() ->
    Y0 = 0.6, F = fun(Y) -> (Y - Y0) * (1 + Y) / (1 - Y0) / 2 end, N = 200000, H = (1 - Y0) / N,
    I = lists:foldl(fun(K, A) -> X = Y0 + (K + 0.5) * H, A + H * (1 + X * X) / (1 - X) * (F(X) - 1) end, 0.0, lists:seq(0, N - 1)),
    #{photons := [P | _]} = pq_qed_ll:moments(F, Y0, #{}), near(P, I + 2 * math:log(1 - Y0) + Y0 + Y0 * Y0 / 2, 1.0e-8).

%% https://arxiv.org/abs/2105.11708, per cent of the lowest order: photons^2, e pairs, photons^3, e pairs, photons^4
published_test() ->
    P = #{alpha => 1 / 137.03599976, mw => 80.4514958, mz => 91.1876, gz => 2.49977, mh => 125.0}, Me = 0.51099907e-3,
    [begin
         Y0 = math:pow((91.1876 + 125.0) / E, 2), S = fun(X) -> pq_ee_born:total(higgs_z, X, {0, 0}, #{parameters => P}) end, S0 = S(E),
         M = pq_qed_ll:moments(fun(Y) -> S(E * math:sqrt(max(Y, Y0 * (1 + 1.0e-13)))) / S0 end, Y0, #{}), Al = maps:get(alpha, P), R = E * E / (Me * Me),
         #{photons := [_, G2, G3, G4], pairs := [E2, E3]} =
             pq_qed_ll:corrections(M, #{photon => pq_qed_ll:log_factor(Al, R, 1), pair => pq_qed_ll:log_factor(Al, R, 0)}),
         [near(100 * A, B, 0.0016) || {A, B} <- lists:zip([G2, E2, G3, E3, G4], L)]
     end || {E, L} <- [{240, [0.500, -0.163, 0.078, 0.008, -0.010]}, {250, [-0.099, -0.119, 0.094, -0.004, -0.007]}]].
