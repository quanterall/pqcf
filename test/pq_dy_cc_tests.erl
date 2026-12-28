%% pq_dy_cc against the tables of https://arxiv.org/abs/hep-ph/0506110 and itself
-module(pq_dy_cc_tests).
-include_lib("eunit/include/eunit.hrl").

near(A, B, Eps) -> ?assert(abs(A - B) < Eps, {A, B}).
rust() -> try pq_nif:nif_version() of _ -> true catch error:_ -> false end.

born_test() ->
    [near(pq_dy_cc:born(#{rs => E}) / S, 1.0, 2.0e-4) || {E, S} <- [{40, 2.646}, {80, 7991.4}, {120, 8.906}, {200, 1.388}]],
    near(1 / pq_dy_cc:coupling(#{}), 131.958, 1.0e-3),
    near(pq_dy_cc:log_factor(), -4 / 3, 1.0e-12).

%% the tables: with the quarks' masses in the alpha(0) coupling; MS-bar with 1 / 132.544
correction_test_() ->
    {timeout, 120, fun() ->
        [begin #{delta := D, msbar := M} = pq_dy_cc:correction(#{rs => E, nodes => 8}), near(100 * D, Full, 0.06), near(100 * M * 137.036 / 132.544, Ms, 0.06) end
         || rust(), {E, Full, Ms} <- [{40, -1.70, 0.73}, {200, 125.3, -3.2}, {1000, 166.9, 18.8}]]
    end}.

%% neither the regulating mass nor the cut stays in the result
independence_test_() ->
    {timeout, 60, fun() ->
        [begin #{msbar := A} = pq_dy_cc:correction(#{rs => 120, nodes => 6}), #{msbar := B} = pq_dy_cc:correction(#{rs => 120, nodes => 6, mass => {1, 5000}, cut => 3.0e-5}), near(A, B, 2.0e-4) end || rust()]
    end}.

%% the diagrams' logarithm of s - M^2, below and above the resonance
logarithm_test_() ->
    {timeout, 90, fun() ->
        V = fun(X) -> pq_dy_cc:virtual(#{rs => 80.35 * math:sqrt(1 + X), nodes => 12, gw => 1.0e-9}) end,
        [near(((V(1.0e-3) - V(1.0e-4)) + (V(-1.0e-3) - V(-1.0e-4))) / 2 / math:log(10), pq_dy_cc:log_factor(), 0.003) || rust()]
    end}.

photons_test_() ->
    {timeout, 60, fun() ->
        [begin
             O = #{rs => E, mu => 0.008, md => 0.008, ml => 0.008, mass => {8, 80350}, points => 100000, bins => 10}, {{X, _}, Es, Cs} = pq_dy_cc:photons(O), near(X / pq_dy_cc:hard(O), 1.0, 1.0e-3),
             [near(lists:sum([B || {B, _} <- L]) / X, 1.0, 1.0e-10) || L <- [Es, Cs]]
         end || rust(), E <- [40, 80, 200]]
    end}.

%% photons at one angle: the spectrum of the closed formula after integration over the angle, below, on and above the resonance
angle_spectrum_test_() ->
    {timeout, 60, fun() ->
        [begin
             W = 80.35, S = 14400.0, M = 0.008, #{g := G} = I = pq_dy_cc:input(#{rs => 120}), Par = [S, M, M, 1.0e-3 * M, M, W, G * W, 2 / 3, -1 / 3, 0.0, -1.0, 1.0e-4, 1.0e9],
             Xs = [{(1 + X) / 2, Wt / 2} || {X, Wt} <- pq_top_gluon:legendre(12)],
             A = lists:sum([Wt * 6 * V * (1 - V) * element(2, pq_nif:dy_photon_angle(Par, 2 * V * V * (3 - 2 * V) - 1, [{S - Sp, 1.0}], Xs, 8, 32)) || {X, Wt} <- pq_top_gluon:legendre(8), V <- [(1 + X) / 2]]),
             near(A * W * W / pq_dy_cc:spectrum(Sp / W / W, I#{masses => {M / W, M / W, M / W}}), 1.0, 2.0e-4)
         end || rust(), Sp <- [0.3 * 14400, 80.35 * 80.35, 0.9 * 14400]]
    end}.

%% table 2 of https://arxiv.org/abs/hep-ph/0411186, pb
angle_test_() ->
    [{timeout, 60, fun() ->
        [begin
             #{born := B, delta := D} = pq_dy_cc:angle(C, #{rs => E, ml => 0.51099907e-3}), near(B / Born, 1.0, 2.0e-5), near(B * (1 + D) / One, 1.0, Eps)
         end || rust()]
      end} || {E, C, Born, One, Eps} <- [{40, -0.5, 2.23256, 2.18961, 5.0e-5}, {80, 0.0, 2996.79, 2769.11, 1.0e-3}, {120, -0.9, 12.0561, 28.1226, 1.0e-4}]].
