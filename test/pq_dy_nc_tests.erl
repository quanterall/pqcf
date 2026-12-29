%% pq_dy_nc against the tables of https://arxiv.org/abs/0711.0625, older boxes and itself
-module(pq_dy_nc_tests).
-include_lib("eunit/include/eunit.hrl").

near(A, B, Eps) -> ?assert(abs(A - B) < Eps, {A, B}).
rust() -> try pq_nif:nif_version() of _ -> true catch error:_ -> false end.

born_test() ->
    [near(pq_dy_nc:born(#{quark => Q, rs => E, scheme => S}) / V, 1.0, 4.0e-4)
     || {Q, E, S, V} <- [{up, 70, alpha0, 4.312}, {up, 90, alpha0, 369.6}, {down, 90, gf, 505.3}, {down, 110, alpha0, 5.237}, {up, 5000, gf, 7.323e-4}, {down, 500, gf_photon, 4.240e-2}]],
    ?assertError({pq_dy_nc, _}, pq_dy_nc:correction(#{scheme => gf_photon})).

%% the constants of the boxes at low energy, and the poles
low_energy_test() ->
    [begin {P, {R, J}} = pq_cc_oneloop:pair_box(K, {1, 10000}, {-1, 30000}, {1, 1}), near(P, 0.0, 1.0e-12), near(R * 1.0e4, V, 1.0e-3), near(J, 0.0, 1.0e-12) end || {K, V} <- [{direct, -1}, {crossed, 4}]].

%% a photon and a boson of mass 1: the boxes of the charged current, which have other integrals and regulators
photon_box_test_() ->
    {timeout, 60, fun() ->
        Mo = pq_ew:model(#{}), M = {1, 100000000}, La = {1, 10000000000000000000}, D = #{t => M, mb => M, ml => M, la => La, qt => 1, qb => 1, qu => 1, qd => 1, model => Mo}, X = fun pq_top_weak:exact/1,
        [begin
             {T, U} = {-(1 - Y) * S, -Y * S}, {_, Old} = pq_cc_oneloop:photon_boxes(X(S), X(U), D), B = fun(K, V) -> {_, {R, _}} = pq_cc_oneloop:pair_box(K, X(S), X(V), {M, 1}), R * (S - 1) / S end,
             near((Old - 4 * (B(direct, U) + B(crossed, T))) / math:log(U / T), 8 * math:log(1.0e-11), 1.0e-3)
         end || {S, Y} <- [{3.0, 0.2}, {155.0, 0.35}]]
    end}.

%% the scheme with the Fermi constant and the alpha(0) scheme with a Higgs boson of 80 GeV
correction_test_() ->
    {timeout, 120, fun() ->
        [begin
             B = pq_dy_nc:boxes(#{rs => E, nodes => 8}), D = fun(O) -> 100 * maps:get(delta, pq_dy_nc:correction(maps:merge(O, #{rs => E, nodes => 8, boxes => B}))) end,
             near(D(#{quark => up, scheme => gf}), Ug, 0.08), near(D(#{quark => down, scheme => gf}), Dg, 0.08), near(D(#{quark => up, mh => 80.0}), Ua, 0.08), near(D(#{quark => down, mh => 80.0}), Da, 0.08)
         end || {E, Ug, Dg, Ua, Da} <- [{90, 2.019, -0.306, 7.481, 5.167}, {1000, 15.23, 9.994, 16.61, 13.53}]]
    end}.

%% the cut drops out of the interference
cut_test_() ->
    {timeout, 60, fun() ->
        O = #{rs => 110, quark => up}, B = pq_dy_nc:boxes(O), [I1, I2] = [pq_dy_nc:interference(O#{boxes => B, cut => C}) || C <- [1.0e-4, 1.0e-6]], near(I1, I2, 0.01)
    end}.

photons_test_() ->
    {timeout, 60, fun() ->
        [begin
             O = #{quark => Q, rs => E, mq => 0.1, cut => 1.0e-3, points => 50000}, R = fun(K) -> element(1, pq_dy_nc:photons(O#{radiate => K})) end,
             [near(R(K) / pq_dy_nc:hard(K, O), 1.0, 1.0e-3) || K <- [quarks, leptons]], E > 100 andalso near((R(both) - R(opposite)) / 2 / pq_dy_nc:hard(interference, O), 1.0, 0.03)
         end || rust(), {Q, E} <- [{up, 90}, {down, 110}, {up, 1000}]]
    end}.
