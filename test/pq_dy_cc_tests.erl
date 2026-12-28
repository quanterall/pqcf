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
