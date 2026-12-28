%% pq_h_gamma against the tables and the printed form factors of https://arxiv.org/abs/hep-ph/0702115, and itself
-module(pq_h_gamma_tests).
-include_lib("eunit/include/eunit.hrl").

near(A, B, Eps) -> ?assert(abs(A - B) < Eps, {A, B}).
ratio(A, B, Eps) -> near(A / B, 1.0, Eps).
flat({{A, B}, {C, D}}) -> lists:append([tuple_to_list(X) || X <- [A, B, C, D]]).
points() -> [{250000.0, -60000.0}, {-60000.0, 250000.0}, {4000.0, 6000.0}, {-20000.0, -30000.0}].

%% the poles cancel, the photon is transverse
gauge_test_() ->
    {timeout, 60, fun() -> [begin {P, G} = pq_h_gamma:check(S, T, #{mh => 120.0}), near(P, 0.0, 1.0e-6), near(G, 0.0, 1.0e-6) end || {S, T} <- points()] end}.

%% two independent evaluations of the amplitude
printed_test_() ->
    {timeout, 60, fun() ->
        [begin [A, B] = [flat(pq_h_gamma:F(S, T, #{mh => 120.0})) || F <- [amplitude, printed]], N = lists:max([abs(X) || X <- A]), [near(X / N, Y / N, 1.0e-6) || {X, Y} <- lists:zip(A, B)] end
         || {S, T} <- points()]
    end}.

%% the leptons exchanged: b1 and b2 change places
exchange_test_() ->
    {timeout, 60, fun() ->
        {S, T} = {250000.0, -60000.0}, {{A, B}, {C, D}} = pq_h_gamma:amplitude(S, T, #{mh => 120.0}), {{B1, A1}, {D1, C1}} = pq_h_gamma:amplitude(S, 14400.0 - S - T, #{mh => 120.0}),
        [near(X, Y, 1.0e-6) || {X, Y} <- lists:zip(flat({{A, B}, {C, D}}), flat({{A1, B1}, {C1, D1}}))]
    end}.

born_test_() ->
    {timeout, 60, fun() ->
        W = fun(O) -> maps:get(born, pq_h_gamma:decay(O#{nodes => 2})) end, In = #{alpha => 1 / 127.9, mw => 91.1876 * math:sqrt(1 - 0.23113)},
        [ratio(W(In#{to => math:sqrt(22500 - 300 * E)}), V, 2.0e-4) || {E, V} <- [{70.0, 2.0491e-9}, {1.0, 2.6264e-7}, {0.01, 6.0474e-7}]],
        ratio(W(#{from => 71.1876, to => 111.1876}), 2.0188e-8, 1.0e-4)
    end}.

decay_test_() ->
    {timeout, 60, fun() ->
        ratio(maps:get(loops, pq_h_gamma:decay(#{from => 10.0, nodes => 8})), 1.29776e-6, 3.0e-3), ratio(pq_h_gamma:resonance(#{from => 50.0}), 1.16771e-6, 4.0e-3),
        ratio(pq_h_gamma:scheme(#{}), 1.2880 / 1.2443, 1.0e-4)
    end}.

%% with the input of hep-ph/9702414 and without the change of the electron's helicity
production_test_() ->
    {timeout, 60, fun() ->
        In = #{mz => 91.187, mw => 91.187 * math:sqrt(1 - 0.2247), mt => 175.0, mb => 4.3, mc => 0.01, mtau => 0.01, alpha => math:pow(1 / 137, 0.75) * math:pow(1 / 128, 0.25), flip => false},
        [ratio(pq_h_gamma:production(In#{rs => E, mh => H}), V, 0.013) || {E, H, V} <- [{500, 80.0, 8.40}, {1000, 200.0, 21.05}, {1500, 400.0, 3.15}]]
    end}.

%% converged, and no value below threshold
annihilation_test_() ->
    {timeout, 60, fun() ->
        [A, B] = [pq_h_gamma:annihilation(#{rs => 1500, mh => 110.0, nodes => N}) || N <- [8, 20]], ratio(A, B, 1.0e-4),
        ?assertError({pq_h_gamma, _}, pq_h_gamma:annihilation(#{rs => 100, mh => 110.0}))
    end}.
