%% Z -> f fbar at one loop (pq_z_ff) against arXiv:hep-ph/0411186 and itself
-module(pq_z_ff_tests).
-include_lib("eunit/include/eunit.hrl").

near(A, B, Eps) -> ?assert(abs(A - B) < Eps, {A, B}).

%% the paper's values are truncated to six figures
table_test_() ->
    {timeout, 60, fun() ->
        #{born := B, soft_width := S, total := T} = pq_z_ff:width(#{f => b}),
        [?assertEqual(P, trunc(X * 1.0e6)) || {P, X} <- [{356948, B}, {336732, S}, {360224, T}]]
    end}.

%% the poles of the ultraviolet region cancel for every fermion
pole_test_() -> {timeout, 60, fun() -> [begin #{pole := P} = pq_z_ff:weak(#{f => F}), near(P, 0.0, 1.0e-6) end || F <- [b, tau, nu]] end}.

%% the photons' cut does not stay in the sum, and light fermions have 3/4 Q^2 alpha / pi
photon_test_() ->
    {timeout, 60, fun() ->
        Sum = fun(O) -> #{virtual_soft := V, hard := H} = pq_z_ff:photon(O), V + H end,
        near(Sum(#{f => b, cut => 1.0e-7}), Sum(#{f => b}), 1.0e-7),
        near(Sum(#{f => tau, mf => 0.01}) / (0.75 / 137.03599976 / math:pi()), 1.0, 1.0e-3), near(Sum(#{f => nu}), 0.0, 1.0e-12)
    end}.

threshold_test() -> ?assertError({pq_z_ff, {below_threshold, _}}, pq_z_ff:width(#{f => t})).
