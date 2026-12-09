%% pq_liealg (plan "brane theory and M-theory", BR3): simple Lie algebras from their Cartan matrices, against the
%% published dimensions (W. G. McKay, J. Patera, Tables of dimensions, indices and branching rules for representations
%% of simple Lie algebras, Dekker 1981; R. Slansky, Phys. Rep. 79 (1981) 1), and the trace identities of anomaly
%% cancellation (Green, Schwarz, Phys. Lett. B 149 (1984) 117).
-module(pq_liealg_tests).
-include_lib("eunit/include/eunit.hrl").

fund(N, I) -> [case J of I -> 1; _ -> 0 end || J <- lists:seq(1, N)].

dimensions_test() ->
    ?assertEqual([24, 21, 21, 28, 496, 78, 133, 248, 52, 14],
                 [pq_liealg:dimension({T, N}) || {T, N} <- [{a, 4}, {b, 3}, {c, 3}, {d, 4}, {d, 16}, {e, 6}, {e, 7}, {e, 8}, {f, 4}, {g, 2}]]),
    % the fundamental representations, Bourbaki's numbering
    ?assertEqual([3875, 147250, 6696000, 6899079264, 146325270, 2450240, 30380, 248],
                 [pq_liealg:dimension(e, 8, fund(8, I)) || I <- lists:seq(1, 8)]),
    ?assertEqual([27, 78, 351, 2925, 351, 27], [pq_liealg:dimension(e, 6, fund(6, I)) || I <- lists:seq(1, 6)]),
    ?assertEqual([133, 912, 8645, 365750, 27664, 1539, 56], [pq_liealg:dimension(e, 7, fund(7, I)) || I <- lists:seq(1, 7)]),
    ?assertEqual([52, 1274, 273, 26], [pq_liealg:dimension(f, 4, fund(4, I)) || I <- lists:seq(1, 4)]),
    ?assertEqual([7, 14], [pq_liealg:dimension(g, 2, fund(2, I)) || I <- [1, 2]]),
    % so(10): the vector 10 and the spinors 16
    ?assertEqual([10, 45, 120, 16, 16], [pq_liealg:dimension(d, 5, fund(5, I)) || I <- lists:seq(1, 5)]),
    % sp(6), so(7)
    ?assertEqual([6, 14, 14], [pq_liealg:dimension(c, 3, fund(3, I)) || I <- [1, 2, 3]]),
    ?assertEqual([7, 21, 8], [pq_liealg:dimension(b, 3, fund(3, I)) || I <- [1, 2, 3]]).

minuscule_test() ->
    ?assertEqual(27, length(pq_liealg:representation_weights(e, 6, fund(6, 1)))),
    ?assertEqual(56, length(pq_liealg:representation_weights(e, 7, fund(7, 7)))),
    ?assertEqual(32, length(pq_liealg:representation_weights(d, 16, fund(16, 1)))),
    ?assertEqual(240, length(pq_liealg:weyl_orbit(e, 8, fund(8, 8)))),     % the roots of E8: the orbit of the adjoint's highest weight
    ?assertThrow({liealg, not_minuscule}, pq_liealg:representation_weights(e, 8, fund(8, 8))).

mul_n(P, K) -> maps:map(fun(_, C) -> C * K end, P).
add(A, B) -> maps:filter(fun(_, C) -> C =/= 0 end, maps:fold(fun(K, C, Acc) -> Acc#{K => maps:get(K, Acc, 0) + C} end, A, B)).

%% E8: Tr F^4 = (Tr F^2)^2 / 100, Tr F^6 = (Tr F^2)^3 / 7200 (no independent quartic or sextic Casimir)
e8_traces_test() ->
    Ad = pq_liealg:adjoint_weights(e, 8),
    [P2, P4, P6] = [pq_liealg:power_sum(Ad, 8, K) || K <- [2, 4, 6]],
    ?assertEqual(pq_sym_gcd:mul(P2, P2), mul_n(P4, 100)),
    ?assertEqual(pq_sym_gcd:mul(P2, pq_sym_gcd:mul(P2, P2)), mul_n(P6, 7200)).

%% SO(32): adjoint traces in vector traces, Tr F^2 = 30 tr F^2, Tr F^4 = 24 tr F^4 + 3 (tr F^2)^2,
%% Tr F^6 = 15 tr F^2 tr F^4: for SO(n) the tr F^6 term has the factor n - 32
so32_traces_test_() ->
    {timeout, 300, fun() ->
        V = pq_liealg:representation_weights(d, 16, fund(16, 1)),
        Ad = pq_liealg:adjoint_weights(d, 16),
        [V2, V4] = [pq_liealg:power_sum(V, 16, K) || K <- [2, 4]],
        [A2, A4, A6] = [pq_liealg:power_sum(Ad, 16, K) || K <- [2, 4, 6]],
        ?assertEqual(mul_n(V2, 30), A2),
        ?assertEqual(add(mul_n(V4, 24), mul_n(pq_sym_gcd:mul(V2, V2), 3)), A4),
        ?assertEqual(mul_n(pq_sym_gcd:mul(V2, V4), 15), A6)
    end}.
