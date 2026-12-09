%% pq_worldsheet (plan "brane theory and M-theory", BR7): central charges from the mode algebra and the critical
%% dimensions (J. Polchinski, String Theory I, sections 2.7, 4.3, 10.4: c = 1 for a boson; bc of weight lambda:
%% -3 (2 lambda - 1)^2 + 1; beta gamma: 3 (2 lambda - 1)^2 - 1), and the Gaussian matrix model's genus expansion
%% (J. Harer, D. Zagier, Invent. Math. 85 (1986) 457) against a direct count of ribbon graphs.
-module(pq_worldsheet_tests).
-include_lib("eunit/include/eunit.hrl").

central_charges_test() ->
    ?assertEqual(1, pq_worldsheet:central_charge(boson)),
    [?assertEqual(-3 * (2 * L - 1) * (2 * L - 1) div D2 + 1, pq_worldsheet:central_charge({bc, {L, D}}))
     || {L, D} <- [{2, 1}, {1, 1}], D2 <- [1]],
    ?assertEqual(-26, pq_worldsheet:central_charge({bc, {2, 1}})),
    ?assertEqual(1, pq_worldsheet:central_charge({bc, {1, 2}})),
    ?assertEqual(11, pq_worldsheet:central_charge({betagamma, {3, 2}})),
    ?assertEqual(-1, pq_worldsheet:central_charge({betagamma, {1, 2}})),
    % the full commutator is cubic: A(m) = (c/12)(m^3 - m) for m = 4 too
    ?assertEqual({-26 * 60 div 12, 1}, pq_worldsheet:central_term({bc, {2, 1}}, 4)).

critical_dimensions_test() ->
    ?assertEqual(26, pq_worldsheet:critical_dimension(bosonic)),
    ?assertEqual(10, pq_worldsheet:critical_dimension(superstring)).

ribbon_graphs_test_() ->
    {timeout, 120, fun() ->
        [?assertEqual(pq_worldsheet:harer_zagier(K), pq_worldsheet:ribbon_count(K)) || K <- lists:seq(1, 6)],
        % planar gluings: the Catalan numbers
        ?assertEqual([1, 2, 5, 14, 42, 132, 429, 1430], [maps:get(K + 1, pq_worldsheet:harer_zagier(K)) || K <- lists:seq(1, 8)])
    end}.
