%% pq_jet: named intermediate values (the straight-line programs of the gravity field, phase G2).
-module(pq_jet_tests).
-include_lib("eunit/include/eunit.hrl").

%% named intermediate values (lets): y' = s, s = y + y, as a straight-line program, gives y = e^(2t)
lets_test() ->
    {ok, [Y]} = pq_jet:integrate([{sym, s}], t, [y], 0, [1], 1, #{lets => [{s, {add, [{sym, y}, {sym, y}]}}], digits => 30}),
    ?assertEqual(pq_mp:to_string(pq_mp:exp(pq_mp:from(2, 120), 120), 25), pq_mp:to_string(Y, 25)).
