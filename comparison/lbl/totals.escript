#!/usr/bin/env escript
%% The published light-by-light totals at a photon collider against PQCF's (README.md here).
%%   rebar3 compile && escript comparison/lbl/totals.escript            the table, about half a minute
%%   escript comparison/lbl/totals.escript box                          pq_oneloop's D0 values used by pq_lbl_tests, minutes
main(Args) ->
    Root = filename:join([filename:dirname(escript:script_name()), "..", ".."]),
    true = code:add_patha(filename:join([Root, "_build", "default", "lib", "pq", "ebin"])),
    case Args of ["box" | _] -> box(); _ -> table() end.

table() ->
    io:format("| sqrt s, GeV | polarisation | published, fb | PQCF, fb | difference / error |~n| --- | --- | --- | --- | --- |~n"),
    Rows = [{250, circular, 22.524, 0.001}, {500, circular, 9.4433, 0.0005}, {1000, circular, 6.9403, 0.0003},
            {2000, circular, 4.3932, 0.0002}, {250, linear, 24.426, 0.001}, {500, linear, 8.0456, 0.0004},
            {1000, linear, 6.8598, 0.0003}, {2000, linear, 4.6406, 0.0002}, {250, mixed, 22.320, 0.001},
            {500, mixed, 8.0139, 0.0004}, {1000, mixed, 6.7968, 0.0004}, {2000, mixed, 4.4459, 0.0002}],
    [begin
         {A, B} = beams(Set, E),
         V = pq_lbl:total(A, B, E, #{nodes => 48}),
         io:format("| ~p | ~p | ~p +- ~p | ~.4f | ~.1f |~n", [E, Set, W, Err, V, (V - W) / Err])
     end || {E, Set, W, Err} <- Rows].

beams(circular, E) -> {circular(E), circular(E)};
beams(linear, E) -> {linear(E), linear(E)};
beams(mixed, E) -> {circular(E), linear(E)}.
circular(E) -> beam(E, #{pe => 0.8, pg => -1}).
linear(E) -> beam(E, #{pt => 1, phi => math:pi() / 2}).
beam(E, P) -> pq_compton:beam(P#{energy => E / 2, laser => 1.26120984, electron_mass => 0.51099907}).

box() ->
    [io:format("D0(0,0,0,0,~p,~p;1,1,1,1) = ~p~n", [S, T, pq_oneloop:value(d0, [0, 0, 0, 0, S, T, 1, 1, 1, 1], Digits)])
     || {S, T, Digits} <- [{-3, -2, 14}, {10, -4, 14}, {2, -1, 14}, {100, -37, 8}]].
