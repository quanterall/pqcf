#!/usr/bin/env escript
%% The published totals at a photon collider against PQCF's (README.md here).
%%   rebar3 compile && escript comparison/lbl/totals.escript aa         gamma gamma -> gamma gamma, half a minute of CPU time
%%   escript comparison/lbl/totals.escript az                           gamma gamma -> gamma Z, a few minutes of CPU time
%%   escript comparison/lbl/totals.escript zz                           gamma gamma -> Z Z, a few minutes of CPU time
%%   escript comparison/lbl/totals.escript az-linear                    the linear gamma Z totals beside the unpolarised ones
%%   escript comparison/lbl/totals.escript aa-two-loop                  the QED and QCD corrections, a minute of CPU time
%%   escript comparison/lbl/totals.escript box                          pq_oneloop's D0 values used by pq_loop64_tests, minutes
%% The rows are computed in parallel.
main(Args) ->
    Root = filename:join([filename:dirname(escript:script_name()), "..", ".."]),
    true = code:add_patha(filename:join([Root, "_build", "default", "lib", "pq", "ebin"])),
    case Args of ["box" | _] -> box(); ["az-linear" | _] -> az_linear(); ["aa-two-loop" | _] -> two_loop(); ["az" | _] -> table(az, 32); ["zz" | _] -> table(zz, 32); _ -> table(aa, 48) end.

published(aa) ->
    [{250, circular, 22.524, 0.001}, {500, circular, 9.4433, 0.0005}, {1000, circular, 6.9403, 0.0003},
     {2000, circular, 4.3932, 0.0002}, {250, linear, 24.426, 0.001}, {500, linear, 8.0456, 0.0004},
     {1000, linear, 6.8598, 0.0003}, {2000, linear, 4.6406, 0.0002}, {250, mixed, 22.320, 0.001},
     {500, mixed, 8.0139, 0.0004}, {1000, mixed, 6.7968, 0.0004}, {2000, mixed, 4.4459, 0.0002}];
published(az) ->
    [{250, circular, 0.54590, 0.00003}, {500, circular, 21.528, 0.001}, {1000, circular, 35.157, 0.002},
     {2000, circular, 26.526, 0.001}, {250, mixed, 0.52999, 0.00003}, {500, mixed, 17.016, 0.001},
     {1000, mixed, 34.528, 0.002}, {2000, mixed, 26.571, 0.001}, {250, linear, 0.51248, 0.00003},
     {500, linear, 19.374, 0.001}, {1000, linear, 38.279, 0.002}, {2000, linear, 28.887, 0.001}];
published(zz) ->
    [{500, circular, 32.335, 0.002}, {1000, circular, 59.678, 0.003}, {2000, circular, 45.900, 0.002},
     {500, linear, 21.808, 0.001}, {1000, linear, 58.945, 0.003}, {2000, linear, 48.723, 0.002},
     {500, mixed, 24.319, 0.001}, {1000, mixed, 58.378, 0.003}, {2000, mixed, 46.381, 0.002}].

table(Final, Nodes) ->
    io:format("| sqrt s, GeV | polarisation | published, fb | PQCF, fb | PQCF / published - 1 |~n| --- | --- | --- | --- | --- |~n"),
    pmap(fun({E, Set, _, _}) -> {A, B} = beams(Set, E), pq_lbl:total(A, B, E, #{final => Final, nodes => Nodes}) end,
         fun({E, Set, W, Err}, V) -> io:format("| ~p | ~p | ~p +- ~p | ~.5f | ~.2e |~n", [E, Set, W, Err, V, V / W - 1]) end,
         published(Final)).

%% both beams linear at the azimuth pi/2, and the same beams unpolarised
az_linear() ->
    io:format("| sqrt s, GeV | published, fb | PQCF, fb | PQCF / published - 1 | PQCF unpolarised, fb |~n| --- | --- | --- | --- | --- |~n"),
    Total = fun(B, E) -> pq_lbl:total(B, B, E, #{final => az, nodes => 32}) end,
    pmap(fun({E, _, _, _}) -> {Total(linear(E), E), Total(beam(E, #{}), E)} end,
         fun({E, _, W, Err}, {L, U}) -> io:format("| ~p | ~p +- ~p | ~.5f | ~.2e | ~.5f |~n", [E, W, Err, L, L / W - 1, U]) end,
         [Row || {_, linear, _, _} = Row <- published(az)]).

%% arXiv:2409.09640, table 1: the corrections in per cent, and PQCF's with alpha(0) and alpha_s = 0.1176, all fermions massless
%% in the two-loop part
two_loop() ->
    P = #{alpha := A0, fermions := Fs} = pq_lbl:parameters(),
    io:format("| sqrt s, GeV | polarisation | QED published, % | QED PQCF, % | QCD published, % | QCD PQCF, % |~n| --- | --- | --- | --- | --- | --- |~n"),
    pmap(fun({E, Set, _, _}) ->
                 {A, B} = beams(Set, E),
                 T = fun(Q) -> pq_lbl:total(A, B, E, #{nodes => 32, parameters => Q}) end, S = T(P),
                 [100 * (T(P#{two_loop => #{alpha_s => As, alpha_v => Av, fermions => Fs}}) / S - 1) || {As, Av} <- [{0.0, A0}, {0.1176, 0.0}]]
         end,
         fun({E, Set, W1, W2}, [V1, V2]) -> io:format("| ~p | ~p | ~ts | ~.4f | ~ts | ~.4f |~n", [E, Set, W1, V1, W2, V2]) end,
         [{250, circular, "0.017(6)", "0.184(6)"}, {500, circular, "-0.039(3)", "-0.415(3)"}, {1000, circular, "-0.062(3)", "-0.662(3)"},
          {250, linear, "-0.038(6)", "-0.406(6)"}, {500, linear, "-0.099(2)", "-1.052(2)"}, {1000, linear, "-0.087(3)", "-0.927(2)"},
          {250, mixed, "-0.042(6)", "-0.444(6)"}, {500, mixed, "-0.103(2)", "-1.101(2)"}, {1000, mixed, "-0.084(2)", "-0.900(2)"}]).

pmap(F, Show, L) ->
    Self = self(),
    Pids = [{X, spawn_link(fun() -> Self ! {self(), F(X)} end)} || X <- L],
    [receive {Pid, V} -> Show(X, V) end || {X, Pid} <- Pids].

beams(circular, E) -> {circular(E), circular(E)};
beams(linear, E) -> {linear(E), linear(E)};
beams(mixed, E) -> {circular(E), linear(E)}.
circular(E) -> beam(E, #{pe => 0.8, pg => -1}).
linear(E) -> beam(E, #{pt => 1, phi => math:pi() / 2}).
beam(E, P) -> pq_compton:beam(P#{energy => E / 2, laser => 1.26120984, electron_mass => 0.51099907}).

box() ->
    pmap(fun({P2, S, T, Digits}) -> pq_oneloop:value(d0, [0, 0, 0, P2, S, T, 1, 1, 1, 1], Digits) end,
         fun({P2, S, T, _}, V) -> io:format("D0(0,0,0,~p,~p,~p;1,1,1,1) = ~p~n", [P2, S, T, V]) end,
         [{0, -3, -2, 14}, {0, 10, -4, 14}, {0, 2, -1, 14}, {0, 100, -37, 8}, {1, 3, -1, 10}, {1, 10, -4, 10},
          {6, 10, -3, 10}, {1, -3, -2, 10}, {6, -3, -2, 10}]).
