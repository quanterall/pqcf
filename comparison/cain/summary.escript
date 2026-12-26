#!/usr/bin/env escript
%% The particles written by CAIN (WRITE BEAM), summed up for results.config:
%%   escript comparison/cain/summary.escript ELECTRONS ENERGY_GEV FILE.dat ...
%% {Name, #{electrons, generations: photons by generation 2, 3, 4, ..., bins: twenty bins in x = E / ENERGY of width 1/20 with
%% {number of photons, sum of xi2, sum of xi3}, scattered: electrons left with their mean energy}}
main([N, E | Files]) ->
    Me = self(), En = list_to_integer(E) * 1.0e9,
    Ps = [spawn_link(fun() -> Me ! {self(), {filename:basename(F, ".dat"), file(F, En, list_to_integer(N))}} end) || F <- Files],
    [receive {P, R} -> io:format("~p.~n", [R]) end || P <- Ps].

file(F, E, N) ->
    {ok, D} = file:open(F, [read, raw, binary, {read_ahead, 4000000}]), {G, B, {K, S}} = lines(D, E, #{}, #{}, {0, 0.0}), file:close(D),
    #{electrons => N, generations => [maps:get(I, G, 0) || I <- lists:seq(2, 12)], bins => [maps:get(I, B, {0, 0.0, 0.0}) || I <- lists:seq(0, 19)],
      scattered => {K, S / max(K, 1)}}.

lines(D, E, G, B, S) ->
    case file:read_line(D) of
        eof -> {G, B, S};
        {ok, <<"!", _/binary>>} -> lines(D, E, G, B, S);
        {ok, L} ->
            case [X || X <- binary:split(L, [<<" ">>, <<"\n">>], [global]), X =/= <<>>] of
                [<<"1">>, Gen | R] ->
                    % weight, t, x, y, s, energy, px, py, ps, xi1, xi2, xi3; the name column is blank
                    [X, P2, P3] = [num(lists:nth(I, R)) || I <- [6, 11, 12]], I = min(19, trunc(20 * X / E)), Gi = binary_to_integer(Gen),
                    lines(D, E, maps:update_with(Gi, fun(C) -> C + 1 end, 1, G),
                          maps:update_with(I, fun({C, A2, A3}) -> {C + 1, A2 + P2, A3 + P3} end, {1, P2, P3}, B), S);
                [<<"2">>, _ | R] -> {K, A} = S, lines(D, E, G, B, {K + 1, A + num(lists:nth(6, R)) / E});
                _ -> lines(D, E, G, B, S)
            end
    end.

num(X) -> binary_to_float(binary:replace(X, <<"D">>, <<"E">>)).
