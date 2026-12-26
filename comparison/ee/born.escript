#!/usr/bin/env escript
%% The Born cross sections of seven SANC papers recomputed with pq_ee_born: one line per published number that is off by more
%% than its printed error, and a summary per process.
%%   rebar3 compile && escript comparison/ee/born.escript           a second; "all" prints every number
main(Args) ->
    [code:add_patha(D) || D <- filelib:wildcard("_build/default/lib/*/ebin")],
    {ok, Tables} = file:consult(filename:join(filename:dirname(escript:script_name()), "born.config")),
    io:format("| paper | process | numbers | within the error | within 2 errors | largest relative difference |~n"
              "| --- | --- | --- | --- | --- | --- |~n"),
    Rows = [table(T) || T <- Tables],
    lists:foreach(fun({Paper, Proc, L}) ->
                          Pull = [abs(V - W) / Err || {_, _, W, Err, V} <- L],
                          io:format("| ~s | ~ts | ~b | ~b | ~b | ~.2e |~n",
                                    [Paper, Proc, length(L), length([X || X <- Pull, X =< 1.0]), length([X || X <- Pull, X =< 2.0]),
                                     lists:max([abs(V / W - 1) || {_, _, W, _, V} <- L])])
                  end, Rows),
    io:format("~n"),
    [io:format("~s ~ts ~p GeV ~p: published ~p(~p), PQCF ~.6g~n", [Paper, Proc, E, Pol, W, Err, V])
     || {Paper, Proc, L} <- Rows, {E, Pol, W, Err, V} <- L, Args =:= ["all"] orelse abs(V - W) > Err].

%% {Paper, Name, Process, Parameters, CosMax, Unit (pb = 1), Polarisations {electron, other beam}, [{E, Errors, Values}]}
table({Paper, Name, Proc, Par, Cut, Unit, Pols, Rows}) ->
    P0 = maps:without([gmu], Par),
    P = case Par of #{gmu := G} -> P0#{alpha => pq_ee_born:alpha_gmu(G, P0)}; _ -> P0 end,
    {Paper, Name, [{E, Pol, V, Err, pq_ee_born:total(Proc, E, Pol, #{parameters => P, cos_max => Cut}) / Unit}
                   || {E, Errs, Vs} <- Rows, {Pol, Err, V} <- lists:zip3(Pols, Errs, Vs)]}.
