#!/usr/bin/env escript
%% -*- erlang -*- coding: utf-8
%% The rows of each paper that test formulas of the thesis (see thesis.erl):  escript comparison/bozhilov/thesis_rows.escript [ID ...] prints {ID, Rows}. for thesis_rows.config
-mode(compile).
main(Args) ->
    Here = filename:dirname(filename:absname(escript:script_name())), true = code:add_patha(filename:join([Here, "..", "..", "_build", "default", "lib", "pq", "ebin"])),
    [begin {ok, M, B} = compile:file(F, [binary, return_errors]), {module, M} = code:load_binary(M, F, B) end || F <- filelib:wildcard(filename:join(Here, "*.erl"))],
    ok = io:setopts([{encoding, unicode}]), put(dir, Here),
    [case thesis:select(P, Here) of {P, N, L} -> io:format("{~p, ~w}.   % ~s of ~b~n", [P, L, case L of error -> "error"; _ -> integer_to_list(length(L)) end, N]) end || {P, _} <- thesis:papers(), Args =:= [] orelse lists:member(P, Args)].
