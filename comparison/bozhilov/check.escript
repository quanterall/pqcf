#!/usr/bin/env escript
%% -*- erlang -*- coding: utf-8
%% P. Bozhilov's papers recomputed with PQCF:  rebar3 compile && escript comparison/bozhilov/check.escript [ID ...]
-mode(compile).
main(Args) ->
    Here = filename:dirname(filename:absname(escript:script_name())),
    [true = code:add_patha(D) || D <- [filename:join([Here, "..", "..", "_build", "default", "lib", "pq", "ebin"])], filelib:is_dir(D)],
    Mods = [begin {ok, M, B} = compile:file(F, [binary, return_errors]), {module, M} = code:load_binary(M, F, B), M end || F <- filelib:wildcard(filename:join(Here, "*.erl"))],
    ok = io:setopts([{encoding, unicode}]), put(dir, Here),
    T = erlang:monotonic_time(millisecond),
    R = [M:run(Id, Here) || M <- Mods, erlang:function_exported(M, ids, 0), Id <- M:ids(), Args =:= [] orelse lists:member(Id, Args)],
    io:format("~ntime: ~.1f s~n", [(erlang:monotonic_time(millisecond) - T) / 1000]),
    halt(case R of [] -> 1; _ -> 0 end).
