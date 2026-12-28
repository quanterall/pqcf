#!/usr/bin/env escript
%% -*- erlang -*- coding: utf-8
%% The comparison of this study:  rebar3 compile && escript docs/reports/studies/AdS3_S3_S3_S1_mixed_flux/check.escript
-mode(compile).
main(_) ->
    Here = filename:dirname(filename:absname(escript:script_name())), Root = filename:join(Here, "../../../.."), Boz = filename:join(Root, "comparison/bozhilov"),
    true = code:add_patha(filename:join(Root, "_build/default/lib/pq/ebin")),
    [begin {ok, M, B} = compile:file(F, [binary, return_errors]), {module, M} = code:load_binary(M, F, B) end || F <- [filename:join(Boz, "bz.erl"), filename:join(Boz, "nr_strings.erl"), filename:join(Here, "study.erl")]],
    ok = io:setopts([{encoding, unicode}]), put(dir, Boz), T = erlang:monotonic_time(millisecond), study:run(Here),
    io:format("~ntime: ~.1f s~n", [(erlang:monotonic_time(millisecond) - T) / 1000]).
