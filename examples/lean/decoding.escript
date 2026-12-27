#!/usr/bin/env escript
%% A decoding certificate: Lean 4 proves that PQCF's correction explains the syndrome and that none is lighter.
%%   rebar3 compile && escript examples/lean/decoding.escript [MODEL.dem SYNDROMES.txt LINE] > certificate.lean
%% Defaults: comparison/decoding/data/d5_p006, line 2. The file is checked by certify_all.sh or any Lean 4 with Mathlib.
main(Args) ->
    ok = io:setopts([{encoding, unicode}]), [code:add_patha(D) || D <- filelib:wildcard("_build/default/lib/*/ebin")],
    [Dem, Txt, Line] = case Args of [_, _, _] -> Args; [] -> ["comparison/decoding/data/d5_p006.dem", "comparison/decoding/data/d5_p006.txt", "2"] end,
    {ok, D} = file:read_file(Dem), {ok, T} = file:read_file(Txt), G = pq_matching:from_dem(D, 1000),
    [_, _, _ | Fired] = [binary_to_integer(X) || X <- string:lexemes(lists:nth(list_to_integer(Line), binary:split(T, <<"\n">>, [global])), " ")],
    {ok, #{source := Src}} = pq_lean:decoding(G, Fired, pq_matching:correct(G, Fired), #{checker => none}), io:put_chars(Src).
