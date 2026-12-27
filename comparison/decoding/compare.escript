#!/usr/bin/env escript
%% pq_matching against PyMatching on the same syndromes, every correction proved minimal by its cuts (README.md).
%%   rebar3 compile && escript comparison/decoding/compare.escript [DIR]
%% DIR as written by sample.py, default comparison/decoding/data (a part of the published run)
-mode(compile).
main(Args) ->
    [code:add_patha(D) || D <- filelib:wildcard("_build/default/lib/*/ebin")],
    Dir = case Args of [D | _] -> D; [] -> filename:join(filename:dirname(escript:script_name()), "data") end,
    io:format("| model | detectors | edges | syndromes | mean fired | proved minimal | weight as PyMatching | prediction as PyMatching | failures PQCF | failures PyMatching |~n"
              "| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |~n"),
    [one(filename:rootname(F)) || F <- lists:sort(filelib:wildcard(filename:join(Dir, "*.dem")))].

one(Name) ->
    {ok, Dem} = file:read_file(Name ++ ".dem"), {ok, Txt} = file:read_file(Name ++ ".txt"),
    G = #{detectors := N, edges := Es} = pq_matching:from_dem(Dem, 1000),
    Rows = [[binary_to_integer(X) || X <- string:lexemes(L, " ")] || L <- binary:split(Txt, <<"\n">>, [global]), L =/= <<>>],
    R = pmap(fun([W, P, O | T]) ->
                     #{weight := Wq, flips := F} = C = pq_matching:correct(G, T),
                     {length(T), b(pq_matching:check(G, T, C) =:= ok), b(Wq =:= W), b(F =:= P), b(F =/= O), b(P =/= O)}
             end, Rows),
    Sum = fun(I) -> lists:sum([element(I, X) || X <- R]) end,
    io:format("| ~s | ~p | ~p | ~p | ~.1f | ~p | ~p | ~p | ~p | ~p |~n",
              [filename:basename(Name), N, tuple_size(Es), length(R), Sum(1) / length(R) | [Sum(I) || I <- lists:seq(2, 6)]]).

b(true) -> 1; b(false) -> 0.

pmap(F, L) ->
    Me = self(), Ps = [spawn_link(fun() -> Me ! {self(), [F(X) || X <- C]} end) || C <- chunks(L)], lists:append([receive {P, V} -> V end || P <- Ps]).
chunks(L) when length(L) > 1000 -> {A, B} = lists:split(1000, L), [A | chunks(B)];
chunks(L) -> [L].
