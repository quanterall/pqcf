#!/usr/bin/env escript
%% The corrections of another decoder, checked: does each explain its syndrome, and how far is its weight from the least one?
%%   rebar3 compile && escript comparison/decoding/union_find.escript DIR > decoder-corrections.csv
%% DIR: NAME.json, NAME.txt and NAME.cor as tools/correction_runs.exs of quantum_computing_simulations reads and writes them.
%% The least weight is pq_matching:correct/2's, each time proved by its cuts. Weights: round(1000 log((1 - p)/p)).
-mode(compile).
main([Dir]) ->
    [code:add_patha(D) || D <- filelib:wildcard("_build/default/lib/*/ebin")],
    io:format("model,syndromes,explain_the_syndrome,predictions_as_the_edges_say,of_least_weight,mean_excess_percent,largest_excess_percent,failures,failures_least_weight~n"),
    [one(filename:rootname(F)) || F <- lists:sort(filelib:wildcard(filename:join(Dir, "*.json")))].

one(Name) ->
    {ok, Json} = file:read_file(Name ++ ".json"), #{<<"detectors">> := N, <<"edges">> := Es} = json:decode(Json),
    G = pq_matching:graph(N, [{U, case V of -1 -> boundary; _ -> V end, round(1000 * math:log((1 - P) / P)), O} || [U, V, P, O] <- Es]),
    R = pmap(fun({[Q | C], [_, _, O | T]}) ->
                     M = #{weight := W, flips := F} = pq_matching:correct(G, T), ok = pq_matching:check(G, T, M), V = pq_matching:weight(G, C),
                     {b(pq_matching:syndrome(G, C) =:= lists:sort(T)), b(pq_matching:flips(G, C) =:= Q), b(V =:= W), V, W,
                      case W of 0 -> 0.0; _ -> V / W - 1 end, b(Q =/= O), b(F =/= O)}
             end, lists:zip(rows(Name ++ ".cor"), rows(Name ++ ".txt"))),
    S = fun(I) -> lists:sum([element(I, X) || X <- R]) end,
    io:format("~s,~p,~p,~p,~p,~.3f,~.1f,~p,~p~n", [filename:basename(Name), length(R), S(1), S(2), S(3), 100 * (S(4) / S(5) - 1),
                                                   100 * lists:max([element(6, X) || X <- R]), S(7), S(8)]).

b(true) -> 1; b(false) -> 0.
rows(F) -> {ok, B} = file:read_file(F), [[binary_to_integer(X) || X <- string:lexemes(L, " ")] || L <- binary:split(B, <<"\n">>, [global]), L =/= <<>>].
pmap(F, L) ->
    Me = self(), Ps = [spawn_link(fun() -> Me ! {self(), [F(X) || X <- C]} end) || C <- chunks(L)], lists:append([receive {P, V} -> V end || P <- Ps]).
chunks(L) when length(L) > 1000 -> {A, B} = lists:split(1000, L), [A | chunks(B)];
chunks(L) -> [L].
