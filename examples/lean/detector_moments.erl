%% The exact moments the deployment tests of quantum_computing_simulations need (pq_qec, decision record Q1): for
%% each error model, the mean and the variance of the total detection events per shot, of each round's sum, and of
%% the first round minus the final round, all in exact rationals and printed as decimals. With them a test's
%% threshold comes from the model instead of from nominal samples.
%%
%%   erl -noshell -pa _build/default/lib/pq/ebin -pa . -eval 'detector_moments:main(["a.dem", "b.dem"], "out.json"), halt().'
-module(detector_moments).
-export([main/2]).

main(Dems, Out) ->
    Rows = [model(D) || D <- Dems],
    ok = file:write_file(Out, [<<"{\n \"what\": \"exact means and variances of the detection events per shot of each "
                                  "model: the total, each round's sum, and the first round minus the final round, "
                                  "computed by PQCF (pq_qec:linear_variance/2) in exact rationals\",\n \"models\": [\n">>,
                               lists:join(<<",\n">>, Rows), <<"\n ]\n}\n">>]),
    io:format("~s written~n", [Out]).

model(Dem) ->
    T0 = erlang:monotonic_time(millisecond),
    {ok, Bin} = file:read_file(Dem),
    {ok, M} = pq_qec:from_dem(Bin),
    Mo = pq_qec:moments(M),
    #{rates := Rates} = Mo,
    #{coords := Coords} = M,
    Rounds = pq_qec:rounds(M),
    InRound = fun(R) -> [D || {D, [_, _, T | _]} <- maps:to_list(Coords), T =:= R] end,
    Weights = fun(Ds, W) -> maps:from_list([{D, W} || D <- Ds]) end,
    Mean = fun(Coeffs) -> maps:fold(fun(D, W, A) -> pq_sym_exact:radd(A, pq_sym_exact:rmul(W, maps:get(D, Rates))) end,
                                    {0, 1}, Coeffs) end,
    Stat = fun(Name, Coeffs) ->
                   [$", Name, <<"\": {\"mean\": ">>, pq_qec:decimal_string(Mean(Coeffs), 12),
                    <<", \"variance\": ">>, pq_qec:decimal_string(pq_qec:linear_variance(Mo, Coeffs), 12), $}]
           end,
    All = Weights(maps:keys(Rates), {1, 1}),
    First = hd(Rounds),
    Final = lists:last(Rounds),
    Contrast = maps:merge(Weights(InRound(First), {1, 1}), Weights(InRound(Final), {-1, 1})),
    RoundStats = [Stat(["round ", pq_qec:decimal_string(R, 0)], Weights(InRound(R), {1, 1})) || R <- Rounds],
    io:format("~s: ~p detectors, ~p pairs sharing a mechanism, in ~p s~n",
              [filename:basename(Dem), maps:size(Rates), maps:size(maps:get(covariances, Mo)),
               (erlang:monotonic_time(millisecond) - T0) div 1000]),
    [<<"  {\"model\": \"">>, filename:basename(Dem), <<"\", \"detectors\": ">>, integer_to_binary(maps:size(Rates)),
     <<", \"sharing_pairs\": ">>, integer_to_binary(maps:size(maps:get(covariances, Mo))), <<",\n   ">>,
     lists:join(<<",\n   ">>, [Stat("total", All), Stat("first_minus_final_round", Contrast) | RoundStats]), <<"}">>].
