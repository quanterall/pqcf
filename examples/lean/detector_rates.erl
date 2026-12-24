%% The exact detector statistics of an error model, certified by Lean 4 (pq_qec, pq_lean, decision record Q1).
%%
%% PQCF reads a detector error model in Stim's flattened text form, computes every detector's firing probability,
%% the expected detection events per shot and the per-round sums in exact rationals, writes them out for the
%% consumer, and asks lean-check to check the arithmetic of a few of them, including the total.
%%
%%   LEAN_CHECK_SRC=../erlang-lean4 DEMO=detector_rates sh examples/lean/run.sh
%%   ARGS=', "examples/lean/data/surface_d5_p006.dem", "/tmp/rates.json"' ... (the defaults)
%%
%% The first argument is the lean-check node, or `local` when lean_check runs in this node, or `none` for the
%% statistics and the Lean sources without a check.
-module(detector_rates).
-export([main/1, main/2, main/3]).

main(Node) -> main(Node, "examples/lean/data/surface_d5_p006.dem", "/tmp/detector-rates.json").
main(Node, Dem) -> main(Node, Dem, "/tmp/detector-rates.json").

main(Node, Dem, Out) ->
    ok = io:setopts([{encoding, unicode}]),
    {ok, Bin} = file:read_file(Dem),
    {ok, M} = pq_qec:from_dem(Bin),
    #{detectors := N, mechanisms := Ms} = M,
    T0 = erlang:monotonic_time(millisecond),
    Rates = pq_qec:detector_rates(M),
    Total = pq_qec:total(M),
    Sums = pq_qec:round_sums(M),
    Ms_ms = erlang:monotonic_time(millisecond) - T0,
    io:format("~s: ~p detectors, ~p mechanisms; exact rates, total and round sums in ~p ms~n",
              [filename:basename(Dem), N, length(Ms), Ms_ms]),
    ok = file:write_file(Out, json(M, Rates, Total, Sums, Dem)),
    io:format("~s written~n~n", [Out]),
    certify(Node, M, Rates, Total).

%% the certificates: the detector with the fewest mechanisms, the one with the most, and the total
certify(none, _, _, _) -> ok;
certify(Node, M, Rates, Total) ->
    Opts = #{checker => case Node of local -> local; _ -> {node, Node} end},
    Counts = [{length(flipping(M, D)), D} || D <- lists:seq(0, maps:get(detectors, M) - 1)],
    {_, Few} = lists:min(Counts),
    {_, Many} = lists:max(Counts),
    [show(io_lib:format("detector ~p (~p mechanisms), rate ~s", [D, length(flipping(M, D)),
                                                                 pq_qec:decimal_string(maps:get(D, Rates), 10)]),
          pq_lean:detector_rate(flipping(M, D), Opts)) || D <- [Few, Many]],
    Rs = [maps:get(D, Rates) || D <- lists:seq(0, maps:get(detectors, M) - 1)],
    show(io_lib:format("the total, ~s detection events per shot", [pq_qec:decimal_string(Total, 6)]),
         pq_lean:detector_total(Rs, Opts)),
    % a rate that is wrong in its last digit must be rejected
    Wrong = pq_sym_exact:radd(maps:get(Few, Rates), {1, 1000000000}),
    {ok, #{verdict := V}} = pq_lean:detector_rate(flipping(M, Few), Opts#{claim => Wrong}),
    io:format("== a rate wrong by 1e-9 -> ~p~n", [maps:get(status, V)]).

flipping(#{mechanisms := Ms}, D) -> [P || {P, Ds} <- Ms, lists:member(D, Ds)].

show(Title, {ok, #{source := Src, verdict := V}}) ->
    io:format("== ~s~n   Lean source ~p bytes -> ~p (~p ms), axioms ~p~n",
              [Title, byte_size(Src), maps:get(status, V), maps:get(elapsed_ms, V),
               [A || #{axioms := A} <- maps:get(theorems, V)]]).

%%% The result for the consumer: exact numerator/denominator and a decimal, per detector and per round

json(M, Rates, Total, Sums, Dem) ->
    Ds = lists:seq(0, maps:get(detectors, M) - 1),
    [<<"{\n \"what\": \"the exact detector statistics of ">>, filename:basename(Dem),
     <<", computed by PQCF (pq_qec) in exact rationals\",\n \"mechanisms\": ">>,
     integer_to_binary(length(maps:get(mechanisms, M))),
     % the total and the round sums as decimals: their exact fractions are sums of the rates below, whose common
     % denominators run to thousands of digits and carry no information the rates do not
     <<",\n \"total_detection_events\": ">>, pq_qec:decimal_string(Total, 12),
     <<",\n \"round_sums\": {">>,
     lists:join(<<", ">>, [[$", pq_qec:decimal_string(R, 0), <<"\": ">>,
                            pq_qec:decimal_string(maps:get(R, Sums), 12)] || R <- pq_qec:rounds(M)]),
     <<"},\n \"detector_rates\": [\n  ">>,
     lists:join(<<",\n  ">>, [q(maps:get(D, Rates)) || D <- Ds]),
     <<"\n ]\n}\n">>].

%% a rational as a decimal of 12 digits. The exact fractions have numerators and denominators of hundreds to
%% thousands of digits (35 decimals per mechanism, up to 80 mechanisms on one detector); they are not written here,
%% where they would be unreadable, but recomputed from the model by pq_qec, and the certified ones are in the Lean
%% statements, which carry the mechanism list and the fraction in full.
q(Q) -> pq_qec:decimal_string(Q, 12).
