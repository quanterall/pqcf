%% Two results that replace a numerical comparison with a proof (pq_qec, pq_mc, pq_lean; decision record Q2).
%%
%% 1. The repetition code's logical failure probability: PQCF enumerates the 2^d error patterns that majority
%%    decoding fails on, and writes the binomial closed form the published sweep uses; Lean proves the two are the
%%    same polynomial in p, for every p, where the sweep compares them at 22 values of it.
%% 2. The two-sided binomial test at P = 1/2, the test the sampler comparisons run through SciPy in floats: the
%%    p-value is a finite sum of rationals, and Lean adds it up.
%%
%%   LEAN_CHECK_SRC=../erlang-lean4 DEMO=exact_tests sh examples/lean/run.sh
-module(exact_tests).
-export([main/1]).

main(Node) ->
    ok = io:setopts([{encoding, unicode}]),
    Opts = #{checker => case Node of local -> local; none -> none; _ -> {node, Node} end},
    % d = 9 puts 256 patterns in front of the kernel and takes about 20 minutes of it; the smaller ones are seconds
    [show(io_lib:format("repetition code, d = ~p: ~p enumerated patterns against the binomial form",
                        [D, length(element(2, pq_qec:repetition_failure(D)))]),
          pq_lean:repetition_failure(D, Opts#{timeout => 1800000})) || D <- [3, 5, 7, 9]],
    [show(io_lib:format("binomial test, ~p of ~p: p = ~s", [K, N, pq_qec:decimal_string(pq_mc:binomial_test_half(K, N), 10)]),
          pq_lean:binomial_test(K, N, Opts)) || {K, N} <- [{3, 10}, {41, 100}, {120, 256}]],
    % the p-value stays exact where the certificate does not fit: 4812 of 10,000 is 0.000176546783633..
    io:format("== binomial test, 4812 of 10000: p = ~s~n   ~p~n",
              [pq_qec:decimal_string(pq_mc:binomial_test_half(4812, 10000), 12),
               pq_lean:binomial_test(4812, 10000, Opts)]),
    % the enumeration with one pattern dropped is a different polynomial, and Lean says so
    {add, [_ | Short]} = pq_qec:repetition_failure(5),
    case pq_lean:identity({add, Short}, pq_qec:repetition_failure_binomial(5),
                          Opts#{name => <<"pqcf_repetition_short">>}) of
        {ok, #{verdict := V}} -> io:format("== the enumeration missing one pattern -> ~p~n", [maps:get(status, V)]);
        {ok, _} -> io:format("== the enumeration missing one pattern -> not checked~n")
    end.

show(Title, {ok, #{source := Src, verdict := V}}) ->
    io:format("== ~s~n   Lean source ~p bytes -> ~p (~p ms)~n",
              [Title, byte_size(Src), maps:get(status, V), maps:get(elapsed_ms, V)]),
    [io:format("   ~ts~n", [M]) || #{message := M} <- lists:sublist(maps:get(errors, V, []), 1)];
show(Title, {ok, #{source := Src}}) ->
    io:format("== ~s~n   Lean source ~p bytes, not checked~n", [Title, byte_size(Src)]).
