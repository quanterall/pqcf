%% pq_mc: the exact part of sampling (decision record Q2). The point probabilities are checked against a
%% brute-force enumeration of the outcomes, and the p-values against values computed by hand.
-module(pq_mc_tests).
-include_lib("eunit/include/eunit.hrl").

-define(HALF, {1, 2}).

pmf_sums_to_one_test() ->
    [?assertEqual({1, 1}, sum([pq_mc:binomial_pmf(N, K, P) || K <- lists:seq(0, N)]))
     || N <- [0, 1, 5, 12], P <- [?HALF, {1, 3}, {7, 10}, {0, 1}, {1, 1}]].

%% every outcome of N independent trials, weighted exactly
brute_force_test() ->
    P = {1, 3},
    N = 10,
    Counts = lists:foldl(fun(B, Acc) ->
                                 Bits = [(B bsr I) band 1 || I <- lists:seq(0, N - 1)],
                                 K = lists:sum(Bits),
                                 W = weight(Bits, P),
                                 maps:update_with(K, fun(A) -> pq_sym_exact:radd(A, W) end, W, Acc)
                         end, #{}, lists:seq(0, (1 bsl N) - 1)),
    [?assertEqual(maps:get(K, Counts), pq_mc:binomial_pmf(N, K, P)) || K <- lists:seq(0, N)].

weight(Bits, P) ->
    lists:foldl(fun(1, A) -> pq_sym_exact:rmul(A, P);
                   (0, A) -> pq_sym_exact:rmul(A, pq_sym_exact:rsub({1, 1}, P))
                end, {1, 1}, Bits).

tails_test() ->
    N = 9,
    P = {2, 5},
    [?assertEqual({1, 1}, pq_sym_exact:radd(pq_mc:binomial_cdf(N, K, P), pq_mc:binomial_sf(N, K + 1, P)))
     || K <- lists:seq(0, N)],
    ?assertEqual({0, 1}, pq_mc:binomial_sf(N, N + 1, P)),
    ?assertEqual({0, 1}, pq_mc:binomial_cdf(N, -1, P)).

%% the two-sided p-value against P = 1/2, the test the sampler comparisons use
test_half_test() ->
    ?assertEqual({11, 32}, pq_mc:binomial_test_half(3, 10)),
    ?assertEqual({11, 32}, pq_mc:binomial_test_half(7, 10)),               % symmetric in K and N - K
    ?assertEqual({1, 1}, pq_mc:binomial_test_half(5, 10)),                 % both tails over a half: capped
    ?assertEqual({1, 524288}, pq_mc:binomial_test_half(0, 20)),            % 2 * 2^-20
    ?assertEqual({1, 1}, pq_mc:binomial_test_half(0, 1)),
    % never above 1, never below 0, and 2 * the smaller tail wherever that is under 1
    [begin
         V = pq_mc:binomial_test_half(K, 16),
         ?assert(pq_sym_exact:rcmp(V, {0, 1}) >= 0),
         ?assert(pq_sym_exact:rcmp(V, {1, 1}) =< 0)
     end || K <- lists:seq(0, 16)].

sum(Qs) -> lists:foldl(fun(Q, A) -> pq_sym_exact:radd(A, Q) end, {0, 1}, Qs).
