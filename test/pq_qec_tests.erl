%% pq_qec: the detector statistics of an error model, exactly (decision record Q1). The formulas are checked against
%% a brute-force enumeration of the mechanisms' 2^m outcomes, in exact rationals.
-module(pq_qec_tests).
-include_lib("eunit/include/eunit.hrl").

-define(DEM, <<"# a two-detector model\n"
               "error(0.01) D0 D1\n"
               "error(0.02) D1 L0\n"
               "detector(1, 2, 0) D0\n"
               "detector(1, 4, 1) D1\n">>).

from_dem_test() ->
    {ok, M} = pq_qec:from_dem(?DEM),
    ?assertEqual(2, maps:get(detectors, M)),
    ?assertEqual([{{1, 100}, [0, 1]}, {{1, 50}, [1]}], maps:get(mechanisms, M)),
    ?assertEqual([{1, 1}, {4, 1}, {1, 1}], maps:get(1, maps:get(coords, M))),
    % decomposed errors ('^' between the parts) flip the union; a line without coordinates is allowed
    {ok, N} = pq_qec:from_dem(<<"error(0.5) D0 ^ D1\ndetector D0\n">>),
    ?assertEqual([{{1, 2}, [0, 1]}], maps:get(mechanisms, N)),
    % a model that is not flattened would need the repeat block expanded: an error, not a silent wrong rate
    ?assertMatch({error, {not_a_flattened_dem, _}}, pq_qec:from_dem(<<"repeat 5 {\nerror(0.01) D0\n}\n">>)).

decimals_test() ->
    Of = fun(P) -> {ok, #{mechanisms := [{Q, _}]}} = pq_qec:from_dem(<<"error(", P/binary, ") D0\n">>), Q end,
    ?assertEqual({1, 1000}, Of(<<"0.001">>)),
    ?assertEqual({1, 100000}, Of(<<"1e-05">>)),
    ?assertEqual({3, 2000}, Of(<<"0.0015">>)),
    ?assertEqual({1, 2}, Of(<<"0.5">>)),
    ?assertEqual({0, 1}, Of(<<"0">>)),
    % the decimal as written, not the nearest float: 0.006 is 3/500 exactly
    ?assertEqual({3, 500}, Of(<<"0.006">>)).

%% every statistic against the enumeration of the mechanisms' outcomes
brute_force_test() ->
    Ms = [{{1, 10}, [0, 1]}, {{1, 5}, [1, 2]}, {{3, 100}, [0]}, {{1, 50}, [0, 1, 2]}, {{7, 100}, [2]}],
    M = #{detectors => 3, mechanisms => Ms, coords => #{0 => [{1, 1}, {1, 1}, {0, 1}],
                                                       1 => [{1, 1}, {3, 1}, {0, 1}],
                                                       2 => [{1, 1}, {5, 1}, {1, 1}]}},
    Rates = pq_qec:detector_rates(M),
    [?assertEqual(brute(Ms, [D], 3), maps:get(D, Rates)) || D <- [0, 1, 2]],
    [?assertEqual(brute(Ms, [I, J], 3), pq_qec:pair_rate(M, I, J)) || {I, J} <- [{0, 1}, {0, 2}, {1, 2}]],
    Sum = lists:foldl(fun(D, A) -> pq_sym_exact:radd(A, maps:get(D, Rates)) end, {0, 1}, [0, 1, 2]),
    ?assertEqual(Sum, pq_qec:total(M)),
    ?assertEqual([{0, 1}, {1, 1}], pq_qec:rounds(M)),
    Sums = pq_qec:round_sums(M),
    ?assertEqual(pq_sym_exact:radd(maps:get(0, Rates), maps:get(1, Rates)), maps:get({0, 1}, Sums)),
    ?assertEqual(maps:get(2, Rates), maps:get({1, 1}, Sums)).

%% P(every detector of S fires), summed over the 2^m outcomes of the mechanisms
brute(Ms, S, _N) ->
    lists:foldl(fun(Bits, Acc) ->
                        {W, Fired} = outcome(Ms, Bits),
                        case lists:all(fun(D) -> lists:member(D, Fired) end, S) of
                            true -> pq_sym_exact:radd(Acc, W);
                            false -> Acc
                        end
                end, {0, 1}, [[(B bsr I) band 1 || I <- lists:seq(0, length(Ms) - 1)]
                              || B <- lists:seq(0, (1 bsl length(Ms)) - 1)]).

outcome(Ms, Bits) ->
    lists:foldl(fun({{P, Ds}, 1}, {W, F}) -> {pq_sym_exact:rmul(W, P), flip(Ds, F)};
                   ({{P, _}, 0}, {W, F}) -> {pq_sym_exact:rmul(W, pq_sym_exact:rsub({1, 1}, P)), F}
                end, {{1, 1}, []}, lists:zip(Ms, Bits)).

flip(Ds, F) -> lists:foldl(fun(D, A) -> case lists:member(D, A) of true -> A -- [D]; false -> [D | A] end end, F, Ds).

%% a mechanism of probability 1/2 makes every detector it flips fair, whatever else touches it
half_test() ->
    {ok, M} = pq_qec:from_dem(<<"error(0.5) D0\nerror(0.1) D0\n">>),
    ?assertEqual({1, 2}, maps:get(0, pq_qec:detector_rates(M))),
    % and independent of a detector it does not touch
    {ok, N} = pq_qec:from_dem(<<"error(0.5) D0\nerror(0.1) D1\n">>),
    ?assertEqual(pq_sym_exact:rmul({1, 2}, {1, 10}), pq_qec:pair_rate(N, 0, 1)).

empty_test() ->
    {ok, M} = pq_qec:from_dem(<<"error(0) D0\ndetector(0, 0, 0) D0\n">>),
    ?assertEqual({0, 1}, pq_qec:total(M)),
    ?assertEqual({0, 1}, pq_qec:rate([])).

%%% The variance of the total (FR-Q07)

%% against the enumeration of the mechanisms' outcomes, on a model whose mechanisms overlap
variance_test() ->
    Ms = [{{1, 100}, [0, 1]}, {{1, 50}, [1]}, {{3, 100}, [0, 1, 2]}],
    M = #{detectors => 3, mechanisms => Ms, coords => #{}},
    {E, E2} = moments(Ms, 3),
    ?assertEqual(E, pq_qec:total(M)),
    ?assertEqual(pq_sym_exact:rsub(E2, pq_sym_exact:rmul(E, E)), pq_qec:total_variance(M)),
    % every pair here shares a mechanism, so all three covariances are listed
    ?assertEqual(3, maps:size(pq_qec:covariances(M))).

%% a weighted sum against the enumeration: all weights one is the total; D0 - D2 is a contrast
linear_variance_test() ->
    Ms = [{{1, 100}, [0, 1]}, {{1, 50}, [1]}, {{3, 100}, [0, 1, 2]}, {{1, 20}, [2]}],
    M = #{detectors => 3, mechanisms => Ms, coords => #{}},
    All = #{0 => {1, 1}, 1 => {1, 1}, 2 => {1, 1}},
    ?assertEqual(pq_qec:total_variance(M), pq_qec:linear_variance(M, All)),
    Contrast = #{0 => {1, 1}, 2 => {-1, 1}},
    ?assertEqual(weighted_variance(Ms, Contrast), pq_qec:linear_variance(M, Contrast)),
    Odd = #{0 => {1, 2}, 1 => {-3, 1}, 2 => {2, 3}},
    ?assertEqual(weighted_variance(Ms, Odd), pq_qec:linear_variance(M, Odd)).

%% Var(Σ c_i D_i) over the 2^m outcomes of the mechanisms
weighted_variance(Ms, Coeffs) ->
    {E, E2} = lists:foldl(fun(B, {Sa, Sb}) ->
                                  Bits = [(B bsr I) band 1 || I <- lists:seq(0, length(Ms) - 1)],
                                  {W, Fired} = outcome(Ms, Bits),
                                  X = lists:foldl(fun(D, Acc) -> pq_sym_exact:radd(Acc, maps:get(D, Coeffs, {0, 1})) end,
                                                  {0, 1}, Fired),
                                  {pq_sym_exact:radd(Sa, pq_sym_exact:rmul(W, X)),
                                   pq_sym_exact:radd(Sb, pq_sym_exact:rmul(W, pq_sym_exact:rmul(X, X)))}
                          end, {{0, 1}, {0, 1}}, lists:seq(0, (1 bsl length(Ms)) - 1)),
    pq_sym_exact:rsub(E2, pq_sym_exact:rmul(E, E)).

%% detectors that share no mechanism are exactly uncorrelated, and then the variance is the diagonal alone
independent_test() ->
    {ok, M} = pq_qec:from_dem(<<"error(0.1) D0\nerror(0.2) D1\nerror(0.3) D2\n">>),
    ?assertEqual(#{}, pq_qec:covariances(M)),
    Rates = pq_qec:detector_rates(M),
    Diagonal = lists:foldl(fun(D, Acc) ->
                                  P = maps:get(D, Rates),
                                  pq_sym_exact:radd(Acc, pq_sym_exact:rmul(P, pq_sym_exact:rsub({1, 1}, P)))
                          end, {0, 1}, [0, 1, 2]),
    ?assertEqual(Diagonal, pq_qec:total_variance(M)),
    % and a shared mechanism makes the covariance positive
    {ok, N} = pq_qec:from_dem(<<"error(0.1) D0 D1\n">>),
    [{_, Cov}] = maps:to_list(pq_qec:covariances(N)),
    ?assert(pq_sym_exact:rcmp(Cov, {0, 1}) > 0).

%% {E[T], E[T^2]} over the 2^m outcomes of the mechanisms
moments(Ms, _N) ->
    lists:foldl(fun(B, {Sa, Sb}) ->
                        Bits = [(B bsr I) band 1 || I <- lists:seq(0, length(Ms) - 1)],
                        {W, Fired} = outcome(Ms, Bits),
                        T = pq_sym_exact:rat(length(Fired), 1),
                        {pq_sym_exact:radd(Sa, pq_sym_exact:rmul(W, T)),
                         pq_sym_exact:radd(Sb, pq_sym_exact:rmul(W, pq_sym_exact:rmul(T, T)))}
                end, {{0, 1}, {0, 1}}, lists:seq(0, (1 bsl length(Ms)) - 1)) .

%%% Code capacity (FR-Q05, FR-Q06)

%% the enumeration has one term per failing pattern, and the two polynomials agree term by term after expansion
repetition_test() ->
    [begin
         {add, Terms} = pq_qec:repetition_failure(D),
         % for odd d exactly half of the 2^d patterns have more than half of their bits flipped
         ?assertEqual(1 bsl (D - 1), length(Terms)),
         {add, Closed} = pq_qec:repetition_failure_binomial(D),
         ?assertEqual((D + 1) div 2, length(Closed))
     end || D <- [3, 5, 7, 9]],
    % and the same value at a point: d = 3 gives 3p^2(1 - p) + p^3, which is 28/1000 at p = 1/10
    ?assertEqual({7, 250}, at(pq_qec:repetition_failure(3), {1, 10})),
    ?assertEqual({7, 250}, at(pq_qec:repetition_failure_binomial(3), {1, 10})),
    % d = 5 at p = 1/2 is a half: a majority of five fair bits is as likely to be wrong as right
    ?assertEqual({1, 2}, at(pq_qec:repetition_failure(5), {1, 2})),
    ?assertEqual({1, 2}, at(pq_qec:repetition_failure_binomial(5), {1, 2})),
    % no error at p = 0, certain failure at p = 1
    [?assertEqual({0, 1}, at(pq_qec:repetition_failure(D), {0, 1})) || D <- [3, 5, 7]],
    [?assertEqual({1, 1}, at(pq_qec:repetition_failure(D), {1, 1})) || D <- [3, 5, 7]].

%% the expression at p = Q, in exact rationals
at({add, Ts}, Q) -> lists:foldl(fun(T, A) -> pq_sym_exact:radd(A, at(T, Q)) end, {0, 1}, Ts);
at({mul, Ts}, Q) -> lists:foldl(fun(T, A) -> pq_sym_exact:rmul(A, at(T, Q)) end, {1, 1}, Ts);
at({pow, E, K}, Q) -> lists:foldl(fun(_, A) -> pq_sym_exact:rmul(A, at(E, Q)) end, {1, 1}, lists:seq(1, K));
at({sym, p}, Q) -> Q;
at(N, _) when is_integer(N) -> pq_sym_exact:rat(N, 1).
