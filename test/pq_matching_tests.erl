%% pq_matching: against exhaustive search on small graphs, PyMatching's weights on a surface code, and its own proof of optimality.
-module(pq_matching_tests).
-include_lib("eunit/include/eunit.hrl").

%% a path of three detectors with the boundary at both ends
path() -> pq_matching:graph(3, [{0, boundary, 2, 1}, {0, 1, 3, 0}, {1, 2, 3, 0}, {2, boundary, 2, 0}]).

path_test() ->
    G = path(),
    ?assertMatch(#{edges := [], weight := 0, flips := 0, cuts := []}, pq_matching:correct(G, [])),
    ?assertMatch(#{edges := [0], weight := 2, flips := 1}, pq_matching:correct(G, [0])),
    % through the boundary: 4 instead of 6
    ?assertMatch(#{edges := [0, 3], weight := 4, flips := 1}, pq_matching:correct(G, [2, 0])),
    ?assertEqual(5, maps:get(weight, pq_matching:correct(G, [1]))),
    [?assertEqual(ok, pq_matching:check(G, T, pq_matching:correct(G, T))) || T <- [[], [0], [1], [2], [0, 1], [0, 2], [1, 2], [0, 1, 2]]].

random_test_() -> {timeout, 60, fun() ->
    _ = rand:seed(exsss, 7),
    [begin
         N = 2 + rand:uniform(5), M = min(10, N + rand:uniform(6)),
         Es = [begin U = rand:uniform(N) - 1, V = rand:uniform(N + 1) - 1, {U, if V =:= U; V =:= N -> boundary; true -> V end, rand:uniform(9) - 1, rand:uniform(2) - 1} end || _ <- lists:seq(1, M)],
         G = pq_matching:graph(N, Es), T = [V || V <- lists:seq(0, N - 1), rand:uniform(2) =:= 1],
         case brute(G, T, M) of
             none -> ?assertError({pq_matching, no_correction}, pq_matching:correct(G, T));
             W -> C = pq_matching:correct(G, T), ?assertEqual(W, maps:get(weight, C)), ?assertEqual(ok, pq_matching:check(G, T, C))
         end
     end || _ <- lists:seq(1, 600)] end}.

brute(G, T, M) ->
    lists:foldl(fun(B, A) -> Is = [I || I <- lists:seq(0, M - 1), (B bsr I) band 1 =:= 1],
                             case pq_matching:syndrome(G, Is) of T -> min(A, pq_matching:weight(G, Is)); _ -> A end end, none, lists:seq(0, (1 bsl M) - 1)).

%% nested blossoms: many fired detectors on a grid with nearly equal weights
grid_test_() -> {timeout, 60, fun() ->
    _ = rand:seed(exsss, 11), L = 10, W = fun() -> 20 + rand:uniform(5) end,
    G = pq_matching:graph(L * L, [{X + Y * L, X + 1 + Y * L, W(), 0} || Y <- lists:seq(0, L - 1), X <- lists:seq(0, L - 2)]
                                  ++ [{X + Y * L, X + (Y + 1) * L, W(), 0} || Y <- lists:seq(0, L - 2), X <- lists:seq(0, L - 1)] ++ [{Y * L, boundary, 25, 1} || Y <- lists:seq(0, L - 1)]),
    [begin T = [V || V <- lists:seq(0, L * L - 1), rand:uniform() < P], ?assertEqual(ok, pq_matching:check(G, T, pq_matching:correct(G, T))) end
     || P <- [0.1, 0.3, 0.6, 1.0], _ <- lists:seq(1, 25)] end}.

data(F) -> {ok, B} = file:read_file(filename:join([code:lib_dir(pq), "..", "..", "..", "..", "comparison", "decoding", "data", F])), B.

pymatching_test_() -> {timeout, 60, fun() ->
    G = pq_matching:from_dem(data("d5_p006.dem"), 1000), ?assertMatch(#{detectors := 120}, G),
    [begin
         [W, _, _ | T] = [binary_to_integer(X) || X <- string:lexemes(L, " ")], C = pq_matching:correct(G, T),
         ?assertEqual(W, maps:get(weight, C)), ?assertEqual(ok, pq_matching:check(G, T, C))
     end || L <- binary:split(data("d5_p006.txt"), <<"\n">>, [global]), L =/= <<>>] end}.

%% a correction that is not minimal, a wrong weight, a cut too many: each is refused
check_test() ->
    G = path(), T = [0, 2], C = #{cuts := Cuts} = pq_matching:correct(G, T),
    ?assertMatch({error, [optimal]}, pq_matching:check(G, T, C#{edges := [1, 2], weight := 6, flips := 0})),
    ?assertMatch({error, [weight, optimal]}, pq_matching:check(G, T, C#{weight := 3})),
    ?assertMatch({error, [syndrome | _]}, pq_matching:check(G, T, C#{edges := [0]})),
    ?assertMatch({error, [packing, optimal]}, pq_matching:check(G, T, C#{cuts := [{1, [0]} | Cuts]})),
    ?assertMatch({error, [cuts | _]}, pq_matching:check(G, T, C#{cuts := [{4, [0, 2]}, {4, [0]}]})).

from_dem_test() ->
    % 0.1 twice on one edge: 0.18; a part without detectors is dropped
    #{detectors := 3, edges := Es} = pq_matching:from_dem("error(0.1) D0 D1 ^ D1 L0\nerror(1e-1) D1 D0\nerror(0.3) L0\ndetector(0, 1) D2 # last\n", 100),
    ?assertEqual({{0, 1, round(100 * math:log(0.82 / 0.18)), 0}, {1, 3, round(100 * math:log(9)), 1}}, Es),
    ?assertError({pq_matching, {not_decomposed, [0, 1, 2]}}, pq_matching:from_dem("error(0.1) D0 D1 D2\n", 100)),
    ?assertError({pq_matching, {line, _}}, pq_matching:from_dem("repeat 3 {\n", 100)),
    ?assertError({pq_matching, {syndrome, _}}, pq_matching:correct(path(), [3])),
    ?assertError({pq_matching, edges}, pq_matching:graph(2, [{0, 0, 1, 0}])).

lean_test() ->
    G = path(), {ok, #{source := S}} = pq_lean:decoding(G, [0, 2], pq_matching:correct(G, [0, 2]), #{checker => none}),
    ?assertMatch({_, _}, binary:match(S, <<"def fired : List ℕ := [0, 2]"/utf8>>)), ?assertMatch({_, _}, binary:match(S, <<"weight correction = 4">>)),
    ?assertMatch({error, _}, pq_lean:decoding(G, [0], pq_matching:correct(G, [0, 2]), #{checker => none})).
