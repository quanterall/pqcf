%% pq_grass: the Rust kernel against the Erlang one, and both against the rules of the algebra.
-module(pq_grass_tests).
-include_lib("eunit/include/eunit.hrl").

kernels() -> [rust, erlang].
g(I, K) -> pq_grass:new([{[I], [], 1}], 3, K).

%% N random terms, reproducible; Big: numbers beyond 128 bits
random(Seed, N, Deg, Big) ->
    {L, _} = lists:mapfoldl(fun(_, S0) ->
        {Gs, S1} = lists:foldl(fun(G, {A, S}) -> {U, T} = rand:uniform_s(S), {case U < 0.3 of true -> [G | A]; false -> A end, T} end, {[], S0}, [0, 1, 2, 3, 4, 17, 46, 47]),
        {[E1, E2, E3, E4, X, Y, D], S2} = lists:mapfoldl(fun(M, S) -> rand:uniform_s(M, S) end, S1, [2, 2, 2, 2, 19, 19, 7]),
        F = case Big of true -> 1 bsl 100 + X; false -> 1 end,
        {{Gs, [E1 - 1, E2 - 1, E3 - 1, E4 - 1], {complex, {(X - 10) * F, D}, Y - 10}}, S2}
    end, rand:seed_s(exsss, Seed), lists:seq(1, N)),
    {L, Deg}.
both({L, Deg}) -> [pq_grass:new(L, Deg, K) || K <- kernels()].
same([A, B]) -> ?assertEqual(pq_grass:terms(B), pq_grass:terms(A)).

kernels_agree_test_() ->
    [fun() ->
         [A, B, C] = [both(random(10 * S + I, 25, D, Big)) || {I, D} <- [{1, 3}, {2, 4}, {3, 3}]],
         Do = fun(F) -> same([F(X, Y, Z) || {X, Y, Z} <- lists:zip3(A, B, C)]) end,
         Do(fun(X, _, _) -> X end), Do(fun(X, Y, Z) -> pq_grass:dot([X, Y, Z], [Y, Z, X]) end), Do(fun(X, Y, _) -> pq_grass:sub(X, Y) end),
         Do(fun(X, _, _) -> pq_grass:scale({complex, {2, 3}, -5}, X) end), Do(fun(X, Y, Z) -> pq_grass:sum([X, Y, Z]) end),
         [Do(fun(X, _, _) -> pq_grass:diff(X, J) end) || J <- [1, 2, 3, 4]],
         [Do(fun(X, _, _) -> pq_grass:coeff(X, Gs, Side) end) || Gs <- [[2], [47, 0], [1, 3, 17], []], Side <- [left, right]]
     end || S <- [1, 2, 3], Big <- [false, true]].

rules_test_() ->
    [fun() ->
         [A, B, C] = [begin {L, D} = random(I, 20, 4, false), pq_grass:new(L, D, K) end || I <- [5, 6, 7]], Eq = fun(X, Y) -> ?assert(pq_grass:equal(X, Y)) end,
         Eq(pq_grass:mul(A, pq_grass:mul(B, C)), pq_grass:mul(pq_grass:mul(A, B), C)),
         Eq(pq_grass:mul(A, pq_grass:add(B, C)), pq_grass:dot([A, A], [B, C])),
         %% the element is c + theta c' with c' its left coefficient, and c + c'' theta with the right one
         [begin
              Th = pq_grass:new([{[2], [], 1}], 4, K), Rest = pq_grass:new([T || {Gs, _, _} = T <- pq_grass:terms(A), not lists:member(2, Gs)], 4, K),
              P = pq_grass:coeff(A, [2], Side), Eq(A, pq_grass:add(Rest, case Side of left -> pq_grass:mul(Th, P); right -> pq_grass:mul(P, Th) end))
          end || Side <- [left, right]],
         %% Leibniz' rule, below the cut-off degree
         Low = fun(X) -> pq_grass:new(pq_grass:terms(X), 3, K) end,
         Eq(Low(pq_grass:diff(pq_grass:mul(A, B), 2)), Low(pq_grass:dot([pq_grass:diff(A, 2), A], [B, pq_grass:diff(B, 2)]))),
         A1 = pq_grass:add(A, pq_grass:new([{[], [], {complex, 100, {1, 2}}}], 4, K)),
         Eq(pq_grass:mul(A1, pq_grass:inv(A1)), pq_grass:new([{[], [], 1}], 4, K))
     end || K <- kernels()].

generators_test_() ->
    [fun() ->
         ?assert(pq_grass:is_zero(pq_grass:mul(g(5, K), g(5, K)))),
         ?assertEqual([{[0, 47], [0, 0, 0, 0], {complex, {-1, 1}, {0, 1}}}], pq_grass:terms(pq_grass:mul(g(47, K), g(0, K)))),
         ?assertEqual([{[1, 2, 3], [1, 0, 0, 2], {complex, {1, 2}, {-1, 3}}}], pq_grass:terms(pq_grass:new([{[3, 1, 2], [1, 0, 0, 2], {complex, {2, 4}, {-1, 3}}}, {[1], [4], 7}, {[1, 1], [], 7}], 3, K))),
         ?assertError({pq_grass, not_invertible}, pq_grass:inv(g(1, K))), ?assertError({pq_grass, {bad_term, [48], []}}, pq_grass:new([{[48], [], 1}], 3, K)),
         ?assertError({pq_grass, {repeated_generator, [1, 1]}}, pq_grass:coeff(g(1, K), [1, 1], left))
     end || K <- kernels()].

bad_arguments_test() ->
    A = g(1, rust),
    ?assertError(badarg, pq_nif:grass_new(16, 1, [])), ?assertError(badarg, pq_nif:grass_new(3, 0, [])),
    ?assertError(badarg, pq_nif:grass_dot([A], [])), ?assertError(badarg, pq_nif:grass_diff(A, 5)).
