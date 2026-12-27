%% pq_qq_prompt: gauge invariance of each colour order, Rust against Erlang, and the published cross sections
-module(pq_qq_prompt_tests).
-include_lib("eunit/include/eunit.hrl").

near(A, B, Eps) -> ?assert(abs(A - B) < Eps).

%% three light-like momenta that sum to {2 E, 0}: fractions x1, x2, x3 of E in a plane turned out of the beam
momenta(E, X1, X2) ->
    X3 = 2 - X1 - X2, C = (X3 * X3 - X1 * X1 - X2 * X2) / (2 * X1 * X2), S = math:sqrt(1 - C * C), {A, B} = {{0.36, 0.48, 0.8}, {0.8, -0.6, 0.0}},
    V = fun(P, Q) -> [X, Y, Z] = [P * element(I, A) + Q * element(I, B) || I <- [1, 2, 3]], {math:sqrt(P * P + Q * Q), X, Y, Z} end,
    {V(E * X1, 0.0), V(E * X2 * C, E * X2 * S), V(-E * (X1 + X2 * C), -E * X2 * S)}.

gauge_test() ->
    {Kg, K1, K2} = momenta(12.0, 0.7, 0.55), Tr = fun({E, X, Y, Z}) -> T = math:sqrt(X * X + Y * Y), {0.0, X * Z / (E * T), Y * Z / (E * T), -T / E} end,
    {G, A, B} = {Tr(Kg), Tr(K1), Tr(K2)}, M = fun(H, X, Y, Z, C) -> {{P, Q}, {R, S}} = pq_qq_prompt:orders({12.0, 1.67}, H, X, Y, Z, C), {abs(P) + abs(Q), abs(R) + abs(S)} end,
    [begin
         {X, Y} = M(H, {Kg, G}, {K1, A}, {K2, B}, 1.0), ?assert(X > 1.0e-4 andalso Y > 1.0e-4),
         [begin {V, W} = M(H, P1, P2, P3, 1.0), near(V, 0, 1.0e-12), near(W, 0, 1.0e-12) end
          || {P1, P2, P3} <- [{{Kg, Kg}, {K1, A}, {K2, B}}, {{Kg, G}, {K1, K1}, {K2, B}}, {{Kg, G}, {K1, A}, {K2, K2}}]],
         % not without the three-gluon vertex
         {V0, _} = M(H, {Kg, G}, {K1, K1}, {K2, B}, 0.0), ?assert(V0 > 1.0e-4)
     end || H <- [{-1, -1}, {-1, 1}, {1, -1}, {1, 1}]].

%% https://arxiv.org/abs/2506.09700, tables 2 and 4, pb
published_test_() ->
    {timeout, 120, fun() ->
        [begin
             #{'--' := {A, Da}, '-+' := {B, Db}, '+-' := {C, _}, '++' := {D, _}} = pq_qq_prompt:helicity_totals(E, #{points => 20000}),
             ?assert(abs(A - Same) < Es + 4 * Da), ?assert(abs(B - Opp) < Eo + 4 * Db), near(B / C, 1, 0.02), near(A / D, 1, 0.02)
         end || {E, Same, Es, Opp, Eo} <- [{24, 1670, 20, 19700, 200}, {500, 0.0259, 2.0e-4, 139, 2}]]
    end}.

rust_test() ->
    case catch pq_nif:qq_prompt_sum([24.0, 0.0073, 0.1178, 0.667, 1.67, 1.0e-4, 0.94, 1.0], [0.1, 0.2, 0.3, 0.4, 0.5], 1) of
        {ok, _} ->
            [A, B] = [pq_qq_prompt:helicity_totals(24, #{points => 500, copies => 2, backend => K}) || K <- [erlang, rust]],
            maps:foreach(fun(K, {X, _}) -> {Y, _} = maps:get(K, B), near(X / Y, 1, 1.0e-9) end, A),
            {T, _} = pq_qq_prompt:total(24, {0, 0}, #{points => 500, copies => 2}), near(T * 4 / lists:sum([X || {X, _} <- maps:values(A)]), 1, 1.0e-9),
            ?assertError(badarg, pq_nif:qq_prompt_sum([1.0], [0.1, 0.2, 0.3, 0.4, 0.5], 1));
        _ -> ok
    end.
