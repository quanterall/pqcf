%% pq_sde: the stream is reproducible, the normals are standard, and the steppers reproduce known
%% moments: Brownian motion, the Ornstein-Uhlenbeck process, geometric Brownian motion. Every test
%% uses a fixed seed, so the statistical bounds are checked once, deterministically.
-module(pq_sde_tests).
-include_lib("eunit/include/eunit.hrl").

stream_is_reproducible_test() ->
    {A, _} = pq_sde:normals(5, pq_sde:stream(42)),
    {B, _} = pq_sde:normals(5, pq_sde:stream(42)),
    {C, _} = pq_sde:normals(5, pq_sde:stream({1, 2, 3})),
    ?assertEqual(A, B),
    ?assertNotEqual(A, C),
    %% drawing 2 then 3 is drawing 5
    {X, S1} = pq_sde:normals(2, pq_sde:stream(42)),
    {Y, _} = pq_sde:normals(3, S1),
    ?assertEqual(A, X ++ Y).

normals_are_standard_test() ->
    {Xs, _} = pq_sde:normals(200_000, pq_sde:stream(7)),
    {M, V} = mean_var(Xs),
    ?assert(abs(M) < 0.01),                  %% sd of the mean ~0.0022
    ?assert(abs(V - 1.0) < 0.01).            %% sd of the variance ~0.0032

%% dY = dW: Euler-Maruyama is exact; Y(1) ~ N(0, 1).
brownian_motion_test() ->
    Zero = fun(_, Y) -> [0.0 || _ <- Y] end,
    One = fun(_, Y) -> [1.0 || _ <- Y] end,
    Ends = ends(fun(T, Y, H, Xi) -> pq_sde:euler_maruyama(Zero, One, T, Y, H, Xi) end, [0.0], 0.01, 100, 20_000, 11),
    {M, V} = mean_var(Ends),
    ?assert(abs(M) < 0.03),
    ?assert(abs(V - 1.0) < 0.04).

%% dY = -theta Y dt + sigma dW from Y0 = 2: E[Y(t)] = 2 e^(-theta t),
%% Var[Y(t)] = sigma^2 / (2 theta) (1 - e^(-2 theta t)).
ornstein_uhlenbeck_test_() ->
    {timeout, 300, fun() ->
        Theta = 1.5, Sigma = 0.8, T = 2.0,
        A = fun(_, [Y]) -> [-Theta * Y] end,
        B = fun(_, _) -> [Sigma] end,
        Ends = ends(fun(T0, Y, H, Xi) -> pq_sde:split_step(A, B, T0, Y, H, Xi) end, [2.0], 0.01, 200, 20_000, 13),
        {M, V} = mean_var(Ends),
        ?assert(abs(M - 2.0 * math:exp(-Theta * T)) < 0.01),
        ?assert(abs(V - Sigma * Sigma / (2 * Theta) * (1 - math:exp(-2 * Theta * T))) / 0.2133 < 0.05)
    end}.

%% dY = mu Y dt + s Y dW from 1: E[Y(T)] = e^(mu T) (weak order 1 of Euler-Maruyama).
geometric_brownian_motion_test_() ->
    {timeout, 300, fun() ->
        Mu = 0.5, S = 0.3,
        A = fun(_, [Y]) -> [Mu * Y] end,
        B = fun(_, [Y]) -> [S * Y] end,
        Ends = ends(fun(T, Y, H, Xi) -> pq_sde:euler_maruyama(A, B, T, Y, H, Xi) end, [1.0], 0.005, 200, 20_000, 17),
        {M, _} = mean_var(Ends),
        ?assert(abs(M - math:exp(Mu * 1.0)) / math:exp(Mu * 1.0) < 0.01)
    end}.

%% Without noise, split_step is pq_integrators:rk4.
no_noise_is_rk4_test() ->
    A = fun(T, [X, V]) -> [V, -X + 0.1 * T] end,
    B = fun(_, _) -> [0.0, 0.0] end,
    Y = [1.0, 0.0],
    ?assertEqual(pq_integrators:rk4(A, 0.3, Y, 0.1), pq_sde:split_step(A, B, 0.3, Y, 0.1, [0.7, -1.2])).

path_test() ->
    A = fun(_, [Y]) -> [-Y] end,
    B = fun(_, _) -> [0.2] end,
    {Pts, S1} = pq_sde:path(A, B, 0.0, [1.0], 0.1, 10, pq_sde:stream(5)),
    ?assertEqual(10, length(Pts)),
    {T, _} = lists:last(Pts),
    ?assert(abs(T - 1.0) < 1.0e-12),
    {Again, S2} = pq_sde:path(A, B, 0.0, [1.0], 0.1, 10, pq_sde:stream(5)),
    ?assertEqual(Pts, Again),
    ?assertEqual(S1, S2).

%% the end values of Paths paths of Steps steps of H, one stream for all
ends(Step, Y0, H, Steps, Paths, Seed) ->
    {Ends, _} = lists:foldl(fun(_, {Acc, S}) ->
        {Y, S1} = lists:foldl(fun(K, {Y, Sk}) ->
            {Xi, Sk1} = pq_sde:normals(length(Y), Sk),
            {Step((K - 1) * H, Y, H, Xi), Sk1}
        end, {Y0, S}, lists:seq(1, Steps)),
        {[hd(Y) | Acc], S1}
    end, {[], pq_sde:stream(Seed)}, lists:seq(1, Paths)),
    Ends.

mean_var(Xs) ->
    N = length(Xs),
    M = lists:sum(Xs) / N,
    {M, lists:sum([(X - M) * (X - M) || X <- Xs]) / (N - 1)}.
