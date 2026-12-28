%% pq_z_gamma against the tables of https://arxiv.org/abs/0710.3083, pq_ee_weak_gz and itself
-module(pq_z_gamma_tests).
-include_lib("eunit/include/eunit.hrl").

near(A, B, Eps) -> ?assert(abs(A - B) < Eps, {A, B}).
rust() -> try pq_nif:nif_version() of _ -> true catch error:_ -> false end.

born_test() ->
    [near(pq_z_gamma:born(K, #{rs => E, fermion => F}) / V, 1.0, 5.0e-4)
     || {K, F, E, V} <- [{annihilation, electron, 200, 27.8548}, {annihilation, up, 500, 0.57540}, {annihilation, down, 5000, 0.0017686}, {production, electron, 200, 8.3381}, {production, electron, 5000, 0.019007}]],
    ?assertError({pq_z_gamma, _}, pq_z_gamma:born(production, #{rs => 80})).

%% the poles cancel for every charge and in every region
poles_test_() ->
    {timeout, 60, fun() ->
        #{model := M, ct := Ct} = pq_z_gamma:input(#{}),
        [[near(X, 0.0, 1.0e-5) || X <- pq_z_gamma:poles(F, P, M, Ct)] || F <- [{-1, -0.5}, {2 / 3, 0.5}, {-1 / 3, -0.5}], P <- [{6.2, -1.3}, {-1.3, 6.2}, {0.4, 0.5}]]
    end}.

%% electrons: the older module with its own diagrams; both orders of the bosons
electron_test_() ->
    {timeout, 60, fun() ->
        #{model := #{z := Z} = M, ct := Ct} = pq_z_gamma:input(#{}), F = fun(Q, S, T) -> pq_z_gamma:relative(Q, {S, T}, M, Ct) end,
        [begin {A, B} = F({-1, -0.5}, S, T), {C, D} = pq_ee_weak_gz:relative(S, T, M, Ct), near(A, C, 1.0e-6), near(B, D, 1.0e-6) end || {S, T} <- [{6.2, -1.3}, {150.0, -40.0}]],
        [begin {A, B} = F({2 / 3, 0.5}, S, T), {C, D} = F({2 / 3, 0.5}, S, Z - S - T), near(A, C, 1.0e-4), near(B, D, 1.0e-4) end || {S, T} <- [{6.2, -1.3}, {-1.3, 6.2}]]
    end}.

%% e gamma -> e Z with soft photons: three programs' common digits, up to 0.03 per cent from the input that the paper does not give
angle_test_() ->
    {timeout, 60, fun() ->
        In = #{alpha => 1 / 137.0359895, mw => 80.231815, mz => 91.175, mh => 100.0, mt => 140.0, mu => 0.041, md => 0.041, mc => 1.5, ms => 0.15, mb => 4.5, me => 0.51099906e-3, mmu => 0.105658387, mtau => 1.7841},
        [begin {W, Q} = pq_z_gamma:angle(math:cos(A * math:pi() / 180), In#{rs => E, omega => 0.025 * E}), near(100 * (W + Q), V, 0.04) end
         || {E, A, V} <- [{100, 20, -5.9556}, {100, 160, -10.005}, {500, 90, -26.744}, {2000, 20, -41.575}, {2000, 160, -33.994}]]
    end}.

%% hard photons: the decay's width, and the cut on soft photons drops out of the complete correction
hard_test_() ->
    {timeout, 120, fun() ->
        rust() andalso begin
            {A, _} = pq_z_gamma:hard(decay, #{alpha => 1 / 127.9, mw => 91.1876 * math:sqrt(1 - 0.23113), omega => 1.0, points => 50000}), near(A / 0.001358, 1.0, 0.01),
            [D1, D2] = [maps:get(delta, pq_z_gamma:correction(production, #{rs => 500, cut => C, points => 60000})) || C <- [1.0e-3, 1.0e-4]], near(D1, 0.0935, 0.012), near(D1, D2, 0.015)
        end
    end}.

%% annihilation: photons against pq_ee_qed through the charge
annihilation_test_() ->
    {timeout, 60, fun() ->
        rust() andalso begin
            #{photons := P, weak := W, delta := D} = pq_z_gamma:correction(annihilation, #{rs => 500, fermion => down, points => 20000}), near(P + W, D, 1.0e-12), near(D, 0.0104, 1.0e-3)
        end
    end}.

decay_test_() ->
    {timeout, 60, fun() -> [near(1.0e8 * maps:get(born, pq_z_gamma:decay_mass(X, #{omega => 1.0e-4})) / 2 / X / V, 1.0, 1.0e-3) || {X, V} <- [{1, 7.918}, {20, 22.63}, {70, 89.11}]] end}.
