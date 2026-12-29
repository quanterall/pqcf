%% an additional pair of leptons in Z -> l- l+ (pq_pair_emission)
-module(pq_pair_emission_tests).
-include_lib("eunit/include/eunit.hrl").

near(A, B, Eps) -> ?assert(abs(A - B) < Eps, {A, B}).
-define(E, 0.51099895e-3).
-define(M, 0.1056583745).

%% the closed kernel is the integral of the factorized matrix element over the exact phase space, also for slow pairs, in sum and in bins
factorized_test_() ->
    {timeout, 120, fun() ->
        [begin
             O = #{ml => A, mf => B, energy => E, matrix => {factor, 0}, points => 100000}, #{probability := {P, Er}} = pq_pair_emission:decay(O), near(pq_pair_emission:probability(91.1876, O) / P, 1, 5 * Er / P + 1.0e-3)
         end || {A, B, E} <- [{?E, ?E, 1.0e9}, {?E, ?M, 1.0e9}, {?M, ?E, 1.0e9}, {?M, ?M, 1.0e9}, {?M, ?M, 1.0}]],
        S = 91.1876 * 91.1876, O = #{matrix => {factor, 0}, points => 100000, bins => 20}, #{spectra := #{ll := H}} = pq_pair_emission:decay(O),
        K = lists:sum([S * 0.05 / 20 * pq_pair_emission:kernel(S, S * (0.5 + 0.05 * (J + 0.5) / 20), O) || J <- lists:seq(0, 19)]), near(lists:nth(11, H) / K, 1, 0.02)
    end}.

%% slow pairs: exact, factorized and both closed forms agree
soft_test_() ->
    {timeout, 120, fun() ->
        O = #{energy => 1.0, points => 100000}, [{A, _}, {B, _}] = [P || K <- [first, {factor, 0}], #{probability := P} <- [pq_pair_emission:decay(O#{matrix => K})]], near(A / B, 1, 5.0e-3),
        near(pq_pair_emission:probability(91.1876, O#{kind => initial}) / B, 1, 0.02)
    end}.

%% exact decays: which pair is called the first does not matter, and the two sources add up but for a small interference
sources_test_() ->
    {timeout, 120, fun() ->
        P = fun(O) -> #{probability := X} = pq_pair_emission:decay(O#{points => 100000}), X end, {A, Ea} = P(#{ml => ?E, mf => ?M}), {B, Eb} = P(#{ml => ?M, mf => ?E}), near(A / B, 1, 5 * (Ea + Eb) / A + 1.0e-3),
        {C, _} = P(#{matrix => first, ml => ?E, mf => ?M}), {D, _} = P(#{matrix => first}), near((C + D) / A, 1, 3.0e-3)
    end}.

%% virtual pairs restore the rate: a spectrum integrates to zero change, exactly and in leading logarithms
rate_test_() ->
    {timeout, 120, fun() ->
        % a resonance on the way down to small masses, where nothing is left
        F = fun(W) when W > 200.0 -> 0.0; (W) -> S = W * W, 1 / ((S - 8315.2) * (S - 8315.2) + 51768.0) end, O = #{ml => 5.0, mf => 1.0}, Q = pq_top_gluon:legendre(12),
        Pieces = [11.0, 30.0, 60.0, 75.0, 84.0, 88.0, 90.0, 91.2, 92.4, 94.4, 98.4, 107.0, 130.0, 160.0, 197.9, 199.99],
        [D, T] = [lists:sum([(B - A) / 2 * V * 2 * W * F(W) * G(W) || {A, B} <- lists:zip(lists:droplast(Pieces), tl(Pieces)), {X, V} <- Q, W <- [A + (B - A) * (1 + X) / 2]])
                  || G <- [fun(W) -> pq_pair_emission:correction(W, F, O) end, fun(W) -> pq_pair_emission:probability(W, O) end]], near(D / T, 0, 0.01)
    end}.

%% the closed form and the convolution of leading logarithms with the operators of pq_qed_ll
leading_test() ->
    F = fun(W) when W > 200.0 -> 0.0; (W) -> 1 / W / W end, M = 100.0,
    % sigma0(y) = s f(s) with s = M^2 / x is constant here: P gives - (terms below x0), so compare with the direct integrals
    L = 1 / 137.035999084 / 2 / 3.141592653589793, X0 = 0.25, N = 20000, Sum = fun(G) -> lists:sum([G(X0 + (1 - X0) * (J + 0.5) / N) || J <- lists:seq(0, N - 1)]) * (1 - X0) / N end,
    Lg = fun(X) -> 2 * math:log(M / math:sqrt(X) / 0.1) - 1 end, L0 = Lg(1.0),
    A = Sum(fun(X) -> 2 / 3 * (1 + X * X) / (1 - X) * (Lg(X) * Lg(X) - L0 * L0) + Lg(X) * Lg(X) * ((1 - X) * (4 + 7 * X + 4 * X * X) / 3 / X + 2 * (1 + X) * math:log(X)) end)
        - 2 / 3 * L0 * L0 * (-2 * math:log(1 - X0) - X0 - X0 * X0 / 2),
    near(pq_pair_emission:leading(M, F, #{mf => 0.1}) / (L * L * A), 1, 1.0e-4).
