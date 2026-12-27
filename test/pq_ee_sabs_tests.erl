%% pq_ee_sabs: independence of the photon cut, Rust against Erlang, the limit of a soft photon, and published first-order values
-module(pq_ee_sabs_tests).
-include_lib("eunit/include/eunit.hrl").

near(A, B, Eps) -> ?assert(abs(A - B) < Eps).

%% BHLUMI in https://arxiv.org/abs/hep-ph/9602393, table 13 (the same values in https://arxiv.org/abs/2312.14766), 92.3 GeV, nb
published_test_() ->
    {timeout, 120, fun() ->
        N = case native() of true -> 1000000; false -> 20000 end,
        Sel = [{K, 0.024, 0.058, Z} || {K, Z} <- [{bare, 0.1}, {bare, 0.5}, {bare, 0.9}, {calo, 0.1}, {calo, 0.5}, {calo, 0.9}]],
        {B, L} = pq_ee_sabs:cross_sections(92.3, Sel, #{points => N, omega => 1.0e-4}),
        [?assert(abs((B + X) / 1000 - P) < 4 * D / 1000 + 0.08) || {{X, D}, P} <- lists:zip(L, [166.05, 162.24, 134.39, 166.33, 165.29, 149.93])]
    end}.

%% the sum does not depend on the photon energy between the two parts
cut_test_() ->
    {timeout, 120, fun() ->
        N = case native() of true -> 1000000; false -> 20000 end,
        [{B, [{X1, D1}]}, {B, [{X2, D2}]}] = [pq_ee_sabs:cross_sections(91.18, [{arms_calo, 0.03, 0.1745, 0.5}], #{points => N, omega => W}) || W <- [1.0e-3, 1.0e-5]],
        ?assert(abs(X1 - X2) < 4 * math:sqrt(D1 * D1 + D2 * D2) + 1.0e-3 * B)
    end}.

%% the paper's figure: 6.54e-5 of the events have a lepton below 10 mrad, among them those where the other lepton and its photon swap arms
small_angle_test_() ->
    {timeout, 60, fun() ->
        case native() of
            false -> ok;
            true ->
                {B, [{X, _}, {Y, _}]} = pq_ee_sabs:cross_sections(91.18, [{K, 0.03, 0.17453, 0.5} || K <- [arms_calo, {arms_calo, 0.01}]], #{points => 1000000, omega => 1.0e-3}),
                near((X - Y) / B, 6.54e-5, 1.0e-5)
        end
    end}.

native() -> try pq_nif:ee_sabs_sum([92.3, 0.0073, 5.0e-4, 1.0e-3, 0.024, 0.058, 0.024, 0.058], [], [0.1, 0.2, 0.3, 0.4, 0.5], 1) of {ok, _} -> true catch error:nif_not_loaded -> false end.

rust_test() ->
    case native() of
        false -> ok;
        true ->
            Sel = [{K, 0.024, 0.058, 0.5} || K <- [bare, calo, arms_bare, arms_calo, {arms_calo, 0.01}]],
            [{B, A}, {B, C}] = [pq_ee_sabs:cross_sections(92.3, Sel, #{points => 2000, copies => 2, backend => K}) || K <- [erlang, rust]],
            [near(X / Y, 1, 1.0e-9) || {{X, _}, {Y, _}} <- lists:zip(A, C)],
            ?assertError(badarg, pq_nif:ee_sabs_sum([1.0], [], [0.1, 0.2, 0.3, 0.4, 0.5], 1))
    end.

%% a selection does not change when others are asked for with it, and a lowest angle of 0 is no cut
together_test_() ->
    {timeout, 60, fun() ->
        O = #{points => 4000}, F = fun(K) -> {K, 0.03, 0.17, 0.5} end, {_, [{Bare, _}]} = pq_ee_sabs:cross_sections(91.18, [F(arms_bare)], O),
        {_, [{Bare2, _}, {Calo, _}, {Calo0, _}, {Calo1, _}]} = pq_ee_sabs:cross_sections(91.18, [F(K) || K <- [arms_bare, arms_calo, {arms_calo, 0}, {arms_calo, 0.01}]], O),
        near(Bare / Bare2, 1, 1.0e-9), near(Calo, Calo0, 1.0e-9), ?assert(Calo1 =< Calo andalso Bare < Calo1)
    end}.

%% a soft photon: the lowest order 2 (s^2 + u^2) / t^2 times the current squared
soft_test() ->
    S = 4.0, T = -0.3, U = -S - T, K1 = 1.0e-6, K3 = 3.0e-6, M2 = 1.0e-7,
    near(pq_ee_sabs:squared({S, U, S, U}, T, K1, K3, M2) / (2 * (S * S + U * U) / (T * T) * 4 * (-T / (K1 * K3) - M2 / (K1 * K1) - M2 / (K3 * K3))), 1, 1.0e-12).

%% the sum of the terms that vanish at small angles goes to -pi^2/6 - log^2/2 + pi^2/6 + log^2/2, and s = -t has none of it
line_test() ->
    O = #{alpha => 1.0, me => 1.0e-3, omega => 1.0}, L = math:log(1.0e6), Pi = math:pi(), Z = 2 * (L - 1) * math:log(2 / 1.0e4) + 1.5 * L - 2,
    near(pq_ee_sabs:line(-1.0, 1.0e8, O) * Pi, Z, 1.0e-6), near(pq_ee_sabs:line(-1.0, 1.0, O) * Pi, 2 * (L - 1) * math:log(2) + 1.5 * L - 2 - Pi * Pi / 6, 1.0e-9),
    % Li2(-1) = - pi^2 / 12
    near(pq_ee_sabs:line(-1.0, 2.0, O) * Pi, 2 * (L - 1) * math:log(2 / math:sqrt(2)) + 1.5 * L - 2 - Pi * Pi / 12 - math:pow(math:log(2), 2) / 2, 1.0e-9).
