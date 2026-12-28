%% Weak corrections to e- e+ -> Z H (pq_ee_weak_zh): the poles, the photon's vertex at s = 0, an
%% older comparison of three programs and SANC's tables
-module(pq_ee_weak_zh_tests).
-include_lib("eunit/include/eunit.hrl").

near(A, B, Eps) -> ?assert(abs(A - B) < Eps).

%% with every fermion heavy enough to be kept in the vertices
poles_test() ->
    One = maps:from_list([{K, 1.0} || K <- [me, mmu, mu, md, ms]]),
    [begin
         #{z := Z, h := H} = Mo = pq_ew:model(maps:merge(One, M)), [near(X, 0.0, 2.0e-6) || X <- pq_ee_weak_zh:poles(S, -F * (S - Z - H), Mo)]
     end || M <- [#{}, #{mt => 100.0, mh => 90.0}], S <- [9.7, 38.0, 155.0], F <- [0.1, 0.5, 0.9]].

%% an on-shell photon couples to a transverse tensor: T1 + (q.k1) T2 -> 0
photon_test() ->
    [begin
         {A, B} = pq_ee_weak_zh:form_factors(a, S, #{z => Z, h => H}), F = fun(X) -> lists:nth(3, pq_eps:from(-2, X)) end,
         near(F(A) + (S + Z - H) / 2 * F(B), 0.0, 10 * S)
     end || {Z, H} <- [{1.28473, 2.41407}, {1.5, 3.0}], S <- [1.0e-2, 1.0e-3]].

%% arXiv:hep-ph/0506120, table 1 (SANC, Grace-Loop and Denner et al.), Higgs bosons up to 800 GeV. MZ and the masses of the u and d quarks are not
%% printed: they give the printed W masses from the Fermi constant (wmass_test)
older(Mh, Mw) -> #{alpha => 1 / 137.0359895, mz => 91.175, mw => Mw, mh => Mh, me => 0.51099906e-3, mmu => 0.10565839, mtau => 1.7841, mu => 0.046, md => 0.046, mc => 1.5, ms => 0.15, mb => 4.5, mt => 140.0}.
older_test_() ->
    [fun() -> near(pq_ee_weak:delta(higgs_z, E, {0, 0}, #{parameters => older(H, W)}), X, 5.0e-5) end
     || {E, H, W, X} <- [{500, 100.0, 80.231815, 4.15239}, {500, 300.0, 80.159313, 6.90166}, {1000, 800.0, 80.081409, 26.10942}, {2000, 100.0, 80.231815, -11.54136}, {2000, 300.0, 80.159313, -12.82256}]].
wmass_test() ->
    [begin {_, D} = pq_ew:delta_r(pq_ew:model(older(H, W))), A = math:pi() / 137.0359895 / (math:sqrt(2) * 1.16637e-5), near(1 - A / (W * W * (1 - W * W / 91.175 / 91.175)), D / (4 * math:pi() * 137.0359895), 1.0e-7) end
     || {H, W} <- [{100.0, 80.231815}, {300.0, 80.159313}, {800.0, 80.081409}]].

%% the boxes times k1(al) q(nu) are symmetric in t and u like those times the Born amplitude, and all parts add up to relative/3
parts_test() ->
    Mo = #{z := Z, h := H} = pq_ew:model(sanc()), S = 9.7, T = -2.0, U = Z + H - S - T, A = fun(X) -> pq_ee_weak_zh:amplitudes(S, X, Mo, pq_ee_weak_zh:s_channel(S, Mo)) end,
    {{T1, T2, B, K}, _} = A(T), {{_, _, B1, K1}, _} = A(U), near(B, B1, 1.0e-8), near(K, K1, 1.0e-8),
    {B0, X, _} = pq_ee_weak_zh:angular(S, T, Z, H), {L, _} = pq_ee_weak_zh:relative(S, T, Mo), near(2 * (T1 + B + T2 * X / B0), L, 1.0e-8).

sanc() -> #{alpha => 1 / 137.03599976, mw => 80.4514958, mz => 91.1876, gz => 2.49977, mh => 125.0, me => 0.51099907e-3}.

%% arXiv:1812.10965, Tables 1 and 2: the whole correction, printed with the error 0.01. The hard photons by pq_ee_hard, 60000 points
%% per copy, pb for the helicities --, ++, -+, +-
published_test_() ->
    Pol = [{0, 0}, {-0.8, 0}, {-0.8, -0.6}, {-0.8, 0.6}],
    [fun() ->
             #{born := B, soft_virtual := V} = pq_ee_qed:soft_virtual(higgs_z, E, #{omega => 1.0, parameters => sanc()}),
             H = maps:from_list(lists:zip(['--', '++', '-+', '+-'], Hard)),
             [near(100 * (pq_ee_born:polarised(V, P) + pq_ee_born:polarised(H, P)) / pq_ee_born:polarised(B, P)
                   + pq_ee_weak:delta(higgs_z, E, P, #{parameters => sanc()}), X, Eps) || {P, X} <- lists:zip(Pol, L)]
     end || {E, Eps, Hard, L} <- [{250, 0.015, [2.5951e-5, 2.5974e-5, 0.2007126, 0.1271901], [-8.28, -15.99, -12.29, -17.15]},
                                  {500, 0.035, [2.1972e-4, 2.2018e-4, 0.0951116, 0.0602715], [16.17, 7.80, 12.16, 6.43]}]].

gmu_test() ->
    O = #{parameters => sanc()}, {_, Dr} = pq_ew:delta_r(pq_ew:model(sanc())), A = pq_ee_weak:delta(higgs_z, 250, {0, 0}, O), G = pq_ee_weak:delta(higgs_z, 250, {0, 0}, O#{scheme => gmu}),
    Al = pq_ee_born:alpha_gmu(1.1663787e-5, sanc()), near(G, (A - 200 / 137.03599976 / (4 * math:pi()) * Dr) * Al * 137.03599976, 1.0e-6).

domain_test() -> ?assertError({pq_ee_weak_zh, {below_threshold, _}}, pq_ee_weak:delta(higgs_z, 200, {0, 0}, #{})).
