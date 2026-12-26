%% Weak corrections to e- e+ -> Z H (pq_ee_weak_zh): the poles, the integrals against other methods, the photon's vertex at s = 0, an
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

%% real parts from an integration over all Feynman parameters on a deformed contour
contour_test() ->
    Z = 1.28473, H = 2.41407, T = (173.8 / 80.4515) * (173.8 / 80.4515),
    [near(pq_ee_weak_zh:integral(I, A), X, 2.0e-5)
     || {I, A, X} <- [{triangle, {38.62, Z, H, 1.0, 1.0, 1.0}, 0.107395}, {triangle, {38.62, Z, H, T, T, T}, -0.082151}, {triangle, {38.62, Z, H, Z, H, Z}, 0.037136},
                      {triangle, {38.62, Z, H, H, Z, H}, 0.003370}, {triangle, {154.5, Z, H, T, T, T}, 0.009149},
                      {box, {9.7, -2.0, Z, H}, -0.043429}, {box, {9.7, -0.8, Z, H}, -0.003346}, {box, {38.0, -20.0, Z, H}, -0.028361}]].

%% with two equal legs it is the box of Z Z, there by another formula
box_limit_test() -> near(pq_ee_weak_zh:integral(box, {9.7, -2.0, 1.28473, 1.28473}), pq_ee_weak_zz:integral(box_w, {9.7, -2.0, 1.28473, 1.0}), 1.0e-7).

%% an on-shell photon couples to a transverse tensor: T1 + (q.k1) T2 -> 0
photon_test() ->
    [begin
         {A, B} = pq_ee_weak_zh:form_factors(a, S, #{z => Z, h => H}), F = fun(X) -> lists:nth(3, pq_eps:from(-2, X)) end,
         near(F(A) + (S + Z - H) / 2 * F(B), 0.0, 10 * S)
     end || {Z, H} <- [{1.28473, 2.41407}, {1.5, 3.0}], S <- [1.0e-2, 1.0e-3]].

%% arXiv:hep-ph/0506120, Table 1 (SANC, Grace-Loop and Denner et al. with mH = 100 GeV): the change with the energy
older_test() ->
    P = #{alpha => 1 / 137.0359895, mz => 91.177, mw => 80.231815, mh => 100.0, me => 0.51099906e-3, mmu => 0.10565839, mtau => 1.7841, mu => 0.041, md => 0.041,
          mc => 1.5, ms => 0.15, mb => 4.5, mt => 140.0},
    [A, B, C] = [pq_ee_weak:delta(higgs_z, E, {0, 0}, #{parameters => P}) || E <- [500, 1000, 2000]],
    near(B - A, -2.16560 - 4.15239, 0.002), near(C - A, -11.54136 - 4.15239, 0.004), near(A, 4.15239, 0.07).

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

domain_test() ->
    ?assertError({pq_ee_weak_zh, {higgs_mass, _}}, pq_ee_weak:delta(higgs_z, 500, {0, 0}, #{parameters => #{mh => 300.0}})),
    ?assertError({pq_ee_weak_zh, {below_threshold, _}}, pq_ee_weak:delta(higgs_z, 200, {0, 0}, #{})).
