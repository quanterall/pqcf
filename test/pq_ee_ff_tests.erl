%% pq_ee_ff and its vertices, boxes and integrals against the tables of https://arxiv.org/abs/hep-ph/0207156, and themselves
-module(pq_ee_ff_tests).
-include_lib("eunit/include/eunit.hrl").

near(A, B, Eps) -> ?assert(abs(A - B) < Eps, {A, B}).
near2({A, B}, {C, D}, Eps) -> near(A, C, Eps), near(B, D, Eps).
ratio(A, B, Eps) -> near(A / B, 1.0, Eps).

%% complex integrals against pq_oneloop with exact arguments, below and above the threshold of the inner fermion and the boson
triangle_test_() ->
    {timeout, 60, fun() ->
        [near2(pq_ee_int:ct(V, A, B, C), pq_ee_int:c0([{0, 1}, A, V, {0, 1}, B, C], 30), 1.0e-6) || {V, A, B, C} <- [{-8.0, 4.667, 1.0, 0.0034}, {-3.0, 0.0034, 1.0, 4.667}, {-8.0, 4.667, 1.2847, 4.667}]],
        near2(pq_ee_int:c0s(4.667, 24.72, 1.0, 0.0034), pq_ee_int:c0([4.667, 4.667, 24.72, 1.0, 0.0034, 1.0], 30), 1.0e-6)
    end}.

%% two photons and an electron on its mass shell: the constant is 2 pi^2 / 3, not the pi^2 / 3 of massless legs
electron_test_() ->
    {timeout, 60, fun() -> near2(pq_ee_int:ee(24.72, 1.0e-5), pq_ee_int:c0([1.0e-5, 1.0e-5, 24.72, {0, 1}, 1.0e-5, {0, 1}], 40), 1.0e-4) end}.

%% the dipole terms of the photon's vertex are the same for both chiralities, for any masses
dipole_test_() ->
    {timeout, 60, fun() ->
        #{z := Z, h := H} = Mo = pq_ew:model(maps:with([mw, mz, mh, mt, mb], pq_ee_ff:parameters(#{}))), X = fun pq_top_weak:exact/1, W2 = 80.4514958 * 80.4514958,
        [begin
             V = pq_ee_vertex:vertex(a, #{s => X(S), t => X(Mt * Mt / W2), tp => X(Mb * Mb / W2), q => 2 / 3, i3 => 0.5, model => Mo, la => 1.0, zx => X(Z), hx => X(H), cl => [z, h, w]}),
             ?assertEqual(3, length(V)), {_, _, {P1, F1}, {P2, F2}} = pq_ee_vertex:sum4([Y || {_, Y} <- V]), near(P1, P2, 1.0e-9), near2(F1, F2, 1.0e-6), ?assert(abs(element(1, F1)) > 1.0e-3)
         end || {S, Mt, Mb} <- [{25.0, 173.8, 4.7}, {5.0, 60.0, 30.0}]]
    end}.

pole_test_() ->
    {timeout, 60, fun() -> [begin {P, [[_, _, {A, B}, {C, D}] | _]} = pq_ee_ff:amplitude(#{f => F, rs => 500.0, cos => 0.3, parts => [self, weak, zz, ww]}), near(P, 0.0, 1.0e-10), near(A, C, 1.0e-6), near(B, D, 1.0e-6) end || F <- [t, b]] end}.

%% table 6 at 700 GeV; LD and QD in GeV^-2
top_test_() ->
    {timeout, 60, fun() ->
        #{ll := Ll, qq := Qq, ld := Ld, qd := Qd} = pq_ee_ff:form_factors(#{rs => 700.0, cos => -0.9}),
        near2(Ll, {79.63957322115, -20.53758995637}, 2.0e-4), near2(Qq, {207.09189805263, 133.45188150116}, 4.0e-4), near2(Ld, {-0.33030593699e-4, 0.14897150833e-4}, 1.0e-9), near2(Qd, {0.29925308488e-4, -0.14107543098e-4}, 1.0e-9)
    end}.

%% table 1: light quarks
light_test_() ->
    {timeout, 60, fun() ->
        #{ll := Ll, lq := Lq} = pq_ee_ff:form_factors(#{f => u, rs => 100.0, cos => 0.0, parts => [self, weak, zz, ww]}), near2(Ll, {12.89583, -1.84786}, 3.0e-5), near2(Lq, {29.10831, 3.26973}, 3.0e-5)
    end}.

%% tables 7 and 8; with soft photons the photon's mass drops out
cross_section_test_() ->
    {timeout, 60, fun() ->
        [#{born := B, loops := L, soft := So}, #{born := B, loops := L1, soft := So1}] = [pq_ee_ff:cross_section(#{rs => 400.0, cos => 0.5, soft => 40.0, la => La}) || La <- [1.0, 0.1]],
        ratio(B + L + So, 0.35592722356682, 1.0e-6), ratio(B + L1 + So1, B + L + So, 1.0e-6), ?assert(abs(So1 / So - 1) > 0.1),
        [#{born := B2, loops := L2}] = pq_ee_ff:cross_section(#{rs => 700.0, cos => [0.9]}), ratio(B2 + L2, 0.33837133344667, 1.0e-6)
    end}.

%% table 4: a massive b quark, at its printed digits
improved_test_() ->
    {timeout, 60, fun() ->
        [A, B] = pq_ee_ff:improved(#{f => b, rs => 100.0, cos => [-0.9, 0.9], mw => 80.4467671, gz => 2.499538, dr => 0.0284495385, alpha_s => pq_ee_ff:running(100.0, 1.064011058)}),
        ratio(A, 84.084519, 2.0e-6), ratio(B, 173.041374, 2.0e-6)
    end}.

threshold_test() -> ?assertError({pq_ee_ff, {below_threshold, _}}, pq_ee_ff:amplitude(#{rs => 300.0, cos => 0.0})).
