%% Weak corrections to e- e+ -> Z Z (pq_ee_weak_zz): the poles, the integrals against other methods, the triangles and SANC's tables
-module(pq_ee_weak_zz_tests).
-include_lib("eunit/include/eunit.hrl").

near(A, B, Eps) -> ?assert(abs(A - B) < Eps).

poles_test() ->
    [begin
         #{z := Z} = Mo = pq_ew:model(M), D = S - 2 * Z, [near(X, 0.0, 1.0e-8) || X <- pq_ee_weak_zz:poles(S, -F * D, Mo)]
     end || M <- [#{}, #{mt => 100.0, mh => 400.0}], S <- [6.0, 9.7, 38.0, 155.0], F <- [0.05, 0.5, 0.9]].

%% real parts in the physical region, from an integration over all Feynman parameters on a deformed contour
contour_test() ->
    Z = 1.28704,
    [near(pq_ee_weak_zz:integral(I, A), X, 3.0e-5)
     || {I, A, X} <- [{box_n, {9.7, -2.0, Z}, -0.37237}, {box_n, {20.0, -6.0, Z}, -0.15395}, {box_w, {9.7, -2.0, Z, 1.0}, 0.02061},
                      {box_w, {9.7, -2.0, Z, 2.418}, 0.05087}, {three, {9.7, Z, 1.0}, -0.18490}, {three, {38.0, Z, 1.0}, 0.08184},
                      {vertex, {-2.0, Z, 1.0}, -0.80010}, {vertex, {-3.0, Z, 1.0}, -0.71652}]].

%% the box with two neutrinos where the leg between them is spacelike, against the integral over its three Feynman parameters
box_m_test() -> near(pq_ee_weak_zz:integral(box_m, {-2.0, -5.0, -1.2, 1.287}), 0.366619, 1.0e-6), near(pq_ee_weak_zz:integral(box_m, {-0.5, -9.0, -3.0, 0.5}), 0.248360, 1.0e-6).

%% and with one outer mass gone it is the one of gamma Z
box_limit_test() -> near(pq_ee_weak_zz:integral(box_m, {-2.0, -5.0, 1.287, 1.0e-9}), pq_ee_weak_gz:integral(box_nn, {-2.0, -5.0, 1.287}), 1.0e-7).

%% C0(z, z, s) for light fermions goes to the massless one, and for heavy ones to -1/(2 m^2)
three_equal_test() ->
    near(pq_ee_weak_zz:integral(three_equal, {9.7, 1.287, 1.0e-10}), pq_ee_weak_zz:integral(three_equal, {9.7, 1.287, 0.0}), 1.0e-6),
    near(-2.0e4 * pq_ee_weak_zz:integral(three_equal, {6.0, 1.0, 1.0e4}), 1.0, 1.0e-3).

%% the form factors from explicit traces with Dirac matrices at m^2 = 40, times s + 2 z
form_factors_test() ->
    [begin
         {A, B, C} = pq_ee_weak_zz:form_factors(S, Z, 40.0), K = S + 2 * Z, near(A * K, Xa, 2.0e-6), near(B * K, Xb, 2.0e-6), near(C * K, Xc, 2.0e-6)
     end || {S, Z, Xa, Xb, Xc} <- [{6.0, 1.0, -0.541484, 3.276655, 0.543060}, {8.0, 1.0, -0.679185, 5.498952, 0.955032},
                                   {12.0, 1.0, -0.957492, 11.710891, 2.122053}, {9.0, 2.0, -1.777988, 8.097941, 1.249170}]].

%% complete families without masses: no triangle at all
anomaly_test() ->
    #{fermions := Fs} = M = pq_ew:model(#{}), {L, R} = pq_ee_weak_zz:triangles(20.0, -5.0, M#{fermions := [{N, Q, I, 0.0} || {N, Q, I, _} <- Fs]}),
    near(L, 0.0, 1.0e-9), near(R, 0.0, 1.0e-9).

sanc() -> #{parameters => #{mt => 172.76, mtau => 1.77686}}.

%% arXiv:2401.13402, Table 2: {E, [per cent]}, printed with the error 0.01 or 0.02
published_test_() ->
    Pol = [{0, 0}, {1, -1}, {-1, 1}, {-0.8, 0.3}, {0.8, -0.3}, {-0.8, 0}, {0.8, 0}],
    [{timeout, 60, fun() -> [near(pq_ee_weak:delta(z_z, E, P, sanc()), X, 0.0151) || {P, X} <- lists:zip(Pol, L)] end}
     || {E, L} <- [{250, [0.29, 23.32, -9.39, -8.59, 19.24, -7.93, 16.48]}, {500, [-2.25, 23.17, -12.94, -12.05, 18.67, -11.33, 15.62]},
                   {1000, [-4.72, 23.13, -16.43, -15.46, 18.21, -14.67, 14.87]}]].

%% Table 3: the cross section with the weak corrections over the Born one in the G_mu scheme
gmu_test_() ->
    [{timeout, 60, fun() -> near(pq_ee_weak:delta(z_z, E, {0, 0}, (sanc())#{scheme => gmu}), 100 * (W / B - 1), 0.02) end}
     || {E, B, W} <- [{250, 1.0961, 1.0323}, {500, 0.41412, 0.37914}, {1000, 0.15095, 0.13433}]].
