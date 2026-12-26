%% Weak corrections to e- e+ -> gamma Z (pq_ee_weak_gz) and the renormalisation (pq_ew): the poles, the two-point function for light
%% masses, integrals against direct integration, Delta r and SANC's tables
-module(pq_ee_weak_gz_tests).
-include_lib("eunit/include/eunit.hrl").

%% the input of arXiv:2111.11490
sanc() -> #{alpha => 1 / 137.03599976, mw => 80.451495, mz => 91.1876, mh => 125.0}.

near(A, B, Eps) -> ?assert(abs(A - B) < Eps).

poles_test() ->
    [[near(X, 0.0, 1.0e-9) || X <- pq_ee_weak_gz:poles(S, -F * (S - 1.2847), pq_ew:model(M))]
     || M <- [#{}, #{mt => 100.0, mh => 400.0}, #{mw => 78.0}], S <- [3.0, 9.7, 40.0, 155.0], F <- [0.05, 0.5, 0.9]].

%% the pole of Delta r, and its value against the difference of the two schemes in the paper's third table: (1 + d)(1 - 2 Delta r)
delta_r_test() ->
    {P, F} = pq_ew:delta_r(pq_ew:model(sanc())), near(P, 0.0, 1.0e-12), near(100 * F / 137.03599976 / (4 * math:pi()), 2.86, 0.01).

%% light fermions far above threshold: 2 - log k2
light_test() -> [near(pq_ew:b0(K, M, M), 2 - math:log(K), 1.0e-8) || K <- [1.0, 1.2847, 150.0], M <- [1.0e-11, 4.0e-11, 1.0e-10]].

%% B0 against its Feynman parameter integral, midpoint rule
b0_test() ->
    N = 200000,
    [near(pq_ew:b0(K, A, B), -lists:sum([begin X = (J - 0.5) / N, math:log(abs(X * A + (1 - X) * B - X * (1 - X) * K)) end || J <- lists:seq(1, N)]) / N, 2.0e-4)
     || {K, A, B} <- [{1.0, 1.0, 2.0}, {-3.0, 1.0, 2.0}, {8.0, 1.0, 2.0}, {5.0, 0.0, 2.0}, {1.0, 1.0, 0.0}]].

%% the triangle below threshold; its two orders add up to the integral over x (1 - x)
triangle_test() ->
    N = 400,
    [begin
         I = lists:sum([begin X = (J - 0.5) / N, L = 1 - X, Y = L * (K - 0.5) / N, L * X * Y / (X * L * K2 + X * Y * (Q2 - K2) - M) end
                        || J <- lists:seq(1, N), K <- lists:seq(1, N)]) / (N * N),
         near(pq_ew:triangle(K2, Q2, M) / I, 1.0, 1.0e-4)
     end || {K2, Q2, M} <- [{1.0, 6.0, 30.0}, {6.0, 1.0, 30.0}, {20.0, 1.0, 30.0}]].

%% complete families without masses: no triangle at all
anomaly_test() ->
    #{fermions := Fs} = M = pq_ew:model(#{}), {L, R} = pq_ee_weak_gz:triangles(20.0, -5.0, M#{fermions := [{N, Q, I, 0.0} || {N, Q, I, _} <- Fs]}),
    near(L, 0.0, 1.0e-10), near(R, 0.0, 1.0e-10).

%% a massless outer boson gives back the box of two photons
box_test() -> near(pq_ee_weak_gz:integral(box_w, {8.0, -2.0, 1.0e-9}), pq_ee_weak:box(8.0, -2.0), 1.0e-7).

%% and with z below threshold: int over the simplex of 1 / (x0 (1 - x2 t) + 1 - x1 x3 s - x2 x3 z), x1 + x2 + x3 = 1, x0 done
box_z_test() ->
    N = 300,
    [begin
         I = lists:sum([begin X2 = (J - 0.5) / N, X1 = (1 - X2) * (K - 0.5) / N, X3 = 1 - X1 - X2, (1 - X2) / ((1 - X2 * T) * (1 - X1 * X3 * S - X2 * X3 * Z)) end
                        || J <- lists:seq(1, N), K <- lists:seq(1, N)]) / (N * N),
         near(pq_ee_weak_gz:integral(box_w, {S, T, Z}) / I, 1.0, 1.0e-3)
     end || {S, T, Z} <- [{3.0, -1.0, 1.2847}, {3.5, -0.2, 1.2847}, {2.0, -0.6, 1.2}]].

%% arXiv:2111.11490, Table 2: {E, [{P(e-), P(e+), per cent}]}, printed with the error 0.01
published_test_() ->
    Pol = [{0, 0}, {1, -1}, {-1, 1}, {-0.8, 0.3}, {0.8, -0.3}, {-0.8, 0}, {0.8, 0}],
    [{timeout, 60, fun() -> [near(pq_ee_weak:delta(gamma_z, E, P, #{parameters => sanc()}), X, 0.0151) || {P, X} <- lists:zip(Pol, L)] end}
     || {E, L} <- [{250, [2.01, 11.68, -4.12, -3.55, 10.31, -3.08, 9.32]}, {500, [-1.69, 11.60, -10.12, -9.33, 9.72, -8.69, 8.36]},
                   {1000, [-8.13, 11.47, -20.55, -19.38, 8.71, -18.45, 6.70]}]].

%% Table 3: the cross section with the weak corrections over the Born one in the G_mu scheme
gmu_test_() ->
    [{timeout, 60, fun() -> near(pq_ee_weak:delta(gamma_z, E, {0, 0}, #{parameters => sanc(), scheme => gmu}), 100 * (W / B - 1), 0.01) end}
     || {E, B, W} <- [{250, 4.36105, 4.19941}, {500, 0.88774, 0.82199}, {1000, 0.21152, 0.18225}]].
