%% pq_lbl_zz: gamma gamma -> Z Z. The amplitudes against exact limits (heavy loops decouple, a massless Z is a photon, a
%% light fermion's vector and axial couplings are the same), the convolution against the published SANCphot totals
%% (arXiv:2201.04350, table 3).
-module(pq_lbl_zz_tests).
-include_lib("eunit/include/eunit.hrl").

%% gV^2's coefficient alone
vector(S, T, P2, M2) ->
    A = pq_lbl_zz:loop({f, 1.0}, S, T, P2, M2), B = pq_lbl_zz:loop({f, 0.0}, S, T, P2, M2),
    maps:map(fun(K, X) -> pq_loop64:csub(X, maps:get(K, B)) end, A).

%% a scalar's and a vector-coupled fermion's 18 functions fall like 1/m^4: doubling m divides them by 16
decoupling_test() ->
    [[begin {A, _} = maps:get(K, F(400.0)), {B, _} = maps:get(K, F(1600.0)), ?assert(abs(A / B - 16) < 0.5) end
      || K <- maps:keys(F(400.0))]
     || {S, T} <- [{7.0, -1.3}, {5.0, -1.9}],
        F <- [fun(M2) -> pq_lbl_zz:loop(scalar, S, T, 1.0, M2) end, fun(M2) -> vector(S, T, 1.0, M2) end]].

%% MZ -> 0: gamma gamma -> gamma gamma for the transverse, 0 for the longitudinal ones; the W's ZZ coupling is cW^2/sW^2
massless_z_test() ->
    {S, T, P2} = {9.0, -3.0, 1.0e-4},
    Same = #{pppp => pppp, ppmm => ppmm, pppm => pppm, ppmp => pppm, pmpp => pppm, pmmm => pppm, pmpm => pmpm, pmmp => pmmp},
    W = maps:map(fun(_, X) -> pq_loop64:cscale(P2, X) end, pq_lbl_zz:loop({w, 1 / P2}, S, T, P2, 1.0)),
    [[case Same of
          #{K := K0} -> {R0, I0} = maps:get(K0, G), ?assert(abs(R - R0) + abs(I - I0) < 5.0e-3);
          _ -> ?assert(abs(R) + abs(I) < 0.4)
      end || {K, {R, I}} <- maps:to_list(Z)]
     || {Z, G} <- [{vector(S, T, P2, 1.0), pq_lbl:amplitudes(S, T, #{alpha => 1.0, mw => none, fermions => [{1.0, 1, 1.0}]})},
                   {W, pq_lbl:amplitudes(S, T, #{alpha => 1.0, mw => 1.0, fermions => []})}]].

chirality_test() ->
    V = vector(7.0, -1.3, 1.0, 1.0e-8), A = pq_lbl_zz:loop({f, 0.0}, 7.0, -1.3, 1.0, 1.0e-8),
    [begin {R, I} = pq_loop64:csub(X, maps:get(K, A)), ?assert(abs(R) + abs(I) < 1.0e-4) end || {K, X} <- maps:to_list(V)].

%% identical particles: everything is symmetric in cos theta*
bose_test() ->
    [begin
         A = #{s0 := S0, s3 := S3, s3p := S3p, s23 := S23, s23p := S23p} = pq_lbl_zz:cross_sections(M * M, C),
         B = pq_lbl_zz:cross_sections(M * M, -C),
         [?assert(abs(X - maps:get(K, B)) < 1.0e-8 * S0) || {K, X} <- maps:to_list(A)],
         ?assert(abs(S3 - S3p) < 1.0e-8 * S0), ?assert(abs(S23 - S23p) < 1.0e-8 * S0),
         [?assert(abs(X) =< S0) || X <- maps:values(A)]
     end || M <- [200, 350, 1500], C <- [0.0, 0.3, 0.8]].

beam(E, P) -> pq_compton:beam(P#{energy => E / 2, laser => 1.26120984, electron_mass => 0.51099907}).
circular(E) -> beam(E, #{pe => 0.8, pg => -1}).
linear(E) -> beam(E, #{pt => 1, phi => math:pi() / 2}).

%% to 6e-5, but for the linear total at 500 GeV, 2e-4 higher than published
published_totals_test_() ->
    [{timeout, 240, fun() ->
         {A, B} = case Set of circular -> {circular(E), circular(E)}; linear -> {linear(E), linear(E)}; mixed -> {circular(E), linear(E)} end,
         ?assert(abs(pq_lbl:total(A, B, E, #{final => zz, nodes => 24}) / Want - 1) < Tol)
     end} || {E, Set, Want, Tol} <-
                 [{500, circular, 32.335, 6.0e-5}, {1000, circular, 59.678, 6.0e-5}, {2000, circular, 45.900, 6.0e-5},
                  {500, linear, 21.808, 2.5e-4}, {1000, linear, 58.945, 6.0e-5}, {2000, linear, 48.723, 6.0e-5},
                  {500, mixed, 24.319, 6.0e-5}, {1000, mixed, 58.378, 6.0e-5}, {2000, mixed, 46.381, 6.0e-5}]].

distributions_test_() ->
    Cm = math:sqrt(3) / 2,
    [{timeout, 240, fun() ->
         B1 = circular(500), B2 = linear(500), H = (B - A) / N,
         Sum = H * lists:sum([pq_lbl:distribution(V, A + (K + 0.5) * H, B1, B2, 500, #{final => zz, nodes => 8}) || K <- lists:seq(0, N - 1)]),
         ?assert(abs(Sum / 24.320 - 1) < Tol)
     end} || {V, A, B, N, Tol} <- [{mass, 200.0, 414.3, 80, 5.0e-3}, {pt, 0.0, 186.0, 100, 1.0e-2}, {cos_theta, -Cm, Cm, 24, 1.0e-2}]].

refused_test() ->
    ?assertError({pq_lbl_zz, {not_physical, _, _}}, pq_lbl_zz:amplitudes(8000, -100)),
    ?assertError({pq_lbl, {cuts, _, _}}, pq_lbl:total(circular(500), circular(500), 500, #{final => zz, m_min => 150})).

%% sigma_0, sigma_22, sigma_33 and sigma_3 over 30 < theta* < 150 degrees: points of the curves of arXiv:1709.05978, figs.
%% 1 to 4, with the input of arXiv:1212.3105 (all points: comparison/lbl/components.escript)
published_components_test() ->
    U = 2 / 3, D = 1 / 3, L = 0.1, Cm = math:cos(math:pi() / 6), Hs = Cm / 20,
    P = #{alpha => 1 / 128, mw => 80.22, mz => 91.173, mh => 125.0,
          fermions => [{L, 1, 1.0}, {L, 1, 1.0}, {L, 1, 1.0}, {L, 3, U}, {L, 3, D}, {L, 3, U}, {L, 3, D}, {120.0, 3, U}, {5.0, 3, D}]},
    [begin
         V = Hs / 3 * lists:sum([(case I of 0 -> 1; 40 -> 1; _ -> 2 + 2 * (I rem 2) end)
                                 * maps:get(K, pq_lbl_zz:cross_sections(E * E, -Cm + I * Hs, P)) || I <- lists:seq(0, 40)]),
         ?assert(abs(V / Want - 1) < Tol, {E, K, V, Want})
     end || {K, E, Want, Tol} <- [{s0, 508.0, 1.2304e+02, 0.002}, {s0, 828.0, 1.2406e+02, 0.002}, {s22, 508.0, 6.3219e+01, 0.003}, {s22, 828.0, 6.3047e+01, 0.003},
                              {s33, 508.0, 3.9429e+00, 0.002}, {s33, 828.0, 3.8072e+00, 0.002}, {s3, 508.0, -3.5455e+00, 0.02}, {s3, 827.9, -1.1431e+00, 0.02}]].
