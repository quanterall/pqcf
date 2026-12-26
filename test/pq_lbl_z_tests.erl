%% pq_lbl_z: gamma gamma -> gamma Z. The amplitudes against two exact limits (a massless Z gives gamma gamma -> gamma gamma,
%% a heavy loop decouples), the convolution against the published SANCphot totals (arXiv:2201.04350, table 2).
-module(pq_lbl_z_tests).
-include_lib("eunit/include/eunit.hrl").

%% one particle with unit weight: alpha = 1 and the couplings divided out
fermion(M, Mz, S, T) ->
    Sw2 = 0.2, G = (0.5 - 2 * Sw2) / (2 * math:sqrt(Sw2 * (1 - Sw2))),
    unit(G, pq_lbl_z:amplitudes(S, T, #{alpha => 1.0, mw => none, mz => Mz, sw2 => Sw2, fermions => [{M, 1, 1.0}]})).
w(M, Mz, S, T) ->
    Sw2 = 0.2,
    unit(math:sqrt((1 - Sw2) / Sw2), pq_lbl_z:amplitudes(S, T, #{alpha => 1.0, mw => M, mz => Mz, sw2 => Sw2, fermions => []})).
unit(G, A) -> maps:map(fun(_, {R, I}) -> {R / G, I / G} end, A).

%% MZ -> 0: the transverse amplitudes are those of gamma gamma -> gamma gamma, the longitudinal ones vanish like MZ
massless_z_test() ->
    {S, T, Mz} = {9.0, -3.0, 1.0e-3},
    Same = [{pppp, pppp}, {pppm, pppm}, {ppmp, pppm}, {ppmm, ppmm}, {pmpm, pmpm}, {pmmp, pmmp}, {pmpp, pppm}, {pmmm, pppm}],
    [begin
         [begin
              {R, I} = maps:get(Kz, Z), {R0, I0} = maps:get(K, A),
              ?assert(abs(R - R0) + abs(I - I0) < 1.0e-6 * max(20.0, abs(R0) + abs(I0)))
          end || {Kz, K} <- Same],
         [begin {R, I} = maps:get(K, Z), ?assert(abs(R) + abs(I) < 0.05) end || K <- [ppp0, ppm0, pmp0, pmm0]]
     end || {Z, A} <- [{fermion(1.0, Mz, S, T), pq_lbl:amplitudes(S, T, #{alpha => 1.0, mw => none, fermions => [{1.0, 1, 1.0}]})},
                       {w(1.0, Mz, S, T), pq_lbl:amplitudes(S, T, #{alpha => 1.0, mw => 1.0, fermions => []})}]].

%% every amplitude of a heavy loop falls like 1/m^4: doubling m divides it by 16. With the published sign of C0(u) in
%% F+-+0 that one tends to a constant (it fails here by a factor of 1000 and more)
decoupling_test() ->
    [begin
         A = fermion(10.0, 1.0, S, T), B = fermion(20.0, 1.0, S, T),
         [begin
              {R, _} = maps:get(K, A), {R2, _} = maps:get(K, B),
              ?assert(abs(R * 1.0e4) < 5.0),
              ?assert(abs(R * 1.0e4 - R2 * 1.6e5) < 0.02 * max(0.1, abs(R * 1.0e4)))
          end || K <- maps:keys(A)]
     end || {S, T} <- [{3.0, -0.7}, {5.0, -3.1}]].

%% the fermion's MZ^2 = 6 m^2 is an ordinary point
no_pole_test() ->
    M = 1 / math:sqrt(6),
    [Lo, At, Hi] = [fermion(M * (1 + D), 1.0, 3.0, -0.7) || D <- [-1.0e-6, 0.0, 1.0e-6]],
    [begin
         {A, _} = maps:get(K, Lo), {B, _} = maps:get(K, At), {C, _} = maps:get(K, Hi),
         ?assert(abs((A + C) / 2 - B) < 1.0e-7 * max(1.0, abs(B)))
     end || K <- maps:keys(At)].

%% exchanging the beams reverses theta*: s3 and s23 go into s3p and s23p, the rest is symmetric
bose_test() ->
    [begin
         A = #{s0 := S0} = pq_lbl_z:cross_sections(M * M, C), B = pq_lbl_z:cross_sections(M * M, -C),
         ?assert(S0 > 0),
         [?assert(abs(maps:get(K, A) - maps:get(K1, B)) < 1.0e-9 * S0)
          || {K, K1} <- [{s0, s0}, {s22, s22}, {s33, s33}, {s33p, s33p}, {s3, s3p}, {s3p, s3}, {s23, s23p}, {s23p, s23}]],
         [?assert(abs(maps:get(K, A)) =< S0) || K <- [s22, s3, s3p, s33, s33p, s23, s23p]]
     end || M <- [105, 170, 400, 1500], C <- [0.0, 0.3, 0.8]].

beam(E, P) -> pq_compton:beam(P#{energy => E / 2, laser => 1.26120984, electron_mass => 0.51099907}).
circular(E) -> beam(E, #{pe => 0.8, pg => -1}).
linear(E) -> beam(E, #{pt => 1, phi => math:pi() / 2}).

%% the published circular and mixed totals to 3e-4 from 500 GeV up and to 2e-3 at 250 GeV, where PQCF is 0.15 % lower.
%% The published linear totals (0.51248, 19.374, 38.279, 28.887) are not reproduced: comparison/lbl/README.md
published_totals_test_() ->
    [{timeout, 240, fun() ->
         Second = case Set of circular -> circular(E); mixed -> linear(E) end,
         Got = pq_lbl:total(circular(E), Second, E, #{final => az, nodes => N}),
         ?assert(abs(Got / Want - 1) < Tol)
     end} || {E, Set, Want, N, Tol} <-
                 [{250, circular, 0.54590, 16, 2.0e-3}, {250, mixed, 0.52999, 16, 2.0e-3},
                  {500, circular, 21.528, 12, 3.0e-4}, {500, mixed, 17.016, 12, 3.0e-4},
                  {1000, circular, 35.157, 16, 3.0e-4}, {1000, mixed, 34.528, 16, 3.0e-4},
                  {2000, circular, 26.526, 24, 3.0e-4}, {2000, mixed, 26.571, 24, 3.0e-4}]].

%% each distribution's midpoint sum against the total at the same accuracy
distributions_test_() ->
    Cm = math:sqrt(3) / 2,
    [{timeout, 240, fun() ->
         B1 = circular(500), B2 = linear(500), H = (B - A) / N,
         Sum = H * lists:sum([pq_lbl:distribution(V, A + (K + 0.5) * H, B1, B2, 500, #{final => az, nodes => 8}) || K <- lists:seq(0, N - 1)]),
         ?assert(abs(Sum / 17.0145 - 1) < Tol)
     end} || {V, A, B, N, Tol} <- [{mass, 100.0, 414.3, 80, 3.0e-3}, {pt, 0.0, 197.1, 100, 1.0e-2}, {cos_theta, -Cm, Cm, 24, 6.0e-3}]].

refused_test() ->
    ?assertError({pq_lbl_z, {not_physical, _, _}}, pq_lbl_z:amplitudes(8000, -100)),
    ?assertError({pq_lbl, {cuts, _, _}}, pq_lbl:total(circular(500), circular(500), 500, #{final => az, m_min => 50})).

%% one photon helicity, one loop and one polarisation of the Z at a time, 30 < theta* < 150 degrees: points of the curves
%% of arXiv:1212.3105, figs. 4 and 5, which are drawn in steps of 0.3 % (all points: comparison/lbl/components.escript)
published_components_test() ->
    U = 2 / 3, D = 1 / 3, L = 0.1, Mz = 91.173, Sw2 = 1 - math:pow(80.22 / Mz, 2),
    Fs = [{L, 1, 1.0}, {L, 1, 1.0}, {L, 1, 1.0}, {L, 3, U}, {L, 3, D}, {L, 3, U}, {L, 3, D}, {120.0, 3, U}, {5.0, 3, D}],
    Par = fun(Mw, F) -> #{alpha => 1 / 128, mw => Mw, sw2 => Sw2, mz => Mz, fermions => F} end,
    F = Par(none, Fs), W = Par(80.22, []), All = Par(80.22, Fs),
    PpT = [pppp, pppm, ppmp, ppmm], PmT = [pmpp, pmpm, pmmp, pmmm], PmL = [pmp0, pmm0],
    [begin
         S = E * E, Beta = 1 - Mz * Mz / S, N = 3.8937937e11 * Beta / (32 * math:pi() * S), Cm = math:cos(math:pi() / 6),
         G = fun(C) ->
                     A = pq_lbl_z:amplitudes(S, -S * Beta * (1 - C) / 2, P),
                     lists:sum([X * X + Y * Y || K <- Ks, {X, Y} <- [maps:get(K, A)]])
             end,
         % Simpson, 40 steps
         Hs = Cm / 20, V = N * Hs / 3 * lists:sum([(case I of 0 -> 1; 40 -> 1; _ -> 2 + 2 * (I rem 2) end) * G(-Cm + I * Hs)
                                                   || I <- lists:seq(0, 40)]),
         ?assert(abs(V / Want - 1) < 0.01, {E, Ks, V, Want})
     end || {E, P, Ks, Want} <- [{200.1, F, PpT, 0.36701}, {200.1, W, PpT, 22.016}, {200.1, All, PpT, 17.286}, {1000.0, All, PpT, 100.45},
                                 {200.1, F, PmL, 0.039883}, {200.1, W, PmL, 1.2989}, {200.1, All, PmL, 1.7629}, {1000.0, All, PmL, 0.12432},
                                 {300.1, F, PmT, 0.1092}, {300.1, W, PmT, 17.34}, {300.1, All, PmT, 19.87}]].
