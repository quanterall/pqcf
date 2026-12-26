%% pq_lbl: light-by-light scattering against four independent references: pq_oneloop's arbitrary-precision integrals,
%% the Euler-Heisenberg limit, the published totals of SANCphot (arXiv:2201.04350, table 1; arXiv:2507.06791, tables 2
%% and 3), and its own distributions integrated back to the total.
-module(pq_lbl_tests).
-include_lib("eunit/include/eunit.hrl").

close(X, Y, Tol) -> abs(X - Y) =< Tol * max(1.0, abs(Y)).

%% pq_oneloop:value(d0, [0, 0, 0, 0, S, T, 1, 1, 1, 1], 14) (8 digits for the last): below threshold, above it, and
%% both invariants negative. About a minute each, so the values are kept here; how to recompute them: comparison/lbl.
box_test() ->
    [begin
         {R, I} = pq_lbl:d0(S, T, 1),
         ?assert(abs(R - Re) < Tol), ?assert(abs(I - Im) < Tol),
         {R1, I1} = pq_lbl:d0(T, S, 1),
         ?assert(abs(R - R1) < 1.0e-14), ?assert(abs(I - I1) < 1.0e-14)
     end || {S, T, Re, Im, Tol} <- [{-3, -2, 0.10940403210214, 0.0, 2.0e-14},
                                    {10, -4, 0.0079422279972143, 0.17701163045620, 2.0e-14},
                                    {2, -1, 0.19714842001191, 0.0, 2.0e-14},
                                    {100, -37, -6.3436081e-3, 5.9549520e-3, 1.0e-10}]].

two_and_three_point_test_() ->
    {timeout, 120, fun() ->
        [begin
             {Br, Bi} = pq_oneloop:b0(S, 1, 1, 80), {Cr, Ci} = pq_oneloop:c0(0, 0, S, 1, 1, 1, 50),
             {B1, B2} = pq_lbl:b0(S, 1), {C1, C2} = pq_lbl:c0(S, 1),
             [?assert(close(X, pq_mp:to_float(Y), 1.0e-13)) || {X, Y} <- [{B1, Br}, {B2, Bi}, {C1, Cr}, {C2, Ci}]]
         end || S <- [-3, 2, 10]]
    end}.

%% a light loop: at 4 m^2 / s = 1e-11 the box is its asymptotic form 2/(s t) (log(-s/m^2) log(-t/m^2) - pi^2/2) up to
%% terms of order m^2/s; the direct formula would lose 11 digits
light_loop_test() ->
    {S, T, M2} = {1.0, -0.3, 2.5e-12},
    Ls = -math:log(M2), Lt = math:log(0.3) - math:log(M2), Pi = math:pi(),
    {R, I} = pq_lbl:d0(S, T, M2),
    ?assert(close(R, 2 / (S * T) * (Ls * Lt - Pi * Pi / 2), 1.0e-9)),
    ?assert(close(I, 2 / (S * T) * (-Pi * Lt), 1.0e-9)).

%% far below the mass: F++++ = 11 s^2/45, F+-+- = 11 u^2/45, F+--+ = 11 t^2/45, F++-- = -(s^2+t^2+u^2)/15, F+++- = 0
%% (alpha = m = 1), and the unpolarised cross section's 139
euler_heisenberg_test() ->
    P = #{alpha => 1.0, mw => none, fermions => [{1.0, 1, 1.0}]},
    S = 0.01, C = 0.4, T = -S * (1 - C) / 2, U = -S - T,
    A = maps:map(fun(_, {R, _}) -> R / (S * S) end, pq_lbl:amplitudes(S, T, P)),
    Q = (S * S + T * T + U * U) / (S * S),
    Want = #{pppp => 11 / 45, pmpm => 11 / 45 * U * U / (S * S), pmmp => 11 / 45 * T * T / (S * S), pppm => 0.0, ppmm => -Q / 15},
    maps:foreach(fun(K, W) -> ?assert(abs(maps:get(K, A) - W) < 4.0e-4) end, Want),
    #{s0 := S0} = pq_lbl:cross_sections(S, C, P),
    ?assert(abs(S0 / (3.8937937e11 / (128 * math:pi() * S) * 139 / 4050 * Q * Q * math:pow(S, 4)) - 1) < 3.0e-3).

%% forward-backward symmetry, positivity, |s22| =< s0
symmetry_test() ->
    [begin
         A = #{s0 := S0, s22 := S22} = pq_lbl:cross_sections(M * M, C),
         B = pq_lbl:cross_sections(M * M, -C),
         ?assert(S0 > 0), ?assert(abs(S22) =< S0),
         [?assert(abs(maps:get(K, A) - maps:get(K, B)) < 1.0e-9 * S0) || K <- maps:keys(A)]
     end || M <- [25, 170, 400, 1500], C <- [0.0, 0.3, 0.85]].

beam(E, P) -> pq_compton:beam(P#{energy => E / 2, laser => 1.26120984, electron_mass => 0.51099907}).
circular(E) -> beam(E, #{pe => 0.8, pg => -1}).
linear(E) -> beam(E, #{pt => 1, phi => math:pi() / 2}).

%% twelve published totals in fb, each with its Monte Carlo error; every one within 2.5 of them
published_totals_test_() ->
    [{timeout, 120, fun() ->
         Beams = case Set of circular -> {circular(E), circular(E)}; linear -> {linear(E), linear(E)};
                             mixed -> {circular(E), linear(E)} end,
         Got = pq_lbl:total(element(1, Beams), element(2, Beams), E),
         ?assert(abs(Got - Want) < 2.5 * Err)
     end} || {E, Set, Want, Err} <-
                 [{250, circular, 22.524, 0.001}, {500, circular, 9.4433, 0.0005}, {1000, circular, 6.9403, 0.0003},
                  {2000, circular, 4.3932, 0.0002},
                  {250, linear, 24.426, 0.001}, {500, linear, 8.0456, 0.0004}, {1000, linear, 6.8598, 0.0003},
                  {2000, linear, 4.6406, 0.0002},
                  {250, mixed, 22.320, 0.001}, {500, mixed, 8.0139, 0.0004}, {1000, mixed, 6.7968, 0.0004},
                  {2000, mixed, 4.4459, 0.0002}]].

exchange_test_() ->
    {timeout, 120, fun() ->
        O = #{nodes => 12},
        ?assert(close(pq_lbl:total(circular(500), linear(500), 500, O), pq_lbl:total(linear(500), circular(500), 500, O), 1.0e-10))
    end}.

%% each distribution's midpoint sum is the total, to the sum's own accuracy
distributions_test_() ->
    B1 = circular(500), B2 = linear(500), Cm = math:sqrt(3) / 2, Mx = 500 * pq_compton:x_max(B1),
    [{timeout, 120, fun() ->
         H = (B - A) / N,
         Sum = H * lists:sum([pq_lbl:distribution(V, A + (K + 0.5) * H, B1, B2, 500, #{nodes => 10}) || K <- lists:seq(0, N - 1)]),
         ?assert(abs(Sum / 8.01403 - 1) < Tol)
     end} || {V, A, B, N, Tol} <- [{mass, 20.0, Mx, 200, 1.0e-3}, {pt, 0.0, Mx / 2, 400, 5.0e-3},
                                   {cos_theta, -Cm, Cm, 40, 2.0e-3}]].

outside_test() ->
    {A, B} = {circular(500), linear(500)},
    ?assertEqual(0.0, pq_lbl:distribution(mass, 19, A, B, 500)),
    ?assertEqual(0.0, pq_lbl:distribution(mass, 415, A, B, 500)),
    ?assertEqual(0.0, pq_lbl:distribution(cos_theta, 0.9, A, B, 500)),
    ?assertEqual(0.0, pq_lbl:distribution(pt, 208, A, B, 500)),
    ?assertEqual(0.0, pq_lbl:total(A, B, 500, #{m_min => 415})),
    ?assertError({pq_lbl, {not_physical, _, _}}, pq_lbl:amplitudes(1, 0.5)).
