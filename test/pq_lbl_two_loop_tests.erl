%% pq_lbl_two_loop: the two-loop amplitudes against the numbers and limits printed in hep-ph/0109079, the correction against
%% its statement for one light lepton and against the SANCphot table (arXiv:2409.09640), up to that table's sign.
-module(pq_lbl_two_loop_tests).
-include_lib("eunit/include/eunit.hrl").

%% the defining series, on both sides of |z| = 1/2, and the inversion's continuity at -1
polylogarithm_test() ->
    [?assert(abs(lists:sum([math:pow(Z, K) / math:pow(K, N) || K <- lists:seq(1, 3000)]) - pq_lbl_two_loop:li(N, Z)) < 1.0e-13)
     || N <- [2, 3, 4], Z <- [0.3, 0.51, 0.97, -0.4, -0.7, -0.97]],
    [?assert(abs(pq_lbl_two_loop:li(N, -1.0) - pq_lbl_two_loop:li(N, -1.0 - 1.0e-12)) < 1.0e-11) || N <- [2, 3, 4]].

%% eq. (M2RightAngle): five digits at 90 degrees
right_angle_test() ->
    M = pq_lbl_two_loop:amplitudes(1.0, -0.5),
    [begin {A, B} = maps:get(K, M), ?assert(abs(A - Re) < 6.0e-6), ?assert(abs(B / math:pi() - Im) < 6.0e-6) end
     || {K, Re, Im} <- [{ppmm, -1.5, 0.0}, {pppm, 0.17770, -0.23287}, {pppp, 1.24077, 1.00717}, {pmpm, 0.01445, 0.36840},
                        {pmmp, 0.01445, 0.36840}]].

%% eq. (M2smallt): the logarithms for -t much smaller than s
small_angle_test() ->
    T = 1.0e-5, X = math:log(T), P2 = math:pi() * math:pi(), Z3 = 1.2020569031595942, M = pq_lbl_two_loop:amplitudes(1.0, -T),
    [begin {A, B} = maps:get(K, M), ?assert(abs(A - Re) + abs(B / math:pi() - Im) < 0.02) end
     || {K, Re, Im} <- [{pppm, X * X / 4 + X / 2 + P2 / 8 - 0.25, (X + 1) / 4},
                        {pppp, -math:pow(X, 4) / 24 - math:pow(X, 3) / 12 - (P2 / 12 + 0.5) * X * X - (5 / 12 * P2 + 0.5) * X
                             + 7 / 360 * P2 * P2 - Z3 - 7 / 12 * P2 - 0.25, X * X / 2 + X / 2 + 2 * Z3 + P2 / 6 - 13 / 4},
                        {pmpm, -math:pow(X, 4) / 24 - math:pow(X, 3) / 12 + (P2 / 6 - 0.5) * X * X + (5 / 6 * P2 - 0.5) * X
                             + 11 / 180 * P2 * P2 - Z3 + 5 / 12 * P2 - 0.25,
                         -math:pow(X, 3) / 6 - 0.75 * X * X - 1.5 * X - 2 * Z3 + 11 / 4},
                        {pmmp, -0.5, 0.0}]].

%% "a 0.07 % decrease for ++ and a 0.35 % increase for +-" for one light lepton, 30 < theta < 150 degrees: this fixes the
%% sign of two loops relative to pq_lbl's one loop
sign_test() ->
    A0 = 1 / 137.036, F = [{1.0e-3, 1, 1.0}], P = #{alpha => A0, mw => none, fermions => F},
    Cm = math:cos(math:pi() / 6), H = Cm / 20,
    I = fun(Par, Sg) ->
                lists:sum([(case J of 0 -> 1; 40 -> 1; _ -> 2 + 2 * (J rem 2) end) * (S0 + Sg * S22)
                           || J <- lists:seq(0, 40), #{s0 := S0, s22 := S22} <- [pq_lbl:cross_sections(1.0e4, -Cm + J * H, Par)]])
        end,
    [?assert(abs(100 * (I(P#{two_loop => #{alpha_s => 0.0, alpha_v => A0, fermions => F}}, Sg) / I(P, Sg) - 1) - Want) < 0.005)
     || {Sg, Want} <- [{1, -0.07}, {-1, 0.35}]].

%% two of the 18 corrections of arXiv:2409.09640, table 1, in per cent; there with the opposite sign, and alpha_s = 0.1176
published_corrections_test_() ->
    {timeout, 300, fun() ->
        P = #{fermions := Fs} = pq_lbl:parameters(),
        B = pq_compton:beam(#{pt => 1, phi => math:pi() / 2, energy => 250.0, laser => 1.26120984, electron_mass => 0.51099907}),
        T = fun(Q) -> pq_lbl:total(B, B, 500, #{nodes => 16, parameters => Q}) end, S = T(P),
        [?assert(abs(100 * (T(P#{two_loop => #{alpha_s => As, alpha_v => Av, fermions => Fs}}) / S - 1) + Want) < 0.004)
         || {As, Av, Want} <- [{0.0, 1 / 137.036, -0.099}, {0.1176, 0.0, -1.052}]]
    end}.

refused_test() ->
    ?assertError({pq_lbl_two_loop, {not_physical, _, _}}, pq_lbl_two_loop:amplitudes(1.0, 0.5)).
