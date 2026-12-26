%% pq_loop64: the double-precision loop integrals against pq_oneloop at arbitrary precision, and their asymptotic form.
-module(pq_loop64_tests).
-include_lib("eunit/include/eunit.hrl").

close(X, Y, Tol) -> abs(X - Y) =< Tol * max(1.0, abs(Y)).

%% pq_oneloop:value(d0, [0, 0, 0, P2, S, T, 1, 1, 1, 1], 10 .. 14) (8 digits for s = 100): below and above threshold, both
%% invariants negative, the massive leg below (P2 = 1) and above (P2 = 6) its own threshold. A minute or so each, so the
%% values are kept here; `escript comparison/lbl/totals.escript box` recomputes them.
box_test() ->
    [begin
         {R, I} = pq_loop64:d0(S, T, P2, 1),
         ?assert(abs(R - Re) < Tol), ?assert(abs(I - Im) < Tol),
         {R1, I1} = pq_loop64:d0(T, S, P2, 1),
         ?assert(abs(R - R1) < 1.0e-14), ?assert(abs(I - I1) < 1.0e-14)
     end || {P2, S, T, Re, Im, Tol} <- [{0, -3, -2, 0.10940403210214, 0.0, 2.0e-14},
                                        {0, 10, -4, 0.0079422279972143, 0.17701163045620, 2.0e-14},
                                        {0, 2, -1, 0.19714842001191, 0.0, 2.0e-14},
                                        {0, 100, -37, -6.3436081e-3, 5.9549520e-3, 1.0e-10},
                                        {1, 3, -1, 0.2783570555, 0.0, 1.0e-10},
                                        {1, 10, -4, -4.478812373e-3, 0.1912277063, 1.0e-10},
                                        {6, 10, -3, -0.1526036022, 0.1244060031, 1.0e-10},
                                        {1, -3, -2, 0.1199739623, 0.0, 1.0e-10},
                                        {6, -3, -2, 0.1582096803, 0.1470864711, 1.0e-10}]].

two_and_three_point_test_() ->
    {timeout, 120, fun() ->
        [begin
             {Br, Bi} = pq_oneloop:b0(S, 1, 1, 80), {Cr, Ci} = pq_oneloop:c0(0, P2, S, 1, 1, 1, 50),
             {B1, B2} = pq_loop64:b0(S, 1), {C1, C2} = pq_loop64:c0(S, P2, 1),
             [?assert(close(X, pq_mp:to_float(Y), 1.0e-13)) || {X, Y} <- [{B1, Br}, {B2, Bi}, {C1, Cr}, {C2, Ci}]]
         end || S <- [-3, 2, 10], P2 <- [0, 1, 6]]
    end}.

%% a light loop: at 4 m^2 / s = 1e-11 the box is its asymptotic form 2/(s t) (log(-s/m^2) log(-t/m^2) - pi^2/2) up to
%% terms of order m^2/s; the textbook formula would lose 11 digits
light_loop_test() ->
    {S, T, M2} = {1.0, -0.3, 2.5e-12},
    Ls = -math:log(M2), Lt = math:log(0.3) - math:log(M2), Pi = math:pi(),
    {R, I} = pq_loop64:d0(S, T, M2),
    ?assert(close(R, 2 / (S * T) * (Ls * Lt - Pi * Pi / 2), 1.0e-9)),
    ?assert(close(I, 2 / (S * T) * (-Pi * Lt), 1.0e-9)).

%% the massive leg's limit P2 -> 0
continuous_test() ->
    [begin
         {R, I} = pq_loop64:d0(S, T, 0, 1), {R1, I1} = pq_loop64:d0(S, T, 1.0e-9, 1),
         ?assert(abs(R - R1) < 1.0e-8), ?assert(abs(I - I1) < 1.0e-8)
     end || {S, T} <- [{10, -4}, {-3, -2}, {2, -1}]].

refused_test() -> ?assertError({pq_loop64, {not_physical, _, _, _}}, pq_loop64:d0(3, 2, 0, 1)).
