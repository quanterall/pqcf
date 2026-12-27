#!/usr/bin/env escript
%% The subtracted J functions of u dbar -> W gamma at s = 10^4 and 10^6 GeV^2, https://arxiv.org/abs/1411.6845: the closed forms and, from the
%% boxes and triangles with quarks of mass squared Mq, an independent value.
%%   rebar3 compile && escript comparison/sanc/jfun.escript [-log10 of Mq in GeV^2, default 12]
main(Args) ->
    ok = io:setopts([{encoding, unicode}]),
    [code:add_patha(D) || D <- filelib:wildcard("_build/default/lib/*/ebin")],
    {ok, B0, B} = compile:file(filename:join(filename:dirname(escript:script_name()), "sanc"), [binary]), {module, B0} = code:load_binary(B0, "", B),
    K = case Args of [A | _] -> list_to_integer(A); _ -> 12 end, Mq = {1, round(math:pow(10, K))}, P = 120,
    T0 = erlang:monotonic_time(millisecond),
    Points = [{Top, M, C, S, Pub} || {Top, M, Rows} <- published(), {C, S, Pub} <- Rows], Self = self(),
    Pids = [spawn_link(fun() ->
                {X, Y} = invariants(S, M, C),
                % table 2 has its rows the other way round
                {T, U} = case Top of t6 -> {Y, X}; _ -> {X, Y} end,
                F = case Top of t6 -> pq_jfun:t6(T, U, M, P); _ -> pq_jfun:Top(S, T, M, P) end,
                Self ! {self(), F, pq_jfun:boxes(Top, S, T, M, Mq, 60)}
            end) || {Top, M, C, S, _} <- Points],
    Res = [receive {Pid, F, Bx} -> {Pt, F, Bx} end || {Pid, Pt} <- lists:zip(Pids, Points)],
    [begin
         R = [{Pt, element(I, F), element(I, Bx), [lists:nth(I, L) || L <- Pub]} || {{Top0, _, _, _, Pub} = Pt, F, Bx} <- Res, Top0 =:= Top, I <- parts(Top)],
         sanc:table(Title, ["cos θ, s/GeV²", "part", "unit", "SANC", "LoopTools", "PQCF, closed form", "SANC off", "LoopTools off", "boxes off"],
                    [[[c(C), ", ", s(S)], I, unit(Sa), man(Sa), man(Lt), dec(F, Sa), off(Sa, F), off(Lt, F), rel(Bx, F)]
                     || {{{_, _, C, S, _}, F, Bx, [Sa, Lt]}, I} <- lists:zip(R, lists:append(lists:duplicate(length(R) div length(parts(Top)), [N || N <- [case J of 1 -> "Re"; 2 -> "Im" end || J <- parts(Top)]])))])
     end || {Top, Title} <- [{t2, "J(T2), M_W = 80 GeV"}, {t6, "J(T6), M_W = 80 GeV"}, {t1, "J(T1), M_W = 80.4 GeV"}]],
    io:format("~n\"off\": relative difference from the closed form. Boxes with quarks of mass squared 1e-~b GeV². ~.1f s~n", [K, (erlang:monotonic_time(millisecond) - T0) / 1000]).

parts(t6) -> [1];
parts(_) -> [1, 2].
c({N, 1000}) when N < 0 -> "−0.999";
c({_, 1000}) -> "0.999";
c(0) -> "0".
s(10000) -> "10⁴";
s(_) -> "10⁶".

%% T^2 = -t and U^2 = -u: (s - M)(1 -+ cos)/2
invariants(S, M, C) ->
    {Mn, Md} = case M of {A, B} -> {A, B}; _ -> {M, 1} end, {Cn, Cd} = case C of 0 -> {0, 1}; _ -> C end, H = S * Md - Mn,
    {{H * (Cd - Cn), 2 * Md * Cd}, {H * (Cd + Cn), 2 * Md * Cd}}.

%% "6.53E-08": the power of ten and the rest; PQCF's value in the same unit
man(T) -> [M, _] = string:split(T, "E"), M.
unit(T) -> [_, E] = string:split(T, "E"), ["10⁻", [lists:nth(D - $0 + 1, "⁰¹²³⁴⁵⁶⁷⁸⁹") || D <- integer_to_list(-list_to_integer(E))]].
dec(X, T) -> [_, E] = string:split(T, "E"), io_lib:format("~.14f", [pq_mp:to_float(pq_mp:mul(X, pq_mp:from(pow10(-list_to_integer(E)), 120), 120))]).
off(T, X) -> {N, D} = exact(T), rel(pq_mp:from({N, D}, 120), X).
rel(A, B) -> io_lib:format("~.2e", [abs(pq_mp:to_float(pq_mp:divide(pq_mp:sub(A, B, 120), B, 120)))]).
%% "6.53E-08" as a fraction
exact(T) ->
    [M, E] = string:split(T, "E"), [I, F] = string:split(M, "."), Ex = list_to_integer(E) - length(F), N = list_to_integer(string:trim(I, leading, "-") ++ F),
    Sg = case T of "-" ++ _ -> -1; _ -> 1 end,
    case Ex < 0 of true -> {Sg * N, pow10(-Ex)}; false -> {Sg * N * pow10(Ex), 1} end.
pow10(0) -> 1;
pow10(N) -> 10 * pow10(N - 1).

%% rows: SANC, LoopTools
published() ->
    Lo = {-999, 1000}, Hi = {999, 1000},
    [{t2, 6400, [
        {Lo, 10000, [["6.53638473617E-08", "-1.13107515511E-07"], ["6.53638447452E-08", "-1.13107515739E-07"]]},
        {Lo, 1000000, [["3.89750326994E-11", "-3.12226209474E-09"], ["3.89750340292E-11", "-3.12226209489E-09"]]},
        {0, 10000, [["9.73334338213E-05", "-1.24690402239E-04"], ["9.73334338175E-05", "-1.24690402239E-04"]]},
        {0, 1000000, [["5.48800329682E-07", "-4.31508792787E-06"], ["5.48800329683E-07", "-4.31508792787E-06"]]},
        {Hi, 10000, [["8.28985241530E-04", "-2.80233766861E-04"], ["8.28985239959E-04", "-2.80233766861E-04"]]},
        {Hi, 1000000, [["5.40166075955E-05", "-3.12695141375E-05"], ["5.40166075954E-05", "-3.12695141375E-05"]]}]},
     {t6, 6400, [
        {Lo, 10000, [["-2.86644118212E-04"], ["-2.86644118211E-04"]]}, {Lo, 1000000, [["-2.43416713242E-03"], ["-2.43416713242E-03"]]},
        {0, 10000, [["-8.41693567906E-05"], ["-8.41693567907E-05"]]}, {0, 1000000, [["3.76366826830E-05"], ["3.76366826830E-05"]]},
        {Hi, 10000, [["1.40586637158E-03"], ["1.40586637160E-03"]]}, {Hi, 1000000, [["1.12954414152E-03"], ["1.12954414152E-03"]]}]},
     {t1, {646416, 100}, [
        {Lo, 10000, [["1.85671149365E-04", "2.50678493204E-04"], ["1.85671149365E-04", "2.50678493205E-04"]]},
        {Lo, 1000000, [["1.42521459789E-05", "9.82990632508E-08"], ["1.42521459789E-05", "9.82990632508E-08"]]},
        {0, 10000, [["2.36366656601E-04", "3.69642886168E-04"], ["2.36366656601E-04", "3.69642886168E-04"]]},
        {0, 1000000, [["3.20290753820E-05", "-6.95783750976E-06"], ["3.20290753820E-05", "-6.95783750976E-06"]]},
        {Hi, 10000, [["3.27769575491E-04", "5.99387751646E-04"], ["3.27769575491E-04", "5.99387751646E-04"]]},
        {Hi, 1000000, [["-1.50514580606E-03", "2.22442249799E-03"], ["-1.50514580606E-03", "2.22442249799E-03"]]}]}].
