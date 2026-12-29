#!/usr/bin/env escript
%% W and Z production at 14 TeV with the first order in the strong coupling against SANC and MCFM in https://arxiv.org/abs/0901.2785
%%   rebar3 compile && escript comparison/sanc/dy_qcd.escript Grid [Part [Points]]
%% Grid: cteq6l1_0000.dat of https://lhapdfsets.web.cern.ch/current/cteq6l1.tar.gz
%% Part: w (transverse momentum of the muon), regions (the same in wide bins), z (mass of the pair), constant or all (default); Points: for each of 8 random shifts
main([Grid]) -> main([Grid, "all"]);
main([Grid, "all"]) -> start(), [part(X, Grid, points(X)) || X <- ["constant", "regions", "w", "z"]];
main([Grid, P]) when P =:= "w"; P =:= "z"; P =:= "constant"; P =:= "regions" -> start(), part(P, Grid, points(P));
main([Grid, P, N]) when P =:= "w"; P =:= "z"; P =:= "regions" -> start(), part(P, Grid, list_to_integer(N));
main(_) -> io:format("usage: dy_qcd.escript cteq6l1_0000.dat [constant|regions|w|z|all [Points]]~n"), halt(1).

start() ->
    ok = io:setopts([{encoding, unicode}]), [code:add_patha(D) || D <- filelib:wildcard("_build/default/lib/*/ebin")],
    [begin {ok, M, Bin} = compile:file(filename:join(filename:dirname(escript:script_name()), F), [binary]), {module, M} = code:load_binary(M, "", Bin) end || F <- ["sanc", "dy_qcd_published"]].

points(P) when P =:= "w"; P =:= "regions" -> 6000000;
points(_) -> 1000000.

f(X, D) -> [case X < 0 of true -> "−"; false -> "" end, sanc:f(abs(X), D)].

input(Grid, N) ->
    #{pdf => Grid, slopes => average, gf => 1.16639e-5, mw => 80.419, gw => 2.06, mz => 91.188, gz => 2.49, vud => 0.975, vcs => 0.975, vus => 0.222, vcd => 0.222, pt => {25.0, 25.0}, energy => 14000.0, points => N}.
run({w, K}, Grid, N) -> pq_dy_qcd:run((input(Grid, N))#{boson => w, charge => 1, eta => {1.2, 1.0e3}, scale => 80.419, alphas => 0.1326, transverse => {25.0, 50.0}, bins => [1, K, 1, 1]});
run("z", Grid, N) -> pq_dy_qcd:run((input(Grid, N))#{boson => z, eta => {1.2, 1.2}, scale => 91.188, alphas => 0.130, mass => 20.0, pair => {50.0, 100.0}, bins => [100, 1, 1, 1]}).

%% bins of the program in pb: {centre, lowest order, with QCD, its error}
bins(L) -> [{X, B, B * (1 + D), B * E} || {X, {B, _}, {D, E}} <- L].
merge(_, []) -> [];
merge(N, L) -> {A, R} = lists:split(N, L), Sum = fun(I) -> lists:sum([element(I, X) || X <- A]) end, [{Sum(1) / N, Sum(2), Sum(3), math:sqrt(lists:sum([E * E || {_, _, _, E} <- A]))} | merge(N, R)].
merged(_, []) -> [];
merged(N, L) -> {A, R} = lists:split(N, L), [lists:sum(A) / N | merged(N, R)].

part("w", Grid, N) ->
    R = run({w, 100}, Grid, N), Bins = bins(maps:get(transverse, R)), [B, M, S] = [dy_qcd_published:curve(K) || K <- [w_born, w_mcfm, w_sanc]],
    #{born := {B0, _}, gluons := {G, Ge}, quarks := {Q, Qe}, delta := {D, De}} = R,
    sanc:table("W+: total cross section with cuts, all transverse momenta, pb", ["lowest order", "gluons, per cent", "gluon and quark, per cent", "with QCD"], [[f(B0, 1), pm(100 * G, 100 * Ge, 2), pm(100 * Q, 100 * Qe, 2), pm(B0 * (1 + D), B0 * De, 1)]]),
    sanc:table("W+: transverse momentum of the muon, pb/GeV", ["pT, GeV", "lowest order", "paper", "with QCD", "error", "SANC", "MCFM"],
        [[f(X, 1), f(V, 2), f(Pb, 2), f(T, 2), f(E, 2), f(Ps, 2), f(Pm, 2)] || {{X, V, T, E}, {Pb, Ps, Pm}} <- lists:zip(merge(4, Bins), lists:zip3(merged(4, B), merged(4, S), merged(4, M)))]),
    sanc:table("W+: differences in the 100 bins, pb/GeV", ["curves", "mean", "root of the mean square", "largest", "mean error of PQCF"],
        [differences("lowest order, PQCF − paper", [{4 * V, P} || {{_, V, _, _}, P} <- lists:zip(Bins, B)], 0.0),
         differences("with QCD, PQCF − SANC", [{4 * T, P} || {{_, _, T, _}, P} <- lists:zip(Bins, S)], 4 * mean([E || {_, _, _, E} <- Bins])),
         differences("with QCD, PQCF − MCFM", [{4 * T, P} || {{_, _, T, _}, P} <- lists:zip(Bins, M)], 4 * mean([E || {_, _, _, E} <- Bins])),
         differences("with QCD, SANC − MCFM", lists:zip(S, M), 0.0)]);
%% wide regions with their own histograms: the errors of neighbouring narrow bins are not independent
part("regions", Grid, N) ->
    [B, M, S] = [dy_qcd_published:curve(K) || K <- [w_born, w_mcfm, w_sanc]],
    sanc:table("W+: cross section in parts of the figure, pb", ["pT, GeV", "lowest order", "paper", "with QCD", "error", "SANC", "MCFM"],
        [[[f(X - W / 2, 0), " to ", f(X + W / 2, 0)], f(V, 1), f(P(B), 1), f(T, 1), f(E, 1), f(P(S), 1), f(P(M), 1)]
         || K <- [5, 1], W <- [25 / K], {X, V, T, E} <- bins(maps:get(transverse, run({w, K}, Grid, N))), P <- [fun(L) -> lists:sum(lists:sublist(L, round(4 * (X - W / 2 - 25)) + 1, round(4 * W))) / 4 end]]);
part("z", Grid, N) ->
    R = run("z", Grid, N), Bins = bins(maps:get(mass, R)), [M, S] = [dy_qcd_published:curve(K) || K <- [z_mcfm, z_sanc]], Sum = fun(I) -> lists:sum([element(I, X) || X <- Bins]) end,
    sanc:table("Z: cross section with cuts and a mass between 50 and 100 GeV, pb", ["", "lowest order", "with QCD", "error"],
        [["PQCF", f(Sum(2), 2), f(Sum(3), 2), f(math:sqrt(lists:sum([E * E || {_, _, _, E} <- Bins])), 2)] | [[Nm, "—", f(lists:sum(C) / 2, 2), "—"] || {Nm, C} <- [{"SANC", S}, {"MCFM", M}]]]),
    sanc:table("Z: mass of the pair, pb/GeV", ["mass, GeV", "lowest order", "with QCD", "error", "SANC", "MCFM"],
        [[f(X, 2), f(2 * V, 3), f(2 * T, 3), f(2 * E, 3), f(Ps, 3), f(Pm, 3)] || {{X, V, T, E}, Ps, Pm} <- lists:zip3(Bins, S, M)]),
    sanc:table("Z: differences in the 100 bins, pb/GeV", ["curves", "mean", "root of the mean square", "largest", "mean error of PQCF"],
        [differences(Nm, L, E) || {Nm, L, E} <- [{"PQCF − SANC", [{2 * T, P} || {{_, _, T, _}, P} <- lists:zip(Bins, S)], 2 * mean([E || {_, _, _, E} <- Bins])},
                                                {"PQCF − MCFM", [{2 * T, P} || {{_, _, T, _}, P} <- lists:zip(Bins, M)], 2 * mean([E || {_, _, _, E} <- Bins])}, {"SANC − MCFM", lists:zip(S, M), 0.0}]]);
%% virtual and soft gluons less the subtraction at the scale of the quarks' energy: the constant next to L^2 / 2, in alpha_s C_F / pi, and what it means for the figures
part("constant", _, _) ->
    Pi2 = math:pi() * math:pi(), Printed = -1 / 2 - Pi2 / 6 - 7 / 2, Known = Pi2 / 3 - 4,
    sanc:table("Constant of virtual and soft gluons after the subtraction, in units of alpha_s C_F / pi", ["", "value"], [["printed, −4 − π²/6", f(Printed, 4)], ["in PQCF, −4 + π²/3", f(Known, 4)], ["difference, π²/2", f(Known - Printed, 4)]]),
    sanc:table("Effect of the difference on the cross sections, per cent of the lowest order", ["process", "αs", "effect"], [[Nm, f(A, 4), f(100 * A * 4 / 3 / math:pi() * Pi2 / 2, 2)] || {Nm, A} <- [{"W", 0.1326}, {"Z", 0.130}]]).

pm(X, E, D) -> [f(X, D), " ± ", f(E, D)].
mean(L) -> lists:sum(L) / length(L).
differences(Name, L, E) -> D = [A - B || {A, B} <- L], [Name, f(mean(D), 3), f(math:sqrt(mean([X * X || X <- D])), 3), f(lists:foldl(fun(X, M) -> max(abs(X), M) end, 0.0, D), 3), case E == 0 of true -> "—"; false -> f(E, 3) end].
