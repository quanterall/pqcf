#!/usr/bin/env escript
%% The statements in numbers of https://arxiv.org/abs/0911.0572 on W production with photons and electroweak corrections, and the papers behind them:
%% https://arxiv.org/abs/hep-ph/0303102 (shift of the W's mass) and https://arxiv.org/abs/hep-ph/0109062 (large transverse momenta).
%%   rebar3 compile && escript comparison/sanc/winhac_talk.escript Grid [shift|large|all [Points]]
%% Grid: MRST2004qed_proton_0000.dat of https://lhapdfsets.web.cern.ch/current/MRST2004qed_proton.tar.gz; Points: for each of 8 random shifts (default 2000000)
main([Grid]) -> main([Grid, "all"]);
main([Grid, Part]) -> main([Grid, Part, "2000000"]);
main([Grid, "all", N]) -> [main([Grid, P, N]) || P <- ["shift", "large"]];
main([Grid, Part, N]) ->
    ok = io:setopts([{encoding, unicode}]), [code:add_patha(D) || D <- filelib:wildcard("_build/default/lib/*/ebin")],
    {ok, M, Bin} = compile:file(filename:join(filename:dirname(escript:script_name()), "sanc"), [binary]), {module, M} = code:load_binary(M, "", Bin), part(Part, Grid, list_to_integer(N));
main(_) -> io:format("usage: winhac_talk.escript MRST2004qed_proton_0000.dat [shift|large|all [Points]]~n"), halt(1).

f(X, D) -> [case X < 0 of true -> "−"; false -> "" end, sanc:f(abs(X), D)].
all(F, Xs) -> Me = self(), Ps = [spawn_link(fun() -> Me ! {self(), F(X)} end) || X <- Xs], [receive {P, V} -> V end || P <- Ps].

part("shift", _, _) ->
    Me = 0.51099907e-3,
    Cases = [{"muon", "none", #{}}, {"muon", "2", #{resolution => 0.02}}, {"muon", "3", #{resolution => 0.03}}, {"muon", "4", #{resolution => 0.04}},
             {"muon, narrower window", "none", #{window => {70.0, 90.0}}}, {"muon, other densities", "none", #{power => 5.0}}, {"electron, photons not added", "none", #{ml => Me}}],
    Vs = all(fun({O, D, Mo}) -> 1000 * pq_w_shift:shift(D, Mo, O) end, [{O, D, Mo} || {_, _, O} <- Cases, {D, Mo} <- [{0, 1}, {1, 2}, {1, all}]]),
    sanc:table("Shift of the W boson's mass in a fit to the transverse mass, MeV", ["lepton", "resolution, per cent", "first order", "second order", "all higher orders"],
        [[N, R | [f(V, 1) || V <- lists:sublist(Vs, 3 * I + 1, 3)]] || {I, {N, R, _}} <- lists:enumerate(0, Cases)] ++ [["muon, figure of hep-ph/0303102", "detector", "109.6", "", "−9.4"]]);
%% the weak tables take most of the time and serve both colliders
part("large", Grid, Np) ->
    Cs = lists:usort([C || {_, _, _, Table} <- published(), {C, _, _, _} <- Table]),
    Weak = maps:from_list(lists:zip(Cs, all(fun(C) -> pq_dy_w:weak_table((input())#{pt => {C, 25.0}, range => {max(50.0, 2 * C) + 0.001, 13000.0}}) end, Cs))),
    [[begin
         Rows = lists:map(fun({C, B0, De, Dm}) ->
             Rng = {max(50.0, 2 * C) + 0.001, min(E, 13000.0) * 0.98}, O = maps:merge(input(), #{pdf => Grid, slopes => parabola, beams => Bm, energy => E, pt => {C, 25.0}, range => Rng, points => Np}), T = maps:get(C, Weak),
             [R1, R2] = [pq_dy_w:run(O#{ml => Ml, weak_table => T}) || Ml <- [0.51099907e-3, 0.105658389]], [Qm, Qd] = [pq_dy_w:quarks(O#{scheme => Sc}) || Sc <- [msbar, dis]],
             #{gmu := #{born := {B, _}, delta := D1}} = R1, #{gmu := #{delta := D2, weak := W}} = R2, {C, B, B0, D1, De, D2, Dm, W, Qm, Qd} end, Table),
         sanc:table([Name, ": lowest order in pb and corrections in per cent"], ["pT above, GeV", "lowest order", "published", "electrons", "error", "with α of Gμ", "published", "muons", "error", "with α of Gμ", "published"],
             [[f(C, 0), io_lib:format("~.4g", [B]), io_lib:format("~.4g", [B0]), f(100 * (V1 + Q), 2), f(100 * E1, 2), f(100 * K * (V1 + Q), 2), f(De, 1), f(100 * (V2 + Q), 2), f(100 * E2, 2), f(100 * K * (V2 + Q), 2), f(Dm, 1)] || {C, B, B0, {V1, E1}, De, {V2, E2}, Dm, _, {Q, _}, _} <- Rows]),
         sanc:table([Name, ": parts that do not depend on the lepton, per cent"], ["pT above, GeV", "weak-like part", "photons of the quarks, MS-bar", "photons of the quarks, DIS"],
             [[f(C, 0), f(100 * W, 2), f(100 * Q, 3), f(100 * Qd, 3)] || {C, _, _, _, _, _, _, {W, _}, {Q, _}, {Qd, _}} <- Rows])
     end || {Name, Bm, E, Table} <- published()] || K <- [gmu_factor()]];
part(_, _, _) -> main([]).

%% input and tables of hep-ph/0109062: least pT, lowest order in pb, corrections in per cent for electrons and muons; |eta| < 1.2, pT of the neutrino above 25 GeV
input() -> #{alpha0 => 1 / 137.0359895, mw => 80.35, gw => 2.08699, mz => 91.1867, mh => 150.0, mt => 174.17, eta => 1.2, ml => 0.105658389}.
%% the coupling of the G_mu scheme, sqrt(2) G_mu MW^2 sw^2 / pi, over alpha(0)
gmu_factor() -> #{alpha0 := A, mw := W, mz := Z} = input(), math:sqrt(2) * 1.16637e-5 * W * W * (1 - W * W / Z / Z) / math:pi() / A.
published() ->
    [{"Proton and proton, 14 TeV", pp, 14000.0, [{25.0, 1933.5, -5.5, -2.9}, {50.0, 11.50, -9.2, -4.9}, {100.0, 0.8198, -11.8, -8.5}, {200.0, 0.1015, -16.5, -13.1}, {500.0, 0.005277, -27.5, -23.4}, {1000.0, 0.0003019, -39.1, -34.5}]},
     {"Proton and antiproton, 2 TeV", ppbar, 2000.0, [{25.0, 407.03, -5.4, -2.9}, {50.0, 2.481, -9.7, -5.3}, {75.0, 0.3991, -11.2, -7.3}, {100.0, 0.1305, -12.9, -9.0}, {200.0, 0.006020, -18.8, -14.2}, {300.0, 0.0004821, -23.8, -18.5}]}].
