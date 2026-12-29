#!/usr/bin/env escript
%% W, Z, H Z, H W and single top production at the LHC: the tables of https://arxiv.org/abs/1207.4400 and https://arxiv.org/abs/1301.3687 and their figures
%%   rebar3 compile && escript comparison/sanc/mcsanc.escript Folder [Part]
%% Folder: with CT10_0000.dat and CT10.info of https://lhapdfsets.web.cern.ch/current/CT10.tar.gz
%% Part: totals, pieces, top_qcd, top_weak, weak, figures or all (default). Needs the Rust library.
main([Folder | Args]) ->
    ok = io:setopts([{encoding, unicode}]),
    [code:add_patha(D) || D <- filelib:wildcard("_build/default/lib/*/ebin")],
    [begin {ok, M, Bin} = compile:file(filename:join(filename:dirname(escript:script_name()), F), [binary]), {module, M} = code:load_binary(M, "", Bin) end || F <- ["sanc", "mcsanc_published"]],
    Part = case Args of [P | _] -> P; [] -> "all" end, All = ["totals", "pieces", "top_qcd", "top_weak", "weak", "figures"],
    lists:member(Part, ["all" | All]) orelse begin io:format("parts: ~ts~n", [lists:join(", ", All)]), halt(1) end,
    I = (input())#{pdf => filename:join(Folder, "CT10_0000.dat"), info => filename:join(Folder, "CT10.info")}, [part(X, I) || X <- All, Part =:= "all" orelse Part =:= X];
main(_) -> io:format("usage: mcsanc.escript Folder [Part]~n"), halt(1).

%% the input of the papers. Factorisation and renormalisation scale: the boson's mass, the sum of the bosons' masses, the top quark's mass
input() -> #{energy => 14000.0, gf => 1.16637e-5, alpha0 => 1 / 137.035999679, mw => 80.399, gw => 2.085, mz => 91.1876, gz => 2.4952, mh => 120.0, mt => 172.9, mb => 4.67, mc => 1.2, ms => 0.15, mu => 0.066, md => 0.066,
             light => 0.066, me => 0.51099891e-3, mmu => 0.105658367, mtau => 1.77682, ml => 0.105658367, vud => 0.9738, vus => 0.2272, vcd => 0.2271, vcs => 0.9730, slopes => average}.

f(X, D) -> [case X < 0 of true -> "−"; false -> "" end, sanc:f(abs(X), D)].
pm({V, E}, D) -> [f(V, D), " ± ", f(E, D)].
pc({V, E}, D) -> pm({100 * V, 100 * E}, D).
minus(T) -> string:replace(T, "-", "−").
name(z) -> "Z"; name(hz) -> "H Z"; name({w, 1}) -> "W+"; name({w, -1}) -> "W−"; name({hw, 1}) -> "H W+"; name({hw, -1}) -> "H W−";
name({s, 1}) -> "top, s channel"; name({s, -1}) -> "antitop, s channel"; name({t, 1}) -> "top, t channel"; name({t, -1}) -> "antitop, t channel".
%% W production without a cut on the mass of the lepton pair: the grid's least scale ends the integral at 2 GeV
least({w, _}, I) -> I#{mass => 2.0};
least(_, I) -> I.

part("totals", I) ->
    sanc:table("Lowest order and QCD, pb and per cent", ["process", "lowest order", "paper", "quarks", "with a gluon", "correction", "paper", "with correction", "paper", "MCFM"],
        [begin {L, N, M, D} = mcsanc_published:total(P), #{born := B, quarks := Q, gluons := G, delta := De} = pq_hadron:cross(P, least(P, I)), K = case B > 100 of true -> 1; false -> 4 end,
               [name(P), f(B, K), L, f(100 * Q, 2), f(100 * G, 2), f(100 * De, 2), minus(D), f(B * (1 + De), K), N, M] end || P <- [z, {w, 1}, {w, -1}, hz, {hw, 1}, {hw, -1}]]);
part("pieces", I) ->
    Rs = [{S, pq_hadron:pieces({hw, S}, #{mq => 0.066, omega => 1.0e-4, photons => {5 / 9, maps:get(alpha0, I)}}, I)} || S <- [1, -1]],
    sanc:table("Higgs and W, the pieces of the first order, pb", ["piece", "", "H W+", "paper", "H W−", "paper"],
        [[atom_to_list(K), T | lists:append([[f(maps:get(K, R), 4), f(mcsanc_published:pieces(S, K), 4)] || {S, R} <- Rs])]
         || {K, T} <- [{id0, "lowest order"}, {id1, "QCD, subtraction, quarks"}, {id3, "QCD, virtual and soft"}, {id4, "QCD, hard gluon"}, {id5, "QCD, subtraction, gluon"}, {id6, "QCD, gluon and quark"}, {photons, "electroweak, subtraction"}]]);
part("top_qcd", I) ->
    A = I#{alpha_s => pq_hadron:alpha_s(172.9, maps:get(info, I))}, Mc = A#{points => 5000000, seed => 11},
    T = maps:from_list([{K, pq_top_hadron:table(K, case lists:member(K, [quarks_bu, quarks_bd]) of true -> Mc; false -> A end)} || K <- [final, quarks_bu, quarks_bd, gluon_u, gluon_d, gluon_b]]), J = A#{tables => T},
    sanc:table("Single top quarks, corrections for quarks and gluons at fixed energy, per cent of the lowest order", ["GeV", "final state, s channel", "b u", "b anti-d", "g u", "g anti-d", "g b"],
        [[f(E, 0) | [case lists:keyfind(E, 1, maps:get(K, T)) of {_, V, +0.0} -> f(100 * V, 3); {_, V, D} -> pc({V, D}, 3) end || K <- [final, quarks_bu, quarks_bd, gluon_u, gluon_d, gluon_b]]] || E <- pq_top_hadron:energies()]),
    Line = fun(C, S, R, Parts) -> #{born := B, delta := D} = R, {L, N, M, De} = mcsanc_published:total({C, S}), [name({C, S}), f(B, 3), L] ++ [f(100 * maps:get(K, R), 2) || K <- Parts] ++ [f(100 * D, 2), minus(De), f(B * (1 + D), 3), N, M] end,
    sanc:table("Single top quarks, s channel, pb and per cent", ["process", "lowest order", "paper", "initial state", "final state", "correction", "paper", "with correction", "paper", "MCFM"], [Line(s, S, pq_top_hadron:corrections(s, S, J), [initial, final]) || S <- [1, -1]]),
    sanc:table("Single top quarks, t channel, pb and per cent", ["process", "lowest order", "paper", "quarks", "gluon, top line", "gluon, light line", "correction", "paper", "with correction", "paper", "MCFM"],
        [Line(t, S, pq_top_hadron:corrections(t, S, J), [quarks, top, light]) || S <- [1, -1]]);
part("top_weak", I) ->
    T = maps:from_list([{K, pq_top_hadron:table(K, I#{energies => [176.0, 182.0, 195.0, 215.0, 245.0, 300.0, 380.0, 500.0, 700.0, 1000.0, 1600.0, 2800.0, 5500.0]})} || K <- [ew_s, ew_bu, ew_bd]]),
    sanc:table("Single top quarks, electroweak corrections for quarks at fixed energy with α(0), per cent", ["GeV", "s channel", "b u", "b anti-d"], [[f(E, 0) | [pc({V, D}, 3) || K <- [ew_s, ew_bu, ew_bd], {X, V, D} <- maps:get(K, T), X =:= E]] || {E, _, _} <- maps:get(ew_s, T)]),
    sanc:table("Single top quarks, electroweak corrections, per cent", ["process", "with α(0)", "with the Fermi constant", "paper"],
        [begin #{alpha := A, gmu := G} = pq_top_hadron:electroweak(C, S, I#{tables => T}), [name({C, S}), f(100 * A, 2), f(100 * G, 2), minus(mcsanc_published:electroweak({C, S}))] end || C <- [s, t], S <- [1, -1]]);
part("weak", I) ->
    Z = maps:get(gmu, pq_dy_z:run((cuts(I))#{points => 1000000, bins => [1, 1, 1, 1]})), Row = fun(P, #{born := B, weak := W, delta := D}) -> [name(P), pm(B, 1), f(100 * W, 2), pc(D, 3), minus(mcsanc_published:electroweak(P))] end,
    Ws = [begin J = (maps:remove(mass, I))#{charge => S, scale => mw, pt => {0.1, 0.1}, eta => 1.0e3, range => {20.0, 14000.0}, bins => [1, 1, 1], mq => 0.066, points => 1000000}, #{gmu := #{born := B, weak := {W, _}, delta := {D, E}}} = pq_dy_w:run(J), #{delta := {Q, Eq}} = pq_dy_w:quarks_bins(J),
                Row({w, S}, #{born => B, weak => W, delta => {D + Q, math:sqrt(E * E + Eq * Eq)}}) end || S <- [1, -1]],
    sanc:table("Z and W, electroweak corrections with the Fermi constant, pair of leptons above 20 GeV, per cent", ["process", "lowest order, pb", "weak", "complete", "paper"], [Row(z, Z) | Ws]);
part("figures", I) ->
    M = maps:get(mz, I), C = fun mcsanc_published:curve/1, K = (cuts(I))#{points => 2000000}, Low = K#{energy => 7000.0, pair => {66.0, 116.0}, bins => [25, 1, 1, 1]},
    #{mass := A7, shift := Sh} = pq_dy_z:run(Low), F = pq_dy_fsr:corrections(#{boson => z, pdf => maps:get(pdf, I), energy => 7000.0, mw => maps:get(mw, I), mz => M, gz => maps:get(gz, I), alpha => maps:get(alpha0, I), ml => maps:get(ml, I), scale => M, pt => {0.1, 0.1},
                                                             window => {20.0, 1.0e4}, range => {20.0, 1000.0}, mass => {66.0, 116.0}, transverse => {25.0, 50.0}, bins => 25, points => 2000000}),
    Full = [{X, V + Sh, E} || {X, _, {V, E}} <- A7], Rad = maps:get(mass, F), Diff = [{X, V - V1, math:sqrt(E * E + E1 * E1)} || {{X, V, E}, {_, V1, E1}} <- lists:zip(Full, Rad)],
    %% the paper's bins of the transverse momentum begin 0.14 GeV higher than its axis says, see lowest order below
    G = K#{pair => {20.0, 120.0}, transverse => {25.14, 50.14}, bins => [50, 50, 1, 1]}, Ew = pq_dy_z:run(G), As = pq_hadron:alpha_s(M, maps:get(info, I)),
    %% neighbouring seeds share starts of the random numbers: rand:seed gives {1, 3, _} and {2, 2, _} the same state
    Qs = [pq_dy_qcd:run((maps:without([mu, md], G))#{alphas => As, mq => 0.1, points => 1000000, seed => S}) || S <- [1, 101, 201]],
    Qcd = fun(H) -> [begin L = [D || {_, _, D} <- [lists:nth(J, maps:get(H, Q)) || Q <- Qs]], {X, _, _} = lists:nth(J, maps:get(H, hd(Qs))), {X, lists:sum([V || {V, _} <- L]) / 3, math:sqrt(lists:sum([E * E || {_, E} <- L])) / 3} end || J <- lists:seq(1, 50)] end,
    Weak = fun(H) -> [{X, V + Sh, E} || {X, _, {V, E}} <- maps:get(H, Ew)] end, Both = fun(L1, L2) -> [{X, V + V1, math:sqrt(E * E + E1 * E1)} || {{X, V, E}, {_, V1, E1}} <- lists:zip(L1, L2)] end,
    {Qm, Qt} = {Qcd(mass), Qcd(transverse)}, Cs = [{"7 TeV, mass: complete electroweak", Full, C(complete)}, {"7 TeV, mass: photons from the leptons", Rad, C(radiation)}, {"7 TeV, mass: difference", Diff, C(difference)},
        {"14 TeV, mass: QCD", Qm, C({mass, qcd})}, {"14 TeV, mass: QCD and electroweak", Both(Qm, Weak(mass)), C({mass, both})}, {"14 TeV, pT: electroweak", Weak(transverse), C({transverse, ew})}, {"14 TeV, pT: QCD", Qt, C({transverse, qcd})}],
    sanc:table("Z production, totals of these runs, per cent", ["", "correction"], [["electroweak, 14 TeV", pc(maps:get(delta, maps:get(gmu, Ew)), 3)] | [["QCD, 14 TeV, run " ++ integer_to_list(S), pc(maps:get(delta, Q), 3)] || {S, Q} <- lists:enumerate(Qs)]]),
    sanc:table("The curves of Z production, percentage points", ["curve", "bins", "mean difference", "root of the mean square", "largest", "our error"],
        [begin D = [100 * V - Y || {{_, V, _}, Y} <- lists:zip(L, P)], N = length(D), [T, integer_to_list(N), f(lists:sum(D) / N, 2), f(math:sqrt(lists:sum([X * X || X <- D]) / N), 2), f(lists:max([abs(X) || X <- D]), 2), f(100 * lists:sum([E || {_, _, E} <- L]) / N, 2)] end || {T, L, P} <- Cs]),
    [sanc:table([T, ", per cent"], ["GeV", "PQCF", "error", "paper"], [[f(X, 2), f(100 * V, 2), f(100 * E, 2), f(Y, 2)] || {{X, V, E}, Y} <- lists:zip(L, P)]) || {T, L, P} <- Cs],
    sanc:table("14 TeV, lowest order over the transverse momentum, pb per GeV; the paper's from its curves with and of the electroweak correction", ["GeV", "PQCF", "paper"],
        [[f(X, 2), f(2 * B, 2), f(Y / (1 + D / 100), 2)] || {{X, {B, _}, _}, Y, D} <- lists:zip3(maps:get(transverse, Ew), C(pt_ew), C({transverse, ew}))]).

cuts(I) -> I#{boson => z, scale => maps:get(mz, I), pt => {0.1, 0.1}, eta => {1.0e3, 1.0e3}, mass => 20.0}.
