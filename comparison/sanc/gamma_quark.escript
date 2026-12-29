#!/usr/bin/env escript
%% Photons from the protons in W and Z production, and the lowest orders and the W's complete correction with the cuts of https://arxiv.org/abs/1011.5444
%%   rebar3 compile && escript comparison/sanc/gamma_quark.escript Grid [Part]
%% Grid: the file MRST2004qed_proton_0000.dat of https://lhapdfsets.web.cern.ch/current/MRST2004qed_proton.tar.gz
%% Part: lowest, neutral, charged, curves_z, curves_w, w_cut1, w_cut2 or all (default). Needs the Rust library.
main([Grid | Args]) ->
    ok = io:setopts([{encoding, unicode}]),
    [code:add_patha(D) || D <- filelib:wildcard("_build/default/lib/*/ebin")],
    [begin {ok, M, Bin} = compile:file(filename:join(filename:dirname(escript:script_name()), F), [binary]), {module, M} = code:load_binary(M, "", Bin) end || F <- ["sanc", "gamma_quark_published"]],
    Part = case Args of [P | _] -> P; [] -> "all" end, All = ["lowest", "neutral", "charged", "curves_z", "curves_w", "w_cut1", "w_cut2"],
    lists:member(Part, ["all" | All]) orelse begin io:format("parts: ~ts~n", [lists:join(", ", All)]), halt(1) end,
    [part(X, Grid) || X <- All, Part =:= "all" orelse Part =:= X];
main([]) -> io:format("usage: gamma_quark.escript MRST2004qed_proton_0000.dat [Part]~n"), halt(1).

f(X, D) -> [case X < 0 of true -> "−"; false -> "" end, sanc:f(abs(X), D)].
pm({V, E}, D) -> [f(V, D), " ± ", f(E, D)].
pc({V, E}, D) -> pm({100 * V, 100 * E}, D).

%% input of 0806.3822 for the W, of 0711.0625 for the Z; alpha of the Fermi constant for the additional photon
w() -> #{boson => w, mw => 80.37399, gw => 2.0836, mz => 91.1876}.
z() -> #{boson => z}.
alpha(#{mw := W} = P) -> Z = maps:get(mz, P, 91.1876), math:sqrt(2) * 1.16637e-5 * W * W * (1 - W * W / Z / Z) / math:pi();
alpha(P) -> alpha(P#{mw => 80.425}).
cuts(z, 1) -> #{pt => {2.0, 2.0}, eta => {3.5, 3.5}};
cuts(z, 2) -> #{pt => {20.0, 20.0}, eta => {2.5, 2.5}};
cuts(w, 1) -> #{pt => {0.0, 0.0}, eta => {4.0, 1.0e3}};
cuts(w, 2) -> #{pt => {20.0, 20.0}, eta => {2.5, 1.0e3}}.

part("lowest", Grid) ->
    Run = fun(O) -> #{born := B} = pq_dy_gq:run(O#{pdf => Grid, points => 2000000, photons => false}), pm(B, 1) end, Pb = fun(K) -> {{V, E}, _} = gamma_quark_published:total(K), pm({V, E}, 1) end,
    sanc:table("Lowest order, pb", ["process", "input", "cut 1", "cut 2"],
        [["W", "MW 80.37399, width 2.0836", Run(maps:merge(w(), cuts(w, 1))), Run(maps:merge(w(), cuts(w, 2)))],
         ["W", "the same, neutrino inside 2.5", "", Run((maps:merge(w(), cuts(w, 2)))#{eta => {2.5, 2.5}})],
         ["W", "MW 80.425, width 2.124", Run((maps:merge(w(), cuts(w, 1)))#{mw => 80.425, gw => 2.124}), Run((maps:merge(w(), cuts(w, 2)))#{mw => 80.425, gw => 2.124})],
         ["W", "SANC", Pb({w, 1}), Pb({w, 2})],
         ["Z", "MW 80.425, MZ 91.1876", Run(maps:merge(z(), cuts(z, 1))), Run(maps:merge(z(), cuts(z, 2)))],
         ["Z", "SANC", Pb({z, 1}), Pb({z, 2})]]);
part("neutral", Grid) ->
    Row = fun(O, Ms) -> A = (maps:merge(z(), O))#{pdf => Grid, pt => {25.0, 25.0}, mq => 0.7, points => 400000}, T = pq_dy_gq:tables(A), [begin #{born := {B, _}, delta := D} = pq_dy_gq:run(A#{tables => T, mass => float(M)}), {B, D} end || M <- Ms] end,
    Ms = [50, 100, 200, 500, 1000, 2000], A = #{mw => 80.403}, Pole = #{mw => 80.375, mz => 91.1535, gz => 2.4943}, [Ra, Rp] = [Row(X#{alpha => alpha(X), photons => Ph}, Ms) || {X, Ph} <- [{A, true}, {Pole, false}]],
    sanc:table("Z: lowest order in pb and photons in per cent, both transverse momenta above 25 GeV", ["mass above, GeV", "lowest order", "SANC", "pole masses", "DH", "photons", "SANC", "DH"],
        [begin {{S, Sd}, {H, Hd}} = gamma_quark_published:neutral(M), Sg = fun(X) -> sig(X, 5) end, [integer_to_list(M), Sg(B), Sg(S), Sg(Bp), Sg(H), pc(D, 3), f(Sd, 2), f(Hd, 2)] end || {M, {B, D}, {Bp, _}} <- lists:zip3(Ms, Ra, Rp)]);
part("charged", Grid) ->
    A = #{boson => w, pdf => Grid, mz => 91.1867, eta => {1.2, 1.0e3}, mq => 0.7, points => 400000}, T = pq_dy_gq:tables(A),
    sanc:table("W: lowest order in pb and photons in per cent, missing transverse momentum above 25 GeV", ["pT above, GeV", "lowest order", "SANC", "DK", "photons", "SANC", "DK"],
        [begin #{born := {B, _}, delta := D} = pq_dy_gq:run(A#{tables => T, pt => {float(M), 25.0}}), {{S, Sd}, {H, Hd}} = gamma_quark_published:charged(M), [integer_to_list(M), sig(B, 5), sig(S, 5), sig(H, 5), pc(D, 3), f(Sd, 3), f(Hd, 3)] end
         || M <- [25, 50, 100, 200, 500, 1000]]);
part("curves_z", Grid) -> curves(z, z(), Grid, 1000000);
part("curves_w", Grid) -> curves(w, w(), Grid, 400000);
part("w_cut1", Grid) -> complete(1, Grid, #{pt => {0.0, 0.0}, eta => 4.0, range => {20.0, 2000.0}});
part("w_cut2", Grid) -> complete(2, Grid, #{}).

curves(B, O, Grid, N) ->
    Rs = [{C, pq_dy_gq:run((maps:merge(O, cuts(B, C)))#{pdf => Grid, mq => 0.7, alpha => alpha(O), points => N})} || C <- [2, 1]], Nm = case B of z -> "Z"; w -> "W" end,
    sanc:table([Nm, ": photons, per cent of the lowest order"], ["", "cut 2", "cut 1"], [["all" | [pc(maps:get(delta, R), 4) || {_, R} <- Rs]]]),
    [begin P = gamma_quark_published:curve({B, photons, H}), [Z2, Z1] = [maps:get(H, R) || {_, R} <- Rs],
           sanc:table([Nm, ": photons, ", Hd, ", per cent"], [Hd ++ ", GeV", "cut 2", "error", "cut 1", "error", "SANC"], [[f(X, 1), f(100 * V, 2), f(100 * E, 2), f(100 * V1, 2), f(100 * E1, 2), f(Pb, 2)] || {{X, _, {V, E}}, {_, _, {V1, E1}}, Pb} <- lists:zip3(Z2, Z1, P)]) end
     || {H, Hd} <- [{mass, case B of z -> "mass"; w -> "transverse mass" end}, {transverse, "pT"}]].

complete(C, Grid, Cut) ->
    Bs = [50, 50, 15], A = (maps:merge(maps:remove(boson, w()), Cut))#{pdf => Grid, mass => {40.0, 120.0}, transverse => {20.0, 100.0}, bins => Bs}, R = pq_dy_w:run(A#{points => 2000000}), Q = pq_dy_w:quarks_bins(A#{mq => 0.7, points => 1000000}),
    G = pq_dy_gq:run((maps:merge(w(), cuts(w, C)))#{pdf => Grid, mq => 0.7, alpha => alpha(w()), points => 400000, bins => Bs ++ [1]}), #{gmu := #{delta := D, weak := {W, _}}} = R, #{delta := Dq} = Q, #{delta := Dg} = G,
    Sum = fun(L) -> {lists:sum([V || {V, _} <- L]), math:sqrt(lists:sum([E * E || {_, E} <- L]))} end, {_, Pub} = gamma_quark_published:total({w, C}), N = integer_to_list(C),
    sanc:table(["W, cut ", N, ": complete correction, per cent"], ["part", "PQCF", "SANC"],
        [["weak, and photons of the lepton and interference", pc(D, 3), ""], ["of this weak", f(100 * W, 3), ""], ["photons of the quarks, MS-bar", pc(Dq, 3), ""], ["photons from the protons", pc(Dg, 3), ""], ["sum", pc(Sum([D, Dq, Dg]), 2), pm(Pub, 2)]]),
    [begin Rows = [{X, Sum([Dx, Qx, Gx]), Gx, 100 * (P - 1)} || {{X, _, Dx, _}, {Qx, {_, _, Gx}, P}} <- lists:zip(maps:get(case H of lepton -> eta; _ -> H end, R), lists:zip3(maps:get(case H of lepton -> eta; _ -> H end, Q), maps:get(H, G), gamma_quark_published:curve({w, complete, H})))],
           sanc:table(["W, cut 2: complete correction, ", Hd, ", per cent"], [Hd, "all", "error", "of this photons from the protons", "SANC"], [[f(X, Digits), f(100 * V, 2), f(100 * E, 2), f(100 * Vg, 2), f(P, 2)] || {X, {V, E}, {Vg, _}, P} <- Rows]) end
     || C =:= 2, {H, Hd, Digits} <- [{mass, "transverse mass, GeV", 1}, {transverse, "pT, GeV", 1}, {lepton, "pseudorapidity", 2}]].

%% N significant digits
sig(X, N) -> f(X, max(0, N - 1 - floor(math:log10(abs(X))))).
