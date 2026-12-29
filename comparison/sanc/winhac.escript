#!/usr/bin/env escript
%% p p -> W+ -> l+ nu at 14 TeV with one-loop electroweak corrections against SANC and WINHAC in https://arxiv.org/abs/0806.3822
%%   rebar3 compile && escript comparison/sanc/winhac.escript Grid [Part]
%% Grid: the file MRST2004qed_proton_0000.dat of https://lhapdfsets.web.cern.ch/current/MRST2004qed_proton.tar.gz
%% Part: lowest, bracket, muon, electron, quarks or all (default). Needs the Rust library.
main([Grid | Args]) ->
    ok = io:setopts([{encoding, unicode}]),
    [code:add_patha(D) || D <- filelib:wildcard("_build/default/lib/*/ebin")],
    [begin {ok, M, Bin} = compile:file(filename:join(filename:dirname(escript:script_name()), F), [binary]), {module, M} = code:load_binary(M, "", Bin) end || F <- ["sanc", "winhac_published"]],
    Part = case Args of [P | _] -> P; [] -> "all" end, All = ["lowest", "bracket", "muon", "electron", "quarks"],
    lists:member(Part, ["all" | All]) orelse begin io:format("parts: ~ts~n", [lists:join(", ", All)]), halt(1) end,
    [part(X, Grid) || X <- All, Part =:= "all" orelse Part =:= X];
main([]) -> io:format("usage: winhac.escript MRST2004qed_proton_0000.dat [Part]~n"), halt(1).

f(X, D) -> [case X < 0 of true -> "−"; false -> "" end, sanc:f(abs(X), D)].
pm({V, E}, D) -> [f(V, D), " ± ", f(E, D)].
pc({V, E}, D) -> pm({100 * V, 100 * E}, D).

weak_table() -> case get(weak) of undefined -> T = pq_dy_w:weak_table(#{}), put(weak, T), T; T -> T end.

part("lowest", Grid) ->
    sanc:table("Lowest order with cuts, pb", ["interpolation of the grid", "Gμ scheme", "α(0) scheme"],
        [[N | [f(maps:get(K, R), 2) || K <- [gmu, alpha]]] || {N, S} <- [{"parabola through three nodes (LHAPDF 5)", parabola}, {"mean of two differences (LHAPDF 6)", average}], R <- [pq_dy_w:lowest(#{pdf => Grid, slopes => S, nodes => 3})]]
        ++ [["SANC", "5419.19 ± 0.02", "5039.20 ± 0.02"], ["WINHAC", "5419.01 ± 0.12", "5039.03 ± 0.11"]]);
part("bracket", _) ->
    Cs = [-0.9, -0.3, 0.5], W = fun(O) -> [f(100 * V, 4) || V <- pq_dy_w:weak(80.4, Cs, O)] end,
    sanc:table("Weak correction of u anti-d → l+ ν at 80.4 GeV in the Gμ scheme, per cent", ["second logarithm with", "cut ε" | [["cos θ = ", f(C, 1)] || C <- Cs]],
        [[N, E | W(#{bracket => B, soft => Cut})] || {N, B} <- [{"Qu", up}, {"Qd, as printed", down}], {E, Cut} <- [{"1e-5", 1.0e-5}, {"1e-6", 1.0e-6}]]);
part("quarks", Grid) ->
    Q = pq_dy_w:quarks(#{pdf => Grid, mq => 0.7, points => 4000000}), sanc:table("What the quarks' photons add with MS-bar densities, per cent", ["", "electron", "muon"], [["PQCF", pc(Q, 4), pc(Q, 4)], ["SANC", "0.035 ± 0.0014", "0.037 ± 0.0014"]]);

part(Name, Grid) ->
    {L, Ml} = case Name of "muon" -> {mu, 0.105658369}; "electron" -> {el, 0.51099892e-3} end, R = pq_dy_w:run(#{pdf => Grid, ml => Ml, points => 8000000, bins => [50, 60, 25], weak_table => weak_table()}),
    sanc:table([Name, ": corrections in per cent"], ["scheme", "", "PQCF", "SANC", "WINHAC"],
        lists:append([begin #{delta := D, weak := {W, _}} = maps:get(K, R), {_, _, {S, Se}, {H, He}} = winhac_published:table(L, K), {Sw, Hw} = winhac_published:weak(L, K), {Dv, De} = D,
                            [[T, "all", pm({100 * Dv, 100 * De}, 4), pm({S, Se}, 3), pm({H, He}, 3)], [T, "weak", f(100 * W, 4), f(Sw, 4), f(Hw, 4)], [T, "photons", pm({100 * (Dv - W), 100 * De}, 4), pm({S - Sw, Se}, 4), pm({H - Hw, He}, 4)]] end
                      || {K, T} <- [{alpha, "α(0)"}, {gmu, "Gμ"}]])),
    Rows = [{H, N, K, I, lists:zip(maps:get(H, R), winhac_published:curve(L, K, H))} || {H, N} <- [{mass, "transverse mass"}, {transverse, "pT"}, {eta, "pseudorapidity"}], {K, I} <- [{delta, 3}, {weak, 4}]],
    sanc:table([Name, ": difference from the curves of SANC over all bins, percentage points"], ["distribution", "correction", "bins", "mean", "mean without sign", "mean error of PQCF"],
        [begin D = [100 * element(1, element(I, B)) - P || {B, P} <- Z], N0 = length(D), [N, atom_to_list(K), integer_to_list(N0), f(lists:sum(D) / N0, 3), f(lists:sum([abs(X) || X <- D]) / N0, 3), f(100 * lists:sum([element(2, element(I, B)) || {B, _} <- Z]) / N0, 3)] end || {_, N, K, I, Z} <- Rows]),
    [sanc:table([Name, ": ", N, ", Gμ scheme, per cent"], [Hd, "all", "error", "SANC", "weak", "SANC"],
        [[f(X, Dg), f(100 * D, 2), f(100 * De, 2), f(Pd, 2), f(100 * W, 3), f(Pw, 3)] || {{{X, _, {D, De}, {W, _}}, Pd}, {_, Pw}} <- lists:zip(Z1, Z2)])
     || {H, Hd, Dg} <- [{mass, "transverse mass, GeV", 1}, {transverse, "pT, GeV", 2}, {eta, "pseudorapidity", 2}], {H1, N, delta, _, Z1} <- Rows, H1 =:= H, {H2, _, weak, _, Z2} <- Rows, H2 =:= H].
