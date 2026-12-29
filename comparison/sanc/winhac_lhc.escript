#!/usr/bin/env escript
%% p p -> W -> mu nu at 14 TeV with electroweak corrections above a least transverse momentum, against WINHAC in https://arxiv.org/abs/1310.5994
%%   rebar3 compile && escript comparison/sanc/winhac_lhc.escript Grid [Part [Cut]]
%% Grid: MSTW2008nlo68cl_0000.dat of https://lhapdfsets.web.cern.ch/current/MSTW2008nlo68cl.tar.gz
%% Part: lowest, corrections, scale or all (default); Cut: one of 25 50 100 200 500 1000, for corrections. Or: densities Grid1 Grid2 ...
main(["densities" | Gs]) when Gs =/= [] -> start(), densities(Gs);
main([Grid]) -> start(), [part(X, Grid, winhac_lhc_published:cuts()) || X <- ["lowest", "corrections", "scale"]];
main([Grid, "all"]) -> main([Grid]);
main([Grid, Part]) -> start(), part(Part, Grid, winhac_lhc_published:cuts());
main([Grid, "corrections", Cut]) -> start(), part("corrections", Grid, [C || C <- winhac_lhc_published:cuts(), C == list_to_integer(Cut)]);
main(_) -> io:format("usage: winhac_lhc.escript MSTW2008nlo68cl_0000.dat [lowest|corrections|scale|all [Cut]] or densities Grid1 Grid2 ...~n"), halt(1).

start() ->
    ok = io:setopts([{encoding, unicode}]), [code:add_patha(D) || D <- filelib:wildcard("_build/default/lib/*/ebin")],
    [begin {ok, M, Bin} = compile:file(filename:join(filename:dirname(escript:script_name()), F), [binary]), {module, M} = code:load_binary(M, "", Bin) end || F <- ["sanc", "winhac_lhc_published"]].

f(X, D) -> [case X < 0 of true -> "−"; false -> "" end, sanc:f(abs(X), D)].
pc(X, D) -> f(100 * X, D).
g(X) -> io_lib:format("~.5g", [X]).
name(1) -> "W+"; name(-1) -> "W−".
cut(C) -> integer_to_list(round(C)).
rows(Ch, Cuts) -> [{C, R} || {C, R} <- lists:zip(winhac_lhc_published:cuts(), winhac_lhc_published:rows(Ch)), lists:member(C, Cuts)].

input(Grid, C, Ch) ->
    #{pdf => Grid, slopes => average, mw => 80.385, gw => 2.085, mz => 91.1876, mh => 125.0, mt => 173.5, vud => 0.97427, vcs => 0.97427, vus => 0.22534, vcd => 0.22534, scale => quarks, charge => Ch,
      pt => {C, C}, range => {2 * C + 0.001, 13000.0}, points => 1000000}.

part("lowest", Grid, _) ->
    Set = pq_pdf:load(Grid, average),
    [sanc:table([name(Ch), ": lowest order, pb"], ["pT above, GeV", "scale: mass of the pair", "scale: MW", "paper", "difference, per cent", "error of the paper, per cent"],
        [[cut(C), g(B), g(pq_dy_ll:lowest(C, O#{scale => mw})), T, f(100 * (B / P - 1), 2), f(100 * E / P, 2)] || O <- [#{pdf => Set, charge => Ch}], {C, {{P, E, T}, _, _}} <- rows(Ch, winhac_lhc_published:cuts()), B <- [pq_dy_ll:lowest(C, O)]]) || Ch <- [1, -1]];
part("corrections", Grid, Cuts) ->
    Set = pq_pdf:load(Grid, average), Ls = [{Ch, pq_dy_ll:table(#{pdf => Set, charge => Ch})} || Ch <- [1, -1]],
    Rs = [begin T = pq_dy_w:weak_table(input(Grid, C, 1)), {C, [{Ch, maps:get(gmu, pq_dy_w:run((input(Grid, C, Ch))#{weak_table => T})), pq_dy_ll:photons(C, #{pdf => Set, charge => Ch, table => L})} || {Ch, L} <- Ls]} end || C <- Cuts],
    Get = fun(Ch, C) -> {_, R} = lists:keyfind(C, 1, Rs), {_, M, Ll} = lists:keyfind(Ch, 1, R), {M, Ll} end,
    [begin
         sanc:table([name(Ch), ": electroweak correction, per cent"], ["pT above, GeV", "first order", "error", "weak times photons", "second photon", "sum", "paper"],
             [[cut(C), pc(D, 3), pc(De, 3), pc(X, 3), pc(Two, 3), pc(D + X + Two, 3), T] || {C, {_, {_, _, T}, _}} <- rows(Ch, Cuts), {#{delta := {D, De}, product := {X, _}}, #{second := Two}} <- [Get(Ch, C)]]),
         sanc:table([name(Ch), ": weak correction, per cent"], ["pT above, GeV", "alone", "with photons", "paper", "alone over paper", "with photons over paper"],
             [[cut(C), pc(W, 3), pc(W + X, 3), T, f(100 * W / P, 3), f(100 * (W + X) / P, 3)] || {C, {_, _, {P, _, T}}} <- rows(Ch, Cuts), {#{weak := {W, _}, product := {X, _}}, _} <- [Get(Ch, C)]]),
         sanc:table([name(Ch), ": photons of the lepton, per cent"], ["pT above, GeV", "first order less weak", "first order, leading logarithm", "second order, leading logarithm"],
             [[cut(C), pc(D - W, 3), pc(One, 3), pc(Two, 3)] || {C, _} <- rows(Ch, Cuts), {#{delta := {D, _}, weak := {W, _}}, #{first := One, second := Two}} <- [Get(Ch, C)]])
     end || Ch <- [1, -1]];
part("scale", Grid, _) ->
    T = pq_dy_w:weak_table(input(Grid, 25.0, 1)),
    sanc:table("First-order electroweak correction above 25 GeV for three scales of the densities, per cent", ["scale", "W+", "error", "W−", "error"],
        [[N | lists:append([begin #{gmu := #{delta := {D, E}}} = pq_dy_w:run((input(Grid, 25.0, Ch))#{scale => Sc, weak_table => T}), [pc(D, 3), pc(E, 3)] end || Ch <- [1, -1]])]
         || {N, Sc} <- [{"mass of the pair with its photon", quarks}, {"mass of the pair without the photon", pair}, {"MW", mw}]]);
part(_, _, _) -> main([]).

densities(Gs) ->
    [sanc:table([name(Ch), ": lowest order over the paper's for several densities, scale: mass of the pair"], ["densities" | [["above ", cut(C), " GeV"] || C <- Cs]],
        [[filename:basename(G, "_0000.dat") | [f(pq_dy_ll:lowest(C, #{pdf => Set, charge => Ch}) / P, 4) || {C, {{P, _, _}, _, _}} <- rows(Ch, Cs)]] || G <- Gs, Set <- [pq_pdf:load(G, average)]]) || Cs <- [[25.0, 50.0, 100.0, 200.0]], Ch <- [1, -1]].
