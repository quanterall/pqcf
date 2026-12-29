#!/usr/bin/env escript
%% W and Z production at the LHC and the Tevatron with electroweak and QCD corrections: the tables and curves of https://arxiv.org/abs/2207.04332
%%   rebar3 compile && escript comparison/sanc/renesance_pp.escript Grid GridWithPhoton [Part [Seed]]
%% Grids: CT14nlo_0000.dat and CT14qed_inc_proton_0000.dat of https://lhapdfsets.web.cern.ch/current/
%% Part: photons, qcd, z, w or all (default). Needs the Rust library.
%% Seed: another start of the random numbers, default 1; use 1001, 2001, ..., because neighbouring numbers share starts
main([Grid, Photon | Args]) ->
    ok = io:setopts([{encoding, unicode}]),
    [code:add_patha(D) || D <- filelib:wildcard("_build/default/lib/*/ebin")],
    [begin {ok, M, Bin} = compile:file(filename:join(filename:dirname(escript:script_name()), F), [binary]), {module, M} = code:load_binary(M, "", Bin) end || F <- ["sanc", "renesance_pp_published"]],
    {Part, Seed} = case Args of [P, S | _] -> {P, list_to_integer(S)}; [P] -> {P, 1}; [] -> {"all", 1} end, All = ["photons", "qcd", "z", "w"],
    lists:member(Part, ["all" | All]) orelse begin io:format("parts: ~ts~n", [lists:join(", ", All)]), halt(1) end,
    [part(X, Grid, Photon, Seed) || X <- All, Part =:= "all" orelse Part =:= X];
main(_) -> io:format("usage: renesance_pp.escript CT14nlo_0000.dat CT14qed_inc_proton_0000.dat [Part [Seed]]~n"), halt(1).

f(X, D) -> [case X < 0 of true -> "−"; false -> "" end, sanc:f(abs(X), D)].
pm({V, E}, D) -> [f(V, D), " ± ", f(E, D)].
pc({V, E}, D) -> pm({100 * V, 100 * E}, D).
add(L) -> {lists:sum([V || {V, _} <- L]), math:sqrt(lists:sum([E * E || {_, E} <- L]))}.

%% the input of the paper; the densities' scale is the mass of the lepton pair
input() -> #{gf => 1.1663787e-5, alpha0 => 1 / 137.035999084, alpha => 1 / 137.035999084, mw => 80.379, gw => 2.085, mz => 91.1876, gz => 2.4952, mh => 125.25, mt => 172.76, mb => 4.78, mc => 1.67, ms => 0.15, mu => 0.066, md => 0.066,
             light => 0.066, me => 0.51099895e-3, mmu => 0.1056583745, mtau => 1.77686, vud => 0.9737, vus => 0.2252, vcd => 0.221, vcs => 0.987, scale => pair, pt => {25.0, 25.0}}.
collider(lhc) -> #{energy => 8000.0, beams => pp};
collider(tevatron) -> #{energy => 1960.0, beams => ppbar}.
process(z) -> #{boson => z, eta => {2.5, 2.5}, mass => 50.0};
process(wp) -> #{boson => w, charge => 1, eta => {2.5, 1.0e3}, mass => 1.0};
process(wm) -> (process(wp))#{charge => -1}.
lepton(e) -> 0.51099895e-3;
lepton(mu) -> 0.1056583745.
name(lhc) -> "LHC"; name(tevatron) -> "Tevatron"; name(z) -> "Z"; name(wp) -> "W+"; name(wm) -> "W−"; name(e) -> "e"; name(mu) -> "μ"; name(gmu) -> "Gμ"; name(alpha) -> "α(0)".

part("photons", _, Grid, Seed) ->
    #{mw := W, mz := Z, gf := G, alpha := Al} = input(), Ratio = math:pow(Al * math:pi() / (math:sqrt(2) * G * W * W * (1 - W * W / Z / Z)), 2),
    Rows = [{C, B, pq_dy_gq:run(maps:merge(maps:merge(maps:merge(input(), collider(C)), process(B)), #{pdf => Grid, mq => 0.7, ml => lepton(mu), points => 400000, seed => Seed}))} || C <- [lhc, tevatron], B <- [z, wp, wm]],
    sanc:table("Photons from the protons, pb", ["collider", "process", "scheme", "lowest order", "paper", "photon and quark", "paper", "two photons", "paper"],
        [begin {P0, P1, P2} = renesance_pp_published:photons(C, S, B), F = case S of gmu -> 1.0; alpha -> Ratio end,
               [name(C), name(B), name(S), pm({Bo * F, E * F}, 2), f(P0, 2), pm({Bo * F * D, Bo * F * De}, 3), f(P1, 3) | case B of z -> [f(Bo * T, 3), f(P2, 3)]; _ -> ["", ""] end] end
         || S <- [gmu, alpha], {C, B, #{born := {Bo, E}, delta := {D, De}, two_photons := {T, _}}} <- Rows]);
part("qcd", Grid, _, Seed) ->
    sanc:table("First order in α_s, per cent of the lowest order", ["collider", "process", "gluons in the final state", "gluons in the initial state", "sum", "paper"],
        [begin #{gluons := G, quarks := Q, delta := D} = pq_dy_qcd:run(maps:merge(maps:merge(maps:merge(input(), collider(C)), process(B)), #{pdf => Grid, ml => lepton(e), mass => 50.0, points => 2000000, seed => Seed})),
               [name(C), name(B), pc(G, 2), pc(Q, 2), pc(D, 2), f(renesance_pp_published:qcd(C, B), 2)] end || {C, B} <- [{lhc, z}, {lhc, wp}, {lhc, wm}, {tevatron, z}, {tevatron, wp}]]);
part("z", Grid, _, Seed) ->
    I = (maps:merge(input(), process(z)))#{pdf => Grid, pair => {50.0, 200.0}, transverse => {25.0, 55.0}, lepton => {0.0, 2.5}, rapidity => {0.0, 2.5}, bins => [150, 30, 25, 25], points => 1500000, seed => Seed}, T = pq_dy_z:tables(maps:merge(I, collider(lhc))),
    Rs = lists:append([begin P = maps:merge(I, collider(C)), D = pq_dy_z:densities(P), [{C, z, L, pq_dy_z:run(P#{tables => T, densities => D, ml => lepton(L)})} || L <- [e, mu]] end || C <- [lhc, tevatron]]),
    totals("Z", Rs), curves([{C, B, L, [{H, [{X, V} || {X, _, V} <- maps:get(case H of other -> lepton; _ -> H end, R)]} || H <- [mass, transverse | [H || C =:= lhc, H <- [lepton, other, rapidity]]]]} || {C, B, L, R} <- Rs]);
part("w", Grid, _, Seed) ->
    I = (maps:remove(boson, input()))#{pdf => Grid, eta => 2.5, range => {50.001, 2000.0}, mass => {50.0, 100.0}, transverse => {25.0, 55.0}, bins => [50, 30, 25], mq => 0.7, points => 1500000, seed => Seed}, T = pq_dy_w:weak_table(I),
    Rs = lists:append([begin P = (maps:merge(I, collider(C)))#{charge => Q}, #{delta := Dq} = Qs = pq_dy_w:quarks_bins(P#{points => 600000}),
                             [begin #{gmu := #{born := B1, delta := D1, weak := {W1, _}}, alpha := #{born := B2, delta := D2, weak := {W2, _}}, shift := Sh} = R = pq_dy_w:run(P#{weak_table => T, ml => lepton(L)}),
                                    {C, B, L, #{gmu => #{born => B1, delta => add([D1, Dq]), weak => W1}, alpha => #{born => B2, delta => add([D2, Dq]), weak => W2},
                                                bins => [{K, [{X, add([{V + Sh, E}, Qb])} || {{X, _, {V, E}, _}, Qb} <- lists:zip(maps:get(N, R), maps:get(N, Qs))]} || {K, N} <- [{mass, mass}, {transverse, transverse}, {lepton, eta}]]}} end || L <- [e, mu]] end
                       || {C, B, Q} <- [{lhc, wp, 1}, {lhc, wm, -1}, {tevatron, wp, 1}]]),
    totals("W", Rs), curves([{C, B, L, [X || {H, _} = X <- Bins, C =:= lhc orelse H =/= lepton]} || {C, B, L, #{bins := Bins}} <- Rs, B =:= wp]).

totals(N, Rs) ->
    sanc:table([N, ": lowest order in pb and complete electroweak correction in per cent"], ["collider", "process", "scheme", "lowest order", "paper", "weak", "correction", "paper"],
        [begin #{born := Bo, delta := D, weak := W} = maps:get(S, R), {P0, Pe, Pm} = renesance_pp_published:weak(C, S, B),
               [name(C), [name(B), " → ", name(L)], name(S), pm(Bo, 2), f(P0, 2), f(100 * W, 2), pc(D, 3), f(case L of e -> Pe; mu -> Pm end, 2)] end || S <- [gmu, alpha], {C, B, L, R} <- Rs]).

%% Rs: [{collider, process, lepton, [{histogram, [{centre, {value, error}}]}]}]
curves(Rs) ->
    All = [{C, B, L, H, V, renesance_pp_published:curve(C, B, L, H)} || {C, B, L, Hs} <- Rs, {H, V} <- Hs], Mean = fun(X) -> lists:sum(X) / length(X) end, [{_, B0, _, _, _, _} | _] = All,
    sanc:table([name(B0), ": the curves, percentage points"], ["collider", "lepton", "curve", "bins", "mean difference", "mean size of it", "our error", "mean square, in errors", "MCSANC to ReneSANCe"],
        [begin D = [100 * X - (M + R) / 2 || {{_, {X, _}}, M, R} <- lists:zip3(V, Ms, Re)],
               [name(C), name(L), title(B, H), integer_to_list(length(V)), f(Mean(D), 3), f(Mean([abs(X) || X <- D]), 3), f(100 * Mean([E || {_, {_, E}} <- V]), 3), f(Mean([X * X / (1.0e4 * E * E) || {X, {_, {_, E}}} <- lists:zip(D, V), E > 0]), 2), f(Mean([abs(M - R) || {M, R} <- lists:zip(Ms, Re)]), 3)] end || {C, B, L, H, V, {Ms, Re}} <- All]),
    [sanc:table([name(B), " at the ", name(C), ", ", name(L), ": ", title(B, H), ", per cent"], [title(B, H), "PQCF", "error", "MCSANC", "ReneSANCe"],
                [[f(X, 2), f(100 * A, 2), f(100 * E, 2), f(M, 2), f(R, 2)] || {{X, {A, E}}, M, R} <- lists:zip3(V, Ms, Re)]) || {C, B, L, H, V, {Ms, Re}} <- All].

title(z, mass) -> "mass, GeV";
title(_, mass) -> "transverse mass, GeV";
title(_, transverse) -> "pT of l+, GeV";
title(_, lepton) -> "pseudorapidity of l+";
title(_, other) -> "pseudorapidity of l+, against the figure for l−";
title(_, rapidity) -> "rapidity of the pair".
