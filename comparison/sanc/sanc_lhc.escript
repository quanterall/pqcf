#!/usr/bin/env escript
%% The complete electroweak corrections to W and Z production at 14 TeV that https://arxiv.org/abs/1310.3644 shows in eight figures: SANC, HORACE and WGRAD2 / ZGRAD2
%% with the input of https://arxiv.org/abs/0705.3251 (W) and https://arxiv.org/abs/0803.0678 (Z), where the total numbers are printed.
%%   rebar3 compile && escript comparison/sanc/sanc_lhc.escript Grid [Part [Points [Seed]]]
%% Grid: the file MRST2004qed_proton_0000.dat of https://lhapdfsets.web.cern.ch/current/MRST2004qed_proton.tar.gz
%% Part: z, w or all (default); Points for each of 8 random shifts, default 2000000. Needs the Rust library.
%% Seed: another start of the random numbers, default 1; use 1001, 2001, ..., because neighbouring numbers share starts
main([Grid | Args]) ->
    ok = io:setopts([{encoding, unicode}]),
    [code:add_patha(D) || D <- filelib:wildcard("_build/default/lib/*/ebin")],
    [begin {ok, M, Bin} = compile:file(filename:join(filename:dirname(escript:script_name()), F), [binary]), {module, M} = code:load_binary(M, "", Bin) end || F <- ["sanc", "sanc_modules_published", "sanc_lhc_published"]],
    {Part, N, Seed} = case Args of [P, X, S | _] -> {P, list_to_integer(X), list_to_integer(S)}; [P, X] -> {P, list_to_integer(X), 1}; [P] -> {P, 2000000, 1}; [] -> {"all", 2000000, 1} end,
    lists:member(Part, ["z", "w", "all"]) orelse begin io:format("parts: z, w, all~n"), halt(1) end,
    [part(X, Grid, N, Seed) || X <- ["z", "w"], Part =:= "all" orelse Part =:= X];
main([]) -> io:format("usage: sanc_lhc.escript MRST2004qed_proton_0000.dat [Part [Points [Seed]]]~n"), halt(1).

f(X, D) -> [case X < 0 of true -> "−"; false -> "" end, sanc:f(abs(X), D)].
pm(V, E, D) -> [f(V, D), " ± ", f(E, D)].
leptons() -> [{el, "electrons", 0.51099892e-3}, {mu, "muons", 0.105658369}].
%% name, unit, first edge, width of a bin, peak
hist(z) -> [{mass, "mass of the pair", 50.0, 5.0}, {transverse, "pT of the positive lepton", 20.0, 0.5}];
hist(w) -> [{mass, "transverse mass", 50.0, 2.0}, {transverse, "pT of the charged lepton", 20.0, 0.25}].
programs(z) -> [{horace, "HORACE"}, {sanc, "SANC"}, {grad, "ZGRAD2"}];
programs(w) -> [{horace, "HORACE"}, {sanc, "SANC"}, {grad, "WGRAD2"}].

part("z", Grid, N, Seed) ->
    O = #{pdf => Grid, energy => 14000.0, beams => pp, pt => {20.0, 20.0}, eta => {2.5, 2.5}, mass => 50.0, gf => 1.16637e-5, alpha0 => 1 / 137.03599911, mw => 80.37399, mz => 91.1876, gz => 2.4924,
          mh => 115.0, mt => 174.0, mb => 4.6, mc => 1.2, ms => 0.15, mu => 0.06983, md => 0.06984, me => 0.51099892e-3, mmu => 0.105658369, mtau => 1.77699, scale => 91.1876, factorization => dis,
          bins => [30, 80, 1, 1], pair => {50.0, 200.0}, transverse => {20.0, 60.0}, points => N, seed => Seed},
    P = O#{tables => pq_dy_z:tables(O), densities => pq_dy_z:densities(O)},
    Rs = [{L, Name, pq_dy_z:run(P#{ml => Ml})} || {L, Name, Ml} <- leptons()],
    sanc:table("Z boson: with cuts, lowest order in pb and correction in per cent", ["leptons", "quantity", "PQCF", "HORACE", "SANC", "ZGRAD2"], lists:append(
        [[[Name, "lowest order", pm(B, Eb, 2) | [pm(V, E, 2) || {{V, E}, _, _} <- sanc_lhc_published:z(L)]], [Name, "correction", pm(100 * D, 100 * Ed, 3) | [pm(V, E, 3) || {_, _, {V, E}} <- sanc_lhc_published:z(L)]]]
         || {L, Name, #{alpha := #{born := {B, Eb}, delta := {D, Ed}}}} <- Rs])),
    figures(z, "Z boson", [{L, Name, fun(H) -> [{100 * D, 100 * E} || {_, _, {D, E}} <- maps:get(H, R)] end} || {L, Name, R} <- Rs]);
part("w", Grid, N, Seed) ->
    T = pq_dy_w:weak_table(#{}),
    Rs = [begin P = #{pdf => Grid, ml => Ml, bins => [75, 120, 1], mass => {50.0, 200.0}, transverse => {20.0, 50.0}, points => N, seed => Seed},
              [R, Q] = both(fun() -> pq_dy_w:run(P#{weak_table => T}) end, fun() -> pq_dy_w:quarks_bins(P#{mq => 0.7, scheme => dis}) end), {L, Name, R, Q} end || {L, Name, Ml} <- leptons()],
    sanc:table("W boson: with cuts, lowest order in pb and correction in per cent", ["leptons", "quantity", "PQCF", "HORACE", "SANC", "WGRAD2"], lists:append(
        [[[Name, "lowest order", pm(B, Eb, 2) | [pm(V, E, 2) || {{V, E}, _} <- sanc_modules_published:table(lhc, L)]], [Name, "correction", pm(100 * (D + Dq), 100 * math:sqrt(Ed * Ed + Eq * Eq), 3) | [pm(V, E, 3) || {_, {V, E}} <- sanc_modules_published:table(lhc, L)]]]
         || {L, Name, #{alpha := #{born := {B, Eb}, delta := {D, Ed}}}, #{delta := {Dq, Eq}}} <- Rs])),
    figures(w, "W boson", [{L, Name, fun(H) -> [{100 * (D + Sh + Dq), 100 * math:sqrt(E * E + Eq * Eq)} || {{_, _, {D, E}, _}, {Dq, Eq}} <- lists:zip(maps:get(H, R), maps:get(H, Q))] end} || {L, Name, #{shift := Sh} = R, Q} <- Rs]).

both(F, G) -> S = self(), Ps = [spawn_link(fun() -> S ! {self(), X()} end) || X <- [F, G]], [receive {P, R} -> R end || P <- Ps].

%% each error has the reading of the figures, 0.03 points, added
figures(B, Title, Rs) ->
    Rows = fun(L, G, H, P) -> [{J, D, math:sqrt(E * E + 0.0009), V} || {J, {D, E}, V} <- lists:zip3(lists:seq(0, length(G(H)) - 1), G(H), sanc_lhc_published:curve(B, L, H, P)), V =/= none] end,
    sanc:table([Title, ": published minus PQCF over all bins, percentage points"], ["leptons", "distribution", "program", "bins", "weighted mean", "its error", "root mean square", "mean square over the squared error"],
        [begin X = Rows(L, G, H, P), We = lists:sum([1 / (E * E) || {_, _, E, _} <- X]), M = lists:sum([(V - D) / (E * E) || {_, D, E, V} <- X]) / We, K = length(X),
             [Name, Hn, Pn, integer_to_list(K), f(M, 3), f(1 / math:sqrt(We), 3), f(math:sqrt(lists:sum([(V - D) * (V - D) || {_, D, _, V} <- X]) / K), 2), f(lists:sum([(V - D) * (V - D) / (E * E) || {_, D, E, V} <- X]) / K, 2)] end
         || {L, Name, G} <- Rs, {H, Hn, _, _} <- hist(B), {P, Pn} <- programs(B)]),
    [sanc:table([Title, ", ", Name, ", ", Hn, ": correction in per cent"], ["from, GeV", "to", "PQCF", "error" | [Pn || {_, Pn} <- programs(B)]],
        [[f(A + W * J, 2), f(A + W * (J + 1), 2), f(D, 2), f(E, 2) | [case V of none -> "–"; _ -> f(V, 2) end || V <- Vs]]
         || {J, {D, E}, Vs} <- lists:zip3(lists:seq(0, length(G(H)) - 1), G(H), [tuple_to_list(X) || X <- lists:zip3(sanc_lhc_published:curve(B, L, H, horace), sanc_lhc_published:curve(B, L, H, sanc), sanc_lhc_published:curve(B, L, H, grad))])])
     || {L, Name, G} <- Rs, {H, Hn, A, W} <- hist(B)].
