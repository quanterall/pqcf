#!/usr/bin/env escript
%% The distributions of SANC's event generator for p p -> W+ -> mu+ nu in https://arxiv.org/abs/0812.4207, whose setup the paper does not print,
%% and the tuned comparison of SANC, HORACE and WGRAD2 in https://arxiv.org/abs/0705.3251 with the same input.
%%   rebar3 compile && escript comparison/sanc/sanc_modules.escript Grid [Part]
%% Grid: the file MRST2004qed_proton_0000.dat of https://lhapdfsets.web.cern.ch/current/MRST2004qed_proton.tar.gz
%% Part: lowest, correction, workshop or all (default). Needs the Rust library.
main([Grid | Args]) ->
    ok = io:setopts([{encoding, unicode}]),
    [code:add_patha(D) || D <- filelib:wildcard("_build/default/lib/*/ebin")],
    [begin {ok, M, Bin} = compile:file(filename:join(filename:dirname(escript:script_name()), F), [binary]), {module, M} = code:load_binary(M, "", Bin) end || F <- ["sanc", "sanc_modules_published"]],
    Part = case Args of [P | _] -> P; [] -> "all" end, All = ["lowest", "correction", "workshop"],
    lists:member(Part, ["all" | All]) orelse begin io:format("parts: ~ts~n", [lists:join(", ", All)]), halt(1) end,
    [part(X, Grid) || X <- All, Part =:= "all" orelse Part =:= X];
main([]) -> io:format("usage: sanc_modules.escript MRST2004qed_proton_0000.dat [Part]~n"), halt(1).

f(X, D) -> [case X < 0 of true -> "−"; false -> "" end, sanc:f(abs(X), D)].
weak_table() -> case get(weak) of undefined -> T = pq_dy_w:weak_table(#{}), put(weak, T), T; T -> T end.
names() -> [{mass, "transverse mass", 1.0, 1}, {transverse, "pT", 0.5, 2}].

%% inputs of two workshops: https://arxiv.org/abs/0705.3251, also that of https://arxiv.org/abs/0806.3822, and https://arxiv.org/abs/hep-ph/0604120
setups() -> [{"TeV4LHC", #{}}, {"Les Houches 2005", #{mw => 80.425, gw => 2.124, mt => 178.0, mb => 4.3, mu => 0.066, md => 0.066, light => 0.066}}].

%% the lowest order in the alpha(0) scheme, with a table of zeros for the weak part
part("lowest", Grid) ->
    Zero = {[3.0, 4.0, 5.0, 8.0], lists:duplicate(4, [0.0])},
    Rs = [begin R = pq_dy_w:run(O#{pdf => Grid, points => 300000, weak_table => Zero}), #{gmu := G, alpha := A} = pq_dy_w:lowest(O#{pdf => Grid}), {N, A, A / G, R} end || {N, O} <- setups()],
    Bins = fun({_, _, K, R}, H, W) -> [K * B / W || {_, {B, _}, _, _} <- maps:get(H, R)] end,
    sanc:table("Lowest order in the α(0) scheme, pb: the range of each figure, and the mean difference from its curve in pb/GeV", ["input", "with cuts", "transverse mass 50-100 GeV", "difference", "pT 20-50 GeV", "difference"],
        [[N, f(A, 1) | lists:append([begin B = Bins(X, H, W), P = sanc_modules_published:curve(H, lowest), [f(W * lists:sum(B), 1), f(lists:sum([abs(U - V) || {U, V} <- lists:zip(B, P)]) / length(P), 2)] end || {H, _, W, _} <- names()])]
         || {N, A, _, _} = X <- Rs]
        ++ [["SANC, figures", "" | lists:append([[f(W * lists:sum(sanc_modules_published:curve(H, lowest)), 1), ""] || {H, _, W, _} <- names()])]]),
    [First | _] = Rs,
    [sanc:table(["Lowest order, ", N, ", pb/GeV"], [[N, ", GeV"], "PQCF", "SANC"],
        [[f(C, Dg), f(B, 1), f(P, 1)] || {{C, _, _, _}, B, P} <- lists:zip3(maps:get(H, element(4, First)), Bins(First, H, W), sanc_modules_published:curve(H, lowest))]) || {H, N, W, Dg} <- names()];

%% delta = one loop and photons + shift of the scheme + photons of the quarks (none, MS-bar, DIS) + square of half the weak part (no, yes: without linearization)
part("correction", Grid) ->
    #{shift := Sh, alpha := #{weak := {W0, _}}} = R = pq_dy_w:run(#{pdf => Grid, points => 4000000, weak_table => weak_table()}), [Ms, Dis] = [pq_dy_w:quarks_bins(#{pdf => Grid, mq => 0.7, points => 4000000, scheme => S}) || S <- [msbar, dis]],
    sanc:table("Parts of the correction with cuts, per cent", ["part", "PQCF"],
        [["one loop and photons without those of the quarks", f(100 * element(1, maps:get(delta, maps:get(alpha, R))), 3)], ["its weak part", f(100 * W0, 3)], ["square of half the weak part", f(25 * W0 * W0, 4)]]
        ++ [[["photons of the quarks, ", N], [f(100 * V, 4), " ± ", f(100 * E, 4)]] || {N, #{delta := {V, E}}} <- [{"MS-bar", Ms}, {"DIS", Dis}]]),
    Rows = fun(H, Q, Sq) ->
        [begin {Qv, Qe} = Qu, X = V + Sh + Qv + Sq * math:pow((Wk + Sh) / 2, 2), {C, B, 100 * X, 100 * math:sqrt(E * E + Qe * Qe), P, Pe} end
         || {{C, {B, _}, {V, E}, {Wk, _}}, Qu, {P, Pe}} <- lists:zip3(maps:get(H, R), case Q of none -> [{0.0, 0.0} || _ <- maps:get(H, R)]; _ -> maps:get(H, Q) end,
                                                                      lists:zip(sanc_modules_published:curve(H, delta), sanc_modules_published:curve(H, bar)))] end,
    Stat = fun(L) -> S = fun(G) -> lists:sum([0.0 | [G(X) || X <- L]]) end, We = fun({_, _, _, E, _, Pe}) -> 1 / (E * E + Pe * Pe) end,
                     Me = S(fun({_, _, V, _, P, _} = X) -> (P - V) * We(X) end) / S(We), [f(Me, 3), f(1 / math:sqrt(S(We)), 3), f(S(fun({_, _, V, _, P, _} = X) -> (P - V) * (P - V) * We(X) end) / length(L), 2)] end,
    Cases = [{"none", "no", none, 0}, {"MS-bar", "no", Ms, 0}, {"DIS", "no", Dis, 0}, {"none", "yes", none, 1}, {"MS-bar", "yes", Ms, 1}, {"DIS", "yes", Dis, 1}],
    [sanc:table(["SANC minus PQCF, ", N, ", percentage points: weighted mean, its error, and mean square of the difference over its error"], ["photons of the quarks", "square", "below the peak: mean", "error", "square per bin", "above: mean", "error", "square per bin"],
        [[A, B | Stat([X || X <- L, element(1, X) < Cut]) ++ Stat([X || X <- L, element(1, X) > Cut])] || {A, B, Q, Sq} <- Cases, L <- [Rows(H, Q, Sq)]]) || {H, N, _, _} <- names(), Cut <- [case H of mass -> 82.0; transverse -> 41.0 end]],
    [sanc:table(["Correction, ", N, ", per cent, photons of the quarks in the DIS scheme"], [[N, ", GeV"], "PQCF", "error", "SANC", "error bar"],
        [[f(C, Dg), f(V, 2), f(E, 2), f(P, 2), f(Pe, 2)] || {C, _, V, E, P, Pe} <- Rows(H, Dis, 0)]) || {H, N, _, Dg} <- names()];

%% cross sections with the bare cuts, photons of the quarks in the DIS scheme
part("workshop", Grid) ->
    Colliders = [{"Tevatron", tevatron, #{beams => ppbar, energy => 1960.0, range => {40.001, 1900.0}}}, {"LHC", lhc, #{}}],
    Rows = [begin P = O#{pdf => Grid, ml => Ml}, #{alpha := L} = pq_dy_w:lowest(P), #{alpha := #{delta := {D, E}, weak := {W, _}}} = pq_dy_w:run(P#{points => 2000000, weak_table => weak_table()}),
                #{delta := {Q, Eq}} = pq_dy_w:quarks_bins(P#{mq => 0.7, points => 2000000, scheme => dis}), Er = 100 * math:sqrt(E * E + Eq * Eq), V = 100 * (D + Q),
                {[[C, " ", N], f(L, 3) | [io_lib:format("~ts (~ts)", [f(X, 3), f(Y, 3)]) || {X, Y} <- [B || {B, _} <- sanc_modules_published:table(K, T)]]],
                 [[C, " ", N], [f(V, 3), " ± ", f(Er, 3)] | [[f(X, 3), " ± ", f(Y, 3)] || {_, {X, Y}} <- sanc_modules_published:table(K, T)]] ++ [f(V + 25 * W * W, 3)]} end
            || {C, K, O} <- Colliders, {N, T, Ml} <- [{"electron", el, 0.51099892e-3}, {"muon", mu, 0.105658369}]],
    sanc:table("Tuned comparison, lowest order, pb", ["process", "PQCF", "HORACE", "SANC", "WGRAD2"], [A || {A, _} <- Rows]),
    sanc:table("Tuned comparison, correction, per cent", ["process", "PQCF", "HORACE", "SANC", "WGRAD2", "PQCF with the square"], [B || {_, B} <- Rows]).
