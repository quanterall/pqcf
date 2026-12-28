#!/usr/bin/env escript
%% The decay t -> b l nu with one-loop electroweak corrections, https://arxiv.org/abs/hep-ph/0703043. Needs the Rust library.
%%   rebar3 compile && escript comparison/sanc/top_lnu.escript [Part] [Points]
%% Part: born, complete, cascade, hard, or all (default); Points: a factor for the number of Monte Carlo points (default 1).
main(Args) ->
    ok = io:setopts([{encoding, unicode}]),
    [code:add_patha(D) || D <- filelib:wildcard("_build/default/lib/*/ebin")],
    {ok, M, Bin} = compile:file(filename:join(filename:dirname(escript:script_name()), "sanc"), [binary]), {module, M} = code:load_binary(M, "", Bin),
    {Part, K} = case Args of [P, X | _] -> {P, sanc:num(X)}; [P] -> {P, 1}; [] -> {"all", 1} end,
    [part(X, K) || X <- ["born", "complete", "cascade", "hard"], Part =:= "all" orelse Part =:= X].

f(X, D) -> [case X < 0 of true -> "−"; false -> "" end, lists:flatten(io_lib:format("~.*f", [D, abs(float(X))]))].
g(X) -> lists:flatten(io_lib:format("~.5g", [float(X)])).

part("born", _) ->
    #{born := C} = pq_top_weak:cascade(#{}),
    sanc:table("Table 5: lowest order with a smaller width of the W, GeV", ["width", "complete", "paper", "two decays", "paper"],
        [[T, g(pq_top_weak:born(#{gw => 2.141 / N})), P, g(C * N), Q] || {T, N, P, Q} <- [{"Γ", 1, "0.14948", "0.15187"}, {"Γ/10", 10, "1.5163", "1.5187"}, {"Γ/100", 100, "15.185", "15.187"}, {"Γ/1000", 1000, "151.87", "151.87"}]]);
part("complete", K) ->
    #{born := B, delta := {D, E}} = pq_top_weak:width(#{points => round(1000000 * K)}), {F, Dr} = pq_top_weak:fermi(#{}), A = 1 / 137.03599911 / math:pi(), L = pq_top_weak:log_shift(1, #{}),
    sanc:table("Tables 3, 4, 6: the complete correction, %", ["scheme", "lowest order, GeV", "paper", "PQCF", "PQCF + 2 α/π", "paper", "0903.1533"],
        [["α(0)", g(B), "0.14948", sanc:e(100 * D, 100 * E, 2), f(100 * (D + 2 * A), 2), "7.47, 7.46", "6.993"], ["Fermi", g(B * F * F), "0.16018", f(100 * (D - 2 * Dr), 2), f(100 * (D - 2 * Dr + 2 * A), 2), "1.75", "—"]]),
    io:format("~nWidths of the paper: 0.16064 / 0.14948 − 1 = ~s %. 2 α/π = ~s %. The W's width in the logarithms adds ~s %.~n", [f(100 * (0.16064 / 0.14948 - 1), 2), f(200 * A, 3), f(100 * L, 3)]);
part("cascade", _) ->
    #{top := {T, Dt}, w := {W, Dw}, born := B} = pq_top_weak:cascade(#{}), {F, Dr} = pq_top_weak:fermi(#{}), P = fun(X, Y) -> (1 + X) * (1 + Y) - 1 end,
    Rows = fun(Fa, S, Pb, Pd) -> [["lowest order, GeV" | lists:append([[g(X), Y] || {X, Y} <- lists:zip([T * Fa, W * Fa, B * Fa * Fa], Pb)])],
                                 ["correction, %" | lists:append([[f(100 * X, 2), Y] || {X, Y} <- lists:zip([Dt - S, Dw - S, P(Dt - S, Dw - S)], Pd)])]] end,
    Head = ["", "t → W b", "paper", "W → e ν", "paper", "combined", "paper"],
    sanc:table("Table 7: the two decays one after the other, α(0)", Head, Rows(1, 0, ["1.4800", "0.21970", "0.15187"], ["4.49", "2.54", "7.15"])),
    sanc:table("Table 8: the same with the Fermi constant", Head, Rows(F, Dr, ["1.5321", "0.22742", "0.16274"], ["1.64", "−0.32", "1.31"]));
part("hard", K) ->
    P = [{10, "10", 0.2578, 0.2592}, {1, "1", 0.6982, 0.8582}, {0.1, "0.1", 0.8538, 1.5}, {0.01, "0.01", 0.9628, 2.1495}, {0.001, "0.001", 1.0730, 2.8005}, {0.0001, "0.0001", 1.1809, 3.4525}],
    W = fun(M, E, R) -> {X, _} = pq_top_weak:photons(#{ml => M, e_min => E, real_products => R, points => round(400000 * K)}), 100 * X end, {Tau, Mu} = {1.77699, 0.105658369},
    R = [{T, S, C, W(Tau, E, false), W(Mu, E, false), W(Tau, E, true)} || {E, T, C, S} <- P],
    Fit = fun(I) -> L = [element(2, X) / element(I, X) || X <- R], lists:sum(L) / length(L) end, {Ft, Fm} = {Fit(4), Fit(5)},
    Born = fun(M) -> pq_top_gluon:born(#{mw => 80.403, mz => 91.1876, mt => 174.2, gw => 2.141, alpha => 1 / 137.03599911, colours => 1, mb => 4.7, m1 => 0.0, m2 => M}) end,
    sanc:table("Table 2: photons above an energy, 10⁻² GeV; PQCF times one factor for the couplings", ["least energy, GeV", "SANC", "PQCF, tau", "PQCF, muon"], [[T, f(S, 4), f(Ft * X, 4), f(Fm * Y, 4)] || {T, S, _, X, Y, _} <- R]),
    X = 0.16936 / Born(Mu),
    io:format("~nFactors: tau ~s, muon ~s. The lowest order of table 1, 0.16936 GeV, is ~s times that with α(0); with this change in α² alone the factor is ~s.~n", [f(Ft, 3), f(Fm, 3), f(X, 4), f(math:pow(X, 1.5), 3)]),
    sanc:table("Table 2: without the W's width in products of two propagators, tau, over the complete result", ["least energy, GeV", "PQCF", "CompHEP / SANC"], [[T, f(Z / Y, 3), f(C / S, 3)] || {T, S, C, Y, _, Z} <- R]).
