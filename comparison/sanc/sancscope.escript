#!/usr/bin/env escript
%% The two benchmark tables of SANCscope v.1.00, https://arxiv.org/abs/hep-ph/0411186: the width of Z -> b anti-b and d sigma / d cos of u anti-d -> e+ nu
%%   rebar3 compile && escript comparison/sanc/sancscope.escript [Part]
%% Part: width, input, angle, cut or all (default). angle and cut need the Rust library. The paper prints no input: see the part input.
main(Args) ->
    ok = io:setopts([{encoding, unicode}]),
    [code:add_patha(D) || D <- filelib:wildcard("_build/default/lib/*/ebin")],
    {ok, M, Bin} = compile:file(filename:join(filename:dirname(escript:script_name()), "sanc"), [binary]), {module, M} = code:load_binary(M, "", Bin),
    Part = case Args of [P | _] -> P; [] -> "all" end, All = ["width", "input", "angle", "cut"],
    lists:member(Part, ["all" | All]) orelse begin io:format("parts: ~ts~n", [lists:join(", ", All)]), halt(1) end,
    [part(X) || X <- All, Part =:= "all" orelse Part =:= X].

f(X, D) -> [case X < 0 of true -> "−"; false -> "" end, sanc:f(abs(X), D)].
%% truncated to six figures as in the paper, at most five decimals
cut6(X) -> D = max(0, min(5, 5 - floor(math:log10(X)))), K = round(math:pow(10, D)), sanc:f(trunc(X * K + 1.0e-7) / K, D).
%% electron's and light quarks' masses in the logarithms, GeV
o(E) -> #{rs => E, mu => 0.00485, md => 0.00485, ml => 0.51099907e-3}.

part("width") ->
    #{born := B, weak := We, virtual_soft := Vs, hard := H, soft_width := S, total := T} = pq_z_ff:width(#{f => b}),
    sanc:table("Table 1: Γ(Z → b anti-b), GeV, both truncated to six figures", ["", "paper", "PQCF", "PQCF, more digits"],
        [["lowest order", "0.356948", tr(B), f(B, 8)], ["with virtual and soft photons, ω = 1e-10 GeV", "0.336732", tr(S), f(S, 8)], ["one loop", "0.360224", tr(T), f(T, 8)], ["one loop, Monte Carlo method", "0.360229 ± 0.000721", "", ""]]),
    io:format("~nParts of the lowest order: weak ~ts %, virtual and soft photons ~ts %, hard photons ~ts %~n", [f(100 * We, 4), f(100 * Vs, 4), f(100 * H, 4)]);
part("input") ->
    sanc:table("Table 1 with other masses of the Higgs boson", ["MH, GeV", "with soft photons, GeV", "one loop, GeV", "weak correction, %"],
        [[f(M, 0), f(S, 6), f(T, 6), f(100 * We, 4)] || M <- [100.0, 115.0, 120.0, 125.0, 150.0], #{weak := We, soft_width := S, total := T} <- [pq_z_ff:width(#{f => b, mh => M})]]),
    sanc:table("Lowest order of table 2 at cos θ = 0 with the input of either table, pb", ["√s, GeV", "paper", "MW = 80.35", "MW = 80.4514958"],
        [[integer_to_list(E), P | [cut6(3 / 8 * pq_dy_cc:born((o(E))#{mw => W})) || W <- [80.35, 80.4514958]]] || {E, P} <- [{40, "0.99225"}, {80, "2996.79"}, {120, "3.33966"}]]);
part("angle") ->
    Pub = [{40, [{-0.9, "3.58202", "3.53427"}, {-0.5, "2.23256", "2.18961"}, {0.0, "0.99225", "0.97192"}, {0.5, "0.24806", "0.24453"}, {0.9, "0.00992", "0.01072"}]},
           {80, [{-0.9, "10818.4", "9990.97"}, {-0.5, "6742.78", "6226.00"}, {0.0, "2996.79", "2769.11"}, {0.5, "749.198", "695.224"}, {0.9, "29.9679", "30.2878"}]},
           {120, [{-0.9, "12.0561", "28.1226"}, {-0.5, "7.51423", "12.8563"}, {0.0, "3.33966", "5.12160"}, {0.5, "0.83491", "1.47999"}, {0.9, "0.03339", "0.09277"}]}],
    [sanc:table(io_lib:format("Table 2: dσ/d cos θ of u anti-d → e+ ν at ~p GeV, pb", [E]),
        ["cos θ", "lowest order", "paper", "one loop", "paper", "correction, %", "difference from the paper in parts of the lowest order, %"],
        [[f(C, 1), cut6(B), Pb, cut6(B * (1 + D)), Po, f(100 * D, 3), f(100 * (1 + D - sanc:num(Po) / B), 3)] || {C, Pb, Po} <- L, #{born := B, delta := D} <- [pq_dy_cc:angle(C, o(E))]]) || {E, L} <- Pub];
part("cut") ->
    sanc:table("Correction in per cent with another cut for the soft photons and twice as many nodes", ["√s, GeV", "cos θ", "cut 1e-5", "cut 1e-6", "nodes × 2"],
        [[integer_to_list(E), f(C, 1) | [f(100 * D, 4) || X <- [#{}, #{cut => 1.0e-6}, #{fine => 2}], #{delta := D} <- [pq_dy_cc:angle(C, maps:merge(o(E), X))]]] || {E, C} <- [{40, 0.9}, {80, -0.5}, {120, -0.9}]]).

tr(X) -> sanc:f(trunc(X * 1.0e6) / 1.0e6, 6).
