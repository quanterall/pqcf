#!/usr/bin/env escript
%% The charged-current Drell-Yan process of free quarks, https://arxiv.org/abs/hep-ph/0506110. Needs the Rust library.
%%   rebar3 compile && escript comparison/sanc/dy_cc.escript [Part] [Points]
%% Part: total, resonance, hard, bins, or all (default); Points: a factor for the number of Monte Carlo points (default 1).
main(Args) ->
    ok = io:setopts([{encoding, unicode}]),
    [code:add_patha(D) || D <- filelib:wildcard("_build/default/lib/*/ebin")],
    {ok, M, Bin} = compile:file(filename:join(filename:dirname(escript:script_name()), "sanc"), [binary]), {module, M} = code:load_binary(M, "", Bin),
    {Part, K} = case Args of [P, X | _] -> {P, sanc:num(X)}; [P] -> {P, 1}; [] -> {"all", 1} end,
    [part(X, K) || X <- ["total", "resonance", "hard", "bins"], Part =:= "all" orelse Part =:= X].

f(X, D) -> [case X < 0 of true -> "−"; false -> "" end, lists:flatten(io_lib:format("~.*f", [D, abs(float(X))]))].
g(X) -> lists:flatten(io_lib:format("~.5g", [float(X)])).
%% decimals in the paper's MS-bar rows
pub(X) when abs(X) < 3 -> 2;
pub(_) -> 1.
%% the coupling at the photon in the paper's G_F' rows
gfp() -> 137.0359895 / 132.544.

part("total", _) ->
    % energy, born, full, full', MSbar(s), MSbar(MW), hep-ph/0109062; born and corrected with alpha(0), corrected with G_F
    Pub = [{40, "2.646", -1.70, -1.76, 0.56, 0.73, "0.7", "2.454", "2.665", "2.617"}, {80, "7991.4", -7.62, -7.87, 2.48, 2.48, "2.42", "7410.2", "8183.2", "8029.5"}, {120, "8.906", 89.9, 92.9, -17.2, -12.9, "−12.9", "8.258", "7.796", "7.721"},
           {200, "1.388", 125.3, 129.6, -16.0, -3.2, "−3.3", "1.287", "1.345", "1.324"}, {500, "0.165", 155.9, 161.2, -17.9, 11.6, "12", "0.153", "0.183", "0.179"}, {1000, "0.0396", 166.9, 172.5, -23.2, 18.8, "19", "0.0368", "0.0467", "0.0455"},
           {2000, "0.00979", 173.0, 178.9, -31.5, 22.8, "23", "0.00908", "0.01195", "0.01162"}],
    U = 1 / 4 / math:pi() / 137.0359895, Ra = math:pow(1 / 137.0359895 / pq_dy_cc:coupling(#{}), 2), [D5, D66] = [U * pq_dy_cc:scheme_shift(#{light => M}) || M <- [0.00485, 0.066]],
    R = [begin
             #{born := B, delta := D, msbar := Ms} = C = pq_dy_cc:correction(#{rs => E}), T = lists:sum([maps:get(X, C) || X <- [virtual, soft, hard]]) - pq_dy_cc:scheme_shift(#{}), {P, T, D, Ms, U * (T + pq_dy_cc:collinear(msbar, #{rs => E, mu_f => E})), B}
         end || P <- Pub, E <- [element(1, P)]],
    K = gfp(), N = fun(X) when abs(X) >= 80 -> 1; (_) -> 2 end,
    sanc:table("Table 1: lowest order and correction with the quarks' masses", ["√s, GeV", "σ₀, pb", "paper", "δ, α(0), %", "paper", "δ, 1/132.544, %", "paper"],
        [[integer_to_list(element(1, P)), g(B), element(2, P), f(100 * D, N(100 * D)), f(element(3, P), N(100 * D)), f(100 * K * D, N(100 * D)), f(element(4, P), N(100 * D))] || {P, _, D, _, _, B} <- R]),
    sanc:table("Table 1: correction in the MS-bar scheme, 1/132.544", ["√s, GeV", "scale √s, %", "paper", "scale M_W, %", "paper", "hep-ph/0109062"],
        [[integer_to_list(element(1, P)), f(100 * K * S, 2), f(element(5, P), pub(element(5, P))), f(100 * K * Ms, 2), f(element(6, P), pub(element(6, P))), element(7, P)] || {P, _, _, Ms, S, _} <- R]),
    sanc:table("Table 2: cross sections in pb, MS-bar at M_W", ["√s, GeV", "σ₁, Fermi", "paper", "σ₀, α(0)", "paper", "σ₁, 66 MeV", "σ₁, 4.85 MeV", "paper"],
        [[integer_to_list(element(1, P)), g(B * (1 + Ms)), element(9, P), g(Ra * B), element(8, P), g(Ra * B * (1 + Ms + D66)), g(Ra * B * (1 + Ms + D5)), element(10, P)] || {P, _, _, Ms, _, B} <- R]),
    io:format("~n2 Δr = ~s % with 4.85 MeV for the light quarks in the vacuum polarisation, ~s % with 66 MeV. The Fermi constant gives α = 1/~s.~n", [f(100 * D5, 2), f(100 * D66, 2), f(1 / pq_dy_cc:coupling(#{}), 2)]);
part("resonance", _) ->
    #{g := G} = pq_dy_cc:input(#{}), U = 100 * gfp() / 4 / math:pi() / 137.0359895, X = math:pow(80 / 80.35, 2) - 1, W = pq_dy_cc:log_factor() * math:log(1 + G * G / X / X) / 2, #{msbar := Ms} = pq_dy_cc:correction(#{rs => 80}),
    sanc:table("At 80 GeV: the W's width in the logarithm, MS-bar at M_W, %", ["", "δ"],
        [["PQCF, log(s − M² + i M Γ)", f(100 * gfp() * Ms, 2)], ["PQCF, log(s − M²)", f(100 * gfp() * Ms - U * W, 2)], ["paper", "2.48"], ["hep-ph/0109062", "2.42"]]);
part("hard", K) ->
    M = 0.0001 * 80.35,
    sanc:table("Hard photons over the lowest order: closed formula and photon loop, α/4π", ["√s, GeV", "formula", "loop", "formula with Q_l = +1"],
        [[integer_to_list(E), f(H, 2), sanc:e(X, Er, 2), f(H + 2 * I, 2)]
         || E <- [40, 80, 120, 200, 1000], O <- [#{rs => E, mu => M, md => M, ml => M, points => round(400000 * K)}], H <- [pq_dy_cc:hard(O)], {{X, Er}, _, _} <- [pq_dy_cc:photons(O)], I <- [interference(O)]]);
part("bins", K) ->
    Pe = [0.0006, 0.0010, 0.0023, 0.0452, 0.0569, 0.0549, 0.0546, 0.0563, 0.0603, 0.0667, 0.0755, 0.0868, 0.1008, 0.1175, 0.1372, 0.1605, 0.1881, 0.2227, 0.2739, 0.0],
    Pc = [0.5867, 0.3538, 0.1857, 0.1111, 0.0740, 0.0541, 0.0427, 0.0360, 0.0321, 0.0298, 0.0287, 0.0284, 0.0286, 0.0292, 0.0299, 0.0302, 0.0294, 0.0263, 0.0187, 0.0059],
    % alpha(MZ) and |Vud| from the input of hep-ph/0109062; sigma = |Vud|^2 sigma_0 alpha / (4 pi) T
    Al = 1 / 128.887, U = 0.975 * 0.975 * pq_dy_cc:born(#{rs => 200}) * math:pow(Al / pq_dy_cc:coupling(#{}), 2) * Al / 4 / math:pi(),
    [{E1, C1}, {E2, C2}] = [begin
                                {_, Es, Cs} = pq_dy_cc:photons(#{rs => 200, mu => M, md => M, e_min => 0.5, top => 95, bins => 20, points => round(1000000 * K)}), {[U * X || {X, _} <- Es], [U * X || {X, _} <- Cs]}
                            end || M <- [0.00485, 0.066]],
    sanc:table("Table 0: hard photons at 200 GeV in 20 bins, pb", ["bin", "muon energy", "paper", "66 MeV", "cosine", "paper", "66 MeV"],
        [[integer_to_list(I) | [f(X, 4) || X <- Xs]] || {I, Xs} <- lists:zip(lists:seq(1, 20), transpose([E1, Pe, E2, C1, Pc, C2]))] ++ [["sum" | [f(lists:sum(X), 3) || X <- [E1, Pe, E2, C1, Pc, C2]]]]).

%% the part of the formula with Q_l to the first power
interference(O) ->
    #{s := S, g := G, cut := Cut} = pq_dy_cc:input(O), N = 20000, L = math:log(1 / Cut),
    F = fun(P) -> P * (S + P) / 3 * ((1 - S) * (1 - P) + G * G) / ((P - 1) * (P - 1) + G * G) * 2 / S / S end,
    % s - s' evenly in its logarithm
    -lists:sum([F(S - S * Cut * math:exp(L * (J + 0.5) / N)) * L / N || J <- lists:seq(0, N - 1)]).

transpose([[] | _]) -> [];
transpose(L) -> [[hd(X) || X <- L] | transpose([tl(X) || X <- L])].
