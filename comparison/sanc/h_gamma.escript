#!/usr/bin/env escript
%% e+ e- -> gamma H, H -> mu- mu+ gamma and e gamma -> e H at one loop, https://arxiv.org/abs/hep-ph/0702115.
%%   rebar3 compile && escript comparison/sanc/h_gamma.escript [Part]
%% Part: amplitude, annihilation, born, decay, resonance, production, or all (default).
main(Args) ->
    ok = io:setopts([{encoding, unicode}]),
    [code:add_patha(D) || D <- filelib:wildcard("_build/default/lib/*/ebin")],
    {ok, M, Bin} = compile:file(filename:join(filename:dirname(escript:script_name()), "sanc"), [binary]), {module, M} = code:load_binary(M, "", Bin),
    Part = case Args of [P | _] -> P; [] -> "all" end, [part(X) || X <- ["amplitude", "annihilation", "born", "decay", "resonance", "production"], Part =:= "all" orelse Part =:= X].

f(X, D) -> [case X < 0 of true -> "−"; false -> "" end, lists:flatten(io_lib:format("~.*f", [D, abs(float(X))]))].
g(X, D) -> lists:flatten(string:replace(io_lib:format("~.*g", [D, float(X)]), "-", "−", all)).
i(X) -> integer_to_list(X).
c({A, B}) -> [g(A, 7), case B < 0 of true -> " − "; false -> " + " end, g(abs(B), 7), " i"].
%% deviation in %
d(A, B) -> f(100 * (A / B - 1), 2).

mass_mu() -> 0.105658369.

part("amplitude") ->
    sanc:table("The amplitude at MH = 120 GeV from the diagrams and from the form factors printed in the paper", ["region", "helicity", "structure", "diagrams", "printed form factors"],
        lists:append([begin
                          {{A1, A2}, {A3, A4}} = pq_h_gamma:amplitude(S, T, #{mh => 120.0}), {{B1, B2}, {B3, B4}} = pq_h_gamma:printed(S, T, #{mh => 120.0}),
                          [[N, He, K, c(X), c(Y)] || {He, K, X, Y} <- [{"left", "b1", A1, B1}, {"left", "b2", A2, B2}, {"right", "b1", A3, B3}, {"right", "b2", A4, B4}]]
                      end || {N, S, T} <- [{"annihilation", 250000.0, -60000.0}, {"production", -60000.0, 250000.0}, {"decay", 4000.0, 6000.0}]])),
    sanc:table("Largest pole and largest violation of transversality, relative to the amplitude", ["region", "pole", "violation"],
        [[N, g(A, 2), g(B, 2)] || {N, S, T} <- [{"annihilation", 250000.0, -60000.0}, {"production", -60000.0, 250000.0}, {"decay", 4000.0, 6000.0}], {A, B} <- [pq_h_gamma:check(S, T, #{mh => 120.0})]]);
part("annihilation") ->
    sanc:table("e⁻ e⁺ → γ H, fb; the paper's values are read from the curves of its figure", ["MH, GeV", "500 GeV, PQCF", "figure", "difference, %", "1500 GeV, PQCF", "figure", "difference, %"],
        [[i(H), g(A, 4), g(V, 4), d(A, V), g(B, 4), g(W, 4), d(B, W)]
         || {H, V, W} <- [{110, 0.03572, 0.008936}, {120, 0.03691, 0.009376}, {140, 0.04117, 0.01073}, {160, 0.05815, 0.01493}, {180, 0.05702, 0.01629}, {200, 0.04853, 0.01593}, {250, 0.02655, 0.0133}, {300, 0.01321, 0.01107},
                          {350, 0.00592, 0.009339}, {400, 0.00201, 0.008043}], [A, B] <- [[pq_h_gamma:annihilation(#{rs => E, mh => float(H)}) || E <- [500, 1500]]]]),
    %% two of the four couplings at the scale of the W boson, 1/128
    Two = #{alpha => math:sqrt(1 / 137.03599911 / 128), mt => 175.0},
    sanc:table("Three calculations of e⁻ e⁺ → γ H, fb: PQCF with α(0)² / 128², Djouadi et al. (hep-ph/9609420, read from the curves of their figure 2) and SANC's figure",
        ["MH, GeV", "500 GeV, PQCF", "Djouadi et al.", "ratio", "SANC / PQCF", "1500 GeV, PQCF", "Djouadi et al.", "ratio", "SANC / PQCF"],
        [[i(H)] ++ lists:append([[g(A, 4), g(Dj, 4), f(Dj / A, 3), f(Sa / A, 3)] || {E, {Dj, Sa}} <- [{500, X}, {1500, Y}], A <- [pq_h_gamma:annihilation(Two#{rs => E, mh => float(H)})]])
         || {H, X, Y} <- [{110, {0.04449, 0.03572}, {0.009613, 0.008936}}, {120, {0.04582, 0.03691}, {0.01005, 0.009376}}, {140, {0.05059, 0.04117}, {0.0114, 0.01073}}, {160, {0.06968, 0.05815}, {0.01558, 0.01493}}, {180, {0.07045, 0.05702}, {0.01726, 0.01629}}, {200, {0.05988, 0.04853}, {0.01674, 0.01593}}, {250, {0.03468, 0.02655}, {0.01428, 0.0133}}, {300, {0.01857, 0.01321}, {0.01202, 0.01107}}, {350, {0.009188, 0.00592}, {0.01027, 0.009339}}, {400, {0.003188, 0.00201}, {0.008906, 0.008043}}]]),
    sanc:table("The same at 500 GeV, MH = 300 GeV, for two masses of the top quark, fb", ["mt, GeV", "PQCF", "paper", "difference, %"],
        [[f(Mt, 1), g(A, 4), g(V, 3), d(A, V)] || {Mt, V} <- [{174.2, 0.0132}, {140.0, 0.0189}], A <- [pq_h_gamma:annihilation(#{rs => 500, mh => 300.0, mt => Mt})]]);
part("born") ->
    %% the input was found from the numbers: that of CompHEP
    In = #{alpha => 1 / 127.9, mw => 91.1876 * math:sqrt(1 - 0.23113)},
    sanc:table("H → μ⁻ μ⁺ γ, lowest order, MH = 150 GeV, width in GeV", ["least energy of the photon, GeV", "PQCF", "SANC", "GRACE", "CompHEP"],
        [[g(E, 2), g(maps:get(born, pq_h_gamma:decay(In#{to => math:sqrt(22500 - 300 * E), nodes => 2})), 5), S, G, C]
         || {E, S, G, C} <- [{70.0, "2.0491e−9", "2.0490(1)e−9", "2.0489(1)e−9"}, {50.0, "1.4188e−8", "1.4187(1)e−8", "1.4189(1)e−8"}, {10.0, "1.0030e−7", "1.0029(1)e−7", "1.0030(1)e−7"},
                             {1.0, "2.6264e−7", "2.6265(2)e−7", "2.6266(1)e−7"}, {0.1, "4.3326e−7", "4.3329(2)e−7", "4.3325(1)e−7"}, {0.01, "6.0474e−7", "unstable", "unstable"}]]);
part("decay") ->
    Gm = pq_h_gamma:scheme(#{}), Mi = 2 * mass_mu(),
    R = [{N, pq_h_gamma:decay(#{from => A, to => B}), V} || {N, A, B, V} <- [{"2 mμ to 148.997", Mi, 148.997, {23.499, 1.7536, 24.325, 1.8152}}, {"2 mμ to 139.642", Mi, 139.642, {8.9737, 1.6239, 9.2891, 1.6810}},
                                                                 {"MZ ± 40", 51.1876, 131.1876, {5.5040, 1.2443, 5.6975, 1.2880}}, {"MZ ± 20", 71.1876, 111.1876, {2.0188, 1.1822, 2.0898, 1.2238}}]],
    io:format("\nG_mu scheme over alpha(0): ~.5f~n~n", [Gm]),
    sanc:table("H → μ⁻ μ⁺ γ, lowest order between two masses of the pair (GeV), 1e−8 GeV", ["masses", "α(0), PQCF", "paper", "Gμ, PQCF", "paper"],
        [[N, f(1.0e8 * B, 4), f(V1, 4), f(1.0e8 * Gm * B, 4), f(V3, 4)] || {N, #{born := B}, {V1, _, V3, _}} <- R]),
    sanc:table("The same with the loops, 1e−6 GeV", ["masses", "loops", "interference", "sum, PQCF", "paper", "difference, %", "Gμ, PQCF", "paper"],
        [[N, f(1.0e6 * L, 4), f(1.0e6 * I, 5), f(1.0e6 * X, 4), f(V2, 4), d(1.0e6 * X, V2), f(1.0e6 * Gm * X, 4), f(V4, 4)] || {N, #{born := B, loops := L, interference := I}, {_, V2, _, V4}} <- R, X <- [B + I + L]]),
    sanc:table("Loops alone above a mass of the pair, 1e−6 GeV", ["least mass, GeV", "α(0), PQCF", "paper", "difference, %", "Gμ, PQCF", "paper"],
        [[N, f(L, 5), f(V, 5), d(L, V), f(Gm * L, 5), f(W, 5)] || {N, A, V, W} <- cuts(complete), L <- [1.0e6 * maps:get(loops, pq_h_gamma:decay(#{from => A}))]]);
part("resonance") ->
    Gm = pq_h_gamma:scheme(#{}), io:format("~nH -> gamma Z: ~ts GeV~n~n", [g(pq_h_gamma:z_gamma_width(#{}), 5)]),
    sanc:table("H → γ Z followed by Z → μ⁻ μ⁺, 1e−6 GeV", ["least mass, GeV", "α(0), PQCF", "paper", "difference, %", "Gμ, PQCF", "paper"],
        [[N, f(L, 5), f(V, 5), d(L, V), f(Gm * L, 5), f(W, 4)] || {N, A, V, W} <- cuts(resonance), L <- [1.0e6 * pq_h_gamma:resonance(#{from => A})]]);
part("production") ->
    %% Gabrielli, Ilyin, Mele: sin^2 = 0.2247 with MZ = 91.187, heavy quarks alone, alpha = 1/137 at three vertices and 1/128 at one
    In = #{mz => 91.187, mw => 91.187 * math:sqrt(1 - 0.2247), mt => 175.0, mb => 4.3, mc => 0.01, mtau => 0.01, alpha => math:pow(1 / 137, 0.75) * math:pow(1 / 128, 0.25)},
    T = [{80, {8.40, 8.38}, {9.31, 9.29}, {9.76, 9.74}}, {100, {8.85, 8.85}, {9.95, 9.94}, {10.48, 10.5}}, {120, {9.77, 9.80}, {11.16, 11.2}, {11.80, 11.8}}, {140, {11.76, 11.8}, {13.68, 13.7}, {14.52, 14.6}},
         {160, {20.91, 21.1}, {24.82, 25.0}, {26.48, 26.6}}, {180, {20.67, 20.9}, {25.04, 25.3}, {26.81, 27.0}}, {200, {16.99, 17.2}, {21.05, 21.2}, {22.64, 22.8}}, {300, {5.90, 5.97}, {8.44, 8.53}, {9.33, 9.43}},
         {400, {1.64, 1.64}, {2.74, 2.78}, {3.15, 3.18}}],
    [sanc:table(["e⁻ γ → e⁻ H at ", i(E), " GeV, fb"], ["MH, GeV", "PQCF", "without helicity change", "SANC", "Gabrielli et al.", "without, to SANC, %", "without, to Gabrielli et al., %"],
        [begin {S, G} = element(J, Row), [A, B] = [pq_h_gamma:production(In#{rs => E, mh => float(element(1, Row)), flip => Fl}) || Fl <- [true, false]],
             [i(element(1, Row)), g(A, 4), g(B, 4), g(S, 4), g(G, 3), d(B, S), d(B, G)] end || Row <- T]) || {J, E} <- [{2, 500}, {3, 1000}, {4, 1500}]].

cuts(complete) -> [{"2 mμ", 0.0, 1.54394, 1.59822}, {"1", 1.0, 1.45652, 1.50773}, {"10", 10.0, 1.29776, 1.34339}, {"30", 30.0, 1.22548, 1.26857}, {"50", 50.0, 1.19604, 1.23809}, {"70", 70.0, 1.17259, 1.21381}];
cuts(resonance) -> [{"2 mμ", 0.0, 1.17006, 1.2112}, {"1", 1.0, 1.17006, 1.2112}, {"10", 10.0, 1.17006, 1.2112}, {"30", 30.0, 1.16981, 1.2109}, {"50", 50.0, 1.16771, 1.2088}, {"70", 70.0, 1.15659, 1.1973}].
