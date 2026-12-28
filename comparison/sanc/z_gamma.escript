#!/usr/bin/env escript
%% f antif -> Z gamma, Z -> mu- mu+ gamma and e gamma -> e Z with one-loop corrections, https://arxiv.org/abs/0710.3083. Needs the Rust library.
%%   rebar3 compile && escript comparison/sanc/z_gamma.escript [Part]
%% Part: born, hard, compton, electron, quarks, decay, or all (default).
main(Args) ->
    ok = io:setopts([{encoding, unicode}]),
    [code:add_patha(D) || D <- filelib:wildcard("_build/default/lib/*/ebin")],
    {ok, M, Bin} = compile:file(filename:join(filename:dirname(escript:script_name()), "sanc"), [binary]), {module, M} = code:load_binary(M, "", Bin),
    Part = case Args of [P | _] -> P; [] -> "all" end, [part(X) || X <- ["born", "hard", "compton", "electron", "quarks", "decay"], Part =:= "all" orelse Part =:= X].

f(X, D) -> [case X < 0 of true -> "−"; false -> "" end, lists:flatten(io_lib:format("~.*f", [D, abs(float(X))]))].
g(X, D) -> lists:flatten(io_lib:format("~.*g", [D, float(X)])).
i(X) -> integer_to_list(X).
%% value and error, %
v(X, E) -> lists:flatten(string:replace(sanc:e(100 * X, 100 * E, 2), "-", "−")).

%% the input of tables 1, 2, 6 and 7, found from the numbers: alpha = 1 / 127.9 and sin^2 = 0.23113
comphep() -> #{alpha => 1 / 127.9, mw => 91.1876 * math:sqrt(1 - 0.23113)}.
%% the comparison of three programs (Denner and Dittmaier): MZ, MW and the light masses are not in the paper
denner() -> #{alpha => 1 / 137.0359895, mw => 80.231815, mz => 91.175, mh => 100.0, mt => 140.0, mu => 0.041, md => 0.041, mc => 1.5, ms => 0.15, mb => 4.5, me => 0.51099906e-3,
              mmu => 0.105658387, mtau => 1.7841}.

born(annihilation, electron) -> [27.8548, 3.37334, 0.816485, 0.202534, 0.0323355];
born(annihilation, up) -> [4.7504, 0.57540, 0.13927, 0.034548, 0.005516];
born(annihilation, down) -> [1.5230, 0.18450, 0.044658, 0.011078, 0.0017686];
born(production, electron) -> [8.3381, 1.79168, 0.46840, 0.11842, 0.019007].
energies() -> [200, 500, 1000, 2000, 5000].

part("born") ->
    sanc:table("Lowest order with one-loop input, pb", ["process" | [[i(E), " GeV"] || E <- energies()]],
        lists:append([[[N | [g(pq_z_gamma:born(K, #{rs => E, fermion => F}), 6) || E <- energies()]], ["paper" | [g(V, 6) || V <- born(K, F)]]]
                      || {N, K, F} <- [{"e⁻ e⁺ → Z γ", annihilation, electron}, {"u anti-u → Z γ", annihilation, up}, {"d anti-d → Z γ", annihilation, down}, {"e⁻ γ → e⁻ Z", production, electron}]])),
    sanc:table("Lowest order without angular cuts, pb", ["process", "100 GeV", "200 GeV", "500 GeV", "1000 GeV", "2000 GeV"],
        lists:append([[[N | [g(F(float(E)), 5) || E <- [100, 200, 500, 1000, 2000]]], ["paper" | [g(V, 5) || V <- Vs]]]
                      || {N, F, Vs} <- [{"e⁻ e⁺ → Z γ", fun(E) -> uncut(annihilation, 0.51099892e-3, E) end, [2482.0, 86.230, 11.652, 2.9845, 0.77816]},
                                        {"μ⁻ μ⁺ → Z γ", fun(E) -> uncut(annihilation, 0.105658369, E) end, [1349.5, 49.086, 6.9785, 1.8469, 0.49555]},
                                        {"e⁻ γ → e⁻ Z", fun(E) -> uncut(production, 0.51099892e-3, E) end, [82.266, 23.716, 5.5747, 1.5343, 0.40648]}]]));
part("hard") ->
    An = fun(M, E) -> P = pq_z_gamma:input(comphep()), pq_ee_hard:total(gamma_z, E, {0, 0}, #{parameters => (maps:with([alpha, mw, mz, gz, mh], P))#{me => M}, omega => 1.0, points => 400000, copies => 16}) end,
    Pr = fun(E) -> pq_z_gamma:hard(production, (comphep())#{rs => E, omega => 1.0, degrees => 0, lepton => muon, points => 200000, copies => 32}) end,
    De = fun(W) -> pq_z_gamma:hard(decay, (comphep())#{omega => W, points => 100000, copies => 32}) end,
    Row = fun({N, F, X, Vs}) -> {A, D} = F(X), [N, i(X)] ++ [sanc:e(A, D, 2)] ++ Vs end,
    sanc:table("Hard photons above 1 GeV without angular cuts, pb", ["process", "energy, GeV", "PQCF", "SANC", "CompHEP"],
        [Row({N, F, E, [S, C]}) || {N, F, L} <- [{"μ⁻ μ⁺ → Z γ γ", fun(E) -> An(0.105658369, E) end, [{100, "173.82(3)", "173.82(3)"}, {200, "14.138(3)", "14.083(21)"}, {500, "2.7978(9)", "2.7627(21)"}, {1000, "0.9228(4)", "0.9045(11)"}, {2000, "0.3024(2)", "0.2936(4)"}]},
            {"e⁻ e⁺ → Z γ γ", fun(E) -> An(0.51099892e-3, E) end, [{100, "586.7(7)", "586.7(3)"}, {200, "43.26(8)", "42.48(5)"}, {500, "7.69(2)", "7.47(1)"}, {1000, "2.341(6)", "unstable"}, {2000, "0.717(2)", "unstable"}]},
            {"μ⁻ γ → μ⁻ Z γ", Pr, [{100, "4.012(1)", "4.014(0)"}, {200, "3.689(2)", "3.688(1)"}, {500, "1.368(1)", "1.364(1)"}, {1000, "0.4986(6)", "0.4973(6)"}, {2000, "0.1682(3)", "0.1678(3)"}]}], {E, S, C} <- L]),
    sanc:table("Z → μ⁻ μ⁺ γ γ, width in keV, both photons above the least energy", ["least energy, GeV", "PQCF", "SANC", "CompHEP"],
        [begin {A, D} = De(W), [f(W, 1), sanc:e(1.0e6 * A, 1.0e6 * D, 2), S, C] end
         || {W, S, C} <- [{0.1, "4393(2)", "4392(3)"}, {1.0, "1358(1)", "1359(1)"}, {2.0, "794.4(4)", "794.0(5)"}, {5.0, "294.1(2)", "294.6(2)"}]]);
part("compton") ->
    Paper = [{100, [-5.9556, -8.5562, -10.005], [-9.0389, -10.273]}, {500, [-30.079, -26.744, -23.054], [-25.690, -22.313]}, {2000, [-41.575, -41.981, -33.994], [-39.529, -30.845]}],
    sanc:table("e⁻ γ → e⁻ Z with soft photons up to 0.025 of the energy, correction in %", ["energy, GeV", "angle of the electron", "PQCF", "paper", "difference"],
        lists:append([[begin {W, Q} = pq_z_gamma:angle(math:cos(A * math:pi() / 180), (denner())#{rs => E, omega => 0.025 * E}), D = 100 * (W + Q), [i(E), [i(A), "°"], f(D, 3), f(V, 3), f(D - V, 3)] end || {A, V} <- lists:zip([20, 90, 160], Vs)]
                      ++ [begin D = 100 * soft(E, A), [i(E), [i(A), "° to ", i(180 - A), "°"], f(D, 3), f(V, 3), f(D - V, 3)] end || {A, V} <- lists:zip([20, 1], Ws)] || {E, Vs, Ws} <- Paper])),
    complete("e⁻ γ → e⁻ Z, complete correction, %", production, #{points => 300000, copies => 32}, electron, [{5.54, "5.54(1)"}, {9.35, "9.35(1)"}, {11.29, "11.29(1)"}, {11.23, "11.23(1)"}, {7.16, "7.16(1)"}]);
part("electron") ->
    complete("e⁻ e⁺ → Z γ, complete correction, %", annihilation, #{points => 400000}, electron, [{55.7, "55.7(2)"}, {54.6, "54.6(3)"}, {51.9, "51.9(4)"}, {47.4, "47.4(6)"}, {34.9, "34.9(8)"}]);
part("quarks") ->
    complete("u anti-u → Z γ, complete correction, %", annihilation, #{points => 400000}, up, [{12.41, "12.41(2)"}, {12.48, "12.48(3)"}, {10.34, "10.34(4)"}, {5.54, "5.54(6)"}, {-5.67, "−5.67(11)"}]),
    complete("d anti-d → Z γ, complete correction, %", annihilation, #{points => 400000}, down, [{5.274, "5.274(4)"}, {2.549, "2.549(6)"}, {-1.869, "−1.869(10)"}, {-9.807, "−9.807(14)"}, {-27.486, "−27.486(23)"}]);
part("decay") ->
    O = #{omega => 1.0e-4, points => 50000, copies => 16},
    sanc:table("Z → μ⁻ μ⁺ γ at the mass of the pair, dΓ/ds in 10⁻⁸ GeV⁻¹, corrections in %", ["mass, GeV", "lowest order", "paper", "weak", "virtual and soft", "hard", "sum", "paper"],
        [begin
             #{born := B, weak := W, virtual_soft := V} = pq_z_gamma:decay_mass(X, O), {H0, E} = pq_z_gamma:hard({decay, X}, O), H = H0 / B,
             [i(X), g(1.0e8 * B / 2 / X, 4), g(Bp, 4), f(100 * W, 2), f(100 * V, 2), v(H, E / B), f(100 * (W + V + H), 1), f(100 * D, 1)]
         end || {X, Bp, D} <- [{1, 7.918, 92.992}, {10, 18.57, 0.0140}, {20, 22.63, -0.0300}, {50, 39.98, -0.1014}, {70, 89.11, -0.1458}]]).

%% for the annihilation also paper - PQCF over Q^2 ln(E^2 / m^2) with E = rs / 2 * 1 degree, the logarithm of a photon in the cone of 1 degree around the beam
complete(Title, Kind, O, F, Vs) ->
    #{charge := Q, me := Me, mu := Mu, md := Md} = pq_z_gamma:input(#{fermion => F}), M = case F of electron -> Me; up -> Mu; down -> Md end, Cone = Kind =:= annihilation,
    Rs = [{E, pq_z_gamma:correction(Kind, O#{rs => E, fermion => F}), V} || {E, V} <- lists:zip(energies(), Vs)],
    sanc:table(Title, ["energy, GeV", "weak", "photons", "sum", "paper", "difference"] ++ ["over the logarithm" || Cone],
        [begin
             D = maps:get(delta, R), W = maps:get(weak, R), Er = maps:get(error, R), X = 100 * D - V,
             [i(E), f(100 * W, 2), f(100 * (D - W), 2), v(D, Er), T, f(X, 2)] ++ [f(-X / Q / Q / 2 / math:log(E / 2 * math:pi() / 180 / M), 2) || Cone]
         end || {E, R, {V, T}} <- Rs]).

%% virtual and soft photons and the weak part between A and 180 - A degrees
soft(E, A) ->
    C = math:cos(A * math:pi() / 180), Y = math:atanh(C), O = (denner())#{rs => E, omega => 0.025 * E}, Z = 91.175 * 91.175, S = E * E,
    {N, D} = lists:foldl(fun({X, W}, {N, D}) ->
                                 Th = math:tanh(Y * X), {T, U} = {-(S - Z) / 2 * (1 - Th), -(S - Z) / 2 * (1 + Th)}, B = -W * (1 - Th * Th) * (S * S + U * U + 2 * T * Z) / U, {A1, A2} = pq_z_gamma:angle(Th, O),
                                 {N + B * (A1 + A2), D + B}
                         end, {0, 0}, pq_top_gluon:legendre(12)), N / D.

%% the lowest order with the fermion's mass in the logarithm
uncut(Kind, M, E) ->
    #{alpha := Al, g := {L, R}, mz := Mz} = pq_z_gamma:input(comphep()), S = E * E, Z = Mz * Mz, D = S - Z, X = Z / S,
    J = case Kind of annihilation -> 2 * S * ((1 + X * X) * math:log(S / M / M) - 2 * X) / (1 - X) - 2 * D; production -> ((D * D + Z * Z) * math:log(D * D / M / M / S) + D * D / 2 + 4 * Z * D) / S end,
    3.8937937e8 * math:pi() * Al * Al * (L * L + R * R) / S / S * J.
