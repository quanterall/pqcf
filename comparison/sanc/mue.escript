#!/usr/bin/env escript
%% Polarised mu- e- and mu+ e- scattering at 250 GeV, https://arxiv.org/abs/2112.09361: hard photons (Rust kernel), the lowest order in two
%% schemes, and the vacuum polarisation. About a minute with Rust.
%%   rebar3 compile && escript comparison/sanc/mue.escript [Millions of points]
main(Args) ->
    ok = io:setopts([{encoding, unicode}]),
    [code:add_patha(D) || D <- filelib:wildcard("_build/default/lib/*/ebin")],
    {ok, M, B} = compile:file(filename:join(filename:dirname(escript:script_name()), "sanc"), [binary]), {module, M} = code:load_binary(M, "", B),
    N = case Args of [K | _] -> sanc:num(K); _ -> 4 end, E = 250.0,
    P = #{alpha => 1 / 137.035999084, mz => 91.1876, mw => 80.379, gz => 2.4952, mh => 125.25, me => 0.51099895e-3, mmu => 0.1056583745},
    Pg = P#{alpha => pq_ee_born:alpha_gmu(1.1663787e-5, P)},
    % the paper has the muon first; for PQCF it is the second beam
    Pols = [{0, 0}, {-1, -1}, {-1, 1}, {1, -1}, {1, 1}], Row = fun(H, F) -> [F(H, {Pe, Pm}) || {Pm, Pe} <- Pols] end,
    [begin
         X = {exchange, Mu},
         H = pq_ee_hard:helicity_totals(X, E, #{omega => 1.0e-4 * E / 2, cos_max => 0.9, points => round(N * 1000000), copies => 8, parameters => P}),
         V = maps:map(fun(_, {Y, _}) -> Y end, H), D = maps:map(fun(_, {_, Y}) -> Y end, H),
         sanc:table([Name, ", hard photons, pb"], ["", "0, 0", "−1, −1", "−1, 1", "1, −1", "1, 1"],
                    [[T | L] || {T, L} <- Hard] ++ [["PQCF" | [sanc:e(sanc:pol(V, {A, C}), sanc:pol(D, {A, C}), 3) || {C, A} <- Pols]]]),
         [B0, Bg] = [pq_ee_born:helicity_totals(X, E, #{cos_max => 0.9, parameters => Q}) || Q <- [P, Pg]],
         Vp = vp(X, E, P),
         sanc:table([Name, ", lowest order and vacuum polarisation"], ["", "0, 0", "−1, −1", "−1, 1", "1, −1", "1, 1"],
                    [["α(0), pb" | Q1], ["PQCF" | Row(B0, fun(Y, Z) -> sanc:f(sanc:pol(Y, Z), 4) end)],
                     ["Gμ, pb" | Q2], ["PQCF" | Row(Bg, fun(Y, Z) -> sanc:f(sanc:pol(Y, Z), 4) end)],
                     ["vacuum polarisation, %" | Q3], ["PQCF" | [sanc:f(100 * sanc:pol(Vp, {A, C}) / sanc:pol(B0, {A, C}), 4) || {C, A} <- Pols]]])
     end || {Mu, Name, Hard, Q1, Q2, Q3} <- [
        {muon, "μ⁻e⁻", [{"SANC", ["102.42(1)", "157.64(1)", "56.53(1)", "56.52(1)", "139.05(1)"]}, {"WHIZARD", ["102.43(1)", "157.62(1)", "56.53(1)", "56.54(1)", "139.05(1)"]},
                         {"CalcHEP", ["102.43(1)", "157.63(1)", "56.53(1)", "56.52(1)", "139.06(2)"]}],
         ["75.231(1)", "115.076(1)", "42.157(1)", "42.157(1)", "101.538(1)"], ["80.855(1)", "123.679(1)", "45.309(1)", "45.309(1)", "109.128(1)"],
         ["10.849(1)", "9.602(1)", "13.305(1)", "13.305(1)", "10.220(1)"]},
        {antimuon, "μ⁺e⁻", [{"SANC", ["91.63(1)", "77.27(1)", "99.88(1)", "112.12(1)", "77.28(1)"]}, {"WHIZARD", ["91.63(1)", "77.28(1)", "99.90(1)", "112.12(1)", "77.28(1)"]},
                             {"CalcHEP", ["91.63(1)", "77.27(1)", "99.89(1)", "112.11(1)", "77.27(1)"]}],
         ["66.487(1)", "55.333(1)", "73.186(1)", "82.097(1)", "55.333(1)"], ["71.458(1)", "59.470(1)", "78.658(1)", "88.234(1)", "59.470(1)"],
         ["11.466(1)", "13.729(2)", "10.151(1)", "9.586(1)", "13.729(2)"]}]].

%% 2 Re of the photon's self-energy by fermion loops on the photon part of the amplitude, pb per helicity
vp({exchange, Mu}, E, #{alpha := Al, mz := Mz} = P) ->
    {L, R, _} = pq_ee_born:couplings(P), S = E * E, N = 2000, H = 1.8 / N,
    F = fun(G, Same) ->
                lists:sum([begin
                               C = -0.9 + (I + 0.5) * H, T = -S * (1 - C) / 2, U = -S * (1 + C) / 2, X = case Same of true -> S; false -> U end,
                               H * 2 * math:pi() * Al * Al / S * 3.8937937e8 * X * X * 2 * (1 / T + G / (T - Mz * Mz)) / T * pq_ew:delta_alpha(T, P#{mt => 172.76, mtau => 1.77686})
                           end || I <- lists:seq(0, N - 1)])
        end,
    case Mu of
        muon -> #{'--' => F(L * L, true), '-+' => F(L * R, false), '+-' => F(L * R, false), '++' => F(R * R, true)};
        antimuon -> #{'--' => F(L * R, true), '-+' => F(L * L, false), '+-' => F(R * R, false), '++' => F(L * R, true)}
    end.
