#!/usr/bin/env escript
%% e+ e- -> mu+ mu- and tau+ tau- at 5 and 7 GeV, https://arxiv.org/abs/2206.09469: lowest order with polarised electrons, vacuum
%% polarisation, and the leading logarithms of initial-state radiation of the second and third order, with cuts on both muons' angles
%% in the laboratory, |cos| < 0.9, and on their mass, 1 GeV. No random numbers; seconds.
%%   rebar3 compile && escript comparison/sanc/tau_factory.escript
main(_) ->
    ok = io:setopts([{encoding, unicode}]),
    [code:add_patha(D) || D <- filelib:wildcard("_build/default/lib/*/ebin")],
    {ok, M, B} = compile:file(filename:join(filename:dirname(escript:script_name()), "sanc"), [binary]), {module, M} = code:load_binary(M, "", B),
    P = #{alpha => 1 / 137.035999084, mz => 91.1876, mw => 80.379, gz => 2.4952, mh => 125.25, me => 0.51099895e-3, mmu => 0.1056583745, mtau => 1.77686, mt => 172.76},
    Born = fun(L, E, Pol, Q) -> pq_ee_born:total({pair, L}, E, Pol, #{cos_max => 0.9, parameters => Q}) end,
    sanc:table("Lowest order with polarised electrons, pb", ["process", "√s, GeV", "P(e⁻) = 0", "PQCF", "0.8", "PQCF", "−0.8", "PQCF"],
               [[T, sanc:f(E, 0) | lists:append([[Q, sanc:f(Born(L, E, {Pe, 0}, P), 2)] || {Q, Pe} <- lists:zip(Qs, [0, 0.8, -0.8])])]
                || {T, L, E, Qs} <- [{"μ⁺μ⁻", muon, 5, ["2978.6(1)", "2979.1(1)", "2978.0(1)"]}, {"μ⁺μ⁻", muon, 7, ["1519.6(1)", "1520.1(1)", "1519.0(1)"]}] ++ taus()]),
    % a Z boson of 100 TeV with the same mixing angle is no Z boson
    Ph = P#{mz => 1.0e5, mw => 1.0e5 * 80.379 / 91.1876},
    sanc:table("Lowest order and vacuum polarisation for muons", ["√s, GeV", "", "Z and photon, pb", "photon only, nb", "vacuum polarisation, %"],
               lists:append([[[sanc:f(E, 0), "published" | Q], ["", "PQCF", sanc:f(Born(muon, E, {0, 0}, P), 3), sanc:f(Born(muon, E, {0, 0}, Ph) / 1000, 5), sanc:f(200 * pq_ew:delta_alpha(E * E, P), 4)]]
                             || {E, Q} <- [{5, ["2978.58(1)", "2.9786(1)", "5.467(1)"]}, {7, ["1519.55(1)", "1.5196(1)", "6.272(1)"]}]])),
    R = [{E, Q, orders(float(E), P)} || {E, Q} <- [{5, ["0.315(1)", "0.238(1)", "0.100(1)", "-0.008(1)", "0.016(1)", "0.007(1)", "0.668(1)"]},
                                                  {7, ["0.436(1)", "0.258(1)", "0.114(1)", "-0.004(1)", "0.033(1)", "0.015(1)", "0.850(1)"]}]],
    sanc:table("Leading logarithms of initial-state radiation, per cent", ["√s, GeV", "", "γ, L²", "e⁺e⁻, L²", "μ⁺μ⁻, L²", "γ, L³", "e⁺e⁻, L³", "μ⁺μ⁻, L³", "sum"],
               lists:append([[[sanc:f(E, 0), "published" | Q], ["", "PQCF" | [sanc:f(X, 4) || X <- L ++ [lists:sum(L)]]]] || {E, Q, F} <- R, L <- [F(-1 / 9)]])),
    sanc:table("The third order by electron pairs for two values of the coefficient c, per cent", ["√s, GeV", "published", "c = −1/9", "c = 2/9"],
               [[sanc:f(E, 0), lists:nth(5, Q), sanc:f(lists:nth(5, F(-1 / 9)), 4), sanc:f(lists:nth(5, F(2 / 9)), 4)] || {E, Q, F} <- R]).

taus() -> [{"τ⁺τ⁻", tau, 5, ["2703.3(1)", "2703.8(1)", "2702.8(1)"]}, {"τ⁺τ⁻", tau, 7, ["1503.0(1)", "1503.6(1)", "1502.4(1)"]}].

%% the orders in per cent as a function of c. The structure functions of the two beams act separately, D = exp(l P) for photons,
%% since the cuts depend on the boost of the pair as well as on its energy
orders(E, #{alpha := Al, me := Me, mmu := Mm} = P) ->
    S = E * E, Y0 = 1 / S, B = cross(S, 1.0, 1.0, P), N = 48, O = #{nodes => N, gauss => N}, H = #{nodes => N div 2, gauss => N div 2, order => 2},
    #{photons := [P1, P2, P3], r := R, pr := Pr} = pq_qed_ll:moments(fun(Y) -> cross(S, Y, 1.0, P) / B end, Y0, O#{order => 3}),
    % P, P^2 and R of the first beam as functions of the second beam's fraction
    Hs = fun(Y2) when Y0 / Y2 >= 0.999 -> {0.0, 0.0, 0.0};
            (Y2) -> #{photons := [A1, A2], r := A3} = pq_qed_ll:moments(fun(Y) -> cross(S, Y, Y2, P) / B end, Y0 / Y2, H), {A1, A2, A3} end,
    [PP, PPP, RP] = [begin #{photons := [X]} = pq_qed_ll:moments(fun(Y) -> element(I, Hs(Y)) end, Y0, O#{order => 1}), X end || I <- [1, 2, 3]],
    Lg = pq_qed_ll:log_factor(Al, S / (Me * Me), 1), Lp = pq_qed_ll:log_factor(Al, S / (Me * Me), 0), Rm = pq_qed_ll:log_factor(Al, S / (Mm * Mm), 0) / Lp,
    fun(C) ->
            E2 = Lp * Lp * (2 / 3 * P1 + R), E3 = Lp * Lp * Lp * (2 * (P2 / 3 + 4 / 27 * P1 + Pr / 3 + C * R) + 2 / 3 * PP + RP),
            [100 * X || X <- [Lg * Lg * (P2 + PP), E2, E2 * Rm, Lg * Lg * Lg * (P3 / 3 + PPP), E3, E3 * Rm]]
    end.

%% pb for beams with the fractions X1, X2 of their energy, with the cuts
cross(S, X1, X2, _) when X1 * X2 * S < 1 - 1.0e-9 -> 0.0;
cross(S, X1, X2, #{mmu := M} = P) ->
    Sh = X1 * X2 * S, V = (X1 - X2) / (X1 + X2), Bm = math:sqrt(1 - 4 * M * M / Sh),
    % cos in the laboratory grows with C, that in the pair's frame, as long as the boost V is below the muon's velocity; the mass cut ensures it
    Lab = fun(C) -> A = Bm * C + V, A / math:sqrt(A * A + (1 - V * V) * Bm * Bm * (1 - C * C)) end,
    Lo = root(Lab, -0.9, -1.0, 1.0, 50), Hi = root(Lab, 0.9, -1.0, 1.0, 50), A0 = max(Lo, -Hi), B0 = min(Hi, -Lo),
    D = fun(C) -> pq_ee_born:polarised(pq_ee_born:distribution({pair, muon}, Sh, C, P), {0, 0}) end,
    if B0 =< A0 -> 0.0; true -> (B0 - A0) / 6 * (D(A0) + 4 * D((A0 + B0) / 2) + D(B0)) end.

root(_, _, A, B, 0) -> (A + B) / 2;
root(F, T, A, B, N) -> M = (A + B) / 2, case F(M) < T of true -> root(F, T, M, B, N - 1); false -> root(F, T, A, M, N - 1) end.
