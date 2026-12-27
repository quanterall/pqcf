#!/usr/bin/env escript
%% e+ e- -> Z H beyond one loop, https://arxiv.org/abs/2105.11708: the leading logarithms of initial-state radiation to the fourth
%% order with pq_qed_ll, and the weak corrections in three schemes with pq_ee_weak_zh. No random numbers; seconds.
%%   rebar3 compile && escript comparison/sanc/zh.escript
main(_) ->
    ok = io:setopts([{encoding, unicode}]),
    [code:add_patha(D) || D <- filelib:wildcard("_build/default/lib/*/ebin")],
    {ok, M, B} = compile:file(filename:join(filename:dirname(escript:script_name()), "sanc"), [binary]), {module, M} = code:load_binary(M, "", B),
    Me = 0.51099907e-3, Mmu = 0.105658389, Al = 1 / 137.03599976,
    P = #{alpha => Al, mw => 80.4514958, mz => 91.1876, gz => 2.49977, mh => 125.0},
    Ls = [begin
              S = E * E, Sig = fun(X) -> 1000 * pq_ee_born:total(higgs_z, X, {0, 0}, #{parameters => P}) end, S0 = Sig(E),
              F = fun(Y) -> Sig(E * math:sqrt(max(Y, y0(E) * (1 + 1.0e-13)))) / S0 end,
              Mom = pq_qed_ll:moments(F, y0(E), #{order => 8}),
              C = fun(Scale) ->
                          Q = S * Scale * Scale, Lg = pq_qed_ll:log_factor(Al, Q / (Me * Me), 1), Le = pq_qed_ll:log_factor(Al, Q / (Me * Me), 0),
                          Lm = pq_qed_ll:log_factor(Al, Q / (Mmu * Mmu), 0), Sg = #{singlet => -1 / 9},
                          #{photons := G} = pq_qed_ll:corrections(Mom, #{photon => Lg}),
                          #{pairs := Ee} = pq_qed_ll:corrections(Mom, Sg#{pair => Le}), #{pairs := Mm} = pq_qed_ll:corrections(Mom, Sg#{pair => {Le * Lm, Le * Le * Lm}}),
                          {G, Ee, Mm, Lm * Lm * 2 / 3 * hd(maps:get(photons, Mom))}
                  end,
              {E, S0, C}
          end || E <- [240, 250]],
    Pub = #{240 => {"225.74(1)", ["0.500(1)", "-0.163(1)", "-0.097(1)", "0.078(1)", "0.008(1)", "0.005(1)", "-0.010(1)", "0.322(1)"], ["0.361(1)", "0.286(1)"]},
            250 => {"225.59(1)", ["-0.099(1)", "-0.119(1)", "-0.070(1)", "0.094(1)", "-0.004(1)", "-0.003(1)", "-0.007(1)", "-0.207(1)"], ["-0.228(1)", "-0.187(1)"]}},
    Eight = fun({[_, G2, G3, G4 | _], [E2, E3], [M2, M3], _}) -> L = [G2, E2, M2, G3, E3, M3, G4], [100 * X || X <- L ++ [lists:sum(L)]] end,
    sanc:table("Leading logarithms, per cent of the lowest order", ["√s, GeV", "", "γ, L²", "e⁺e⁻, L²", "μ⁺μ⁻, L²", "γ, L³", "e⁺e⁻, L³", "μ⁺μ⁻, L³", "γ, L⁴", "sum"],
               lists:append([[[sanc:f(E, 0), "published" | element(2, maps:get(E, Pub))], ["", "PQCF" | [sanc:f(X, 4) || X <- Eight(C(1))]]] || {E, _, C} <- Ls])),
    sanc:table("The sum for other scales of the logarithm", ["√s, GeV", "scale", "published", "PQCF"],
               [[sanc:f(E, 0), T, Q, sanc:f(lists:last(Eight(C(X))), 4)] || {E, _, C} <- Ls, {T, X, Q} <- lists:zip3(["2√s", "√s/2"], [2, 0.5], element(3, maps:get(E, Pub)))]),
    sanc:table("Photons only, cross section to the order N over that to all orders", ["√s, GeV", "", "N = 1", "N = 2", "N = 3", "N = 4"],
               lists:append([begin
                                 {G, _, _, _} = C(1), Sum = fun(N) -> 1 + lists:sum(lists:sublist(G, N)) end, All = Sum(8),
                                 [[sanc:f(E, 0), "published" | Q], ["", "PQCF" | [sanc:f(Sum(N) / All, 4) || N <- [1, 2, 3, 4]]]]
                             end || {{E, _, C}, Q} <- lists:zip(Ls, [["0.9934", "0.9993", "1.0002", "1.0001"], ["1.0001", "0.9990", "1.0000", "0.9999"]])])),
    sanc:table("Muon pairs in the second order, per cent", ["√s, GeV", "with L(e)·L(μ) and the singlet term, as published", "with L(μ)² and without it"],
               [begin {_, _, [M2, _], N} = C(1), [sanc:f(E, 0), sanc:f(100 * M2, 4), sanc:f(100 * N, 4)] end || {E, _, C} <- Ls]),
    Weak = P#{mu => 0.062, md => 0.083, ms => 0.215, mc => 1.5, mb => 4.7, mt => 173.8, me => Me, mmu => Mmu, mtau => 1.77705},
    sanc:table("Weak corrections in three schemes", ["√s, GeV", "scheme", "lowest order, fb", "PQCF", "weak, %", "PQCF", "sum, fb", "PQCF"],
               lists:append([[begin
                                  {A, Dw} = scheme(Sch, E, Weak), S1 = 1000 * pq_ee_born:total(higgs_z, E, {0, 0}, #{parameters => P#{alpha => A}}),
                                  [case Sch of alpha0 -> sanc:f(E, 0); _ -> "" end, Name, Q1, sanc:f(S1, 2), Q2, sanc:f(Dw, 3), Q3, sanc:f(S1 * (1 + Dw / 100), 2)]
                              end || {Sch, Name, Q1, Q2, Q3} <- L]
                             || {E, L} <- [{240, [{alpha0, "α(0)", "225.74(1)", "2.72(1)", "231.88(1)"}, {gmu, "Gμ", "240.43(1)", "-2.99(1)", "233.25(1)"}, {mz, "α(MZ)", "254.65(1)", "-8.97(1)", "231.80(1)"}]},
                                           {250, [{alpha0, "α(0)", "225.59(1)", "2.47(1)", "231.17(1)"}, {gmu, "Gμ", "240.27(1)", "-3.24(1)", "232.49(1)"}, {mz, "α(MZ)", "254.49(1)", "-9.22(1)", "231.01(1)"}]}]])).

y0(E) -> math:pow((91.1876 + 125.0) / E, 2).

%% the paper's loops have alpha(0) in every scheme; only the lowest order changes: G_mu takes out Delta r, alpha(MZ) = 1/129.02 the
%% running of the charge, once for each power of alpha
scheme(alpha0, E, P) -> {maps:get(alpha, P), pq_ee_weak:delta(higgs_z, E, {0, 0}, #{parameters => P})};
scheme(gmu, E, #{alpha := A0} = P) ->
    A = pq_ee_born:alpha_gmu(1.16637e-5, P),
    {A, A0 / A * pq_ee_weak:delta(higgs_z, E, {0, 0}, #{parameters => P, scheme => gmu, gmu => 1.16637e-5})};
scheme(mz, E, #{alpha := A0} = P) ->
    A = 1 / 129.02, {A, pq_ee_weak:delta(higgs_z, E, {0, 0}, #{parameters => P}) - 200 * (1 - A0 / A)}.
