#!/usr/bin/env escript
%% e+ e- -> e+ e- and e+ e- -> Z H for fully polarised beams, https://arxiv.org/abs/2001.10755, tables 1 to 6: lowest order, hard photons
%% (Rust kernel), and for Z H the soft and virtual part and the complete one-loop cross section. About a minute.
%% omega is the least photon energy in units of the beam energy.
%%   rebar3 compile && escript comparison/sanc/renesance.escript [zh | bhabha] [Millions of points] [Energy]
main(Args) ->
    ok = io:setopts([{encoding, unicode}]),
    [code:add_patha(D) || D <- filelib:wildcard("_build/default/lib/*/ebin")],
    {ok, M, B} = compile:file(filename:join(filename:dirname(escript:script_name()), "sanc"), [binary]), {module, M} = code:load_binary(M, "", B),
    What = case Args of [] -> [zh, bhabha]; [W | _] -> [list_to_atom(W)] end, N = case Args of [_, K | _] -> sanc:num(K); _ -> 1 end,
    put(energies, case Args of [_, _ | Es] when Es =/= [] -> [list_to_integer(X) || X <- Es]; _ -> [250, 500, 1000] end),
    P = maps:merge(pq_ee_hard:parameters(), #{alpha => 1 / 137.03599976, mw => 80.4515, mz => 91.1867, gz => 2.49977, mh => 125.0, me => 0.51099907e-3}),
    [run(X, P, round(N * 1000000)) || X <- What].

hard(Proc, E, W, P, N, C) -> pq_ee_hard:helicity_totals(Proc, E, #{omega => W * E / 2, points => N, copies => 8, cos_max => C, parameters => P}).

run(zh, P, N) ->
    Weak = P#{mu => 0.062, md => 0.083, ms => 0.215, mc => 1.5, mb => 4.7, mt => 173.8, mmu => 0.105658389, mtau => 1.77705},
    [begin
         Born = pq_ee_born:helicity_totals(higgs_z, E, #{parameters => P}), Dw = pq_ee_weak_zh:helicity_deltas(E, #{parameters => Weak}),
         H0 = hard(higgs_z, E, 1.0e-6, P, N, 1.0),
         Parts = [begin
                      #{soft_virtual := V} = pq_ee_qed:soft_virtual(higgs_z, E, #{omega => W * E / 2, parameters => P}),
                      {W, hard(higgs_z, E, W, P, N, 1.0), V}
                  end || W <- [1.0e-5, 1.0e-4]],
         % the paper lists the positron first; PQCF's helicities are electron, positron
         Rows = [begin
                     {Hd, Dh} = maps:get(K, H0), [T, "0", "0", Q, sanc:e(1000 * Hd, 1000 * Dh, 4), "", "", Q, sanc:e(1000 * Hd, 1000 * Dh, 4)]
                 end || {T, K, Q} <- [{"-1, -1", '--', element(1, Eq)}, {"1, 1", '++', element(2, Eq)}]] ++
                [begin
                     Bk = 1000 * maps:get(K, Born), {Hd, Dh} = maps:get(K, H), Bvs = Bk * (1 + maps:get(K, Dw) / 100) + 1000 * maps:get(K, V),
                     [T, sanc:f(math:log10(W), 0), [Qb, " / ", sanc:f(Bk, 3)], Qh, sanc:e(1000 * Hd, 1000 * Dh, 3), Qv, sanc:f(Bvs, 3), Q1,
                      sanc:e(Bvs + 1000 * Hd, 1000 * Dh, 3)]
                 end || {T, K, Qb, Qs} <- Un, {{W, H, V}, {Qh, Qv, Q1}} <- lists:zip(Parts, Qs)],
         sanc:table(io_lib:format("ZH at ~b GeV, fb", [E]),
                    ["P(e⁺), P(e⁻)", "log ω", "lowest order", "hard", "PQCF", "B+v+s", "PQCF", "one loop", "PQCF"], Rows)
     end || {E, Eq, Un} <- lists:filter(fun wanted/1, [
        {250, {"0.0260(1)", "0.0260(1)"},
         [{"-1, 1", '+-', "350.00(1)", [{"400.85(1)", "-28.82(1)", "372.03(1)"}, {"306.51(1)", "65.53(1)", "372.04(1)"}]},
          {"1, -1", '-+', "552.45(1)", [{"632.74(1)", "-177.74(1)", "455.00(1)"}, {"483.80(1)", "-28.81(1)", "454.99(1)"}]}]},
        {500, {"0.2199(1)", "0.2200(1)"},
         [{"-1, 1", '+-', "83.373(1)", [{"121.97(1)", "-12.05(1)", "109.92(1)"}, {"98.26(1)", "11.66(1)", "109.92(1)"}]},
          {"1, -1", '-+', "131.60(1)", [{"192.53(1)", "-53.16(1)", "139.37(1)"}, {"155.10(1)", "-15.73(1)", "139.37(1)"}]}]},
        {1000, {"0.1327(1)", "0.1327(1)"},
         [{"-1, 1", '+-', "18.702(1)", [{"30.874(1)", "-4.979(1)", "25.895(1)"}, {"25.280(1)", "0.617(1)", "25.897(1)"}]},
          {"1, -1", '-+', "29.521(1)", [{"48.734(2)", "-16.644(1)", "32.090(2)"}, {"39.904(1)", "-7.810(1)", "32.094(1)"}]}]}])];

run(bhabha, P, N) ->
    [begin
         Born = pq_ee_born:helicity_totals(bhabha, E, #{parameters => P, cos_max => 0.9}), Hs = [hard(bhabha, E, W, P, N, 0.9) || W <- [1.0e-6, 1.0e-5]],
         sanc:table(io_lib:format("Bhabha scattering at ~b GeV, pb", [E]),
                    ["P(e⁺), P(e⁻)", "lowest order", "PQCF", "hard, log ω = -6", "PQCF", "hard, log ω = -5", "PQCF"],
                    [begin [{H1, D1}, {H2, D2}] = [maps:get(K, H) || H <- Hs], [T, Q0, sanc:f(maps:get(K, Born), 4), Q1, sanc:e(H1, D1, 3), Q2, sanc:e(H2, D2, 3)] end
                     || {T, K, Q0, Q1, Q2} <- Rows])
     end || {E, Rows} <- lists:filter(fun wanted/1, [
        {250, [{"-1, -1", '--', "55.263(1)", "154.99(1)", "127.65(1)"}, {"-1, 1", '+-', "55.346(1)", "152.23(1)", "125.11(1)"},
               {"1, -1", '-+', "60.834(1)", "167.56(1)", "137.71(1)"}, {"1, 1", '++', "55.253(1)", "154.99(1)", "127.66(1)"}]},
        {500, [{"-1, -1", '--', "10.554(1)", "31.406(1)", "25.866(1)"}, {"-1, 1", '+-', "16.574(1)", "48.166(3)", "39.547(2)"},
               {"1, -1", '-+', "19.832(1)", "57.618(3)", "47.300(3)"}, {"1, 1", '++', "10.554(1)", "31.407(1)", "25.865(1)"}]},
        {1000, [{"-1, -1", '--', "2.2208(1)", "6.9922(2)", "5.7579(1)"}, {"-1, 1", '+-', "4.5715(1)", "14.040(1)", "11.532(1)"},
                {"1, -1", '-+', "5.7038(1)", "17.512(1)", "14.381(1)"}, {"1, 1", '++', "2.2208(1)", "6.9920(2)", "5.7579(1)"}]}])].

wanted(T) -> lists:member(element(1, T), get(energies)).
