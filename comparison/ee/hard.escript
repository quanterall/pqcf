#!/usr/bin/env escript
%% Hard photon radiation in seven SANC papers recomputed with pq_ee_hard, 250, 500 and 1000 GeV.
%%   rebar3 compile && escript comparison/ee/hard.escript PROCESS [POINTS] [SEED]
%% PROCESS: higgs_z z_z gamma_z gamma_gamma muon bhabha moller; POINTS per copy (8 copies), default 20000: seconds to a minute
%% per energy. The table in README.md used the numbers of points given there.
main([Name | Rest]) ->
    [code:add_patha(D) || D <- filelib:wildcard("_build/default/lib/*/ebin")],
    N = case Rest of [X | _] -> list_to_integer(X); [] -> 20000 end, Seed = case Rest of [_, Y | _] -> list_to_integer(Y); _ -> 1 end,
    A = #{alpha => 1 / 137.03599976, mw => 80.4514958, mz => 91.1876, gz => 2.49977, mh => 125.0, me => 0.51099907e-3},
    B = pq_ee_hard:parameters(), Rel = fun(E) -> 1.0e-4 * E / 2 end, One = fun(_) -> 1.0 end,
    P4 = [{0, 0}, {-0.8, 0}, {-0.8, -0.6}, {-0.8, 0.6}], F4 = [{-1, -1}, {-1, 1}, {1, -1}, {1, 1}],
    {Proc, Par, Omega, Cut, Pols} =
        case Name of
            "higgs_z" -> {higgs_z, A, One, 1.0, P4};
            "z_z" -> {z_z, B, Rel, 1.0, [{0, 0}, {-1, 1}, {1, -1}]};
            "gamma_z" -> {gamma_z, A, Rel, 1.0, F4};
            "gamma_gamma" -> {gamma_gamma, B, Rel, 0.9, [{0, 0}]};
            "muon" -> {{pair, 0.105658389}, A#{mz => 91.1867}, Rel, 1.0, F4};
            "bhabha" -> {bhabha, A#{mz => 91.1867}, One, 0.9, P4};
            "moller" -> {moller, B, Rel, 0.9, [{0, 0} | F4]}
        end,
    [begin
         H = pq_ee_hard:helicity_totals(Proc, E, #{omega => Omega(E), cos_max => Cut, points => N, seed => Seed, parameters => Par}),
         [begin
              V = [{(1 + S1 * P1) * (1 + S2 * P2) / 4, maps:get(K, H)} || {K, S1, S2} <- [{'--', -1, -1}, {'-+', -1, 1}, {'+-', 1, -1}, {'++', 1, 1}]],
              io:format("~s ~p GeV ~p: ~.6g +- ~.2g pb~n", [Name, E, Pol, lists:sum([W * X || {W, {X, _}} <- V]), lists:sum([W * D || {W, {_, D}} <- V])])
          end || {P1, P2} = Pol <- Pols]
     end || E <- case Name of "moller" -> [250]; _ -> [250, 500, 1000] end].
