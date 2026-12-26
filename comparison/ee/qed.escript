#!/usr/bin/env escript
%% The QED corrections of three SANC papers recomputed with pq_ee_qed, 250, 500 and 1000 GeV.
%%   rebar3 compile && escript comparison/ee/qed.escript gamma_gamma | gamma_z | z_z [POINTS] [SEED]
%% POINTS per copy of the hard photons' integral (8 copies), default 20000: up to a minute per energy, errors 0.1 to 0.7 per cent
%% of the Born cross section. README.md's table used the numbers of points given there.
main([Name | Rest]) ->
    [code:add_patha(D) || D <- filelib:wildcard("_build/default/lib/*/ebin")],
    N = case Rest of [X | _] -> list_to_integer(X); [] -> 20000 end, Seed = case Rest of [_, Y | _] -> list_to_integer(Y); _ -> 1 end,
    A = #{alpha => 1 / 137.03599976, mw => 80.4514958, mz => 91.1876, gz => 2.49977, mh => 125.0, me => 0.51099907e-3},
    B = pq_ee_hard:parameters(),
    {Proc, Par, Cut, Pols} =
        case Name of
            "gamma_gamma" -> {gamma_gamma, B, 0.9, [{0, 0}, {0.8, 0.3}, {-0.8, 0.3}]};
            "gamma_z" -> {gamma_z, A, 0.9, pols()};
            "z_z" -> {z_z, B, 1.0, pols()}
        end,
    [begin
         O = #{omega => 1.0e-4 * E / 2, cos_max => Cut, points => N, seed => Seed, parameters => Par},
         #{born := Bo, soft_virtual := V} = pq_ee_qed:soft_virtual(Proc, E, O), H = pq_ee_hard:helicity_totals(Proc, E, O),
         P = fun(M, Pol) -> pq_ee_born:polarised(M, Pol) end, Part = fun(I) -> maps:map(fun(_, T) -> element(I, T) end, H) end,
         [io:format("~s ~p GeV ~p: Born ~.6g pb, QED correction ~.3f +- ~.3f %~n",
                    [Name, E, Pol, P(Bo, Pol), 100 * (P(V, Pol) + P(Part(1), Pol)) / P(Bo, Pol), 100 * P(Part(2), Pol) / P(Bo, Pol)]) || Pol <- Pols]
     end || E <- [250, 500, 1000]].

%% {P(e-), P(e+)}; the papers print P(e+) first
pols() -> [{0, 0}, {1, -1}, {-1, 1}, {-0.8, 0.3}, {0.8, -0.3}, {-0.8, 0}, {0.8, 0}].
