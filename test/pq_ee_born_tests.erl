%% pq_ee_born: closed forms, limits and symmetries, and the Born columns of the SANC papers in comparison/ee/born.config.
-module(pq_ee_born_tests).
-include_lib("eunit/include/eunit.hrl").

-define(GEV2_PB, 3.8937937e8).
near(A, B, Tol) -> ?assert(abs(A - B) =< Tol * abs(B)).
qed() -> (pq_ee_born:parameters())#{mz => 1.0e9, mw => 0.9e9, gz => 0.0}.       % the Z decoupled

%% 4 pi alpha^2 / (3 s), and beta (3 - beta^2) / 2 for a massive fermion with charge 2/3 in 3 colours
qed_pair_test() ->
    P = #{alpha := Al} = qed(), S0 = 4 * math:pi() * Al * Al / (3 * 100.0) * ?GEV2_PB,
    near(pq_ee_born:total({pair, muon}, 10.0, {0, 0}, #{parameters => P}), S0, 1.0e-6),
    M = 4.0, B = math:sqrt(1 - 4 * M * M / 100.0),
    near(pq_ee_born:total({pair, #{q => 2 / 3, t3 => 0.5, colours => 3, mass => M}}, 10.0, {0, 0}, #{parameters => P}),
         S0 * 4 / 3 * B * (3 - B * B) / 2, 1.0e-10).

%% photon exchange: Bhabha alpha^2 (3 + c^2)^2 / (4 s (1 - c)^2), Moeller alpha^2 (3 + c^2)^2 / (s (1 - c^2)^2), the latter
%% halved here for the two equal electrons over all angles; per unit of cos theta 2 pi times that
qed_scattering_test() ->
    P = #{alpha := Al} = qed(), S = 100.0,
    [begin K = 2 * math:pi() * Al * Al / S * ?GEV2_PB, N = (3 + C * C) * (3 + C * C),
           near(pq_ee_born:polarised(pq_ee_born:distribution(bhabha, S, C, P), {0, 0}), K * N / (4 * (1 - C) * (1 - C)), 1.0e-9),
           near(pq_ee_born:polarised(pq_ee_born:distribution(moller, S, C, P), {0, 0}), K * N / (2 * (1 - C * C) * (1 - C * C)), 1.0e-9)
     end || C <- [-0.8, -0.1, 0.3, 0.95]].

%% gamma gamma with a cut, Z Z without one, H Z: the integrals in closed form
closed_forms_test() ->
    P = #{alpha := Al, mz := M, mh := H, gz := W} = pq_ee_born:parameters(), {L, R, Sw} = pq_ee_born:couplings(P),
    [begin
         S = E * E, C = 0.9, K = math:pi() * Al * Al / S * ?GEV2_PB, Mu = M * M / S,
         near(pq_ee_born:total(gamma_gamma, E, {0, 0}, #{cos_max => C}), K * (2 * math:log((1 + C) / (1 - C)) - 2 * C), 1.0e-7),
         B = math:sqrt(1 - 4 * Mu),
         near(pq_ee_born:total(z_z, E, {0, 0}),
              2 * K * (math:pow(L, 4) + math:pow(R, 4)) * ((1 + 4 * Mu * Mu) / (1 - 2 * Mu) * math:log((1 + B) / (1 - B)) - B), 1.0e-6),
         La = (1 - math:pow((H + M) / E, 2)) * (1 - math:pow((H - M) / E, 2)),
         near(pq_ee_born:total(higgs_z, E, {0, 0}),
              K * (L * L + R * R) / (24 * Sw * (1 - Sw)) * math:sqrt(La) * (La + 12 * Mu) / (math:pow(1 - Mu, 2) + Mu * W * W / S),
              1.0e-10)
     end || E <- [250.0, 500.0, 1000.0, 5000.0]].

%% gamma Z is gamma gamma without the factor 1/2 and with gL^2, gR^2 when s >> mz^2
light_z_test() ->
    P = pq_ee_born:parameters(), {L, R, _} = pq_ee_born:couplings(P), O = #{cos_max => 0.9},
    near(pq_ee_born:total(gamma_z, 1.0e5, {0, 0}, O), (L * L + R * R) * pq_ee_born:total(gamma_gamma, 1.0e5, {0, 0}, O), 1.0e-5).

%% equal helicities do not annihilate; the asymmetry of the gauge boson pairs does not depend on energy or angle
helicities_test() ->
    [begin
         #{'--' := A, '++' := B, '-+' := MP, '+-' := PM} = pq_ee_born:helicity_totals(Pr, 300.0, #{cos_max => 0.9}),
         ?assertEqual({0.0, 0.0}, {A, B}), ?assert(MP > 0 andalso PM > 0)
     end || Pr <- [{pair, tau}, higgs_z, gamma_gamma, gamma_z, z_z]],
    {L, R, _} = pq_ee_born:couplings(pq_ee_born:parameters()),
    [begin #{'-+' := X, '+-' := Y} = pq_ee_born:helicity_totals(Pr, E, #{cos_max => 0.7}), near(X / Y, math:pow(L / R, N), 1.0e-10) end
     || {Pr, N} <- [{higgs_z, 2}, {gamma_z, 2}, {z_z, 4}], E <- [260.0, 900.0]],
    #{'-+' := X1, '+-' := X2} = pq_ee_born:distribution(moller, 1.0e4, 0.3, pq_ee_born:parameters()),
    #{'-+' := Y1} = pq_ee_born:distribution(moller, 1.0e4, -0.3, pq_ee_born:parameters()),
    near(X1, X2, 1.0e-12), near(X1, Y1, 1.0e-12).

refused_test() ->
    ?assertError({pq_ee_born, {divergent_without_cut, moller}}, pq_ee_born:total(moller, 250, {0, 0})),
    ?assertError({pq_ee_born, {below_threshold, z_z, 180}}, pq_ee_born:total(z_z, 180, {0, 0})),
    ?assertError({pq_ee_born, {polarisation, _}}, pq_ee_born:total(higgs_z, 250, {1.2, 0})),
    ?assertError({pq_ee_born, {cos_max, 2}}, pq_ee_born:total(bhabha, 250, {0, 0}, #{cos_max => 2})).

%% the Born columns: within 2.5 printed errors, except two numbers of the photon pairs' comparison with BabaYaga, whose
%% own values PQCF gives, and one misprint
published_test() ->
    {ok, Tables} = file:consult(config()),
    Off = [{Paper, E, V} || {Paper, _, Proc, Par, Cut, Unit, Pols, Rows} <- Tables, {E, Errs, Vs} <- Rows,
                            {Pol, Err, V} <- lists:zip3(Pols, Errs, Vs),
                            abs(pq_ee_born:total(Proc, E, Pol, #{parameters => scheme(Par), cos_max => Cut}) / Unit - V) > 2.5 * Err],
    ?assertEqual([{"2211.11467", 160, 12.884}, {"2211.11467", 365, 2.4758}, {"2401.13402", 1000, 0.94571}], Off).

%% exchange in t only: what remains of Moller scattering where u is far away, and of Bhabha scattering with equal helicities
exchange_test() ->
    P = pq_ee_born:parameters(), S = 62500.0, D = fun(X, C) -> pq_ee_born:distribution(X, S, C, P) end,
    #{'--' := A, '++' := A2} = D({exchange, antimuon}, 0.3), #{'--' := B} = D(bhabha, 0.3), ?assert(abs(A / B - 1) < 1.0e-12), ?assert(abs(A2 / B - 1) < 1.0e-12),
    #{'--' := M, '-+' := N} = D({exchange, muon}, 0.99999), #{'--' := M1, '-+' := N1} = D(moller, 0.99999),
    % the exchange in u belongs to electrons going backwards; Moller counts both electrons, 1/2 on twice the range
    ?assert(abs(2 * M1 / M - 1) < 1.0e-3), ?assert(abs(2 * N1 / N - 1) < 1.0e-3).

%% Delta alpha: -q^2/(5 m^2) alpha/(3 pi) for small q^2 and log(-q^2/m^2) - 5/3 for large
delta_alpha_test() ->
    One = maps:from_list([{K, 1.0} || K <- [me, mmu, mtau, mu, md, ms, mc, mb, mt]]), K = 8 * pq_maps_alpha() / (3 * math:pi()),
    F = fun(Q) -> pq_ew:delta_alpha(Q, One) / K end,
    ?assert(abs(F(-1.0e-2) / 2.0e-3 - 1) < 2.0e-3), ?assert(abs(F(1.0e-2) / -2.0e-3 - 1) < 2.0e-3), ?assert(abs(F(-1.0e8) - (math:log(1.0e8) - 5 / 3)) < 1.0e-6),
    ?assert(abs(F(4.0) - (-8 / 3)) < 1.0e-9), ?assert(abs(F(3.999999) - F(4.000001)) < 0.005).
pq_maps_alpha() -> maps:get(alpha, pq_ew:parameters()).

scheme(#{gmu := G} = Par) -> P = maps:remove(gmu, Par), P#{alpha => pq_ee_born:alpha_gmu(G, P)};
scheme(P) -> P.

config() ->
    hd([F || D <- [".", "../../../..", filename:join(filename:dirname(code:which(?MODULE)), "../../../../..")],
             F <- [filename:join(D, "comparison/ee/born.config")], filelib:is_file(F)]).
