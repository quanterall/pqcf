%% pq_photon_collider: against the closed form of a single scattering, energy conservation, the weak-field limit and CAIN's
%% numbers (comparison/cain/results.config).
-module(pq_photon_collider_tests).
-include_lib("eunit/include/eunit.hrl").

weak() ->
    #{energy => 250, laser => 1.26120984, electrons => 60000, intensity => 1.0e21, sigma_t => 3.0e-4, rayleigh => 0.1, sigma_z => 5.0e-5,
      emittance => {1.9e-6, 1.0e-7}, beta => {2.0e-3, 1.0e-4}, seed => 5}.
strong() -> (weak())#{electrons => 40000, intensity => 8.0e21, rayleigh => 1.0e-4, crossing => 0.014, pe => 0.8, pg => 1}.

first_scattering_test_() -> [{timeout, 60, fun() -> first(P) end} || P <- [#{pe => 0.8, pg => 1}, #{pe => 0.8, pg => -1}, #{pt => 1}]].

first(P) ->
    #{photons := Ph, electrons := El} = pq_photon_collider:convert(maps:merge(weak(), P)), N = length(El),
    F = [X || #{generation := 2} = X <- Ph], K = length(F), Pe = maps:get(pe, P, 0), Pg = maps:get(pg, P, 0),
    #{x0 := X0} = B = pq_compton:beam(P#{energy => 250, laser => 1.26120984}),
    Flux = 1.0e21 * math:sqrt(2 * math:pi()) * 3.0e-4 * math:erf(2.5 / math:sqrt(2)) / 299792458.0 / (1.26120984 * 1.602176634e-19),
    Y = lists:sum([(1 + H * Pe) / 2 * (1 - math:exp(-Flux * pq_photon_collider:cross_section(X0, float(H * Pg)))) || H <- [1, -1]]),
    ?assert(abs(K / N - Y) < 4 * math:sqrt(Y * (1 - Y) / N)),
    % the energies in ten bins (the survivors' polarisation shifts the spectrum by less than the statistics here), and mean xi2 and xi3
    M = 400, Xm = pq_compton:x_max(B), S = [pq_compton:spectrum(B, (J + 0.5) / M * Xm) || J <- lists:seq(0, M - 1)],
    Bin = fun(#{energy := E}) -> min(9, trunc(E / 250 / Xm * 10)) end,
    Chi = lists:sum([begin
                         T = K * Xm / M * lists:sum([D || {D, _, _} <- lists:sublist(S, I * 40 + 1, 40)]), C = length([1 || X <- F, Bin(X) =:= I]),
                         (C - T) * (C - T) / T
                     end || I <- lists:seq(0, 9)]),
    ?assert(Chi < 30),
    [?assert(abs(lists:sum([maps:get(Key, X) || X <- F]) / K - Xm / M * lists:sum([element(I, T) || T <- S])) < 0.025) || {Key, I} <- [{xi2, 2}, {xi3, 3}]].

energy_test_() -> {timeout, 60, fun() ->
    [begin
         #{photons := Ph, electrons := El} = pq_photon_collider:convert((strong())#{electrons => 4000, nph => N}),
         ?assert(abs(lists:sum([E || #{energy := E} <- Ph ++ El]) / (4000 * 250) - 1) < 1.0e-10),
         ?assertEqual(length(Ph), lists:sum([G - 1 || #{generation := G} <- El])),
         ?assert(lists:all(fun(#{xi2 := A, xi3 := B}) -> A * A + B * B =< 1 + 1.0e-9 end, Ph))
     end || N <- [0, 2]] end}.

seeded_test() ->
    O = (strong())#{electrons => 300}, ?assertEqual(pq_photon_collider:convert(O), pq_photon_collider:convert(O)),
    ?assertNotEqual(pq_photon_collider:convert(O), pq_photon_collider:convert(O#{seed => 6})).

%% CAIN 2.4.2, 200000 electrons, against 40000: photons per electron by generation and the electrons' mean energy
cain_test_() ->
    {ok, L} = file:consult(filename:join([code:lib_dir(pq), "..", "..", "..", "..", "comparison", "cain", "results.config"])),
    [{Name, {timeout, 60, fun() -> cain(Name, proplists:get_value(Name, L)) end}} || Name <- ["plus_250_n0", "minus_250_n0", "plus_250_n1", "plus_500_n2", "minus_500_n2"]].

cain(Name, #{electrons := Ne, generations := G, scattered := {_, Ec}}) ->
    [P, E, [$n, H]] = string:lexemes(Name, "_"), N = 40000,
    #{photons := Ph, electrons := El} = pq_photon_collider:convert((strong())#{energy => list_to_integer(E), pg => case P of "plus" -> 1; "minus" -> -1 end, nph => H - $0,
        emittance => {case E of "250" -> 1.9e-6; "500" -> 1.5e-6 end, 1.0e-7}}),
    [begin
         A = lists:nth(I, G) / Ne, B = length([1 || #{generation := X} <- Ph, X =:= I + 1]) / N,
         ?assert(abs(A - B) < 4 * math:sqrt(A * (1 / N + 1 / Ne)))
     end || I <- [1, 2, 3, 4]],
    ?assert(abs(lists:sum([X || #{energy := X} <- El]) / N / list_to_integer(E) - Ec) < 0.008).

functions_test() ->
    % weak field: 4 F1..F4 are pq_compton's f0, f1, f3, f2; the harmonics above the first vanish; a very weak field is the limit
    [begin
         V = X / (1 - X), {A, B, C, D, _} = pq_photon_collider:functions(1, V, 4.83, 0.0), Bm = pq_compton:beam(#{x0 => 4.83, pe => 0.3, pg => -0.6}),
         {S, Xi, _} = pq_compton:spectrum(Bm, X), Nm = maps:get(norm, Bm),
         ?assert(abs(4 * (A - 0.18 * B) / Nm - S) < 1.0e-12), ?assert(abs(4 * (-0.6 * C + 0.3 * D) / Nm - Xi) < 1.0e-12),
         ?assertEqual({0.0, 0.0, 0.0}, begin {P, Q, R, _, _} = pq_photon_collider:functions(2, V, 4.83, 0.0), {abs(P), abs(Q), abs(R)} end),
         [?assert(abs(Y - Z) < 1.0e-6) || {Y, Z} <- lists:zip(tuple_to_list(pq_photon_collider:functions(1, V, 4.83, 1.0e-8)), tuple_to_list(pq_photon_collider:functions(1, V, 4.83, 0.0)))]
     end || X <- [0.05, 0.3, 0.6, 0.8]],
    % above the kinematic limit nothing is left
    {F, _, _, _, _} = pq_photon_collider:functions(1, 5.0, 4.83, 0.0), ?assertEqual(0.0, abs(F)).

bessel_test() ->
    [?assert(abs(pq_photon_collider:bessel(N, Z) - V) < 1.0e-14)
     || {N, Z, V} <- [{0, 1.0, 0.7651976865579666}, {1, 1.0, 0.4400505857449335}, {2, 1.0, 0.1149034849319005}, {3, 2.0, 0.1289432494744021}, {0, 0.0, 1.0}, {1, 0.0, 0.0}]].

cross_section_test() ->
    % Thomson's 0.6652 barn for a soft laser
    ?assert(abs(pq_photon_collider:cross_section(1.0e-4, 0.0) / 6.6524587e-29 - 1) < 2.0e-4),
    ?assert(abs(pq_photon_collider:strength(8.0e21, 1.26120984) - 0.28254) < 1.0e-4).

refused_test() ->
    ?assertError({pq_photon_collider, {nonlinear_needs_circular, _}}, pq_photon_collider:convert((strong())#{nph => 1, pg => 0.5})),
    ?assertError({pq_photon_collider, {polarisation, _, _, _}}, pq_photon_collider:convert((strong())#{pt => 0.5})).

%% a simulated beam in place of the closed form: the cross section of a single weak scattering comes out the same
tabulated_test_() -> {timeout, 60, fun() ->
    P = #{pe => 0.8, pg => -1}, B = pq_compton:beam(P#{energy => 250, laser => 1.26120984}), N = 100,
    Exact = [begin S = [pq_compton:spectrum(B, (I + (J + 0.5) / 20) / N) || J <- lists:seq(0, 19)], list_to_tuple([lists:sum([element(K, X) || X <- S]) / 20 || K <- [1, 2, 3]]) end
             || I <- lists:seq(0, N - 1)],
    T0 = pq_lbl:total(B, B, 500, #{nodes => 8}), Tab = pq_compton:tabulated(Exact, #{}),
    ?assert(abs(pq_lbl:total(Tab, Tab, 500, #{nodes => 8}) / T0 - 1) < 0.03),
    #{photons := Ph} = pq_photon_collider:convert(maps:merge(weak(), P#{electrons => 200000})), F = [X || #{generation := 2} = X <- Ph],
    Sim = pq_photon_collider:spectrum(F, 250, N), ?assert(abs(lists:sum([D || {D, _, _} <- Sim]) / N - 1) < 1.0e-12),
    ?assertEqual(Sim, pq_photon_collider:spectrum([{1, X} || X <- F], 250, N)),
    S = pq_compton:tabulated(Sim, #{}), ?assert(abs(pq_lbl:total(S, S, 500, #{nodes => 8}) / T0 - 1) < 0.05) end}.
