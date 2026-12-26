#!/usr/bin/env escript
%% PQCF against CAIN's photons (results.config): the closed form of pq_compton for single scattering, the simulation
%% pq_photon_collider for repeated and nonlinear scattering.
%%   rebar3 compile && escript comparison/cain/compare.escript [ELECTRONS] [bins]
%% ELECTRONS simulated per case, default 400000: about a minute in all. "bins" prints every bin.
main(Args) ->
    [code:add_patha(D) || D <- filelib:wildcard("_build/default/lib/*/ebin")],
    N = case [list_to_integer(A) || A <- Args, A =/= "bins"] of [X | _] -> X; [] -> 400000 end, Bins = lists:member("bins", Args),
    {ok, L} = file:consult(filename:join(filename:dirname(escript:script_name()), "results.config")),
    io:format("Single scattering, closed form: photons per electron, chi^2 of the energies, largest difference of xi2 and xi3~n"),
    [single(Name, R, Bins) || {Name, R} <- L, hd(lists:last(string:lexemes(Name, "_"))) =/= $n],
    io:format("~nFocused laser, simulation with ~p electrons: photons per electron, by generation, chi^2 of the energies~n", [N]),
    [repeated(Name, R, N, Bins) || {Name, R} <- L, hd(lists:last(string:lexemes(Name, "_"))) =:= $n].

polarisation("plus") -> #{pe => 0.8, pg => 1};
polarisation("minus") -> #{pe => 0.8, pg => -1};
polarisation("linear") -> #{pt => 1}.

%% inputs of the weak laser: 1e21 W/m^2, 0.3 mm, cut at 2.5 sigma
single(Name, #{electrons := Ne, bins := Bs, generations := [K | _]}, Print) ->
    [P, E] = string:lexemes(Name, "_") -- ["published"], O = polarisation(P), En = list_to_integer(E), #{x0 := X0} = B = pq_compton:beam(O#{energy => En, laser => 1.26120984}),
    Flux = 1.0e21 * math:sqrt(2 * math:pi()) * 3.0e-4 * math:erf(2.5 / math:sqrt(2)) / 299792458.0 / (1.26120984 * 1.602176634e-19), Pe = maps:get(pe, O, 0), Pg = maps:get(pg, O, 0),
    Yield = lists:sum([(1 + H * Pe) / 2 * (1 - math:exp(-Flux * pq_photon_collider:cross_section(X0, float(H * Pg)))) || H <- [1, -1]]),
    M = 200, T = [begin
                      S = [pq_compton:spectrum(B, (I + (J + 0.5) / M) / 20) || J <- lists:seq(0, M - 1)], F = lists:sum([D || {D, _, _} <- S]) / M / 20,
                      {F, lists:sum([D || {_, D, _} <- S]) / M / 20, lists:sum([D || {_, _, D} <- S]) / M / 20}
                  end || I <- lists:seq(0, 19)],
    Z = [{C, C2, C3, K * F, F2 / F, F3 / F} || {{C, C2, C3}, {F, F2, F3}} <- lists:zip(Bs, T), K * F > 50],
    io:format("~-12s x0 ~.2f  CAIN ~.5f(~.5f)  PQCF ~.5f  chi2 ~.1f for ~p bins  xi2 ~.3f  xi3 ~.3f~n",
              [Name, X0, K / Ne, math:sqrt(K) / Ne, Yield, lists:sum([(C - F) * (C - F) / F || {C, _, _, F, _, _} <- Z]), length(Z),
               lists:max([abs(C2 / C - F2) || {C, C2, _, _, F2, _} <- Z]), lists:max([abs(C3 / C - F3) || {C, _, C3, _, _, F3} <- Z])]),
    Print andalso [io:format("    ~p ~.0f  ~.3f ~.3f  ~.3f ~.3f~n", [C, F, C2 / C, F2, C3 / C, F3]) || {C, C2, C3, F, F2, F3} <- Z].

repeated(Name, #{electrons := Ne, bins := Bs, generations := G, scattered := {_, Ec}}, N, Print) ->
    [P, E, "n" ++ H] = string:lexemes(Name, "_") -- ["published"], En = list_to_integer(E),
    #{photons := Ph, electrons := El} = pq_photon_collider:convert((polarisation(P))#{energy => En, laser => 1.26120984, electrons => N, nph => list_to_integer(H),
        intensity => 8.0e21, sigma_t => 3.0e-4, rayleigh => 1.0e-4, crossing => 0.014, sigma_z => 5.0e-5, beta => {2.0e-3, 1.0e-4},
        emittance => {case En of 250 -> 1.9e-6; 500 -> 1.5e-6 end, 1.0e-7}, seed => 11}),
    Gen = fun(K) -> length([1 || #{generation := X} <- Ph, X =:= K]) / N end,
    B = lists:foldl(fun(#{energy := X, xi2 := Xi}, A) -> maps:update_with(min(19, trunc(20 * X / En)), fun({C, S}) -> {C + 1, S + Xi} end, {1, Xi}, A) end, #{}, Ph),
    Z = [{C, C2, F, F2} || {I, {C, C2, _}} <- lists:zip(lists:seq(0, 19), Bs), C > 50, {F, F2} <- [maps:get(I, B, {0, 0.0})], F > 0], R = Ne / N,
    io:format("~-18s CAIN ~.4f ~s  electrons ~.4f~n~18s PQCF ~.4f ~s            ~.4f  chi2 ~.1f for ~p bins, xi2 ~.3f~n",
              [Name, lists:sum(G) / Ne, [io_lib:format(" ~.4f", [X / Ne]) || X <- lists:sublist(G, 4)], Ec, "", length(Ph) / N, [io_lib:format(" ~.4f", [Gen(K)]) || K <- [2, 3, 4, 5]],
               lists:sum([X || #{energy := X} <- El]) / N / En, lists:sum([(C - R * F) * (C - R * F) / (C + R * R * F) || {C, _, F, _} <- Z]), length(Z),
               lists:max([abs(C2 / C - F2 / F) || {C, C2, F, F2} <- Z, C > 400])]),
    Print andalso [io:format("    ~p ~.0f  ~.3f ~.3f~n", [C, R * F, C2 / C, F2 / F]) || {C, C2, F, F2} <- Z].
