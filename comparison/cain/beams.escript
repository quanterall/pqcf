#!/usr/bin/env escript
%% gamma gamma -> gamma gamma, gamma Z and Z Z with simulated photon beams, beside the rows made with CAIN in arXiv:2507.06791
%% (tables 2 and 3), in fb.
%%   rebar3 compile && escript comparison/cain/beams.escript [DISTANCE_MM [XI2]]       a minute of CPU time
%% DISTANCE_MM: from the conversion to the collision, default 0. Each photon counts with the density of the other beam where it arrives.
%% XI2: the laser's strength at the peak, default 0.287 (the paper: about 0.3; its 0.8 J in a Gaussian pulse give 0.23).
-mode(compile).

rows() ->
    [{250, circular, 0, [16.2857, 8.2950, 12.0139]}, {250, circular, 1, [17.0891, 9.0302, 12.4726]}, {250, circular, 2, [16.4330, 8.5068, 11.8503]},
     {500, circular, 0, [13.2011, 13.6011, 22.620]}, {500, circular, 1, [10.6979, 18.2681, 30.058]}, {500, circular, 2, [11.6521, 16.1505, 26.679]},
     {250, linear, 0, [13.8457, 8.7229, 9.2385]}, {500, linear, 0, [10.3750, 17.3690, 25.644]}].

main(Args) ->
    [code:add_patha(D) || D <- filelib:wildcard("_build/default/lib/*/ebin")],
    {Mm, Xi2} = case [num(A) || A <- Args] of [A, B | _] -> {A, B}; [A] -> {A, 0.287}; [] -> {0.0, 0.287} end,
    io:format("| sqrt s, GeV | laser | n | aa paper | aa PQCF | az paper | az PQCF | zz paper | zz PQCF |~n| --- | --- | --- | --- | --- | --- | --- | --- | --- |~n"),
    D = lists:append([row(R, Mm * 1.0e-3, Xi2 / pq_photon_collider:strength(1, 1.26120984)) || R <- rows()]),
    io:format("~nrms relative difference ~.3f, largest ~.3f~n", [math:sqrt(lists:sum([X * X || X <- D]) / length(D)), lists:max([abs(X) || X <- D])]).

num(A) -> try list_to_float(A) catch error:badarg -> float(list_to_integer(A)) end.

row({E, Laser, N, Paper}, Distance, Intensity) ->
    {Pol, Phi} = case Laser of circular -> {#{pe => 0.8, pg => -1}, 0}; linear -> {#{pt => 1}, math:pi() / 2} end,
    {Ex, Ey, Bx, By} = {case E of 250 -> 1.9e-6; 500 -> 1.5e-6 end, 1.0e-7, 2.0e-3, 1.0e-4}, G = E / 0.51099895e-3,
    #{photons := Ph} = pq_photon_collider:convert(Pol#{energy => E, laser => 1.26120984, electrons => 200000, nph => N, intensity => Intensity, sigma_t => 299792458.0e-12,
        rayleigh => 1.0e-4, crossing => 0.014, sigma_z => 5.0e-5, emittance => {Ex, Ey}, beta => {Bx, By}, distance => Distance, seed => 3}),
    % cells of a quarter of the electrons' sizes, at the collision
    {Cx, Cy} = {math:sqrt(Ex / G * Bx) / 4, math:sqrt(Ey / G * By) / 4},
    L = [{{floor((X - U * Z) / Cx), floor((Y - V * Z) / Cy)}, P} || #{position := {X, Y, Z}, slope := {U, V}} = P <- Ph],
    H = lists:foldl(fun({C, _}, M) -> maps:update_with(C, fun(K) -> K + 1 end, 1, M) end, #{}, L),
    B = pq_compton:tabulated(pq_photon_collider:spectrum([{maps:get(C, H) - 1, P} || {C, P} <- L], E, 100), #{phi => Phi}), Me = self(),
    Ps = [spawn_link(fun() -> Me ! {self(), pq_lbl:total(B, B, 2 * E, #{final => F, nodes => 12})} end) || F <- [aa, az, zz]],
    V = [receive {P, X} -> X end || P <- Ps],
    io:format("| ~p | ~p | ~p | ~s |~n", [2 * E, Laser, N, lists:join(" | ", [io_lib:format("~.2f | ~.2f", [P, X]) || {P, X} <- lists:zip(Paper, V)])]),
    [X / P - 1 || {P, X} <- lists:zip(Paper, V)].
