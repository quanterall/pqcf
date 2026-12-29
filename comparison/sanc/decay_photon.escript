#!/usr/bin/env escript
%% One photon in Z, H and W decays against arXiv:hep-ph/0212209 (https://arxiv.org/abs/hep-ph/0212209) and arXiv:hep-ph/0303260
%% (https://arxiv.org/abs/hep-ph/0303260): every figure, bin by bin, against PQCF: pq_decay_photon (loop in Rust).
%% Run from the repository's root after rebar3 compile:   escript comparison/sanc/decay_photon.escript
main(_) ->
    true = code:add_patha("_build/default/lib/pq/ebin"),
    ok = io:setopts([{encoding, unicode}]),
    Dir = filename:dirname(escript:script_name()), F = "decay_photon_published",
    {ok, M, B} = compile:file(filename:join(Dir, F), [binary]), {module, M} = code:load_binary(M, F, B),
    Fs = decay_photon_published:figures(),
    Keys = lists:usort([{Bos, Max} || {_, Bos, _, Max, _, _} <- Fs]),
    S = maps:from_list([{K, pq_decay_photon:spectra(Bos, opts(Bos, Max))} || {Bos, Max} = K <- Keys]),
    io:format("# One photon in Z, H and W decays (arXiv:hep-ph/0212209 and arXiv:hep-ph/0303260)~n~nAll masses kept; photons above 0.005 of the boson's mass; ten bins.~n"),
    io:format("~nPhotons above the limit over the rate without a photon:~n~n| decay | complete | truncated | corrected | PHOTOS | corrected PHOTOS |~n|---|---|---|---|---|---|~n"),
    [begin #{hard := T} = maps:get(K, S), io:format("| ~s |~s~n", [Bos, [io_lib:format(" ~.6f |", [X]) || X <- tuple_to_list(T)]]) end || {Bos, _} = K <- Keys],
    total(),
    Sums = [figure(Fig, maps:get({Bos, Max}, S)) || {_, Bos, _, Max, _, _} = Fig <- Fs],
    io:format("~n## Summary~n~n| figure | variable | bins | sum of squares | factor | sum with factor |~n|---|---|---|---|---|---|~n"),
    [io:format("| ~ts | ~ts | ~ts | ~ts | ~ts | ~ts |~n", [string:replace(Name, "hep-ph/", ""), var(H) | T]) || {Name, H, T} <- Sums].

var(photon) -> "photon energy"; var(fermion) -> "muon energy"; var(photon_angle) -> "cos(photon, muon)"; var(pair_angle) -> "cos(muon, partner)".
ratio_text(R) -> case R of
    complete_koralz -> "SANC / KORALZ"; complete_photos -> "SANC / PHOTOS"; photos_complete -> "PHOTOS / complete"; truncated_complete -> "truncated / complete";
    corrected_complete -> "truncated and corrected / complete"; corrected_photos_complete -> "corrected PHOTOS / complete" end.

%% Z -> mu mu: photons above a small limit D (over half the mass) from PQCF, the rest from the known formula for soft and virtual photons,
%% (2 alpha/pi) ((L - 1) ln D + 3 L/4 - 1 + pi^2/6), L = ln(M^2/m^2)
total() ->
    A = 1 / 137.035999, Pi = math:pi(), M = 91.1867, L = 2 * math:log(M / 0.10566),
    io:format("~n## Total rate~n~nZ -> mu mu with photons over the rate without~n~n| limit, photon energy over M/2 | photons above | soft and virtual | total |~n|---|---|---|---|~n"),
    [begin
         #{hard := {H, _, _, _, _}} = pq_decay_photon:spectra(z, #{mass => M, fermion => 0.10566, cut => D / 2, grid => {4000, 2000}}),
         V = 2 * A / Pi * ((L - 1) * math:log(D) + 0.75 * L - 1 + Pi * Pi / 6),
         io:format("| ~s | ~.6f | ~ts~.6f | ~.6f |~n", [N, H, [8722], -V, 1 + H + V])
     end || {N, D} <- [{"0.01", 0.01}, {"0.001", 1.0e-3}, {"0.0001", 1.0e-4}]],
    io:format("| expected, 1 + 3 alpha/(4 pi) | | | ~.6f |~n| printed | | | 1.001743 |~n| printed, SANC's events | | | 1.001733 |~n", [1 + 0.75 * A / Pi]).

opts(z, E) -> #{mass => 91.1867, fermion => 0.10566, energy_max => E, grid => {3000, 1500}};
opts(h, E) -> #{mass => 120.0, fermion => 0.10566, energy_max => E, grid => {3000, 1500}};
opts(w, E) -> #{mass => 80.45, fermion => 0.10566, energy_max => E, grid => {3000, 1500}}.

%% the columns of a row for the drawn ratio: {above, below}
columns(R) -> case R of complete_koralz -> {1, 1}; complete_photos -> {1, 4}; photos_complete -> {4, 1}; truncated_complete -> {2, 1}; corrected_complete -> {3, 1}; corrected_photos_complete -> {5, 1} end.

%% the bin that also holds the decays without a photon: the first in the photon's energy, that of half the mass in the fermion's energy, fermions back to back
quiet(photon, _, _) -> 1;
quiet(fermion, B, Max) -> #{mass := M} = opts(B, Max), min(10, trunc(M / 2 / Max * 10) + 1);
quiet(pair_angle, _, _) -> 1;
quiet(photon_angle, _, _) -> none.

figure({Name, B, H, Max, R, Points}, #{hard := Hard} = S) ->
    {Up, Down} = columns(R), Quiet = quiet(H, B, Max),
    % decays without a photon: the rest of the total rate, which is the lowest order's
    Val = fun(K, Row, C) -> element(C, Row) + case K of Quiet -> 1 - element(C, Hard); _ -> 0.0 end end,
    Rows = [{X, V, E, Val(K, Row, Up) / Val(K, Row, Down), K} || {K, {{X, Row}, {V, E}}} <- lists:enumerate(lists:zip(maps:get(H, S), Points))],
    io:format("~n## ~s~n~nDrawn: ~s; variable: ~s~n~n| bin centre | figure | error | PQCF | difference |~n|---|---|---|---|---|~n", [Name, ratio_text(R), var(H)]),
    [io:format("| ~.3f | ~.4f | ~s | ~.4f | ~ts |~n", [X, V, case E > 0 of true -> io_lib:format("~.4f", [E]); false -> "small" end, Q, sign(V - Q)]) || {X, V, E, Q, _} <- Rows],
    Sum = fun(F) -> Chi = [math:pow((V - F * Q) / E, 2) || {_, V, E, Q, K} <- Rows, E > 0.001, K =/= Quiet], {length(Chi), lists:sum([0.0 | Chi])} end,
    {N, C1} = Sum(1.0),
    [io:format("~nSum of (difference/error)^2: ~.1f for ~w bins~n", [C1, N]) || N > 1],
    Show = fun({0, _}) -> [8211]; ({1, _}) -> [8211]; ({_, C}) -> io_lib:format("~.1f", [C]) end,
    % PHOTOS in the W decay: one factor for all photons above the limit
    case B =:= w andalso (Up > 3 orelse Down > 3) of
        true ->
            L = [V / Q || {_, V, _, Q, K} <- Rows, K =/= Quiet], F = lists:sum(L) / length(L),
            io:format("~nMean of figure/PQCF without the bin of the decays without a photon: ~.4f, largest distance from it ~.4f~n", [F, lists:max([abs(X - F) || X <- L])]),
            {Name, H, [integer_to_list(N), Show({N, C1}), io_lib:format("~.4f", [F]), Show(Sum(F))]};
        false -> {Name, H, [integer_to_list(N), Show({N, C1}), [8211], [8211]]}
    end.

sign(X) when X < 0 -> io_lib:format("−~.4f", [-X]);
sign(X) -> io_lib:format("+~.4f", [X]).
