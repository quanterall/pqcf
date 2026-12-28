#!/usr/bin/env escript
%% Photons from the leptons of Z and W bosons at 7 TeV against the curves of SANC in https://arxiv.org/abs/1212.6783
%%   rebar3 compile && escript comparison/sanc/photos.escript Grid [Part]
%% Grid: the file cteq6l1_0000.dat of https://lhapdfsets.web.cern.ch/current/cteq6l1.tar.gz
%% Part: z_mu, z_el, z_calo, w_mu, w_el, w_calo, cutoff, scan_z, scan_w or all (default). Needs the Rust library.
main([Grid | Args]) ->
    ok = io:setopts([{encoding, unicode}]),
    [code:add_patha(D) || D <- filelib:wildcard("_build/default/lib/*/ebin")],
    [begin {ok, M, Bin} = compile:file(filename:join(filename:dirname(escript:script_name()), F), [binary]), {module, M} = code:load_binary(M, "", Bin) end || F <- ["sanc", "photos_published"]],
    Part = case Args of [P | _] -> P; [] -> "all" end, All = ["z_mu", "z_el", "z_calo", "w_mu", "w_el", "w_calo", "cutoff", "scan_z", "scan_w"],
    lists:member(Part, ["all" | All]) orelse begin io:format("parts: ~ts~n", [lists:join(", ", All)]), halt(1) end,
    [part(X, Grid) || X <- All, Part =:= "all" orelse Part =:= X];
main([]) -> io:format("usage: photos.escript cteq6l1_0000.dat [Part]~n"), halt(1).

f(X, D) -> [case X < 0 of true -> "−"; false -> "" end, sanc:f(abs(X), D)].
%% the cut-off is not in the paper; these values describe its curves, see the parts scan_z and scan_w
run({B, L, T}, Grid, O) ->
    pq_dy_fsr:corrections(maps:merge(#{boson => B, ml => case L of mu -> 0.10566; el -> 0.511e-3 end, cone => case T of bare -> 0.0; calo -> 0.1 end, pdf => Grid,
                                       cut => case {B, L, T} of {z, _, _} -> 3.0e-3; {w, el, bare} -> 1.0e-3; _ -> 1.0e-5 end, points => case B of z -> 2000000; w -> 3000000 end}, O)).

part("cutoff", Grid) ->
    [{C0, R0} | Rest] = photos_published:cutoff(), Mass = fun(C) -> maps:get(mass, run({z, mu, bare}, Grid, #{cut => C})) end, M0 = Mass(C0),
    Cols = [{C, [{(1 + D) / (1 + D0) - 1, math:sqrt(E * E + E0 * E0) / (1 + D0), P / P0 - 1} || {{{_, D0, E0}, {_, D, E}}, {P0, P}} <- lists:zip(lists:zip(M0, Mass(C)), lists:zip(R0, R))]} || {C, R} <- Rest],
    sanc:table("Change of the mass distribution of Z → μ μ with the cut-off, relative to 0.003, per cent",
        ["mass, GeV" | lists:append([[["cut-off ", label(C)], "error", "paper"] || {C, _} <- Cols])],
        [[f(X, 1) | lists:append([[f(100 * V, 2), f(100 * E, 2), f(100 * P, 2)] || {_, L} <- Cols, {V, E, P} <- [lists:nth(J, L)]])] || {J, {X, _, _}} <- lists:enumerate(M0)]);
part("scan_" ++ [B], Grid) ->
    Boson = case B of $z -> z; $w -> w end, Cuts = [3.0e-3, 1.0e-3, 1.0e-4, 1.0e-5],
    sanc:table(io_lib:format("~ts: χ² per bin of the curves in mass and in pT for four cut-offs", [string:uppercase([B])]), ["leptons" | [label(C) || C <- Cuts]],
        [[case {L, T} of {mu, _} -> "muons"; {_, bare} -> "electrons"; _ -> "electrons, combined" end
          | [begin H = run({Boson, L, T}, Grid, #{cut => C, points => 1000000}),
                   lists:join(", ", [begin {P, U} = photos_published:curve({Boson, L, T}, O), f(chi2(maps:get(O, H), P, U), 1) end || O <- [mass, transverse]]) end || C <- Cuts]]
         || {L, T} <- [{mu, bare}, {el, bare}, {el, calo}]]);
part(Name, Grid) ->
    Case = maps:get(Name, #{"z_mu" => {z, mu, bare}, "z_el" => {z, el, bare}, "z_calo" => {z, el, calo}, "w_mu" => {w, mu, bare}, "w_el" => {w, el, bare}, "w_calo" => {w, el, calo}}),
    #{mass := M, transverse := T} = run(Case, Grid, #{}), {Pm, Um} = photos_published:curve(Case, mass), {Pt, Ut} = photos_published:curve(Case, transverse),
    {Text, Mt} = case Case of {z, _, _} -> {"Z → ", "mass, GeV"}; _ -> {"W → ", "transverse mass, GeV"} end,
    Full = [Text, case Case of {z, mu, _} -> "μ μ"; {z, el, _} -> "e e"; {w, mu, _} -> "μ ν"; _ -> "e ν" end, case element(3, Case) of calo -> ", electron and near photon combined"; bare -> "" end],
    sanc:table([Full, ": correction in per cent"], [Mt, "PQCF", "error", "paper", "pT, GeV", "PQCF", "error", "paper"],
        [[f(X, 1), f(100 * A, 2), f(100 * Ea, 2), f(Pa, 2), f(Y, 1), f(100 * B, 2), f(100 * Eb, 2), f(Pb, 2)] || {{{X, A, Ea}, Pa}, {{Y, B, Eb}, Pb}} <- lists:zip(lists:zip(M, Pm), lists:zip(T, Pt))]),
    sanc:table([Full, ": agreement over 40 bins"], ["curve", "PQCF / paper", "mean difference", "mean error", "χ² per bin", "largest difference in errors"], [agree("mass", M, Pm, Um), agree("pT", T, Pt, Ut)]).

%% factor that brings our curve to the paper's, both differences without sign; half a unit of the drawing is added to the error
agree(Name, H, P, U) ->
    L = [{100 * V, 100 * E, math:sqrt(1.0e4 * E * E + U * U / 4), X} || {{_, V, E}, X} <- lists:zip(H, P)], N = length(L),
    S = lists:sum([V * V / W / W || {V, _, W, _} <- L]) / lists:sum([V * X / W / W || {V, _, W, X} <- L]), Pull = [abs(V - X) / W || {V, _, W, X} <- L],
    [Name, f(S, 4), f(lists:sum([abs(V - X) || {V, _, _, X} <- L]) / N, 3), f(lists:sum([E || {_, E, _, _} <- L]) / N, 3), f(lists:sum([Q * Q || Q <- Pull]) / N, 2), f(lists:max(Pull), 1)].
label(C) -> E = floor(math:log10(C) + 1.0e-9), io_lib:format("~be~b", [round(C / math:pow(10, E)), E]).
chi2(H, P, U) -> lists:sum([math:pow(100 * V - X, 2) / (1.0e4 * E * E + U * U / 4) || {{_, V, E}, X} <- lists:zip(H, P)]) / length(P).
