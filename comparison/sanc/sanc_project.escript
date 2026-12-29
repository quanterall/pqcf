#!/usr/bin/env escript
%% Helicity amplitudes of B -> f fbar from their covariant form against arXiv:hep-ph/0209297 (https://arxiv.org/abs/hep-ph/0209297), the number of
%% independent amplitudes for H, Z and W, and the lowest-order widths of the Z boson that follow (pq_z_ff). Explicit spinors, boson at rest, f along z.
%% Run from the repository's root after rebar3 compile:   escript comparison/sanc/sanc_project.escript
-define(MZ, 91.1867).
-define(MW, 80.4514958).

main(_) ->
    true = code:add_patha("_build/default/lib/pq/ebin"),
    ok = io:setopts([{encoding, unicode}]),
    amplitudes(), ranks(), widths().

fermions() -> [{"neutrino", 0.0, 0.0, 0.5, 1}, {"muon", 0.10565839, -1.0, -0.5, 1}, {"tau", 1.77705, -1.0, -0.5, 1}, {"c quark", 1.5, 2 / 3, 0.5, 3}, {"b quark", 4.7, -1 / 3, -0.5, 3},
               {"heavy, 40 GeV", 40.0, 2 / 3, 0.5, 3}].
sw2() -> 1 - ?MW * ?MW / ?MZ / ?MZ.

%%% spinors in the chiral representation; the antifermion has the opposite momentum. Helicities 1, -1

u(M1, P, H) -> E = math:sqrt(P * P + M1 * M1), {A, B} = {rt(E - H * P), rt(E + H * P)}, spinor(H, A, B).
v(M2, P, H) -> E = math:sqrt(P * P + M2 * M2), {A, B} = {rt(E + H * P), -rt(E - H * P)}, spinor(H, A, B).
spinor(1, A, B) -> {{A, 0.0}, {B, 0.0}};
spinor(-1, A, B) -> {{0.0, A}, {0.0, B}}.
rt(X) -> math:sqrt(max(X, 0.0)).

%% left (1 + gamma5 of the paper) and right current for a boson of spin L along z: the components that the polarisation vector picks, all real
current({{U1, U2}, {U3, U4}}, {{V1, V2}, {V3, V4}}, L) ->
    case L of
        0 -> {U1 * V1 - U2 * V2, -(U3 * V3 - U4 * V4)};
        1 -> {-math:sqrt(2) * U1 * V2, math:sqrt(2) * U3 * V4};
        -1 -> {math:sqrt(2) * U2 * V1, -math:sqrt(2) * U4 * V3}
    end.
%% ubar v for the left and the right projection
scalar({{U1, U2}, {U3, U4}}, {{V1, V2}, {V3, V4}}) -> {U3 * V1 + U4 * V2, U1 * V3 + U2 * V4}.

momentum(M, A, B) -> math:sqrt((M * M - (A + B) * (A + B)) * (M * M - (A - B) * (A - B))) / 2 / M.

%% Z: gamma_mu gamma_6 a FL + gamma_mu d FQ + m D_mu a FD, in units of g/(2 cw)
z_amplitude(M, Mf, A, D, {Fl, Fq, Fd}, {L, H1, H2}) ->
    P = momentum(M, Mf, Mf), {U, V} = {u(Mf, P, H1), v(Mf, P, H2)}, {Cl, Cr} = current(U, V, L), {S1, S2} = scalar(U, V),
    Dipole = case L of 0 -> 2 * P * Mf * (S1 + S2) * A * Fd; _ -> 0.0 end,
    Cl * (2 * A * Fl + D * Fq) + Cr * D * Fq + Dipole.

helicities() -> [{0, 1, 1}, {0, -1, -1}, {1, 1, -1}, {-1, -1, 1}].

%% the printed ones, in the same units
printed(M, Mf, A, D, {Fl, Fq, Fd}, {L, H1, _}) ->
    B = math:sqrt(1 - 4 * Mf * Mf / M / M),
    case L of 0 -> 2 * Mf * (A * Fl + D * Fq + 0.5 * A * B * B * M * M * Fd); _ -> math:sqrt(2) * M * (A * (1 - H1 * B) * Fl + D * Fq) end.

s(X) -> [case C of $- -> 8722; _ -> C end || C <- lists:flatten(X)].
f(X, D) -> s(io_lib:format("~.*f", [D, X + 0.0])).
hel({L, A, B}) -> G = fun(1) -> "+"; (-1) -> [8722]; (0) -> "0" end, [G(L), G(A), G(B)].

amplitudes() ->
    F = {1.1, 0.7, 3.0e-4},
    io:format("# Amplitudes of arXiv:hep-ph/0209297~n~n## Helicity amplitudes of Z~n~nUnits g/(2 cw) and GeV; form factors FL = 1.1, FQ = 0.7, FD = 0.0003 GeV^-2~n~n"),
    io:format("| fermion | helicities | printed | from the covariant form | relative difference of the sizes |~n|---|---|---|---|---|~n"),
    [begin
         D = -2 * Q * sw2(), {X, Y} = {printed(?MZ, Mf, I, D, F, H), z_amplitude(?MZ, Mf, I, D, F, H)},
         io:format("| ~s | ~ts | ~ts | ~ts | ~s |~n", [N, hel(H), f(X, 6), f(Y, 6), case abs(abs(X) - abs(Y)) =< 1.0e-13 * max(abs(X), 1.0) of true -> "< 1e-13"; false -> io_lib:format("~.1f", [abs(Y / X)]) end])
     end || {N, Mf, Q, I, _} <- fermions(), Mf > 1, H <- helicities()].

%% how many amplitudes are independent: the rank of the map from the form factors to all helicity amplitudes
ranks() ->
    All = [{L, A, B} || L <- [0, 1, -1], A <- [1, -1], B <- [1, -1]],
    One = fun(K, N) -> [case I of K -> 1.0; _ -> 0.0 end || I <- lists:seq(1, N)] end,
    Z = [[z_amplitude(?MZ, 4.7, 1.0, 1.0, list_to_tuple(One(K, 3)), H) || H <- All] || K <- [1, 2, 3]],
    {Mu, Md} = {40.0, 4.7}, P = momentum(?MW, Mu, Md),
    W = [[begin
              {U, V} = {u(Mu, P, A), v(Md, P, B)}, {Cl, Cr} = current(U, V, L), {S1, S2} = scalar(U, V), D = case L of 0 -> 2 * P; _ -> 0.0 end,
              lists:nth(K, [Cl, Cr, Mu * D * S1, Md * D * S2])
          end || {L, A, B} <- All] || K <- [1, 2, 3, 4]],
    Ph = momentum(120.0, 4.7, 4.7), Hi = [[begin {S1, S2} = scalar(u(4.7, Ph, A), v(4.7, Ph, B)), S1 + S2 end || A <- [1, -1], B <- [1, -1]]],
    NonZero = fun(Rows) -> length([x || C <- lists:seq(1, length(hd(Rows))), lists:any(fun(R) -> abs(lists:nth(C, R)) > 1.0e-9 end, Rows)]) end,
    io:format("~n## Independent amplitudes~n~n| decay | form factors | amplitudes that are not zero | independent | printed |~n|---|---|---|---|---|~n"),
    [io:format("| ~s | ~w | ~w | ~w | ~w |~n", [N, length(R), NonZero(R), rank(R), Q]) || {N, R, Q} <- [{"H -> f f", Hi, 1}, {"Z -> f f", Z, 3}, {"W -> u d", W, 4}]].

rank([]) -> 0;
rank([[] | _]) -> 0;
rank(Rows) ->
    [Pivot | Rest] = lists:sort(fun(A, B) -> abs(hd(A)) >= abs(hd(B)) end, Rows),
    case abs(hd(Pivot)) > 1.0e-9 of
        false -> rank([tl(R) || R <- Rows]);
        true -> 1 + rank([[X - Y * hd(R) / hd(Pivot) || {X, Y} <- lists:zip(tl(R), tl(Pivot))] || R <- Rest])
    end.

widths() ->
    Al = 1 / 137.03599976, G2 = 4 * math:pi() * Al / sw2(),
    io:format("~n## Lowest-order widths~n~n| fermion | from the amplitudes, MeV | pq_z_ff, MeV |~n|---|---|---|~n"),
    [begin
         D = -2 * Q * sw2(), P = momentum(?MZ, Mf, Mf),
         Sum = lists:sum([math:pow(printed(?MZ, Mf, I, D, {1.0, 1.0, 0.0}, H), 2) || H <- helicities()]),
         W = Nc * G2 / 4 / (1 - sw2()) * Sum / 3 * P / (8 * math:pi() * ?MZ * ?MZ),
         R = case Mf =:= 0.0 orelse N =:= "c quark" of
                 true -> [8211];
                 false -> #{born := B} = pq_z_ff:weak(#{f => atom(N), mw => ?MW, mz => ?MZ, alpha => Al}), f(1000 * B, 4)
             end,
         io:format("| ~s | ~s | ~ts |~n", [N, f(1000 * W, 4), R])
     end || {N, Mf, Q, I, Nc} <- fermions(), N =/= "heavy, 40 GeV"].

atom("muon") -> mu; atom("tau") -> tau; atom("b quark") -> b.
