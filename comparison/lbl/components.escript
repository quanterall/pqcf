#!/usr/bin/env escript
%% The polarisation components of gamma gamma -> gamma Z and Z Z at fixed photon energy against published curves
%% (README.md here; the points read from the figures are in curves.config). Seconds in all.
%%   rebar3 compile && escript comparison/lbl/components.escript             a line per curve
%%   escript comparison/lbl/components.escript points                        every point
%% Curves: sanc_az, arXiv:1212.3105, figs. 4 and 5 (by loop and by the Z's polarisation); sanc_zz, arXiv:1709.05978, figs.
%% 1 to 4 (the black lines); gounaris_az, hep-ph/9904450, figs. 4a to 4f, and gounaris_az_long, figs. 5a to 5c (Z_L only);
%% gounaris_zz, hep-ph/9909243, figs. 6a to 6f. All integrated over 30 < theta* < 150 degrees.
-mode(compile).

main(Args) ->
    Dir = filename:dirname(escript:script_name()),
    true = code:add_patha(filename:join([Dir, "..", "..", "_build", "default", "lib", "pq", "ebin"])),
    {ok, Curves} = file:consult(filename:join(Dir, "curves.config")),
    io:format("| curve | points | largest difference / the curve's maximum | mean PQCF / published |~n| --- | --- | --- | --- |~n"),
    [curve(Key, Points, Args) || {Key, Points} <- Curves],
    ok.

curve(Key, Points, Args) ->
    Rows = [{E, V, value(Key, E)} || {E, V} <- Points],
    Max = lists:max([abs(V) || {_, V, _} <- Rows]),
    io:format("| ~ts | ~b | ~.2f % | ~.4f |~n",
              [name(Key), length(Rows), 100 * lists:max([abs(P - V) || {_, V, P} <- Rows]) / Max,
               lists:sum([P * V || {_, V, P} <- Rows]) / lists:sum([V * V || {_, V, _} <- Rows])]),
    Args =:= ["points"] andalso [io:format("    ~7.1f GeV  published ~12.5e  PQCF ~12.5e fb~n", [E, V, P]) || {E, V, P} <- Rows].

name(Key) -> lists:join(" ", [atom_to_list(X) || X <- tuple_to_list(Key)]).

%% sin^2 theta_W = 1 - MW^2/MZ^2. SANC's input is the one arXiv:1212.3105 states. The other papers do not state theirs:
%% MW and alpha = 1/128 are taken over, the top is at 175 GeV and the Higgs, as they say, at 100 GeV
parameters(sanc) ->
    L = 0.1, U = 2 / 3, D = 1 / 3,
    #{alpha => 1 / 128, mw => 80.22, mz => 91.173, mh => 125.0,
      fermions => [{L, 1, 1.0}, {L, 1, 1.0}, {L, 1, 1.0}, {L, 3, U}, {L, 3, D}, {L, 3, U}, {L, 3, D}, {120.0, 3, U}, {5.0, 3, D}]};
parameters(gounaris) ->
    P = pq_lbl:parameters(),
    P#{alpha => 1 / 128, mw => 80.22, mz => 91.187, mh => 100.0,
       fermions => [case F of {173.8, N, Q} -> {175.0, N, Q}; _ -> F end || F <- maps:get(fermions, P)]}.

value({sanc_az, H, Loop, Z}, E) ->
    P = parameters(sanc),
    Par = case Loop of fermion -> P#{sw2 => 1 - math:pow(80.22 / 91.173, 2), mw => none}; w -> P#{fermions => []}; sum -> P end,
    Keys = case {H, Z} of
               {pp, long} -> [ppp0, ppm0]; {pp, trans} -> [pppp, pppm, ppmp, ppmm];
               {pm, long} -> [pmp0, pmm0]; {pm, trans} -> [pmpp, pmpm, pmmp, pmmm]
           end,
    % one helicity of the photons: twice the weight of the average over them
    integral(fun(C) -> {A, N} = az(E * E, C, Par), 2 * N * lists:sum([sq(maps:get(K, A)) || K <- Keys]) end);
value({gounaris_az_long, S}, E) ->
    integral(fun(C) ->
                     {#{ppp0 := A, ppm0 := B, pmp0 := P, pmm0 := M}, N} = az(E * E, C, parameters(gounaris)),
                     PP = sq(A) + sq(B), PM = sq(P) + sq(M),
                     N * case S of s0 -> PP + PM; s22 -> PP - PM; s33 -> -2 * re(P, M) end
             end);
value({Set, S}, E) ->
    {Mod, Par} = case Set of
                     sanc_zz -> {pq_lbl_zz, parameters(sanc)};
                     gounaris_zz -> {pq_lbl_zz, parameters(gounaris)};
                     gounaris_az -> {pq_lbl_z, parameters(gounaris)}
                 end,
    integral(fun(C) -> maps:get(S, Mod:cross_sections(E * E, C, Par)) end).

%% the gamma Z amplitudes, and the factor in dsigma/dcos theta* for unpolarised photons
az(S, C, #{mz := Mz} = Par) ->
    Beta = 1 - Mz * Mz / S,
    {pq_lbl_z:amplitudes(S, -S * Beta * (1 - C) / 2, Par), 3.8937937e11 * Beta / (64 * math:pi() * S)}.

sq(A) -> re(A, A).
re({A, B}, {C, D}) -> A * C + B * D.

%% over |cos theta*| < cos 30 degrees; 16 Gauss-Legendre nodes, the integrands are smooth
integral(F) ->
    Cm = math:cos(math:pi() / 6),
    Cm * lists:sum([W * F(Cm * X) || {X, W} <- gauss(16)]).

gauss(N) ->
    [begin
         X = lists:foldl(fun(_, Y) -> {P, D} = legendre(N, Y), Y - P / D end, math:cos(math:pi() * (I - 0.25) / (N + 0.5)), [1, 2, 3, 4, 5, 6]),
         {_, D} = legendre(N, X),
         {X, 2 / ((1 - X * X) * D * D)}
     end || I <- lists:seq(1, N)].
legendre(N, X) ->
    {P, Q} = lists:foldl(fun(K, {A, B}) -> {((2 * K - 1) * X * A - (K - 1) * B) / K, A} end, {X, 1.0}, lists:seq(2, N)),
    {P, N * (X * P - Q) / (X * X - 1)}.
