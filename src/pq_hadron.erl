%% Inclusive cross sections of p p with a W, Z or virtual W that a quark and an antiquark make: Z and W with a lepton pair, Higgs and Z or W, single top quarks
%% in the s channel. Lowest order and first order in alpha_s (MS-bar), with a grid of parton densities and integrals instead of events; no cuts except the least
%% mass of a lepton pair. Compared with https://arxiv.org/abs/1207.4400 and https://arxiv.org/abs/1301.3687.
%%
%% The gluons are attached to the incoming quarks only, so that the corrections are the coefficient functions of the Drell-Yan process. For the s channel this is
%% the part of the initial state; pq_top_hadron has the rest and the t channel.
-module(pq_hadron).
-export([parameters/1, alpha_s/2, process/2, luminosities/4, cross/2, pieces/3, points/2, fold/4, integral/4]).

-define(PI, 3.141592653589793).
-define(GEV2_PB, 3.8937937e8).
-export_type([process/0, luminosity/0]).
-type process() :: z | hz | {w | hw | top_s | top_b | top_d, 1 | -1}.
-type luminosity() :: fun((quarks | gluons, float()) -> float()).

%% pdf: grid of densities; info: the set's file with the table of alpha_s; mass: least mass of the lepton pair; the Fermi constant is the only coupling
-spec parameters(map()) -> map().
parameters(O) ->
    maps:merge(#{energy => 14000.0, gf => 1.16637e-5, mw => 80.399, mz => 91.1876, gw => 2.085, gz => 2.4952, mh => 120.0, mt => 172.9, vud => 0.9738, vus => 0.2272, vcd => 0.2271, vcs => 0.9730, mass => 20.0}, O).

%% cubic in log Q^2 through the four nodes around it in the table of the LHAPDF info file
-spec alpha_s(float(), file:filename()) -> float().
alpha_s(Mu, File) ->
    {ok, B} = file:read_file(File),
    Row = fun(K) -> {match, [X]} = re:run(B, K ++ ":\\s*\\[([^\\]]*)\\]", [{capture, all_but_first, list}]), [number(string:trim(Y)) || Y <- string:lexemes(X, ",")] end,
    lagrange(2 * math:log(Mu), lists:zip([2 * math:log(Q) || Q <- Row("AlphaS_Qs")], Row("AlphaS_Vals"))).

number(X) ->
    case string:to_float(X) of
        {error, _} -> {N, R} = string:to_integer(X), case R of "" -> float(N); [E | T] when E =:= $e; E =:= $E -> N * math:pow(10, list_to_integer(T)) end;
        {F, ""} -> F
    end.

lagrange(X, T) ->
    N = length([1 || {A, _} <- T, A =< X]), P = lists:sublist(T, max(1, min(N - 1, length(T) - 3)), 4),
    lists:sum([Y * lists:foldl(fun({B, _}, Ac) when B =:= A -> Ac; ({B, _}, Ac) -> Ac * (X - B) / (A - B) end, 1.0, P) || {A, Y} <- P]).

%% scale of the densities, least mass^2 of the final state, the resonance if there is one, and the parts [{[{Parton, Parton, Weight}], cross section(s) in GeV^-2}]
-spec process(process(), map()) -> #{scale := float(), least := float(), peak := none | {float(), float()}, parts := [{[{integer(), integer(), float()}], fun((float()) -> float())}]}.
process(Process, P) ->
    #{gf := Gf, mw := W, mz := Z, gw := Gw, gz := Gz, mh := H, mt := T, mass := M} = P, Sw = 1 - W * W / Z / Z, G4 = 32 * Gf * Gf * math:pow(W, 4),
    Mix = [{2, -1, maps:get(vud, P)}, {2, -3, maps:get(vus, P)}, {4, -1, maps:get(vcd, P)}, {4, -3, maps:get(vcs, P)}],
    Charged = fun(S, F) -> [{[{S * A, S * B, V * V} || {A, B, V} <- Mix], F}] end, Va = fun(Q, I) -> {2 * I - 4 * Q * Sw, 2 * I} end,
    Neutral = fun(F) -> [{[{I, -I, 1.0}], F(Va(Q, I3), Q)} || {I, Q, I3} <- [{2, 2 / 3, 0.5}, {4, 2 / 3, 0.5}, {1, -1 / 3, -0.5}, {3, -1 / 3, -0.5}, {5, -1 / 3, -0.5}]] end,
    Higgs = fun(Mv, C) -> fun(X) -> {A, B} = {Mv * Mv / X, H * H / X}, L = (1 - A - B) * (1 - A - B) - 4 * A * B, Gf * Gf * math:pow(Mv, 4) / (288 * ?PI * X) * C * math:sqrt(max(0.0, L)) * (L + 12 * A) / math:pow(1 - A, 2) end end,
    case Process of
        z -> Al = math:sqrt(2) * Gf * W * W * Sw / ?PI, {Vl, Ax} = Va(-1, -0.5), K = 1 / (16 * Sw * (1 - Sw)),
             F = fun({Vq, Aq}, Q) -> fun(X) -> D = X - Z * Z, De = D * D + Z * Z * Gz * Gz,
                     4 * ?PI * Al * Al / 9 / X * (Q * Q - 2 * Q * Vq * Vl * K * X * D / De + (Vq * Vq + Aq * Aq) * (Vl * Vl + Ax * Ax) * K * K * X * X / De) end end,
             #{scale => Z, least => M * M, peak => {Z, Gz}, parts => Neutral(F)};
        {w, S} -> F = fun(X) -> G4 * X / (576 * ?PI) / ((X - W * W) * (X - W * W) + W * W * Gw * Gw) end, #{scale => W, least => M * M, peak => {W, Gw}, parts => Charged(S, F)};
        hz -> #{scale => Z + H, least => (Z + H) * (Z + H), peak => none, parts => Neutral(fun({Vq, Aq}, _) -> Higgs(Z, Vq * Vq + Aq * Aq) end)};
        {hw, S} -> #{scale => W + H, least => (W + H) * (W + H), peak => none, parts => Charged(S, Higgs(W, 4.0))};
        {top_s, S} -> F = fun(X) -> L = X - T * T, G4 / (64 * ?PI * X * X) * L * L * (L / 3 + T * T / 2) / math:pow(X - W * W, 2) end,
                      #{scale => T, least => T * T, peak => none, parts => Charged(S, F)};
        %% t channel: b with u or c, b with anti-d or anti-s; V_tb = 1 and the rows and columns of the matrix summed
        {top_b, S} -> F = fun(X) -> L = X - T * T, G4 * L * L / (64 * ?PI * X * W * W * (L + W * W)) end,
                      #{scale => T, least => T * T, peak => none, parts => [{[{S * 5, S * U, lists:sum([V * V || {A, _, V} <- Mix, A =:= U])} || U <- [2, 4]], F}]};
        {top_d, S} -> F = fun(X) -> L = X - T * T, G4 / (64 * ?PI * X * X) * integral(fun(Y) -> E = math:exp(Y), U = T * T - X + W * W * (E - 1), U * (U - T * T) / (W * W * E) end, 0.0, math:log(1 + L / W / W), 2) end,
                      #{scale => T, least => T * T, peak => none, parts => [{[{S * 5, -S * D, lists:sum([V * V || {_, B, V} <- Mix, B =:= -D])} || D <- [1, 3]], F}]}
    end.

%% tau dL / dtau of the pairs (quarks), and of gluons with each member of a pair (gluons), for tau >= Least; its logarithm interpolated between nodes in log tau
-spec luminosities([{integer(), integer(), float()}], float(), float(), pq_pdf:set()) -> luminosity().
luminosities(Pairs, Mu, Least, Set) ->
    N = 90, L0 = math:log(Least), Ids = lists:usort(lists:append([[A, B] || {A, B, _} <- Pairs])), Gauss = pq_top_gluon:legendre(16),
    Node = fun(J) ->
        Half = -L0 * J / N / 2,
        Xs = [begin
                  Y = Half * ((2 * K + 1 + T) / 6 - 1), [F1, F2] = [maps:from_list([{I, pq_pdf:xf(I, min(X, 1.0), Mu, Set)} || I <- [21 | Ids]]) || X <- [math:exp(Y - Half), math:exp(-Y - Half)]],
                  Q = W * Half / 6, G = fun(M, I) -> maps:get(I, M) end, {G1, G2} = {G(F1, 21), G(F2, 21)},
                  {Q * lists:sum([C * (G(F1, A) * G(F2, B) + G(F1, B) * G(F2, A)) || {A, B, C} <- Pairs]), Q * lists:sum([C * (G1 * (G(F2, A) + G(F2, B)) + G2 * (G(F1, A) + G(F1, B))) || {A, B, C} <- Pairs])}
              end || K <- lists:seq(0, 5), {T, W} <- Gauss],
        {lists:sum([U || {U, _} <- Xs]), lists:sum([U || {_, U} <- Xs])}
    end,
    R = list_to_tuple([{0.0, 0.0} | pq_top_weak:spread(Node, lists:seq(1, N))]),
    fun(Kind, Tau) ->
        I = case Kind of quarks -> 1; gluons -> 2 end, P = N * math:log(Tau) / L0, K = max(1, min(N - 4, trunc(P) - 1)), Js = lists:seq(K, K + 4),
        math:exp(lists:sum([math:log(max(1.0e-60, element(I, element(J + 1, R)))) * lists:foldl(fun(M, Ac) when M =:= J -> Ac; (M, Ac) -> Ac * (P - M) / (J - M) end, 1.0, Js) || J <- Js]))
    end.

%% #{born => pb, quarks | gluons => first order in alpha_s with a quark and an antiquark | with a gluon in the initial state, delta => their sum; in parts of the
%% lowest order, alpha_s => at the scale}
-spec cross(process(), map()) -> #{atom() => float()}.
cross(Process, O) ->
    #{pdf := File, info := Info, energy := E} = P = parameters(O), #{scale := Mu, parts := Parts} = I = process(Process, P), As = alpha_s(Mu, Info), Set = pq_pdf:load(File), S = E * E, Pts = points(I, P),
    [B, Q, G] = [lists:sum(L) || L <- transpose(pq_top_weak:spread(fun({Pairs, F}) -> Lum = luminosities(Pairs, Mu, maps:get(least, I) / S, Set),
                    [lists:sum([W * F(T * S) * H(T, Lum) || {T, W} <- Pts]) || H <- [fun(T, L) -> L(quarks, T) end, fun(T, L) -> quarks(T, math:log(T * S / Mu / Mu), L) end, fun(T, L) -> gluons(T, math:log(T * S / Mu / Mu), L) end]] end, Parts))],
    U = As / 2 / ?PI / B, #{born => ?GEV2_PB * B, quarks => U * Q, gluons => U * G, delta => U * (Q + G), alpha_s => As}.

%% C_F [4 (log(1 - z) / (1 - z))_+ (1 + z^2) ...] with the luminosity, in units of alpha_s / (2 pi); L = log(M^2 / mu^2). z = tau^(v^3) for more nodes near 1
quarks(T, L, Lum) ->
    D = -math:log(T), B = Lum(quarks, T), L1 = math:log(1 - T),
    integral(fun(V) -> Z = math:exp(-D * V * V * V), Lg = math:log(1 - Z), 3 * V * V * D * Z * 8 / 3 / (1 - Z) * ((1 + Z * Z) * (2 * Lg - math:log(Z) + L) * Lum(quarks, T / Z) - 2 * (2 * Lg + L) * B) end, 0.0, 1.0, 3)
        + 4 / 3 * B * (4 * L1 * L1 + 4 * L1 * L + 3 * L + 2 * ?PI * ?PI / 3 - 8).
gluons(T, L, Lum) ->
    D = -math:log(T),
    integral(fun(V) -> Z = math:exp(-D * V * V), 2 * V * D * Z * ((Z * Z + (1 - Z) * (1 - Z)) * (math:log((1 - Z) * (1 - Z) / Z) + L) + 0.5 + 3 * Z - 3.5 * Z * Z) / 2 * Lum(gluons, T / Z) end, 0.0, 1.0, 3).

%% the first order in alpha_s in pb, cut into the pieces that SANC's integrator reports, for quarks of the mass Mq and gluons softer than omega times half the energy:
%% subtraction (id1), virtual and soft (id3), hard (id4), subtraction and process with a gluon (id5, id6). The sums do not depend on Mq and omega;
%% photons => {Q1^2 + Q2^2, alpha}: the subtraction for photons
-spec pieces(process(), #{mq := float(), omega := float(), photons => {float(), float()}}, map()) -> #{atom() => float()}.
pieces(Process, #{mq := Mq, omega := Om} = X, O) ->
    #{pdf := File, energy := E} = P = parameters(O), #{scale := Mu, parts := Parts} = I = process(Process, P), S = E * E, Set = pq_pdf:load(File), Pts = points(I, P), Lm = 2 * math:log(Mu / Mq),
    #{born := B, quarks := Q, gluons := G, alpha_s := As} = cross(Process, O),
    Kernel = fun(Z) -> (1 + Z * Z) / (1 - Z) * (Lm - 1 - 2 * math:log(1 - Z)) end,
    Sub = fun(T, L) -> D = -math:log(T), B0 = L(quarks, T), integral(fun(V) -> Z = math:exp(-D * V * V * V), 3 * V * V * D * Z * Kernel(Z) * (L(quarks, T / Z) - B0) end, 0.0, 1.0, 3) - B0 * integral(fun(V) -> T * Kernel(T * V) end, 0.0, 1.0, 1) end,
    Soft = fun(T, L) -> Lq = math:log(T * S / Mq / Mq), L(quarks, T) * (2 * (Lq - 1) * math:log(Om) + 1.5 * Lq - 2 + ?PI * ?PI / 3) end,
    Split = fun(T, L) -> D = -math:log(T), integral(fun(V) -> Z = math:exp(-D * V * V), V * D * Z * (Z * Z + (1 - Z) * (1 - Z)) * L(gluons, T / Z) end, 0.0, 1.0, 3) end,
    [A1, A3, A5] = [?GEV2_PB * lists:sum(L) || L <- transpose(pq_top_weak:spread(fun({Pairs, F}) -> Lum = luminosities(Pairs, Mu, maps:get(least, I) / S, Set), [lists:sum([W * F(T * S) * H(T, Lum) || {T, W} <- Pts]) || H <- [Sub, Soft, Split]] end, Parts))],
    C = As * 4 / 3 / ?PI, {I1, I3, I5} = {-C * A1, C * A3, -As / 2 / ?PI * Lm * A5}, {Q2, Al} = maps:get(photons, X, {0.0, 0.0}),
    #{id0 => B, id1 => I1, id3 => I3, id4 => B * Q - I1 - I3, id5 => I5, id6 => B * G - I5, photons => -Al / 2 / ?PI * Q2 * A1}.

%% [{tau, weight}] for the integral over log tau, dense at the resonance or at the least mass
-spec points(map(), map()) -> [{float(), float()}].
points(#{peak := none, least := Lo}, #{energy := E}) ->
    L = math:log(Lo / E / E), [{math:exp(L * (1 - V * V)), -W / 6 * V * L} || K <- lists:seq(0, 5), {T, W} <- pq_top_gluon:legendre(12), V <- [(K + (1 + T) / 2) / 6]];
points(#{peak := {M, G}, least := Lo}, #{energy := E}) ->
    A = fun(X) -> math:atan((X - M * M) / M / G) end, Ed = [Lo | [X || F <- [0.25, 0.8, 0.97, 1.03, 1.3, 4, 100], X <- [F * M * M], X > Lo, X < E * E]] ++ [E * E],
    [begin X = M * M + M * G * math:tan(A(X1) + (A(X2) - A(X1)) * (1 + T) / 2), {X / E / E, W / 2 * (A(X2) - A(X1)) * (math:pow(X - M * M, 2) + math:pow(M * G, 2)) / M / G / X} end
     || {X1, X2} <- lists:zip(lists:droplast(Ed), tl(Ed)), {T, W} <- pq_top_gluon:legendre(12)].

%% the lowest order in pb of a process with a factor H(sqrt(s)), and with gluons in place of one parton of its pairs when Kind is gluons
-spec fold(process(), quarks | gluons, fun((float()) -> float()), map()) -> float().
fold(Process, Kind, H, O) ->
    #{pdf := File, energy := E} = P = parameters(O), #{scale := Mu, least := Lo, parts := Parts} = I = process(Process, P), Set = pq_pdf:load(File),
    ?GEV2_PB * lists:sum([begin L = luminosities(Pairs, Mu, Lo / E / E, Set), lists:sum([W * F(T * E * E) * L(Kind, T) * H(E * math:sqrt(T)) || {T, W} <- points(I, P)]) end || {Pairs, F} <- Parts]).

%% Gauss-Legendre with 12 nodes in each of N parts
-spec integral(fun((float()) -> float()), float(), float(), pos_integer()) -> float().
integral(F, A, B, N) -> H = (B - A) / N, lists:sum([H / 2 * W * F(A + H * (K + (1 + T) / 2)) || K <- lists:seq(0, N - 1), {T, W} <- pq_top_gluon:legendre(12)]).

transpose([[] | _]) -> [];
transpose(L) -> [[hd(X) || X <- L] | transpose([tl(X) || X <- L])].
