%% Single top quarks in p p collisions, s and t channel, at the first order in alpha_s and in alpha, inclusive. Compared with https://arxiv.org/abs/1207.4400 and
%% https://arxiv.org/abs/1301.3687.
%%
%% The corrections for quarks at fixed energies (pq_top_gluon, pq_single_top) and those with an incoming gluon (the loop gt.rs) are tabulated over the energy in
%% parts of the lowest order, all with MS-bar densities at the top quark's mass, and folded with the luminosities of pq_hadron. The gluon of the t channel is
%%   top:   g u -> t bbar d and g dbar -> t bbar ubar, the gluon gives the b quark at the top quark's line,
%%   light: g b -> t d ubar, it gives u or dbar at the other line.
%% g b -> t d ubar contains no resonance; g u -> t bbar d interferes with nothing at this order (the s channel has another colour structure).
-module(pq_top_hadron).
-export([energies/0, table/2, corrections/3, electroweak/3, at/2]).

-define(PI, 3.141592653589793).
-define(GEV2_PB, 3.8937937e8).
-type table() :: [{float(), float(), float()}].   % sqrt(s), correction, error

%% sqrt(s) in GeV
-spec energies() -> [float()].
energies() -> [174.0, 178.0, 185.0, 195.0, 210.0, 235.0, 270.0, 320.0, 390.0, 500.0, 680.0, 950.0, 1400.0, 2200.0, 3600.0, 6500.0, 14000.0].

%% quarks_bu, quarks_bd: b u -> t d, b dbar -> t ubar; final: gluons from the t bbar pair of the s channel; gluon_u, gluon_d: at the top line, gluon_b: at the light
%% line; ew_s, ew_bu, ew_bd: photons and weak bosons in the scheme with alpha(0). Options: those of pq_hadron, alpha_s, points, copies, seed, energies
-spec table(atom(), map()) -> table().
table(Kind, O) ->
    #{mt := Mt, mw := W, mz := Z, gw := Gw} = P = parameters(O), Es = maps:get(energies, P, energies()),
    Common = #{mw => W, mz => Z, gw => Gw, mt => Mt, mu_f => Mt}, Qcd = Common#{alpha_s => maps:get(alpha_s, P), mb => 0.3, m1 => 0.05, m2 => 0.05, points => maps:get(points, P), copies => maps:get(copies, P), seed => maps:get(seed, P)},
    F = case Kind of
        final -> fun(E) -> {maps:get(final, pq_top_gluon:cross(Qcd#{rs => E})), 0.0} end;
        _ when Kind =:= quarks_bu; Kind =:= quarks_bd ->
            fun(E) -> R = pq_top_gluon:exchange(Qcd#{process => case Kind of quarks_bu -> bu; _ -> bd end, rs => E, cut => 1.0e-4 * (E - Mt)}), {maps:get(msbar, R), maps:get(error, R)} end;
        _ when Kind =:= gluon_u; Kind =:= gluon_d; Kind =:= gluon_b -> fun(E) -> gluon(Kind, E, P) end;
        _ -> Pr = case Kind of ew_s -> s; ew_bu -> bu; ew_bd -> bd end, Ew = maps:with([mh, mb, mc, ms, mu, md, me, mmu, mtau], P),
             fun(E) -> R = pq_single_top:correction(maps:merge(Ew, Common#{process => Pr, rs => E, alpha => maps:get(alpha0, P)})), {maps:get(msbar, R), maps:get(error, R)} end
    end,
    [begin {V, D} = F(E), {E, V, D} end || E <- Es].

parameters(O) ->
    maps:merge(maps:merge(pq_hadron:parameters(#{}), #{mb => 4.67, mc => 1.2, ms => 0.15, mu => 0.066, md => 0.066, me => 0.51099891e-3, mmu => 0.105658367, mtau => 1.77682, alpha0 => 1 / 137.035999679,
                                                       alpha_s => 0.1076, mq => 0.1, points => 200000, copies => 8, seed => 1}), O).

%% the process with a gluon less alpha_s / (2 pi) log(mu^2 / mq^2) int dz (z^2 + (1 - z)^2) / 2 sigma(z s) of the processes behind the splitting, over the lowest
%% order of b u -> t d at s
gluon(Kind, E, #{mt := Mt, mq := Mq, mw := W, gf := Gf, alpha_s := As, points := N, copies := C, seed := Seed} = P) ->
    S = E * E, G4 = 32 * Gf * Gf * math:pow(W, 4), Self = self(), {No, Behind} = case Kind of gluon_u -> {0, [top_b]}; gluon_d -> {1, [top_d]}; gluon_b -> {2, [top_b, top_d]} end,
    Sigma = fun(K) -> #{parts := [{_, F}]} = pq_hadron:process({K, 1}, P), F end, Fs = [Sigma(K) || K <- Behind],
    Pids = [spawn_link(fun() -> _ = rand:seed(exsss, {Seed, J, 1207}), {ok, {V, _}} = pq_nif:top_from_gluon_sum(No, [E, Mt, Mq, W, G4 * As], [rand:uniform() || _ <- [1, 2, 3, 4]], N), Self ! {self(), V / N} end) || J <- lists:seq(1, C)],
    {V, D} = pq_top_gluon:stat([receive {Pid, X} -> X end || Pid <- Pids]), Lo = ?GEV2_PB * (Sigma(top_b))(S),
    Sub = As / 2 / ?PI * 2 * math:log(Mt / Mq) * ?GEV2_PB * pq_hadron:integral(fun(Z) -> (Z * Z + (1 - Z) * (1 - Z)) / 2 * lists:sum([F(Z * S) || F <- Fs]) end, Mt * Mt / S, 1.0, 4),
    {(V - Sub) / Lo, D / Lo}.

%% a table at sqrt(s) = E: cubic in log(s - mt^2)
-spec at(table(), float()) -> fun((float()) -> float()).
at(Table, Mt) ->
    Y = fun(E) -> math:log(max(1.0e-9, E * E - Mt * Mt)) end, T = [{Y(E), V} || {E, V, _} <- Table], {First, _} = hd(T),
    fun(E) ->
        X = max(First - 1, Y(E)), N = length([1 || {A, _} <- T, A =< X]), P = lists:sublist(T, max(1, min(N - 1, length(T) - 3)), 4),
        lists:sum([V * lists:foldl(fun({B, _}, Ac) when B =:= A -> Ac; ({B, _}, Ac) -> Ac * (X - B) / (A - B) end, 1.0, P) || {A, V} <- P])
    end.

%% corrections of order alpha_s in parts of the lowest order, for top (1) or antitop quarks (-1); Tables: Kind => table/2
-spec corrections(s | t, 1 | -1, map()) -> #{atom() => float()}.
corrections(s, S, #{tables := T} = O) ->
    #{born := B, delta := I, quarks := Q, gluons := G} = pq_hadron:cross({top_s, S}, O), #{mt := Mt} = parameters(O),
    F = pq_hadron:fold({top_s, S}, quarks, at(maps:get(final, T), Mt), O) / B, #{born => B, initial => I, initial_quarks => Q, initial_gluons => G, final => F, delta => I + F};
corrections(t, S, #{tables := T} = O) ->
    #{mt := Mt} = P = parameters(O), One = fun(_) -> 1.0 end, H = fun(K) -> at(maps:get(K, T), Mt) end, Fold = fun(Pr, K) -> pq_hadron:fold({Pr, S}, quarks, K, O) end,
    B = Fold(top_b, One) + Fold(top_d, One), Q = Fold(top_b, H(quarks_bu)) + Fold(top_d, H(quarks_bd)),
    %% the tables are in parts of b u: a gluon with each light parton at the top line, with b at the light line for both rows of the matrix
    #{parts := [{Up, F}]} = pq_hadron:process({top_b, S}, P), #{parts := [{Down, _}]} = pq_hadron:process({top_d, S}, P), Rows = lists:sum([V || {_, _, V} <- Up]),
    Gl = fun(Pairs, K) -> with_gluon(Pairs, F, H(K), O) end,
    Top = Gl([{I, I, V / 2} || {_, I, V} <- Up], gluon_u) + Gl([{I, I, V / 2} || {_, I, V} <- Down], gluon_d), Light = Gl([{5 * S, 5 * S, Rows / 2}], gluon_b),
    #{born => B, quarks => Q / B, top => Top / B, light => Light / B, delta => (Q + Top + Light) / B}.

%% gluons with the partons I of [{I, I, Weight / 2}]
with_gluon(Pairs, F, H, O) ->
    #{pdf := File, energy := E, mt := Mt} = P = parameters(O), S = E * E, Least = Mt * Mt / S, L = pq_hadron:luminosities(Pairs, Mt, Least, pq_pdf:load(File)),
    ?GEV2_PB * lists:sum([W * F(T * S) * L(gluons, T) * H(E * math:sqrt(T)) || {T, W} <- pq_hadron:points(#{peak => none, least => Mt * Mt}, P)]).

%% corrections of order alpha in parts of the lowest order: alpha with alpha(0), gmu with the Fermi constant as input
-spec electroweak(s | t, 1 | -1, map()) -> #{atom() => float()}.
electroweak(Channel, S, #{tables := T} = O) ->
    #{mt := Mt} = P = parameters(O), Shift = 2 * maps:get(alpha0, P) / 4 / ?PI * element(2, pq_ew:delta_r(pq_ew:model(maps:with([mw, mz, mh, mt, mb, mc, ms, mu, md, me, mmu, mtau], P)))),
    Parts = case Channel of s -> [{top_s, ew_s}]; t -> [{top_b, ew_bu}, {top_d, ew_bd}] end, Fold = fun(Pr, K) -> pq_hadron:fold({Pr, S}, quarks, K, O) end,
    B = lists:sum([Fold(Pr, fun(_) -> 1.0 end) || {Pr, _} <- Parts]), D = lists:sum([Fold(Pr, at(maps:get(K, T), Mt)) || {Pr, K} <- Parts]) / B,
    #{born => B, alpha => D, gmu => D - Shift}.
