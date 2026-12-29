%% p p or p antip -> gamma, Z -> l- l+ with the complete one-loop electroweak correction, cuts and real parton densities, as in
%% https://arxiv.org/abs/2207.04332: loop diagrams, virtual, soft and hard photons of the quarks, of the leptons and between them. The photons collinear to the
%% quarks are absorbed in the densities in the MS-bar scheme; the quark mass mq drops out. A photon is not recombined with a lepton.
%%
%% The parts that depend on the angle are tabulated from pq_dy_nc; the event loop is in Rust (native/pq_nif/src/zpp.rs).
%% The top quark in the loops of b quarks is not included: a b quark is a massless d quark here.
-module(pq_dy_z).
-export([parameters/1, energies/1, tables/1, densities/1, run/1]).

-define(PI, 3.141592653589793).
-define(GEV2_PB, 3.8937937e8).

%% options as in pq_dy_gq (mass: least mass of the pair, pt and eta: cuts on l+ and l-, scale, beams, bins and limits of the histograms) and the input of
%% pq_dy_nc; alpha0: 1 / 137; cut: photons softer than this times sqrt(s) / 2 are soft; angles: even number of nodes of the tables;
%% factorization: msbar or dis, of the quarks' photons
-spec parameters(map()) -> map().
parameters(O) ->
    maps:merge(maps:merge(maps:without([alpha, boson], pq_dy_gq:parameters(#{})), #{mh => 150.0, mt => 174.17, mb => 4.5, mc => 1.55, ms => 0.15, mu => 0.066, md => 0.066, me => 0.51099892e-3, mmu => 0.105658369,
                 mtau => 1.77699, alpha0 => 1 / 137.03599911, scale => pair, mq => 0.7, factorization => msbar, cut => 1.0e-4, angles => 8, points => 200000}), O).

%% the energies of the tables in GeV, and the greatest cosine that the cuts allow at an energy
-spec energies(map()) -> {[float()], fun((float()) -> float())}.
energies(O) ->
    #{pt := {P1, P2}, mass := M0, energy := E, mz := Mz} = parameters(O), Pt = max(P1, P2), Lo = max(M0, 2.0005 * Pt),
    {[M || M <- lists:usort([Lo * math:pow(2.0, J / 6) || J <- lists:seq(0, 17)] ++ [Mz + D || D <- [-16.0, -11.0, -7.0, -4.5, -3.0, -2.0, -1.3, -0.7, -0.2, 0.3, 0.8, 1.4, 2.0, 3.0, 4.5, 7.0, 11.0, 16.0]]
                                          ++ [155.0, 160.0, 164.0, 170.0, 178.0] ++ [500 * math:pow(E / 500, J / 7) || J <- lists:seq(0, 7)]), M >= Lo],
     fun(M) -> math:sqrt(max(1.0e-6, 1 - 4 * Pt * Pt / M / M)) end}.

%% {log sqrt(s), [weak correction for up, down], [virtual and soft photons between the pairs]}, each at the Chebyshev nodes of the cosine over its greatest value
-spec tables(map()) -> {[float()], [[[float()]]], [[[float()]]]}.
tables(O) ->
    #{angles := N, cut := Cut} = P = parameters(O), {Ms, Greatest} = energies(P),
    Cs = [math:cos((J + 0.5) * ?PI / N) || J <- lists:seq(0, N - 1)], In = maps:with([gf, alpha0, mw, mz, gz, mh, mt, mb, mc, ms, mu, md, me, mmu, mtau], P),
    One = fun(M) ->
        Cm = Greatest(M), Co = [Cm * C || C <- Cs, C > 0], I = In#{rs => M, pair => 1.0, cut => Cut, cosines => Co}, B = pq_dy_nc:boxes(I#{nodes => Co}),
        [lists:reverse(lists:keysort(1, pq_dy_nc:angular(I#{quark => Q, boxes => B}))) || Q <- [up, down]] end,
    All = [One(M) || M <- Ms], Of = fun(K, J) -> [[element(J, X) || X <- lists:nth(K, R)] || R <- All] end, {[math:log(M) || M <- Ms], [Of(1, 2), Of(2, 2)], [Of(1, 3), Of(2, 3)]}.

%% the densities of pq_dy_gq:tables/1 with what the collinear photons of the quarks take from them:
%%   alpha / (2 pi) Q^2 int dz / z f(x / z) [(1 + z^2) / (1 - z) (log(mu^2 / mq^2) - 1 - 2 log(1 - z))]_+, with the terms of pq_dy_w in the DIS scheme
-spec densities(map()) -> tuple().
densities(O) ->
    #{pdf := File, slopes := Sl, alpha0 := Al, mq := Mq, factorization := Scheme} = P = parameters(O), {Lx, F, _, Lm, Other} = pq_dy_gq:tables(P#{boson => z, photons => false}), Set = pq_pdf:load(File, Sl), Ids = [2, 4, 1, 3, 5, -2, -4, -1, -3, -5],
    Change = pq_top_weak:spread(fun({L, none}) -> _ = L, [0.0 || _ <- Lx];
                                   ({L, I}) -> Mu = math:exp(L), Q2 = case I rem 2 of 0 -> 4 / 9; _ -> 1 / 9 end, [Al / 2 / ?PI * Q2 * pq_dy_w:collinear(math:exp(X), fun(Y) -> pq_pdf:xf(I, min(Y, 1.0), Mu, Set) end, 2 * math:log(Mu / Mq) - 1, Scheme) || X <- Lx] end,
                                [{L, I} || L <- Lm, I <- Ids ++ [none]]),
    {Lx, F, [pq_pdf:slopes(Sl, Lx, V) || V <- Change], Lm, Other}.

%% scheme alpha(0): #{alpha | gmu => #{born => {pb, error}, delta => {value, error}, weak}, mass | transverse | lepton | rapidity => [{centre, born in pb per bin in the
%% G_mu scheme, delta in the scheme alpha(0)}], shift => what the G_mu scheme adds to delta and weak}. Options densities, tables: from an earlier run
-spec run(map()) -> map().
run(O) ->
    #{gf := Gf, alpha0 := Al, mw := W, mz := Mz, gz := Gz, ml := Ml, mq := Mq, energy := E, mass := M, pt := {P1, P2}, eta := {E1, E2}, cut := Cut, bins := Bs, points := Np, copies := C, seed := Seed} = P = parameters(O),
    T = case P of #{tables := T0} -> T0; _ -> tables(P) end, F = case P of #{densities := F0} -> F0; _ -> densities(P) end, Sw2 = 1 - W * W / Mz / Mz, Ag = math:sqrt(2) * Gf * W * W * Sw2 / ?PI, Sc = math:sqrt(Sw2 * (1 - Sw2)),
    G = fun(Q, I3) -> {(I3 - Sw2 * Q) / Sc, -Sw2 * Q / Sc} end, {Ll, Lr} = G(-1, -0.5), Neutral = [begin {L, R} = G(Q, I3), [-Q * 1.0, L, R, Ll, Lr] end || {Q, I3} <- [{2 / 3, 0.5}, {-1 / 3, -0.5}]],
    Keys = [pair, transverse, lepton, rapidity], Par = [float(X) || X <- [Mq, Ml, Mz, Gz, E, M, P1, P2, E1, E2, Cut, ?GEV2_PB * ?PI * Ag * Ag / 9 | lists:append([tuple_to_list(maps:get(K, P)) || K <- Keys])]], Self = self(),
    Pairs = [{I, I + 5, 1.0, Cl} || {I, Cl} <- [{0, 0}, {1, 0}, {2, 1}, {3, 1}, {4, 1}]],
    Pids = [spawn_link(fun() -> _ = rand:seed(exsss, {Seed, J, 2207}), {ok, {R, _}} = pq_nif:z_production_sum(Par, Neutral, F, Pairs, T, Bs, [rand:uniform() || _ <- lists:seq(1, 8)], Np), Self ! {self(), R} end) || J <- lists:seq(1, C)],
    Rs = [receive {Pid, X} -> X end || Pid <- Pids], U = Al / 4 / ?PI, Q = fun(_, +0.0) -> 0.0; (X, Y) -> X / Y end, Stat = fun(H) -> [pq_top_gluon:stat(L) || L <- transpose([H(R) || R <- Rs])] end,
    Born = Stat(fun([B | _]) -> [X / Np || X <- B] end), Delta = Stat(fun([B, We, Ph, Ch]) -> [Q(U * (X + Y) - Z, N) || {{X, Y, Z}, N} <- lists:zip(lists:zip3(We, Ph, Ch), B)] end),
    [{Wk, _} | _] = Stat(fun([B, We | _]) -> [U * hd(We) / hd(B)] end), Shift = -2 * U * element(2, pq_ew:delta_r(pq_ew:model(maps:with([mw, mz, mh, mt, mb, mc, ms, mu, md, me, mmu, mtau], P)))), [{B0, Be} | _] = Born, [{D0, De} | _] = Delta, Ra = math:pow(Al / Ag, 2),
    Bins = lists:zip(tl(Born), tl(Delta)),
    maps:merge(#{alpha => #{born => {B0 * Ra, Be * Ra}, delta => {D0, De}, weak => Wk}, gmu => #{born => {B0, Be}, delta => {D0 + Shift, De}, weak => Wk + Shift}, shift => Shift},
               maps:from_list([begin {A, Z} = maps:get(K, P), Nk = lists:nth(I, Bs), First = lists:sum(lists:sublist(Bs, I - 1)),
                                     {case K of pair -> mass; _ -> K end, [{A + (Z - A) * (J - 0.5) / Nk, Bo, D} || {J, {Bo, D}} <- lists:enumerate(lists:sublist(Bins, First + 1, Nk))]} end || {I, K} <- lists:enumerate(Keys)])).

transpose([[] | _]) -> [];
transpose(L) -> [[hd(X) || X <- L] | transpose([tl(X) || X <- L])].
