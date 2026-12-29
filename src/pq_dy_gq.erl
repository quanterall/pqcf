%% Photons from the protons in W and Z production: gamma q -> q' l+ nu and gamma q -> q l- l+ with cuts and real densities, relative to the lowest order of
%% q antiq -> l l, as in https://arxiv.org/abs/1011.5444. Both need a set of densities with a photon.
%%
%% The amplitudes are those of q antiq -> l l gamma with a line reversed. A small quark mass mq keeps the collinear quark finite; the densities in the MS-bar
%% scheme contain this part already, so that it is subtracted as the lowest order with the changes
%%   quark:   3 alpha / (2 pi) Q^2 int dz / z gamma(x / z) (z^2 + (1 - z)^2) log(mu^2 / mq^2)
%%   photon:  alpha / (2 pi) sum Q^2 int dz / z q(x / z) (1 + (1 - z)^2) / z (log(mu^2 / mq^2) - 2 log z - 1), only for the neutral current, with gamma gamma -> l- l+.
%% The mass drops out. gamma gamma -> l- l+ itself is given apart (run/1, two_photons). The event loop is in Rust (native/pq_nif/src/gq.rs).
-module(pq_dy_gq).
-export([parameters/1, tables/1, scales/2, scales/3, run/1]).

-define(PI, 3.141592653589793).
-define(GEV2_PB, 3.8937937e8).

%% boson: w or z; mass: least mass of the pair; pt, eta: cuts on l+ and on the other lepton; the histograms are the mass (z) or transverse mass (w), the
%% transverse momentum of l+, its |pseudorapidity| and the pair's |rapidity|; scale: of the densities, the boson's mass if absent, or pair: the mass of the pair;
%% charge: 1 or -1, of the W (l+ is then the charged lepton of either sign); beams: pp or ppbar; alpha: of the additional photon;
%% photons => false: the lowest order alone
-spec parameters(map()) -> map().
parameters(O) ->
    maps:merge(#{boson => z, gf => 1.16637e-5, alpha => 1 / 137.03599911, mw => 80.425, gw => 2.124, mz => 91.1876, gz => 2.4952, ml => 0.105658369, mq => 0.07, vud => 0.975, vus => 0.222, vcd => 0.222, vcs => 0.975,
                 energy => 14000.0, slopes => parabola, mass => 20.0, pt => {20.0, 20.0}, eta => {2.5, 2.5}, bins => [50, 50, 25, 25], pair => {40.0, 120.0}, transverse => {20.0, 100.0}, lepton => {0.0, 2.5}, rapidity => {0.0, 2.5},
                 photons => true, charge => 1, beams => pp, points => 300000, copies => 8, seed => 1}, O).

%% {log x, x f of the flavours, their changes, logarithms of the scales, flavours of the second beam}, the photon as the last one, all flavours of one scale after the other
-spec tables(map()) -> {[float()], [[{float(), float()}]], [[{float(), float()}]], [float()], [non_neg_integer()]}.
tables(O) ->
    #{boson := B, mq := Mq, alpha := Al, pdf := File, slopes := Sl, charge := Ch, beams := Beams, photons := Ph, energy := E} = P = parameters(O), Set = pq_pdf:load(File, Sl), N = pq_top_gluon:legendre(12),
    Half = [case B of w -> Ch * I; z -> I end || I <- flavours(B)], Qs = Half ++ [-I || I <- Half], Nh = length(Half), Mus = case scale(P) of pair -> scales(E, Set); M -> [M] end, All = [I || I <- [1, 2, 3, 4, 5, -1, -2, -3, -4, -5]],
    {Lx, _} = pq_pdf:slice([hd(Qs)], hd(Mus), Set),
    One = fun(Mu) ->
        {_, F} = pq_pdf:slice(Qs, Mu, Set), G = case Ph of true -> element(2, pq_pdf:slice([22], Mu, Set)); false -> [[{0.0, 0.0} || _ <- Lx]] end, L = 2 * math:log(Mu / Mq), Xf = fun(I, X) -> pq_pdf:xf(I, min(X, 1.0), Mu, Set) end,
        %% int_x^1 dz K(z) F(x / z)
        Fold = fun(K, H, X) when X > 0.999 -> _ = {K, H}, 0.0;
                  (K, H, X) -> D = -math:log(X), lists:sum([D / 16 * V * Z * K(Z) * H(X / Z) || J <- lists:seq(0, 7), {T, V} <- N, Z <- [math:exp(-D * (J + (1 + T) / 2) / 8)]]) end,
        Of = fun(false, _) -> [0.0 || _ <- Lx]; (true, H) -> [H(math:exp(X)) || X <- Lx] end,
        % the quarks' change over the squared charge
        Quark = Of(Ph, fun(X) -> 3 * Al / 2 / ?PI * L * Fold(fun(Z) -> Z * Z + (1 - Z) * (1 - Z) end, fun(Y) -> Xf(22, Y) end, X) end),
        Photon = Of(Ph andalso B =:= z, fun(X) -> Al / 2 / ?PI * Fold(fun(Z) -> (1 + (1 - Z) * (1 - Z)) / Z * (L - 2 * math:log(Z) - 1) end, fun(Y) -> lists:sum([charge2(I) * Xf(I, Y) || I <- All]) end, X) end),
        {F ++ G, [pq_pdf:slopes(Sl, Lx, V) || V <- [[charge2(I) * X || X <- Quark] || I <- Qs] ++ [Photon]]}
    end,
    {Fs, Changes} = lists:unzip(pq_top_weak:spread(One, Mus)), Same = lists:seq(0, 2 * Nh - 1),
    {Lx, lists:append(Fs), lists:append(Changes), [math:log(M) || M <- Mus], case Beams of pp -> Same; ppbar -> [(I + Nh) rem (2 * Nh) || I <- Same] end ++ [2 * Nh]}.

%% scales for the mass of the pair, not above the grid's greatest: dense around the W and Z, from 30 GeV or the least mass below it. The loops keep the first
%% table for smaller masses, so scale => pair needs Least when the cuts let masses below 30 GeV through
-spec scales(float(), pq_pdf:set()) -> [float()].
scales(E, Set) -> scales(E, Set, 30.0).
-spec scales(float(), pq_pdf:set(), float()) -> [float()].
scales(E, Set, Least) ->
    Top = 0.999 * pq_pdf:greatest(Set), Low = [Least * math:pow(30 / Least, J / 6) || Least < 30, J <- lists:seq(0, 5)],
    lists:usort([min(M, Top) || M <- Low ++ [30 * math:pow(1.07, J) || J <- lists:seq(0, 27)] ++ [200 * math:pow(E / 200, J / 10) || J <- lists:seq(0, 9)]]).

scale(#{scale := M}) -> M;
scale(#{boson := w, mw := M}) -> M;
scale(#{boson := z, mz := M}) -> M.

flavours(w) -> [2, 4, -1, -3];
flavours(z) -> [2, 4, 1, 3, 5].

charge2(I) when I rem 2 =:= 0 -> 4 / 9;
charge2(_) -> 1 / 9.

%% #{born => {pb, error}, delta => what photons add, in parts of it, photon | quarks | pairs => its three terms, before the signs - of the last two; two_photons: gamma gamma -> l- l+ with the coupling alpha, in parts of the lowest order;
%%   mass | transverse | lepton | rapidity => [{centre, born in pb per bin, delta}]}
-spec run(map()) -> map().
run(O) ->
    #{boson := B, ml := Ml, mq := Mq, energy := E, mass := M, pt := {P1, P2}, eta := {E1, E2}, alpha := Al, bins := Bs, points := Np, copies := C, seed := Seed, gf := Gf, mw := W, gw := Gw, mz := Mz, gz := Gz} = P = parameters(O),
    T = case P of #{tables := Tables} -> Tables; _ -> tables(P) end, Sw2 = 1 - W * W / Mz / Mz, Az = math:sqrt(2) * Gf * W * W * Sw2 / ?PI, V2 = fun(K) -> math:pow(maps:get(K, P), 2) end, Self = self(),
    {Mv, Gv, Norm, Neutral, Pairs, Quarks} = case B of
        w -> {W, Gw, ?GEV2_PB / 18 / ?PI * Gf * Gf * math:pow(W, 4), [], [{0, 2, V2(vud), 0}, {0, 3, V2(vus), 0}, {1, 2, V2(vcd), 0}, {1, 3, V2(vcs), 0}],
              [{0, V2(vud) + V2(vus), 0, false}, {1, V2(vcd) + V2(vcs), 0, false}, {2, V2(vud) + V2(vcd), 0, true}, {3, V2(vus) + V2(vcs), 0, true}]};
        z -> Sc = math:sqrt(Sw2 * (1 - Sw2)), G = fun(Q, I3) -> {(I3 - Sw2 * Q) / Sc, -Sw2 * Q / Sc} end, {Ll, Lr} = G(-1, -0.5), Co = fun(Q, I3) -> {L, R} = G(Q, I3), [-Q * 1.0, L, R, Ll, Lr] end,
             {Mz, Gz, ?GEV2_PB * ?PI * Az * Az / 9, [Co(2 / 3, 0.5), Co(-1 / 3, -0.5)], [{I, I + 5, 1.0, Cl} || {I, Cl} <- [{0, 0}, {1, 0}, {2, 1}, {3, 1}, {4, 1}]],
              [{I + 5 * A, 1.0, Cl, A =:= 1} || A <- [0, 1], {I, Cl} <- [{0, 0}, {1, 0}, {2, 1}, {3, 1}, {4, 1}]]} end,
    Keys = [pair, transverse, lepton, rapidity], Lim = lists:append([tuple_to_list(maps:get(K, P)) || K <- Keys]), Par = [float(X) || X <- [Mq, Ml, Mv, Gv, E, M, P1, P2, E1, E2, Al, Norm | Lim]],
    Pids = [spawn_link(fun() -> _ = rand:seed(exsss, {Seed, J, 1011}), {ok, {R, _}} = pq_nif:gamma_quark_sum(Par, Neutral, T, Pairs, [X || maps:get(photons, P), X <- Quarks], Bs, [rand:uniform() || _ <- lists:seq(1, 6)], Np), Self ! {self(), R} end) || J <- lists:seq(1, C)],
    Rs = [receive {Pid, X} -> X end || Pid <- Pids], Stat = fun(F) -> [pq_top_gluon:stat(L) || L <- transpose([F(R) || R <- Rs])] end, Q = fun(_, +0.0) -> 0.0; (X, Y) -> X / Y end,
    Born = Stat(fun([L | _]) -> [X / Np || X <- L] end), Delta = Stat(fun([L, A, D, F, _]) -> [Q(X - Y - Z, N) || {{X, Y, Z}, N} <- lists:zip(lists:zip3(A, D, F), L)] end),
    [Tp, Tq, Tt, Tg] = [hd(Stat(fun(R) -> [hd(lists:nth(I, R)) / hd(hd(R))] end)) || I <- [2, 3, 4, 5]], Bins = lists:zip(tl(Born), tl(Delta)),
    maps:merge(#{born => hd(Born), delta => hd(Delta), photon => Tp, quarks => Tq, pairs => Tt, two_photons => case B of z -> scaled(Tg, math:pow(Al / Az, 2)); w -> Tg end},
               maps:from_list([begin {A, Z} = maps:get(K, P), Nk = lists:nth(I, Bs), First = lists:sum(lists:sublist(Bs, I - 1)),
                                     {case K of pair -> mass; _ -> K end, [{A + (Z - A) * (J - 0.5) / Nk, Bo, D} || {J, {Bo, D}} <- lists:enumerate(lists:sublist(Bins, First + 1, Nk))]} end || {I, K} <- lists:enumerate(Keys)])).

scaled({V, E}, F) -> {F * V, F * E}.

transpose([[] | _]) -> [];
transpose(L) -> [[hd(X) || X <- L] | transpose([tl(X) || X <- L])].
