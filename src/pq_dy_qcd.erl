%% W and Z production with leptonic decay at the first order in alpha_s, with cuts: gluons from the quarks, and gluon and quark in the initial state, both in the
%% MS-bar scheme. Relative to the lowest order, as in https://arxiv.org/abs/2207.04332.
%%
%% The amplitudes are those of photons that only the quarks radiate (the loops of pq_dy_z and pq_dy_gq) with
%%   alpha Q^2 -> 4/3 alpha_s for a gluon in the final state, 3 alpha Q^2 -> alpha_s / 2 for one in the initial state.
%% alpha_s is taken at one scale. Histograms are those of pq_dy_gq: for the W the first one is over the mass of the pair, not the transverse mass.
-module(pq_dy_qcd).
-export([parameters/1, run/1]).

-define(PI, 3.141592653589793).
-define(GEV2_PB, 3.8937937e8).

%% options as in pq_dy_gq (boson, charge, beams, cuts, densities with a gluon) and alphas; scale: of the densities, pair (default): the pair's mass, or a number; cut, mq: as in pq_dy_z, both drop out when they are small; mq moves the
%% result for W production by 0.1 % of the lowest order at 0.7 GeV
-spec parameters(map()) -> map().
parameters(O) -> maps:merge((pq_dy_gq:parameters(#{}))#{mq => 0.1, alphas => 0.118, scale => pair, cut => 1.0e-4, points => 200000, bins => [1, 1, 1, 1]}, O).

%% #{born => {pb, error}, gluons => in the final state, quarks => with a gluon in the initial state, delta => their sum; in parts of the lowest order,
%%   mass | transverse | lepton | rapidity => [{centre, born in pb per bin, delta}]}
-spec run(map()) -> map().
run(O) ->
    #{boson := B, charge := Ch, beams := Beams, gf := Gf, mw := W, gw := Gw, mz := Mz, gz := Gz, ml := Ml, mq := Mq, energy := E, mass := M, pt := {P1, P2}, eta := {E1, E2}, cut := Cut, alphas := As, pdf := File, slopes := Sl,
      points := Np, copies := C, seed := Seed, bins := Bs, scale := Scale} = P = parameters(O), Set = pq_pdf:load(File, Sl), Sw2 = 1 - W * W / Mz / Mz, V2 = fun(K) -> math:pow(maps:get(K, P), 2) end, Self = self(),
    Half = case B of z -> [2, 4, 1, 3, 5]; w -> [Ch * I || I <- [2, 4, -1, -3]] end, Nh = length(Half), Qs = Half ++ [-I || I <- Half], Same = lists:seq(0, 2 * Nh - 1),
    {Mv, Gv, Norm, Neutral, Pairs, Quarks} = case B of
        w -> Mix = [{0, 2, V2(vud)}, {0, 3, V2(vus)}, {1, 2, V2(vcd)}, {1, 3, V2(vcs)}], Sum = fun(J) -> lists:sum([V || {A, D, V} <- Mix, A =:= J orelse D =:= J]) end,
             {W, Gw, ?GEV2_PB / 18 / ?PI * Gf * Gf * math:pow(W, 4), [[0.0, 1.0, 0.0, 1.0, 0.0], [0.0, 1.0, 0.0, 1.0, 0.0]], [{A, D, V, 0} || {A, D, V} <- Mix], [{J, Sum(J), 0, J > 1} || J <- [0, 1, 2, 3]]};
        z -> Sc = math:sqrt(Sw2 * (1 - Sw2)), G = fun(Q, I3) -> {(I3 - Sw2 * Q) / Sc, -Sw2 * Q / Sc} end, {Ll, Lr} = G(-1, -0.5), Co = fun(Q, I3) -> {L, R} = G(Q, I3), [-Q * 1.0, L, R, Ll, Lr] end,
             Az = math:sqrt(2) * Gf * W * W * Sw2 / ?PI, Cl = fun(I) -> if I < 2 -> 0; true -> 1 end end,
             {Mz, Gz, ?GEV2_PB * ?PI * Az * Az / 9, [Co(2 / 3, 0.5), Co(-1 / 3, -0.5)], [{I, I + 5, 1.0, Cl(I)} || I <- [0, 1, 2, 3, 4]], [{I + 5 * A, 1.0, Cl(I), A =:= 1} || A <- [0, 1], I <- [0, 1, 2, 3, 4]]} end,
    Mus = pq_dy_gq:scales(E, Set, max(2.0, float(M))), {Lx, _} = pq_pdf:slice([21], hd(Mus), Set), Zero = [0.0 || _ <- Lx], N = pq_top_gluon:legendre(12),
    Xf = fun(I, Mu) -> fun(Y) -> pq_pdf:xf(I, min(Y, 1.0), Mu, Set) end end, At = fun(Mu) -> case Scale of pair -> Mu; _ -> float(Scale) end end, F = lists:append([element(2, pq_pdf:slice(Qs ++ [21], At(Mu), Set)) || Mu <- Mus]),
    %% gluons from a quark at the kinematics without them, with the opposite sign; what gluons add to its density by g -> q antiq, the same for all quarks
    Kernels = maps:from_list(pq_top_weak:spread(fun({Mu, I}) -> {{Mu, I}, [radiated(math:exp(X), Xf(I, Mu)) || X <- Lx]} end, [{Mu, I} || Mu <- lists:usort([At(Mu) || Mu <- Mus]), I <- Qs])),
    Lost = lists:append([[begin Lg = 2 * math:log(Mu / At(Mu)), [-As / 2 / ?PI * 4 / 3 * (K0 + Lg * K1) || {K0, K1} <- maps:get({At(Mu), I}, Kernels)] end || I <- Qs] ++ [Zero] || Mu <- Mus]),
    Pair = fun(X, _) when X > 0.999 -> 0.0;
              (X, Mu) -> D = -math:log(X), As / 4 / ?PI * 2 * math:log(Mu / Mq) * lists:sum([D / 16 * V * Z * (Z * Z + (1 - Z) * (1 - Z)) * (Xf(21, Mu))(X / Z) || J <- lists:seq(0, 7), {T, V} <- N, Z <- [math:exp(-D * (J + (1 + T) / 2) / 8)]]) end,
    Made = lists:append([lists:duplicate(2 * Nh, G) ++ [Zero] || G <- pq_top_weak:spread(fun(Mu) -> [Pair(math:exp(X), At(Mu)) || X <- Lx] end, Mus)]), Sloped = fun(T) -> [pq_pdf:slopes(Sl, Lx, V) || V <- T] end,
    Tables = fun(Change) -> {Lx, F, Sloped(Change), [math:log(Mu) || Mu <- Mus], case Beams of pp -> Same; ppbar -> [(I + Nh) rem (2 * Nh) || I <- Same] end ++ [2 * Nh]} end,
    Keys = [pair, transverse, lepton, rapidity], Lim = lists:append([tuple_to_list(maps:get(K, P)) || K <- Keys]),
    Par = fun(X) -> [float(Y) || Y <- [Mq, Ml, Mv, Gv, E, M, P1, P2, E1, E2, X, Norm | Lim]] ++ [1.0, 0.0] end, Le = [1.0, 4.0, 7.0, 10.0], No = lists:duplicate(2, [[0.0] || _ <- Le]), {Tl, Tm} = {Tables(Lost), Tables(Made)},
    Pids = [spawn_link(fun() ->
                _ = rand:seed(exsss, {Seed, J, 118}), R = fun(K) -> [rand:uniform() || _ <- lists:seq(1, K)] end,
                {ok, {[L, _, Ph, X], _}} = pq_nif:z_production_sum(Par(Cut), Neutral, Tl, Pairs, {Le, No, No}, Bs, R(8), Np), {ok, {[L1, Q, Y | _], _}} = pq_nif:gamma_quark_sum(Par(As / 6), Neutral, Tm, Pairs, Quarks, Bs, R(6), Np),
                Self ! {self(), [ratios(B1 / Np, As / 3 / ?PI * B2 - B3, B1, Q1 - Q2, Q0) || {{B1, B2, B3}, {Q0, Q1, Q2}} <- lists:zip(lists:zip3(L, Ph, X), lists:zip3(L1, Q, Y))]} end) || J <- lists:seq(1, C)],
    Rs = [receive {Pid, X} -> X end || Pid <- Pids], Stat = fun pq_top_gluon:stat/1, [All | Bins] = columns(Rs),
    Part = fun(I, Col) -> Stat([element(I, X) || X <- Col]) end, Whole = fun(Col) -> Stat([X + Y || {_, X, Y} <- Col]) end,
    maps:from_list([{born, Part(1, All)}, {gluons, Part(2, All)}, {quarks, Part(3, All)}, {delta, Whole(All)}]
                   ++ [begin {A, Z} = maps:get(K, P), Nk = lists:nth(I, Bs), {case K of pair -> mass; _ -> K end, [{A + (Z - A) * (J - 0.5) / Nk, Part(1, Col), Whole(Col)} || {J, Col} <- lists:enumerate(lists:sublist(Bins, lists:sum(lists:sublist(Bs, I - 1)) + 1, Nk))]} end
                       || {I, K} <- lists:enumerate(Keys)]).

%% lowest order in pb, gluons and quarks over it; empty bins are zero
ratios(Pb, G, B, Q, B1) -> D = fun(_, +0.0) -> 0.0; (X, Y) -> X / Y end, {Pb, D(G, B), D(Q, B1)}.

columns([[] | _]) -> [];
columns(L) -> [[hd(X) || X <- L] | columns([tl(X) || X <- L])].

%% one quark's share of virtual, soft and hard gluons without their transverse momentum after the MS-bar subtraction at the pair's mass M, F = x f:
%%   int_x^1 dz [(1 + z^2) / (1 - z) (2 log(1 - z) - log z) F(x / z) - 4 log(1 - z) / (1 - z) F(x)] + (2 log(1 - x)^2 + pi^2 / 3 - 4) F(x)
%% and what log(M^2 / mu^2) multiplies for another scale mu: int_x^1 dz [(1 + z^2) F(x / z) - 2 F(x)] / (1 - z) + (2 log(1 - x) + 3 / 2) F(x)
radiated(X, _) when X > 0.999 -> {0.0, 0.0};
radiated(X, F) ->
    F0 = F(X), Top = 1 - X, Bs = lists:usort([0.0] ++ [Top * math:pow(2, -J) || J <- lists:seq(0, 24)] ++ [1 - X * math:pow(2, J) || J <- lists:seq(0, 16), X * math:pow(2, J) < 1]), L = math:log(Top),
    H = fun(Y) -> Z = 1 - Y, G = (1 + Z * Z) * F(X / Z), {((2 * math:log(Y) - math:log(Z)) * G - 4 * math:log(Y) * F0) / Y, (G - 2 * F0) / Y} end,
    Vs = [{(B - A) / 2 * V, H(A + (B - A) * (1 + T) / 2)} || {A, B} <- lists:zip(lists:droplast(Bs), tl(Bs)), {T, V} <- pq_top_gluon:legendre(12)],
    {lists:sum([W * A || {W, {A, _}} <- Vs]) + F0 * (2 * L * L + ?PI * ?PI / 3 - 4), lists:sum([W * B || {W, {_, B}} <- Vs]) + F0 * (2 * L + 1.5)}.
