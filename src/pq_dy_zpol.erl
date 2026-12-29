%% p p -> gamma, Z -> l- l+ X of longitudinally polarized protons with the complete one-loop electroweak correction, cuts and real parton densities, for the
%% comparison with https://arxiv.org/abs/2211.03561 and https://arxiv.org/abs/2212.05292. The calculation is that of pq_dy_z with the helicities of the quarks apart.
%%
%% With s(+ -) the cross section of a first proton of helicity + and a second one of helicity -, the sums are
%%   none = (s(++) + s(+-) + s(-+) + s(--)) / 4, first = (s(++) + s(+-) - s(-+) - s(--)) / 4, both = (s(++) - s(+-) - s(-+) + s(--)) / 4;
%% the asymmetries are A_L = first / none and A_LL = both / none. The collinear photons of the quarks are absorbed in the densities as in
%% pq_dy_z (MS-bar). A photon of a quark with a small mass flips its helicity with the probability alpha Q^2 / (2 pi) (1 - z), without a logarithm. For the
%% differences of the helicities the kernel therefore has - 2 (1 - z) in addition (option flip => true). Then quarks and antiquarks of equal helicity do not
%% annihilate, with and without photons. flip => false: one kernel for both kinds of densities, the only one that the papers print.
%% The event loop is in Rust (native/pq_nif/src/zpol.rs).
-module(pq_dy_zpol).
-export([parameters/1, tables/1, densities/1, run/1, asymmetries/1]).

-define(PI, 3.141592653589793).
-define(GEV2_PB, 3.8937937e8).

%% options of pq_dy_z; polarized: file of the differences of the helicities x (f+ - f-); rapidity, plus, minus: limits of the histograms in the rapidity of
%% the pair and the pseudorapidities of l+ and l-, with sign, + along the first proton; bins: of these three;
%% loops: the coupling of the correction, alpha for alpha(0), gmu for that of the G_mu scheme; flip: see above;
%% quarks: the flavours that annihilate, 1 to 5 for d, u, s, c, b
-spec parameters(map()) -> map().
parameters(O) ->
    pq_dy_z:parameters(maps:merge(#{energy => 500.0, flip => true, loops => alpha, quarks => [2, 4, 1, 3, 5], rapidity => {-1.5, 1.5}, plus => {-2.5, 2.5}, minus => {-2.5, 2.5}, bins => [30, 50, 50]}, O)).

%% as pq_dy_z:tables/1, but for up quarks of helicity - and +, then down quarks, in parts of the lowest order of each
-spec tables(map()) -> {[float()], [[[float()]]], [[[float()]]]}.
tables(O) ->
    #{angles := N, energy := E, cut := Cut} = P = parameters(O), {Ms, Greatest} = pq_dy_z:energies(P), Cs = [math:cos((J + 0.5) * ?PI / N) || J <- lists:seq(0, N - 1)], true = E > hd(Ms),
    In = maps:with([gf, alpha0, mw, mz, gz, mh, mt, mb, mc, ms, mu, md, me, mmu, mtau], P),
    All = [begin
               Cm = Greatest(M), Co = [Cm * C || C <- Cs, C > 0], I = In#{rs => M, pair => 1.0, cut => Cut, cosines => Co}, B = pq_dy_nc:boxes(I#{nodes => Co}),
               [lists:reverse(lists:keysort(1, pq_dy_nc:angular(I#{quark => Q, helicity => H, boxes => B}))) || Q <- [up, down], H <- [l, r]]
           end || M <- Ms],
    Of = fun(K, J) -> [[element(J, X) || X <- lists:nth(K, R)] || R <- All] end, {[math:log(M) || M <- Ms], [Of(K, 2) || K <- [1, 2, 3, 4]], [Of(K, 3) || K <- [1, 2, 3, 4]]}.

%% the densities of pq_dy_z:densities/1, followed by the differences of the helicities at the same nodes and scales, constant below their first node and above their greatest scale
-spec densities(map()) -> tuple().
densities(O) ->
    #{pdf := File, polarized := Pol, slopes := Sl, alpha0 := Al, mq := Mq, flip := Flip} = P = parameters(O), {Lx, F, Ch, Lm, Other} = pq_dy_z:densities(P#{pdf => File}), Set = pq_pdf:load(Pol, Sl), Ids = [2, 4, 1, 3, 5, -2, -4, -1, -3, -5], M = length(Other), {Lp, _} = pq_pdf:slice([1], math:exp(hd(Lm)), Set), Least = math:exp(hd(Lp)), Top = pq_pdf:greatest(Set) * (1 - 1.0e-9),
    true = M =:= length(Ids) + 1,
    Both = pq_top_weak:spread(fun({L, none}) -> _ = L, {[0.0 || _ <- Lx], [0.0 || _ <- Lx]};
                                 ({L, I}) -> Mu = min(math:exp(L), Top), Q2 = case I rem 2 of 0 -> 4 / 9; _ -> 1 / 9 end, X0 = fun(Y) -> pq_pdf:xf(I, max(Least, min(Y, 1.0)), Mu, Set) end,
                                     {[X0(math:exp(X)) || X <- Lx], [Al / 2 / ?PI * Q2 * (pq_dy_w:collinear(math:exp(X), X0, 2 * math:log(Mu / Mq) - 1) - case Flip of true -> 2 * flipped(math:exp(X), X0); false -> 0.0 end) || X <- Lx]} end, [{L, I} || L <- Lm, I <- Ids ++ [none]]),
    {D, C} = lists:unzip(Both), S = fun(T) -> [pq_pdf:slopes(Sl, Lx, V) || V <- T] end, {Lx, mix(M, F, S(D)), mix(M, Ch, S(C)), Lm, Other ++ [M + I || I <- Other]}.
%% int_x^1 dz (1 - z) F(x / z)
flipped(X, _) when X > 0.999 -> 0.0;
flipped(X, F) -> D = -math:log(X), lists:sum([D / 8 * V * Z * (1 - Z) * F(X / Z) || J <- lists:seq(0, 3), {T, V} <- pq_top_gluon:legendre(12), Z <- [math:exp(-D * (J + (1 + T) / 2) / 4)]]).
mix(_, [], []) -> [];
mix(M, A, B) -> {A1, A2} = lists:split(M, A), {B1, B2} = lists:split(M, B), A1 ++ B1 ++ mix(M, A2, B2).

%% #{none | first | both => #{born => {pb, error}, delta => {value, error}, weak, rapidity | plus | minus => [{centre, born in pb per bin, corrected}]}, samples, shift}
%% in the scheme alpha(0). Option scheme => gmu: the G_mu scheme. Options densities, tables: from an earlier run. The samples, one for each shift of the lattice,
%% {lowest order, with the correction} for the three sums, serve for errors of ratios: asymmetries/1
-spec run(map()) -> map().
run(O) ->
    #{gf := Gf, alpha0 := Al, mw := W, mz := Mz, gz := Gz, ml := Ml, mq := Mq, energy := E, mass := M, pt := {P1, P2}, eta := {E1, E2}, cut := Cut, bins := Bs, points := Np, copies := C, seed := Seed, loops := Loops, quarks := Qk} = P = parameters(O),
    T = case P of #{tables := T0} -> T0; _ -> tables(P) end, F = case P of #{densities := F0} -> F0; _ -> densities(P) end, Sw2 = 1 - W * W / Mz / Mz, Ag = math:sqrt(2) * Gf * W * W * Sw2 / ?PI, Sc = math:sqrt(Sw2 * (1 - Sw2)), Sch = maps:get(scheme, P, alpha),
    G = fun(Q, I3) -> {(I3 - Sw2 * Q) / Sc, -Sw2 * Q / Sc} end, {Ll, Lr} = G(-1, -0.5), Neutral = [begin {L, R} = G(Q, I3), [-Q * 1.0, L, R, Ll, Lr] end || {Q, I3} <- [{2 / 3, 0.5}, {-1 / 3, -0.5}]],
    Keys = [rapidity, plus, minus], Al0 = case Sch of gmu -> Ag; alpha -> Al end,
    Par = [float(X) || X <- [Mq, Ml, Mz, Gz, E, M, P1, P2, E1, E2, Cut, ?GEV2_PB * ?PI * Al0 * Al0 / 9 | lists:append([tuple_to_list(maps:get(K, P)) || K <- Keys])]], Self = self(),
    Pairs = [{I, I + 5, 1.0, Cl} || {Fl, I, Cl} <- [{2, 0, 0}, {4, 1, 0}, {1, 2, 1}, {3, 3, 1}, {5, 4, 1}], lists:member(Fl, Qk)], U = Al / 4 / ?PI,
    Ra = case Loops of gmu -> Ag / Al; alpha -> 1.0 end,
    Shift = Ra * case Sch of gmu -> -2 * U * element(2, pq_ew:delta_r(pq_ew:model(maps:with([mw, mz, mh, mt, mb, mc, ms, mu, md, me, mmu, mtau], P)))); alpha -> 0.0 end,
    Pids = [spawn_link(fun() -> _ = rand:seed(exsss, {Seed, J, 2211}), {ok, {R, _}} = pq_nif:z_polarized_sum(Par, Neutral, F, Pairs, T, Bs, [rand:uniform() || _ <- lists:seq(1, 8)], Np), Self ! {self(), R} end) || J <- lists:seq(1, C)],
    %% per shift and sum: lists over total and bins of {lowest, corrected, weak}
    Rs = [receive {Pid, [B, We, Ph, Ch]} -> [[{Bo / Np, (Bo * (1 + Shift) + Ra * (U * (X + Y) - Z)) / Np, (Ra * U * X + Shift * Bo) / Np} || {{Bo, X}, {Y, Z}} <- lists:zip(lists:zip(Bk, Wk), lists:zip(Pk, Ck))]
                                             || {{Bk, Wk}, {Pk, Ck}} <- lists:zip(lists:zip(B, We), lists:zip(Ph, Ch))] end || Pid <- Pids],
    Names = [none, first, both], Of = fun(K, H) -> [pq_top_gluon:stat(L) || L <- transpose([[H(X) || X <- lists:nth(K, R)] || R <- Rs])] end,
    Sums = [begin
                [{B0, _} = Born | Bb] = Of(K, fun(X) -> element(1, X) end), [_ | Cb] = Of(K, fun(X) -> element(2, X) end), [{D0, De} | _] = Of(K, fun({B, V, _}) -> ratio(V, B) - 1 end), [{W0, _} | _] = Of(K, fun(X) -> element(3, X) end),
                {N, maps:from_list([{born, Born}, {delta, {D0, De}}, {weak, W0 / B0}] ++ [{H, [{X, B, V} || {X, {B, V}} <- lists:zip(centres(H, P), part(I, Bs, lists:zip(Bb, Cb)))]} || {I, H} <- lists:enumerate(Keys)])}
            end || {K, N} <- lists:enumerate(Names)],
    maps:merge(maps:from_list(Sums), #{samples => [[[{B, V} || {B, V, _} <- S] || S <- R] || R <- Rs], shift => Shift, parameters => maps:with([bins | Keys], P)}).

ratio(_, B) when B == 0 -> 0.0;
ratio(A, B) -> A / B.
part(I, Bs, L) -> lists:sublist(L, 1 + lists:sum(lists:sublist(Bs, I - 1)), lists:nth(I, Bs)).
centres(H, #{bins := Bs} = P) -> {A, Z} = maps:get(H, P), N = lists:nth(case H of rapidity -> 1; plus -> 2; minus -> 3 end, Bs), [A + (Z - A) * (J - 0.5) / N || J <- lists:seq(1, N)].

%% from run/1: #{total | rapidity | plus | minus => [{centre, A_L lowest, A_L corrected, difference, A_LL lowest, A_LL corrected, difference}]}, all but the centre as {value, error}
-spec asymmetries(map()) -> map().
asymmetries(#{samples := Rs, parameters := #{bins := Bs} = P}) ->
    L = transpose([[begin A = [ratio(X, Y) || {X, Y} <- [{F0, N0}, {F1, N1}, {B0, N0}, {B1, N1}]], [A1, A2, A3, A4] = A, [A1, A2, A2 - A1, A3, A4, A4 - A3] end
                    || {{N0, N1}, {F0, F1}, {B0, B1}} <- lists:zip3(None, First, Both)] || [None, First, Both] <- Rs]),
    [Total | Rest] = [list_to_tuple([pq_top_gluon:stat(V) || V <- transpose(X)]) || X <- L],
    maps:from_list([{total, Total} | [{H, [erlang:insert_element(1, V, C) || {C, V} <- lists:zip(centres(H, P), part(I, Bs, Rest))]} || {I, H} <- [{1, rapidity}, {2, plus}, {3, minus}]]]).

transpose([[] | _]) -> [];
transpose(L) -> [[hd(X) || X <- L] | transpose([tl(X) || X <- L])].
