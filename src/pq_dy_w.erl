%% p p -> W+ -> l+ nu with the complete one-loop electroweak correction, cuts and a real grid of parton densities, in the scheme of
%% https://arxiv.org/abs/0806.3822: the photons of the incoming quarks are subtracted, soft and virtual ones by a formula and hard ones through the
%% separation of the W's propagators. The remaining photons need no masses of the quarks.
%%
%%   correction = weak + interference and lepton (virtual, soft) + hard photons without those of the quarks alone.
%%
%% The weak correction is what remains of the diagrams of pq_cc_oneloop and soft photons after the subtraction; it is tabulated in the energy and the
%% lepton's angle. The event loop is in Rust (native/pq_nif/src/wpp.rs).
-module(pq_dy_w).
-export([parameters/1, weak/3, weak_table/1, hard_rate/2, lowest/1, run/1, quarks/1, quarks_bins/1, collinear/3, collinear/4]).

-define(PI, 3.141592653589793).
-define(GEV2_PB, 3.8937937e8).
-define(LA, {1, 10000000000000000000}).      % photon mass^2, drops out

%% pdf: file of the grid; slopes: its interpolation; energy: of both protons, GeV; ml: the lepton's mass; pt: least transverse momenta of lepton and
%% neutrino; eta: greatest pseudorapidity of the lepton; bins: of the three histograms; cut: least energy of a hard photon over sqrt(s) / 2; range: of sqrt(s); angles: nodes of the weak
%% table; scale: of the densities, mw, pair, the mass of lepton and neutrino, or quarks, the same with the photon; charge: 1 or -1, of the W (not in lowest/1); beams: pp or ppbar; scheme: msbar or dis, of the quarks' photons (quarks/1, quarks_bins/1); the others are the paper's input
-spec parameters(map()) -> map().
parameters(O) ->
    maps:merge(#{gf => 1.16637e-5, alpha0 => 1 / 137.03599911, mw => 80.37399, gw => 2.0836, mz => 91.1876, mh => 115.0, mt => 174.0, mb => 4.6, mc => 1.2, ms => 0.15, mu => 0.06983, md => 0.06984,
                 light => 0.069835, me => 0.51099892e-3, mmu => 0.105658369, mtau => 1.77699, ml => 0.105658369, vud => 0.975, vus => 0.222, vcd => 0.222, vcs => 0.975, energy => 14000.0, slopes => parabola,
                 pt => {20.0, 20.0}, eta => 2.5, cut => 1.0e-4, mq => 0.07, range => {40.001, 2000.0}, angles => 7, scale => mw, charge => 1, beams => pp, scheme => msbar, bins => [50, 60, 25], mass => {50.0, 100.0}, transverse => {20.0, 50.0}, points => 1000000, copies => 8, seed => 1}, O).

%% the physical input for the partons' process at sqrt(s) = M; other options have the same names there
partons(P, M) -> pq_dy_cc:input((maps:with([gf, alpha0, mw, gw, mz, mh, mt, mb, mc, ms, mu, md, light, me, mmu, mtau, ml], P))#{rs => M}).

%% weak correction in the G_mu scheme in parts of the lowest order at sqrt(s) = M GeV and at cosines of the lepton's angle to the up quark
%% Options for tests: soft, the energy that separates the soft photons, and bracket => down, the interference as printed in the paper
-spec weak(float(), [float()], map()) -> [float()].
weak(M, Cs, O) ->
    #{alpha0 := Al} = P = parameters(O), #{s := S, g := G, ew := Ew, mass := {A, B}} = partons(P, M), M2 = {A * A, B * B}, X = fun pq_top_weak:exact/1, Cut = maps:get(soft, P, 1.0e-5), Q = case maps:get(bracket, P, up) of up -> 2 / 3; down -> -1 / 3 end,
    D = #{t => M2, mb => M2, ml => M2, la => ?LA, qt => 0, qb => -1, qu => 2 / 3, qd => -1 / 3, model => Ew}, E = math:sqrt(S) / 2, Mq = A * A / B / B,
    [Common | Boxes] = pq_top_weak:spread(fun(common) -> element(2, pq_cc_oneloop:two_light_pairs(X(S), D));
                                             ({K, C}) -> T = X(-(1 + C) / 2 * S), element(2, case K of photon -> pq_cc_oneloop:photon_boxes(X(S), T, D); z -> pq_cc_oneloop:z_boxes(X(S), T, D) end)
                                          end, [common | [{K, C} || C <- Cs, K <- [photon, z]]]),
    Shift = 2 * element(2, pq_ew:delta_r(Ew)),
    [begin
         Y = (1 + C) / 2, Width = -4 * (1 + math:log(Y) / 3 + 2 / 3 * math:log(1 - Y)) * math:log(1 + G * G / (S - 1) / (S - 1)),
         Soft = pq_top_weak:soft({[{-2 / 3, E, Mq}, {-1 / 3, E, Mq}, {1, E, Mq}], [{1, 2, S / 2}, {1, 3, (1 - Y) * S / 2}, {2, 3, Y * S / 2}]}, Cut * E, ?LA),
         Al / ?PI * ((Common + Bp + Bz + Width + Soft - Shift) / 4 - subtraction(S, G, Y, S / Mq, math:log(Cut), Q))
     end || {C, {Bp, Bz}} <- lists:zip(Cs, pairs(Boxes))].
pairs([A, B | T]) -> [{A, B} | pairs(T)];
pairs([]) -> [].

%% eqs. 7, 9 and 10 of the paper in units of alpha / pi, all fermions with s / m^2 = R; Y = - t / s. The second logarithm of the interference has the up quark's
%% charge; the paper prints the down quark's, which would leave the logarithm of the cut
subtraction(S, G, Y, R, Le, Q) ->
    {Qu, Qd, Q2, Lm, Z2} = {2 / 3, -1 / 3, 5 / 9, math:log(R), ?PI * ?PI / 6}, {Lt, Lu} = {-math:log(Y), -math:log(1 - Y)}, Res = Le - math:log((S - 1) * (S - 1) + G * G) / 2, Li = fun pq_eps:li2/1,
    (Q2 * (Lm - 1) - 1) * Le + Q2 * (0.75 * Lm - 1 + Z2) + 1 - 2 * Z2
        + 2 * (Qd * Lt - Q * Lu + 1) * Res + Qd * (Lt * (Lt + 1) / 2 + Li(1 - 1 / Y)) - Qu * (Lu * (Lu + 1) / 2 + Li(1 - 1 / (1 - Y))) + Z2 - 2
        + (Lm - 2) * Le + 0.75 * Lm - Z2.

%% {log sqrt(s), the weak correction at the Chebyshev nodes of cos over the greatest cosine that passes the cuts}
-spec weak_table(map()) -> {[float()], [[float()]]}.
weak_table(O) ->
    #{angles := N, pt := {P1, P2}, range := {Lo, Hi}} = parameters(O), Pt = max(P1, P2),
    Least = 2 * Pt, Ms = [Least * X || Least > 40.0, X <- [1.0005, 1.02, 1.05]] ++ [M || Lo < 40.0, M <- [0.99 * Lo, 1.15 * Lo, 1.35 * Lo, 1.6 * Lo], M < 40.0] ++ [M || M <- [40.2, 42.0, 48.0, 56.0, 64.0, 70.0, 74.0, 77.0, 79.0, 79.6, 80.0, 80.25, 80.5, 80.75, 81.2, 82.0, 84.0, 88.0, 94.0, 102.0, 112.0, 125.0, 140.0, 155.0, 168.0, 176.0, 190.0, 215.0, 250.0, 300.0, 380.0, 500.0, 700.0, 1000.0, 1500.0, 2200.0, 3200.0, 4800.0, 7500.0, 12000.0], M < 1.2 * Hi, Least =< 40.0 orelse M > 1.06 * Least],
    {[math:log(M) || M <- Ms], [begin Cm = math:sqrt(1 - 4 * Pt * Pt / M / M), weak(M, [Cm * math:cos((J + 0.5) * ?PI / N) || J <- lists:seq(0, N - 1)], O) end || M <- Ms]}.

%% photons harder than the cut without those of the quarks alone, over the lowest order at sqrt(s) = M, all angles, in units of alpha / pi
-spec hard_rate(float(), map()) -> float().
hard_rate(M, O) ->
    #{ml := Ml, mw := W, cut := Cut} = P = parameters(O), I0 = #{s := S, g := G} = partons(P, M), Mq = 1.0e-4, I = I0#{masses => {Mq, Mq, Ml / W}}, N = pq_top_gluon:legendre(12),
    Quarks = fun(X) -> R = X / S * ((S - 1) * (S - 1) + G * G) / ((X - 1) * (X - 1) + G * G),
                       2 * R / (S * S * (S - X)) * ((S * S + X * X) * 5 / 9 * (math:log(S / Mq / Mq) - 1) - 2 / 3 * (S * S + S * X + X * X)) end,
    D0 = Cut * S, F = fun(D) -> X = S - D, pq_dy_cc:spectrum(X, I) - Quarks(X) end, Lo = 4 * Ml * Ml / W / W,
    Bs = lists:usort([D0, S - Lo] ++ [X || X <- [D0 * math:pow(S / D0, J / 12) || J <- lists:seq(1, 11)] ++ [S * (1 - math:pow(4, -J)) || J <- lists:seq(1, 14)]
                                               ++ [S - 1 + Sg * G * K || Sg <- [1, -1], K <- [0, 0.5, 1, 2, 4, 8, 16]], X > D0, X < S - Lo]),
    lists:sum([(B - A) / 2 * V * F(A + (B - A) * (1 + T) / 2) || {A, B} <- lists:zip(lists:droplast(Bs), tl(Bs)), {T, V} <- N]) / 4.

%% quarks and antiquarks that make the W, for an antiproton also the opposite ones
flavours(#{charge := C, beams := B}) -> Ids = [C * I || I <- [2, 4, -1, -3]], case B of pp -> Ids; ppbar -> Ids ++ [-I || I <- Ids] end.

%% {log x, x f of these flavours for one scale after the other, logarithms of the scales, which flavour stands for each in the second beam}
densities(#{scale := Sc, mw := W, energy := E, beams := B} = P, Set) ->
    Ids = flavours(P), Mus = case Sc of mw -> [W]; _ -> pq_dy_gq:scales(E, Set) end, All = [pq_pdf:slice(Ids, M, Set) || M <- Mus],
    {element(1, hd(All)), lists:append([F || {_, F} <- All]), [math:log(M) || M <- Mus], case B of pp -> [0, 1, 2, 3]; ppbar -> [4, 5, 6, 7, 0, 1, 2, 3] end}.

hard_table(O) ->
    #{mw := W, gw := G, range := {Lo, Hi}} = parameters(O), L = math:log(1.05 * Hi / Lo * 1.02), Ms = lists:usort([Lo / 1.02 * math:exp(L * J / 80) || J <- lists:seq(0, 80)] ++ [W + Sg * G * K / 4 || Sg <- [1, -1], K <- lists:seq(0, 32)]),
    {[math:log(M) || M <- Ms], pq_top_weak:spread(fun(M) -> hard_rate(M, O) end, Ms)}.

%% the lowest order in pb with the cuts, without random points: the lepton's angle in closed form, energy and rapidity with fixed nodes; nodes: a factor
-spec lowest(map()) -> #{gmu | alpha => float()}.
lowest(O) ->
    #{mw := W, gw := G, energy := E, range := {_, Hi}, pt := {P1, P2}, eta := Eta, pdf := File, slopes := Sl, beams := Be} = P = parameters(O), F = maps:get(nodes, O, 1), Set = pq_pdf:load(File, Sl), Gl = pq_top_gluon:legendre(12),
    {W2, Mg, Lo, Np, Nq} = {W * W, W * G, 4 * math:pow(max(P1, P2), 2), 10 * F, 8 * F}, {A, B} = {math:atan((Lo - W2) / Mg), math:atan((Hi * Hi - W2) / Mg)}, Xf = fun(I, X) -> pq_pdf:xf(I, X, W, Set) end,
    Second = case Be of pp -> Xf; ppbar -> fun(I, X) -> Xf(-I, X) end end,
    Mix = [{U, D, math:pow(maps:get(K, P), 2)} || {U, D, K} <- [{2, -1, vud}, {2, -3, vus}, {4, -1, vcd}, {4, -3, vcs}]],
    Angles = fun(S, Y) -> C = math:sqrt(max(0.0, 1 - Lo / S)), {C1, C2} = {max(-C, math:tanh(-Eta - Y)), min(C, math:tanh(Eta - Y))}, Cu = fun(X) -> X * X * X / 8 end,
                          case C2 > C1 of true -> {Cu(1 - C1) - Cu(1 - C2), Cu(1 + C2) - Cu(1 + C1)}; false -> none end end,
    Energy = fun(U) ->
        S = W2 + Mg * math:tan(A + (B - A) * U * U * (3 - 2 * U)), Tau = S / E / E, Ym = -math:log(Tau) / 2,
        6 * U * (1 - U) * lists:sum([Ym / Nq * V * lists:sum([Z * (Xf(I, X1) * Second(J, X2) * Up + Xf(J, X1) * Second(I, X2) * Down) || {I, J, Z} <- Mix])
                                     || K <- lists:seq(0, Nq - 1), {T, V} <- Gl, Y <- [Ym * ((2 * K + 1 + T) / Nq - 1)], {Up, Down} <- [Angles(S, Y)], X1 <- [math:sqrt(Tau) * math:exp(Y)], X2 <- [math:sqrt(Tau) * math:exp(-Y)]]) end,
    I = (B - A) / Mg * lists:sum(pq_top_weak:spread(fun({U, V}) -> V * Energy(U) end, [{(K + (1 + T) / 2) / Np, V / 2 / Np} || K <- lists:seq(0, Np - 1), {T, V} <- Gl])), {Kg, Ka} = units(P), #{gmu => Kg * I, alpha => Ka * I}.

%% the partons' lowest order is this times s / |s - M^2 + i M G|^2, in pb: G_mu scheme and alpha(0)
units(#{mw := W, mz := Mz, gf := Gf, alpha0 := Al}) -> K = ?GEV2_PB / 18 / ?PI, {K * Gf * Gf * math:pow(W, 4), K * math:pow(?PI * Al / (1 - W * W / Mz / Mz), 2) / 2}.

%% for gmu and alpha (the scheme with alpha(0)): lowest order in pb, delta and weak in parts of it, and all three over the bins:
%% (product, in gmu: what the weak correction adds as a factor of the photons' part of each event) #{gmu | alpha => #{born, delta, weak => {value, error}}, mass | transverse | eta => [{centre, born in pb per bin, delta, weak}] in the G_mu scheme,
%%   shift => what the scheme with alpha(0) adds to delta and weak}. Option weak_table: from an earlier run
-spec run(map()) -> map().
run(O) ->
    #{ml := Ml, mw := W, gw := G, alpha0 := Al, energy := E, cut := Cut, range := {R1, R2}, pt := {P1, P2}, eta := Eta, mass := {M1, M2}, transverse := {T1, T2}, pdf := File, slopes := Sl, bins := N,
      points := Np, copies := C, seed := Seed} = P = parameters(O),
    Weak = case P of #{weak_table := T} -> T; _ -> weak_table(P) end, Hard = hard_table(P), Pdf = densities(P, pq_pdf:load(File, Sl)), Self = self(),
    Mix = [math:pow(maps:get(K, P), 2) || K <- [vud, vus, vcd, vcs]], Par = [float(X) || X <- [Ml, 1.0e-3, W, G, E, Cut, R1, R2, P1, P2, Eta, M1, M2, T1, T2, 0, Eta, case maps:get(scale, P) of quarks -> 1; _ -> 0 end]],
    Pids = [spawn_link(fun() -> _ = rand:seed(exsss, {Seed, J, 806}), {ok, {[B, We, Ph, _, Pr], _}} = pq_nif:w_production_sum(Par, Mix, Pdf, Weak, Hard, N, [rand:uniform() || _ <- lists:seq(1, 8)], Np),
                                Self ! {self(), [B, We, Ph, Pr]} end) || J <- lists:seq(1, C)],
    Rs = [receive {Pid, X} -> X end || Pid <- Pids], Stat = fun(F) -> [pq_top_gluon:stat(L) || L <- transpose([F(R) || R <- Rs])] end,
    Q = fun(_, +0.0) -> 0.0; (X, Y) -> X / Y end, Born = Stat(fun([B | _]) -> [X / Np || X <- B] end), Wk = Stat(fun([B, We | _]) -> lists:zipwith(Q, We, B) end),
    De = Stat(fun([B, We, Ph, _]) -> [Q(X + Al / ?PI * Y, Z) || {X, Y, Z} <- lists:zip3(We, Ph, B)] end), [Product | _] = Stat(fun([B, _, _, Pr]) -> [Q(Al / ?PI * X, Y) || {X, Y} <- lists:zip(Pr, B)] end),
    #{ew := Ew} = partons(P, 100.0), Sh = Al / 2 / ?PI * element(2, pq_ew:delta_r(Ew)),
    {Kg, Ka} = units(P), Sc = fun({V, Er}, F) -> {V * F, Er * F} end, Up = fun({V, Er}) -> {V + Sh, Er} end,
    [{B0, W0, D0} | Bins] = lists:zip3(Born, Wk, De), H = fun(J, {A, Z}) -> Nj = lists:nth(J, N), First = lists:sum(lists:sublist(N, J - 1)), [{A + (Z - A) * (I - 0.5) / Nj, Sc(B, Kg), D, V} || {I, {B, V, D}} <- lists:enumerate(lists:sublist(Bins, 1 + First, Nj))] end,
    #{gmu => #{born => Sc(B0, Kg), delta => D0, weak => W0, product => Product}, alpha => #{born => Sc(B0, Ka), delta => Up(D0), weak => Up(W0)}, shift => Sh, mass => H(1, {M1, M2}), transverse => H(2, {T1, T2}), eta => H(3, {0.0, Eta})}.

%% what the photons of the quarks add to delta when their collinear part is absorbed in the densities in the MS-bar scheme at the scale MW:
%%   f -> f - alpha / (2 pi) Q^2 int dz / z f(x / z) [(1 + z^2) / (1 - z) (log(MW^2 / mq^2) - 1 - 2 log(1 - z))]_+.
%% With scheme => dis the brackets also hold (1 + z^2) / (1 - z) (log((1 - z) / z) - 3 / 4) + (9 + 5 z) / 4, the DIS scheme.
%% The mass mq drops out. The lowest order with changed densities is bilinear in them, so that a difference of two signs has no error
-spec quarks(map()) -> {float(), float()}.
quarks(O) -> maps:get(delta, quarks_bins(O#{bins => [1, 1, 1]})).

%% the same with the distributions of run/1: #{delta => {value, error}, mass | transverse | eta => [{value, error}]}
-spec quarks_bins(map()) -> map().
quarks_bins(O) ->
    #{ml := Ml, mq := Mq, mw := W, gw := G, alpha0 := Al, energy := E, cut := Cut, range := {R1, R2}, pt := {P1, P2}, eta := Eta, mass := {M1, M2}, transverse := {T1, T2}, bins := Bs, pdf := File, slopes := Sl, points := Np, copies := C, seed := Seed} = P = parameters(O),
    Set = pq_pdf:load(File, Sl), {Lx, F, Lm, Other} = densities(P, Set), Zero = {[3.0, 4.0, 5.0, 8.0], lists:duplicate(4, [0.0])},
    Change = pq_top_weak:spread(fun({Lu, I}) -> Mu = math:exp(Lu), Q = case I rem 2 of 0 -> 2 / 3; _ -> 1 / 3 end, [Al / 2 / ?PI * Q * Q * collinear(math:exp(X), fun(Y) -> pq_pdf:xf(I, min(Y, 1.0), Mu, Set) end, 2 * math:log(Mu / Mq) - 1, maps:get(scheme, P)) || X <- Lx] end,
                                [{Lu, I} || Lu <- Lm, I <- flavours(P)]), Self = self(),
    Par = [float(X) || X <- [Ml, Mq, W, G, E, Cut, R1, R2, P1, P2, Eta, M1, M2, T1, T2, 0, Eta, case maps:get(scale, P) of quarks -> 1; _ -> 0 end]], Mix = [math:pow(maps:get(K, P), 2) || K <- [vud, vus, vcd, vcs]],
    Over = fun(_, +0.0) -> 0.0; (X, Y) -> X / Y end, With = fun(Sign) -> {Lx, [pq_pdf:slopes(Sl, Lx, [V - Sign * D || {{V, _}, D} <- lists:zip(A, B)]) || {A, B} <- lists:zip(F, Change)], Lm, Other} end,
    Sum = fun(J, Pdf, N) -> _ = rand:seed(exsss, {Seed, J, 807}), {ok, {R, _}} = pq_nif:w_production_sum(Par, Mix, Pdf, Zero, {element(1, Zero), [0.0, 0.0, 0.0, 0.0]}, Bs, [rand:uniform() || _ <- lists:seq(1, 8)], N), R end,
    Pids = [spawn_link(fun() -> [B, _, _, Q, _] = Sum(J, {Lx, F, Lm, Other}, Np), M = Np div 5, [[U | _], [D | _], [B1 | _]] = [Sum(J, X, M) || X <- [With(1), With(-1), {Lx, F, Lm, Other}]],
                                Self ! {self(), [Al / ?PI * Over(Qi, Bi) + Over((Ui - Di) / 2, B1i) || {{Qi, Bi}, {Ui, Di, B1i}} <- lists:zip(lists:zip(Q, B), lists:zip3(U, D, B1))]} end) || J <- lists:seq(1, C)],
    [Total | Rest] = [pq_top_gluon:stat(X) || X <- transpose([receive {Pid, X} -> X end || Pid <- Pids])], [Nm, Nt, Ne] = Bs, {Ma, Ot} = lists:split(Nm, Rest), {Tr, Et} = lists:split(Nt, Ot), Ne = length(Et),
    #{delta => Total, mass => Ma, transverse => Tr, eta => Et}.

%% int_x^1 dz K(z) (F(x / z) - F(x)) - F(x) int_0^x dz K(z), F = x f
collinear(X, F, L) -> collinear(X, F, L, msbar).
collinear(X, _, _, _) when X > 0.999 -> 0.0;
collinear(X, F, L, Scheme) ->
    K = fun(Y) -> kernel(Scheme, Y, L) end, N = pq_top_gluon:legendre(12), F0 = F(X),
    Int = fun(H, Bs) -> lists:sum([(B - A) / 2 * V * H(A + (B - A) * (1 + T) / 2) || {A, B} <- lists:zip(lists:droplast(Bs), tl(Bs)), {T, V} <- N]) end, Top = 1 - X,
    Low = case Scheme of msbar -> [Top + X * J / 4 || J <- lists:seq(0, 4)]; dis -> lists:usort([1.0, Top] ++ [1 - X * math:pow(2, -J) || J <- lists:seq(1, 24)]) end,
    Int(fun(Y) -> K(Y) * (F(X / (1 - Y)) - F0) end, lists:usort([0.0] ++ [Top * math:pow(2, -J) || J <- lists:seq(0, 24)] ++ [1 - X * math:pow(2, J) || J <- lists:seq(0, 16), X * math:pow(2, J) < 1]))
        - F0 * Int(K, Low).

%% Y = 1 - z
kernel(msbar, Y, L) -> Z = 1 - Y, (1 + Z * Z) / Y * (L - 2 * math:log(Y));
kernel(dis, Y, L) -> Z = 1 - Y, (1 + Z * Z) / Y * (L - math:log(Y) - math:log(Z) - 0.75) + (9 + 5 * Z) / 4.

transpose([[] | _]) -> [];
transpose(L) -> [[hd(X) || X <- L] | transpose([tl(X) || X <- L])].
