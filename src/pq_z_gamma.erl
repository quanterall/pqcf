%% A massless fermion, a Z and a photon with all electroweak corrections of order alpha, on-shell scheme with alpha(0):
%%   annihilation  f antif -> Z gamma  (electrons, u and d quarks);   production  e- gamma -> e- Z;   decay  Z -> mu- mu+ gamma.
%% All three are one amplitude at different signs of its invariants, S for the fermion pair, T and U for a fermion and the photon, S + T + U = MZ^2.
%%
%% The weak part, relative to the lowest order and for the left-handed fermion of charge Q, coupling g, partner of charge Q', g', with W charge e = Q - Q' = +-1:
%%   g^2 V_Z + 1/(2 sw^2) W + fermion triangles + counterterms.
%% W has ten gauge-invariant or not separately invariant structures (comparison/sanc/z_gamma_diagrams.erl writes pq_z_gamma_table): v1..v4 photon and Z on the
%% fermion lines (v1 photon on the partner, v2 the Z, v3 neither, v4 both), wa both on the W, wb the Z, wc the photon, wg with a Goldstone boson, nb photon on
%% the W and Z on the partner, nc the other way round. With Q' = 0 they are those of pq_ee_weak_gz. The poles cancel for every charge (poles/4, a test).
%%   The integrals are real parts for any signs of S, T and U with |U|, |T| away from the fermion's mass^2.
%% Virtual and soft photons: pq_ee_qed's amplitude and the electron's form factor; hard ones pq_ee_hard (annihilation) and zgamma.rs (Rust library).
-module(pq_z_gamma).
-export([correction/2, angle/2, born/2, hard/2, relative/4, poles/4, input/1, decay_mass/2]).

-import(pq_eps, [coefficient/4, re_pow/2, li2/1, from/2, plus/2, times/2, inverse/1]).

-define(PI, 3.141592653589793).
-define(GEV2_PB, 3.8937937e8).
-define(Q, 16777216).                                                   % S, T and MZ^2 are rounded to 1/Q, in units of the boson's mass^2

%% options: parameters of pq_ew and alpha, mmu; rs (GeV), fermion (electron, up, down), degrees (least angle to the beams, 1), cut (least energy of hard
%% photons over rs / 2, 1e-4), nodes (16), points (100000 for each of copies = 8), quark masses mu and md also regulate the photons of the quarks
-spec input(map()) -> map().
input(O) ->
    P = maps:merge(#{alpha => 1 / 137.03599911, mw => 80.403, mz => 91.1876, gz => 2.4952, mh => 120.0, me => 0.51099892e-3, mmu => 0.105658369, mtau => 1.77699,
                     mu => 0.062, md => 0.083, mc => 1.5, ms => 0.215, mt => 174.2, mb => 4.7, fermion => electron, degrees => 1, cut => 1.0e-4, nodes => 16,
                     points => 100000, copies => 8}, O),
    M = pq_ew:model(P), {Q, I} = case maps:get(fermion, P) of electron -> {-1, -0.5}; up -> {2 / 3, 0.5}; down -> {-1 / 3, -0.5} end,
    P#{model => M, ct => pq_ew:counterterms(M), charge => Q, isospin => I, g => pq_ew:couplings(Q, I, M)}.

%% the lowest order, pb
-spec born(annihilation | production, map()) -> float().
born(Kind, O) -> element(1, integrate(Kind, input(O), fun(_, _, _) -> [] end)).

%% #{born, corrected (pb), delta and its parts relative to the lowest order, error: the Monte Carlo error of delta}
-spec correction(annihilation | production, map()) -> #{atom() => float()}.
correction(annihilation, O) ->
    #{rs := E, charge := Q, cut := Cut} = P = input(O), {B, [Weak]} = integrate(annihilation, P, fun(S, T, _) -> [weak(S, T, P)] end),
    M = case maps:get(fermion, P) of electron -> maps:get(me, P); up -> maps:get(mu, P); down -> maps:get(md, P) end,
    {D, Er} = pq_ee_qed:delta(gamma_z, E, {0, 0}, #{parameters => (maps:with([alpha, mw, mz, gz, mh], P))#{me => M}, cos_max => cosine(P), omega => Cut * E / 2,
                                                   points => maps:get(points, P), copies => maps:get(copies, P)}),
    Qed = Q * Q * D / 100, Dl = Weak + Qed, #{born => B, corrected => B * (1 + Dl), delta => Dl, weak => Weak, photons => Qed, error => Q * Q * Er / 100};
correction(production, O) ->
    #{rs := E, cut := Cut} = P = input(O), {B, [Weak, Soft]} = integrate(production, P, fun(S, T, _) -> [weak(S, T, P), photonic(S, T, Cut * E / 2, P)] end),
    {H, Er} = hard(production, O#{omega => Cut * E / 2}), Dl = Weak + Soft + H / B,
    #{born => B, corrected => B * (1 + Dl), delta => Dl, weak => Weak, virtual_soft => Soft, hard => H / B, error => Er / B}.

%% production at one cosine between the electrons with soft photons up to omega (GeV) only: {weak, virtual and soft photons}
-spec angle(number(), map()) -> {float(), float()}.
angle(C, O) -> #{rs := E, mz := Mz, omega := W} = P = input(O), S = -(E * E - Mz * Mz) / 2 * (1 - C), {weak(S, E * E, P), photonic(S, E * E, W, P)}.

cosine(#{degrees := D}) -> math:cos(D * ?PI / 180).

%% {the lowest order, the averages of a list of functions of S, T, U}, GeV^2
integrate(Kind, #{rs := E, mz := Mz, alpha := Al, charge := Q, g := {Gl, Gr}, nodes := N} = P, F) ->
    S = E * E, Z = Mz * Mz, S > Z orelse error({pq_z_gamma, {below_threshold, E}}), D = S - Z, Y = math:atanh(cosine(P)),
    R = pq_top_weak:spread(
          fun({X, W}) ->
                  C = math:tanh(Y * X), {A, B} = {-D / 2 * (1 - C), -D / 2 * (1 + C)}, J = Y * (1 - C * C) * W * D / 2,
                  case Kind of
                      annihilation -> {J * (A * A + B * B + 2 * S * Z) / (A * B), F(S, A, B)};
                      production -> {-J * (S * S + B * B + 2 * A * Z) / (S * B), F(A, S, B)}
                  end
          end, pq_top_gluon:legendre(N)),
    T = lists:sum([J || {J, _} <- R]), Colours = if Q == -1 -> 1; true -> 3 end,
    {?GEV2_PB * ?PI * Al * Al * Q * Q * (Gl * Gl + Gr * Gr) / Colours / S / S * T, [lists:sum([J * V || {J, V} <- L]) / T || L <- columns(R)]}.
columns([{_, []} | _]) -> [];
columns(R) -> [[{J, hd(L)} || {J, L} <- R] | columns([{J, tl(L)} || {J, L} <- R])].

%% the weak part averaged over the helicities
weak(S, T, #{mw := Mw, alpha := Al, g := {Gl, Gr}, charge := Q, isospin := I, model := M, ct := Ct}) ->
    {L, R} = relative({Q, I}, {S / Mw / Mw, T / Mw / Mw}, M, Ct), Al / (4 * ?PI) * (Gl * Gl * L + Gr * Gr * R) / (Gl * Gl + Gr * Gr).

%%% Hard photons, Rust

%% production: pb, photons above omega (GeV); decay: the width with two photons above omega in the Z's rest frame, GeV;
%% {decay, Mass}: its distribution in the mass of the pair. lepton: electron (production) or muon. {value, error}
-spec hard(production | decay | {decay, number()}, map()) -> {float(), float()}.
hard(What, O) ->
    #{mz := Mz, alpha := Al, omega := W, points := N, copies := C} = P = input(O), {Gl, Gr} = pq_ew:couplings(-1, -0.5, maps:get(model, P)),
    {Kind, Rs, L0, Cm} = case What of production -> {0, maps:get(rs, P), electron, cosine(P)}; decay -> {1, 0.0, muon, 1.0}; {decay, X} -> {2, X, muon, 1.0} end,
    M = case maps:get(lepton, P, L0) of electron -> maps:get(me, P); muon -> maps:get(mmu, P) end,
    Vs = pq_top_weak:spread(
           fun(J) ->
                   _ = rand:seed(exsss, {1, J, 7919}),
                   {ok, {S, _}} = pq_nif:z_gamma_sum(Kind, [float(V) || V <- [Rs, M, Mz, Al, Gl, Gr, W, Cm]], [rand:uniform() || _ <- [1, 2, 3, 4, 5]], N), S / N
           end, lists:seq(1, C)),
    A = lists:sum(Vs) / C, {A, math:sqrt(lists:sum([(V - A) * (V - A) || V <- Vs]) / C / (C - 1))}.

%% Z -> mu- mu+ gamma at the mass X of the pair: #{born (d Gamma / dX), weak, virtual_soft}, photons softer than omega in the Z's rest frame. The muon's mass is
%% kept in the lowest order and in the logarithms; the virtual part is good for T, U >> m^2 only
-spec decay_mass(number(), map()) -> #{atom() => float()}.
decay_mass(X, O) ->
    #{mz := Mz, mmu := Mm, alpha := Al, omega := W, nodes := N, g := {Gl, Gr}} = P = input(O), {S, Z, M2} = {X * X, Mz * Mz, Mm * Mm},
    D = Z - S, B = math:sqrt(1 - 4 * M2 / S), Y = math:atanh(B),
    R = pq_top_weak:spread(
          fun({V, Wt}) ->
                  C = math:tanh(Y * V), T = D / 2 * (1 - C), U = D - T,
                  J = Y * (1 - C * C) / B * Wt * ((T * T + U * U + 2 * S * Z) / (T * U) - 2 * M2 * Z * (1 / T / T + 1 / U / U)),
                  {J, [weak(S, T, P), Al / ?PI * photonic(S, T, Mz, Mm, W, {(T + S) / 2 / Mz, (U + S) / 2 / Mz})]}
          end, pq_top_gluon:legendre(N)),
    A = lists:sum([J || {J, _} <- R]), [Weak, Soft] = [lists:sum([J * V || {J, V} <- L]) / A || L <- columns(R)],
    E2 = 4 * ?PI * Al, K = 2 * X * E2 * E2 * 8 * (Gl * Gl + Gr * Gr) / 6 / (2 * Mz) * D / (8 * ?PI * Z) * B / (8 * ?PI) / (4 * ?PI),
    #{born => K * A, weak => Weak, virtual_soft => Soft}.

%%% Virtual and soft photons of an electron line

photonic(S, T, W, #{alpha := Al, me := Me, mz := Mz}) -> E = math:sqrt(T), Al / ?PI * photonic(S, T, Mz, Me, W, {E / 2, (T - Mz * Mz) / 2 / E}).

%% form factor at S and soft photons up to W between electrons of the energies E1, E2; the photon's mass, 1 GeV here, drops out. In units of alpha / pi
photonic(S, T, Mz, M, W, {E1, E2}) ->
    L = math:log(abs(S) / M / M), [L1, L2] = [2 * math:log(2 * E / M) || E <- [E1, E2]],
    Soft = 2 * math:log(2 * W) * (L - 1) - (L1 * L1 + L2 * L2) / 4 + (L1 + L2) / 2 - ?PI * ?PI / 3 - li2(1 - 4 * E1 * E2 / abs(S)),
    Form = -(L - 1) * 2 * math:log(M) - L * L / 2 + 3 * L / 2 - 2 + (if S > 0 -> 2 / 3; true -> 1 / 6 end) * ?PI * ?PI, Z = Mz * Mz,
    Soft + Form + lists:nth(3, massless(S / Z, T / Z)) / 4.

%% 2 Re(one loop x Born) / Born^2 minus the massless form factor's, as pq_ee_qed's, for any signs: [eps^-2, eps^-1, 1]
massless(S0, T0) ->
    [S, T] = [round(X * ?Q) || X <- [S0, T0]], [{born, N, D} | Rows] = pq_ee_qed_table:table(0, 1),
    F = fun(X) -> lists:foldl(fun({I, A, B}, Acc) -> plus(Acc, times(coefficient(A, B, [S, X], ?Q), light(I, S / ?Q, X / ?Q))) end, {-2, []}, Rows) end,
    {-2, R} = times({-2, lists:zipwith(fun(X, Y) -> 2 * (X + Y) end, from(-2, F(T)), from(-2, F(?Q - S - T)))}, inverse(coefficient(N, D, [S, T], ?Q))),
    {-2, V} = times({-2, [-4.0, -6.0, -16.0]}, power(S0)), lists:zipwith(fun(X, Y) -> X - Y end, lists:sublist(R, 3), lists:sublist(V, 3)).

light({1, 0, 1, 0}, _, T) -> bubble(T);
light({0, 1, 0, 1}, S, _) -> bubble(S);
light({0, 0, 1, 1}, _, _) -> bubble(1.0);
light({1, 1, 1, 1}, S, T) ->
    Two = fun(P) -> times({-2, [2.0]}, P) end, L = ln(S) - ln(T), Sq = L * L - (if S * T < 0 -> ?PI * ?PI; true -> 0.0 end),
    Poles = plus(plus(Two(power(S)), Two(power(T))), times({-2, [-2.0]}, power(1.0))),
    times({0, [1 / (S * T)]}, {-2, lists:sublist(element(2, plus(Poles, {0, [-2 * li2(1 - 1 / S) - 2 * li2(1 - 1 / T) - Sq - ?PI * ?PI / 3]})), 3)}).

%% Re (-x - i0)^-eps, and the massless bubble
power(X) -> re_pow(ln(X), if X > 0 -> 1; true -> 0 end).
bubble(X) -> times({-1, [math:pow(2, K) || K <- lists:seq(0, 7)]}, power(X)).
ln(X) -> math:log(max(1.0e-300, abs(X))).

%%% The weak part, units of MW^2

%% {left, right} without alpha / (4 pi) at {S, T}
-spec relative({number(), float()}, {float(), float()}, pq_ew:model(), map()) -> {float(), float()}.
relative(F, {S, T}, M, Ct) ->
    {L, R} = expansions(F, S, T, M, Ct), {Tl, Tr} = triangles(F, S, T, M), {lists:nth(3, L) + Tl, lists:nth(3, R) + Tr}.

%% the coefficients of 1/eps^2 and 1/eps that must vanish, for both helicities
-spec poles({number(), float()}, {float(), float()}, pq_ew:model(), map()) -> [float()].
poles(F, {S, T}, M, Ct) -> {[A, B | _], [C, D | _]} = expansions(F, S, T, M, Ct), [A, B, C, D].

expansions({Q, I}, S, T, #{sw := Sw, cw := Cw, z := Z} = M, #{ze := Ze, aa := Aa, za := Za, az := Az, zz := Zz, gm := Dm, gp := Dp}) ->
    {G, Gr} = pq_ew:couplings(Q, I, M), E = if I > 0 -> 1; true -> -1 end, Qp = Q - E, {Gp, _} = pq_ew:couplings(Qp, -I, M), K = Cw / Sw,
    Wave = times({0, [2.0]}, times(times({0, [-4.0, 8.0, -4.0]}, inverse({0, [4.0, -2.0]})), pq_ee_weak_gz:tadpole())),
    Vz = plus(loops(z, S / Z, T / Z, 1.0), Wave),
    % over the lowest order's Q g; nb and nc are counted in both orders of the bosons
    Ws = [{v1, Qp / Q}, {v2, Gp / G}, {v3, 1.0}, {v4, Qp * Gp / Q / G}, {wa, K / Q / G}, {wb, E * K / G}, {wg, -1 / K / Q / G}, {wc, E / Q},
          {nb, E * Gp / Q / G / 2}, {nc, Qp * E * K / Q / G / 2}],
    W = lists:foldl(fun({N, X}, Acc) -> plus(times({0, [float(X)]}, loops(N, S, T, Z)), Acc) end, Wave, [X || {_, C} = X <- Ws, C /= 0]),
    % twice the counterterm of the amplitude over the lowest order; pq_ew has the electron's shifts of the couplings
    Counter = fun(X, Dx) ->
                      F = fun(J) -> [A, B, C, D, H] = [element(J, Y) || Y <- [Ze, Aa, Za, Az, Zz]], 4 * A + B - X * C / Q - Q * D / X + H + 2 * Dx(J) / X end, {-1, [F(1), F(2)]}
              end,
    Right = fun(J) -> -Q * element(J, Dp) end, Left = fun(J) -> Right(J) + 2 * I * (element(J, Dp) - element(J, Dm)) end,
    Fin = fun(X) -> lists:sublist(from(-2, X), 3) end,
    {Fin(plus(Counter(G, Left), plus(times({0, [G * G]}, Vz), times({0, [1 / (2 * Sw * Sw)]}, W)))), Fin(plus(Counter(Gr, Right), times({0, [Gr * Gr]}, Vz)))}.

%% photon and Z through a fermion loop to photon and Z, pq_ee_weak_gz's formula with the charge of the external fermion
triangles({Q, I}, S, T, #{z := Z, fermions := Fs} = M) ->
    U = Z - S - T, B = 4 * (T * T + U * U + 2 * S * Z) / (T * U), {Gl, Gr} = pq_ew:couplings(Q, I, M),
    F = fun(G) ->
                lists:sum([begin
                               {X, Y} = pq_ew:couplings(Qf, If, M), {V, A} = {(Y + X) / 2, (Y - X) / 2},
                               Outer = -32 * S * (S + Z) * triangle(Z, S, Ms), Inner = 32 * Z * (S + Z) * triangle(S, Z, Ms),
                               N * Qf * A * (Qf * Outer / S / G + V * (Outer + Inner) / (S - Z) / Q)
                           end || {N, Qf, If, Ms} <- Fs, Qf /= 0]) * 2 / B
        end,
    {-F(Gl), F(Gr)}.
%% pq_ew:triangle/3 for any sign
triangle(K, X, M) -> D = X - K, 1 / (2 * D) - (K / 2 * (pq_ew:b0(K, M, M) - pq_ew:b0(X, M, M)) - M * (c0(X / M) - c0(K / M))) / (D * D).
c0(S) when S < 0 -> A = math:log(math:sqrt(-S) / 2 + math:sqrt(1 - S / 4)), 2 * A * A;
c0(S) -> pq_ew:c0(S).

%% 2 Re (one loop x Born) / Born^2 of one structure, both orders of the bosons
loops(G, S0, T0, Z0) ->
    [S, T, Z] = [round(X * ?Q) || X <- [S0, T0, Z0]], [{born, N, D} | Rows] = case G of z -> pq_ee_weak_gz_table:table(z); _ -> pq_z_gamma_table:table(G) end,
    Fam = family(G),
    F = fun(X, Y) ->
                Inv = {S / ?Q, X / ?Q, Y / ?Q, Z / ?Q},
                lists:foldl(fun({I, A, C}, Acc) -> plus(Acc, times(coefficient(A, C, [S, X, Z], ?Q), master(Fam, I, Inv))) end, {-2, []}, Rows)
        end,
    times({0, [2.0]}, times(plus(F(T, Z - S - T), F(Z - S - T, T)), inverse(coefficient(N, D, [S, T, Z], ?Q)))).
family(G) when G =:= z; G =:= v1; G =:= v2; G =:= v3; G =:= v4 -> v;
family(G) when G =:= nb; G =:= nc -> G;
family(_) -> w.

%%% Master integrals, real parts, {S, T, U, Z}; the inner boson's mass is 1

master(v, {1, 0, 0, 0}, _) -> pq_ee_weak_gz:tadpole();
master(v, {1, 0, 1, 0}, {_, T, _, _}) -> mixed(T);
master(v, {0, 1, 0, 1}, {S, _, _, _}) -> bubble(S);
master(v, {0, 0, 1, 1}, {_, _, _, Z}) -> bubble(Z);
master(v, {1, 1, 0, 1}, {S, _, _, _}) -> {0, [(?PI * ?PI / 6 - li2(1 + S)) / S]};
master(v, {1, 0, 1, 1}, {_, T, _, Z}) -> {0, [corner_v(T, Z)]};
master(v, {1, 1, 1, 1}, {S, T, _, Z}) ->
    % box 10 of https://arxiv.org/abs/0712.1851
    L = ln(Z / ((1 - T) * S)),
    times({0, [1 / (S * T - S + Z)]},
          {-1, [L, li2(1 + (1 - T) / Z) - li2(1 + 1 / S) + 2 * li2(T) - 2 * li2(1 - Z / S) + 2 * li2(1 - Z / (S * (1 - T))) - 2 * ln(1 - T) * L]});
master(nb, {1, 1, 0, 0}, {_, _, _, Z}) -> bubble(Z);
master(nb, {1, 0, 1, 0}, {_, T, _, _}) -> mixed(T);
master(nb, {0, 1, 0, 1}, {_, _, U, _}) -> mixed(U);
master(nb, {1, 1, 1, 0}, {_, T, _, Z}) -> {0, [corner_v(T, Z)]};
master(nb, {1, 1, 0, 1}, {_, _, U, Z}) -> {0, [corner_v(U, Z)]};
master(nb, {1, 0, 1, 1}, {_, T, _, _}) -> {0, [-li2(T) / T]};
master(nb, {0, 1, 1, 1}, {_, _, U, _}) -> {0, [-li2(U) / U]};
master(nb, {1, 1, 1, 1}, {_, T, U, Z}) -> {0, [box_nb(T, U, Z)]};
master(nc, {1, 0, 1, 1}, {_, _, U, Z}) -> {0, [corner_w(U, Z)]};
master(nc, {0, 1, 1, 1}, {_, T, _, Z}) -> {0, [corner_w(T, Z)]};
master(nc, {1, 0, 0, 1}, {_, _, U, _}) -> mixed(U);
master(nc, {0, 1, 1, 0}, {_, T, _, _}) -> mixed(T);
master(nc, {1, 1, 1, 1}, {_, T, U, Z}) -> box_nc(T, U, Z);
master(w, {1, 0, 1, 0}, {_, T, _, _}) -> mixed(T);
master(w, {0, 1, 0, 1}, {S, _, _, _}) -> {-1, [1.0, pq_ew:b0(S, 1.0, 1.0)]};
master(w, {1, 1, 1, 0}, {_, T, _, _}) -> {0, [-li2(T) / T]};
master(w, {1, 1, 0, 1}, {S, _, _, _}) -> {0, [2 * c0(S) / S]};
master(w, {1, 0, 1, 1}, {_, T, _, Z}) -> {0, [corner_w(T, Z)]};
master(w, {0, 1, 1, 1}, {S, _, _, Z}) -> {0, [(c0(S) - c0(Z)) / (S - Z)]};
master(w, {1, 1, 1, 1}, {S, T, _, Z}) -> {0, [box_w(S, T, Z)]};
master(_, {0, 0, 1, 1}, {_, _, _, Z}) -> {-1, [1.0, pq_ew:b0(Z, 1.0, 1.0)]};
master(_, {A, B, C, D}, _) when A + B + C + D =:= 1 -> pq_ee_weak_gz:tadpole().

%% one massless and one massive line to the order eps: the integral over x of (x (1 - T + x T))^-eps, with - pi^2 where it is negative
mixed(T) when T < 0 -> pq_ee_weak_gz:bubble_t(T);
mixed(T) ->
    X0 = max(0.0, 1 - 1 / T), F = fun(P) -> along(fun(X) -> math:pow(ln(X) + ln(1 - T + X * T), P) end, [0.0, X0, 1.0]) end,
    times({0, [1.0, 0.0, ?PI * ?PI / 6]}, {-1, [1.0, -F(1), (F(2) - ?PI * ?PI * X0) / 2]}).

%% a massless line and two W, legs T, Z, 0;   two massless lines and a W, legs Z between the massless ones, T, 0
corner_w(T, Z) ->
    F = fun(X) -> A = off(1 - X * T), N = 1 - X * (1 - X) * Z, R = N / A - 1, if abs(R) < 1.0e-7 -> (1 - R / 2) / A; true -> ln(N / A) / (N - A) end end,
    -along(F, [0.0, 1.0 | [1 / T || T > 1]]).
corner_v(T, Z) ->
    F = fun(X) -> B = off(1 + X * (1 - T)), D = X * (T - Z - X * Z), R = D / B, if abs(R) < 1.0e-8 -> (1 - R / 2) / B; true -> ln((1 + X) * (1 - X * Z) / B) / D end end,
    Ps = [0.0, 1 / Z, 2 / Z] ++ [1 / (T - 1) || T > 1] ++ [(T - Z) / Z || T > Z], M = 2 * lists:max(Ps),
    -(along(F, [M | Ps]) + along(fun(Y) -> F(1 / Y) / (Y * Y) end, [0.0, 1 / M])).
off(X) -> if abs(X) < 1.0e-14 -> 1.0e-14; true -> X end.

%% a massless line and three W: a dispersion integral in T; for T > 1 its principal value
box_w(S, T, Z) ->
    H = fun(Y) ->
                P = Y * S + (1 - Y) * Z, D = P * P - 4 * S, Q = math:sqrt(max(abs(D), 1.0e-16)),
                G = if D > 0 -> fun(X) -> ln((2 * S * X - P - Q) / (2 * S * X - P + Q)) end; true -> fun(X) -> 2 * math:atan((2 * S * X - P) / Q) end end,
                (G(Y) - G(0.0)) / Q
        end,
    Ps = [0.0, 1.0] ++ [Y || S > 4, Y <- [(2 * math:sqrt(S) - Z) / (S - Z)], Y > 0, Y < 1],
    if T > 1 ->
           Y0 = 1 - 1 / T, H0 = H(Y0), along(fun(Y) -> D = Y - Y0, if abs(D) < 1.0e-9 -> 0.0; true -> (H(Y) - H0) / (D * T) end end, [Y0 | Ps]) + H0 / T * math:log((1 - Y0) / Y0);
       true -> along(fun(Y) -> H(Y) / (1 - (1 - Y) * T) end, Ps) end.

%% two massless lines joined by the Z and two W joined by the photon
box_nb(T, U, Z) ->
    along(fun(X) -> P = (1 - X * T) * (1 - (1 - X) * U), R = P / Z, if abs(R + 1) < 1.0e-8 -> -1 / Z; true -> ln(R) / (P + Z) end end,
          [0.0, 1.0] ++ [1 / T || T > 1] ++ [1 - 1 / U || U > 1]).

%% two massless lines joined by the photon and two W joined by the Z. With the Feynman parameters y w, y (1 - w) of the W and v of the massless lines the
%% denominator is y (1 - Z y w (1 - w) - (1 - y) (U v w + T (1 - v) (1 - w))): v and y by hand, w on a path below the real axis for T > 1
box_nc(T, U, Z) when U > 1 -> box_nc(U, T, Z);
box_nc(T, U, Z) ->
    One = {1.0, 0.0},
    F = fun(X) ->
                {W, Dw} = if T > 1 -> {{X, -X * (1 - X)}, {1.0, 2 * X - 1}}; true -> {{X, 0.0}, One} end, V = sub(One, W),
                % at y = 1 and, for v = 0 and 1, at y = 0
                C = sub(One, scale(Z, mul(W, V))), A = sub(One, scale(T, V)), B = sub(One, scale(U, W)), [Lc, La, Lb] = [log(Y) || Y <- [C, A, B]],
                A1 = sub(C, A), B1 = sub(C, B), Det = sub(mul(A, B1), mul(B, A1)),
                L = divide(sub(divide(add(La, One), A), divide(add(Lb, One), B)), sub(B, A)),
                Ra = divide(add(A, A1), mul(A, Det)), Rb = divide(add(B, B1), mul(B, Det)),
                {element(1, divide(Dw, mul(A, B))), element(1, mul(add(L, sub(mul(Ra, sub(Lc, La)), mul(Rb, sub(Lc, Lb)))), Dw))}
        end,
    E = 1.0e-13, [I0, I1] = [along(fun(X) -> element(J, F(X + E)) end, [0.0, 0.5, 1.0 - 2 * E]) || J <- [1, 2]], {-1, [-I0, I1 - I0]}.

%% an integral over the intervals between the points, which may be singular
along(F, Ps0) -> [P | Ps] = lists:usort(Ps0), {_, S} = lists:foldl(fun(B, {A, Acc}) -> {B, Acc + pq_ee_weak_gz:tanh_sinh(F, A, B)} end, {P, 0.0}, Ps), S.

add({A, B}, {C, D}) -> {A + C, B + D}.
sub({A, B}, {C, D}) -> {A - C, B - D}.
mul({A, B}, {C, D}) -> {A * C - B * D, A * D + B * C}.
divide(X, {C, D}) -> N = C * C + D * D, mul(X, {C / N, -D / N}).
scale(K, {A, B}) -> {K * A, K * B}.
log({A, B}) -> {math:log(A * A + B * B) / 2, math:atan2(B, A)}.
