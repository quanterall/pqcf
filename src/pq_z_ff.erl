%% Z -> f fbar at one loop with all masses: electroweak corrections in the scheme with alpha(0), and photons.
%%
%%   Gamma = Gamma0 (1 + weak + virtual_soft + hard)
%%
%% weak: the vertices of pq_ee_vertex without the photon, the fermion's field constants of pq_ee_ff and the counterterms of pq_ew. With the couplings gL, gR
%% the counterterm is g (dZe + dZzz / 2) - Q dZaz / 2 + dg, and the poles of both chiralities cancel. The photon's part is that of a gluon
%% (pq_qcd_pair) with Q^2 alpha for CF alpha_s, separately for the vector and the axial current. Its virtual and soft part has photons below cut GeV.
-module(pq_z_ff).
-export([width/1, weak/1, photon/1]).

-define(PI, 3.141592653589793).

%% options: those of pq_ee_ff:parameters/1 (f: the fermion, mw, mz, mh, the fermions' masses, alpha) and cut (GeV, default 1e-10). Widths in GeV
-spec width(map()) -> #{atom() => float()}.
width(O) ->
    #{born := B, weak := W} = weak(O), #{virtual_soft := V, hard := H} = photon(O),
    #{born => B, weak => W, virtual_soft => V, hard => H, soft_width => B * (1 + W + V), total => B * (1 + W + V + H)}.

%% {vector, axial vector} parts of the couplings squared, as shares of the lowest order
shares(#{mz := Mz, mf := M, q := Q, i3 := I} = P) ->
    M + M < Mz orelse error({?MODULE, {below_threshold, M}}),
    {L, R} = pq_ee_vertex:couplings(z, Q, I, pq_ew:model(P)), X = M * M / Mz / Mz, V = math:pow((L + R) / 2, 2) * (1 + 2 * X), A = math:pow((L - R) / 2, 2) * (1 - 4 * X), {V / (V + A), A / (V + A), V + A}.

%% photons: parts of the lowest order
-spec photon(map()) -> #{atom() => float()}.
photon(O) ->
    #{mz := Mz, mf := M, q := Q, alpha := Al} = P = pq_ee_ff:parameters(O), {V, A, _} = shares(P), E = maps:get(cut, O, 1.0e-10),
    [{V1, S1, H1}, {V2, S2, H2}] = [pq_qcd_pair:parts(K, Mz * Mz, M, M, E, 24) || K <- [v, a]], U = Q * Q * Al / ?PI,
    #{virtual_soft => U * (V * (V1 + S1) + A * (V2 + S2)), hard => U * (V * H1 + A * H2)}.

%% the lowest order in GeV, the weak correction in parts of it, and the largest pole left
-spec weak(map()) -> #{atom() => float()}.
weak(O) ->
    #{mw := Mw, mz := Mz, mf := M, mp := Mp, q := Q, i3 := I, nc := Nc, alpha := Al} = P = pq_ee_ff:parameters(O), {_, _, Sum} = shares(P),
    #{sw := Sw, cw := Cw, z := Z, h := H} = Mo = pq_ew:model(P), X = fun pq_top_weak:exact/1, {T, Tp, S2, C2} = {X(M * M / Mw / Mw), X(Mp * Mp / Mw / Mw), Sw * Sw, Cw * Cw}, La = 1.0e-8,
    #{ze := Ze, zz := Zz, az := Az, s := Ds} = pq_ew:counterterms(Mo),
    {L, R, D1, D2} = pq_ee_vertex:sum4([Y || {_, Y} <- pq_ee_vertex:vertex(z, #{s => X(Z), t => T, tp => Tp, q => Q, i3 => I, model => Mo, la => La, zx => X(Z), hx => X(H), cl => [z, h, w]})]),
    {Gl, Gr} = pq_ee_vertex:couplings(z, Q, I, Mo), {Fl, Fr, _} = pq_ee_ff:fields(T, Tp, Q, I, Mo, La), Cr = -Sw / Cw * Q / C2, Cl = Cr + I / (Sw * Cw) * (S2 - C2) / C2,
    Add = fun(L0) -> {lists:sum([K * A || {K, {A, _}} <- L0]), lists:sum([K * B || {K, {_, B}} <- L0])} end, Re = fun({A, {B, _}}) -> {A, B} end,
    Total = fun(V, G, F, C) -> Add([{1, Re(V)}, {G, Re(F)}, {G, Ze}, {G / 2, Zz}, {-Q / 2, Az}, {C, Ds}]) end,
    {Pl, L1} = Total(L, Gl, Fl, Cl), {Pr, R1} = Total(R, Gr, Fr, Cr), {_, D} = Add([{0.5, Re(D1)}, {0.5, Re(D2)}]),
    Y = M * M / Mz / Mz, B2 = 1 - 4 * Y, {V0, A0, V1, A1} = {(Gl + Gr) / 2, (Gl - Gr) / 2, (L1 + R1) / 2, (L1 - R1) / 2},
    #{born => Al * Nc * Mz / 3 * math:sqrt(B2) * Sum, weak => Al / 2 / ?PI * (V0 * V1 * (1 + 2 * Y) + (A0 * A1 - V0 * D) * B2) / Sum, pole => max(abs(Pl), abs(Pr))}.
