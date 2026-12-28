%% Boxes e-(k1) e+(k2) -> f(p1) fbar(p2) with two vector bosons, a massless electron and massive f, in units of the W's mass: tensor
%% reduction in four dimensions (the boxes are finite in the ultraviolet) and amplitudes between spinors, solved for the coefficients of
%% gamma^mu PL, gamma^mu PR, D^mu / m PL and D^mu / m PR of the f line. direct: the first boson goes from the electron to f; crossed: to fbar.
-module(pq_ee_box).
-export([box/6, heavy/5, photons/5, photon_z/7, z_triangles/4]).
-import(pq_ee_int,[add/2,sub/2,mul/2,sc/2,sum/1]).
r(X) -> {float(X), 0.0}.
%% matrices as lists of rows of complex numbers, chiral representation: PL = first two
mm(A, B) -> Bt = tr(B), [[sum([mul(X, Y) || {X, Y} <- lists:zip(R, C)]) || C <- Bt] || R <- A].
tr([[] | _]) -> []; tr(M) -> [[hd(R) || R <- M] | tr([tl(R) || R <- M])].
ma(A, B) -> [[add(X, Y) || {X, Y} <- lists:zip(R, Q)] || {R, Q} <- lists:zip(A, B)].
ms(C, A) -> [[mul(C, X) || X <- R] || R <- A].
g(M) -> Z = {0.0, 0.0}, O = {1.0, 0.0}, N = {-1.0, 0.0}, I = {0.0, 1.0}, J = {0.0, -1.0},
    case M of 0 -> [[Z, Z, O, Z], [Z, Z, Z, O], [O, Z, Z, Z], [Z, O, Z, Z]];
        1 -> [[Z, Z, Z, O], [Z, Z, O, Z], [Z, N, Z, Z], [N, Z, Z, Z]];
        2 -> [[Z, Z, Z, J], [Z, Z, I, Z], [Z, I, Z, Z], [J, Z, Z, Z]];
        3 -> [[Z, Z, O, Z], [Z, Z, Z, N], [N, Z, Z, Z], [Z, O, Z, Z]] end.
met(0) -> 1.0; met(_) -> -1.0.
sl(P) -> lists:foldl(fun ma/2, z(), [ms(r(met(M) * lists:nth(M + 1, P)), g(M)) || M <- [0, 1, 2, 3]]).
z() -> [[{0.0, 0.0} || _ <- [1, 2, 3, 4]] || _ <- [1, 2, 3, 4]].
one(X) -> [[if I =:= J -> r(X); true -> r(0) end || J <- [1, 2, 3, 4]] || I <- [1, 2, 3, 4]].
pr(l) -> [[if I =:= J, I < 3 -> r(1); true -> r(0) end || J <- [1, 2, 3, 4]] || I <- [1, 2, 3, 4]];
pr(r) -> [[if I =:= J, I > 2 -> r(1); true -> r(0) end || J <- [1, 2, 3, 4]] || I <- [1, 2, 3, 4]].
dot([A, B, C, D], [E, F, G, H]) -> A * E - B * F - C * G - D * H.
vs(A, P, B, Q) -> [A * X + B * Y || {X, Y} <- lists:zip(P, Q)].
%% columns (p-slash + m) e_i as spinors: any basis of the two solutions; bar u = row e_i^T (p-slash + m)
kin(S, T, M2) -> E = math:sqrt(S) / 2, B = math:sqrt(1 - 4 * M2 / S), C = (T - M2 + S / 2) / (S / 2 * B), Sn = math:sqrt(max(0.0, 1 - C * C)),
    {[E, 0.0, 0.0, E], [E, 0.0, 0.0, -E], [E, E * B * Sn, 0.0, E * B * C], [E, -E * B * Sn, 0.0, -E * B * C]}.
%% scalar functions are given: Sf = #{d0, c = {C0 without line 0, 1, 2, 3}, b = #{ {I, J} => B0 }}, lines 0: boson a (k), 1: electron (k - k1), 2: boson b (k - q), 3: f (k - p)
tens(Sf, Rs = {R1, R2, R3}, {M0, M1, M2, M3}) ->
    #{d0 := D0, c := {Ca, Cb, Cc, Cd}, b := B} = Sf, F = fun(R, M) -> dot(R, R) - M + M0 end, F1 = F(R1, M1), F2 = F(R2, M2), F3 = F(R3, M3),
    G = [[2 * dot(X, Y) || Y <- tuple_to_list(Rs)] || X <- tuple_to_list(Rs)], Gi = inv(G),
    Ap = fun(L) -> [sum([sc(A, V) || {A, V} <- lists:zip(R, L)]) || R <- Gi] end,
    Fs = [F1, F2, F3],
    Dv = Ap([sub(sub(C, Ca), sc(Fk, D0)) || {C, Fk} <- lists:zip([Cb, Cc, Cd], Fs)]),
    % C_i of the pinched integrals; without line n: lines 0, a, b
    C2 = fun(L1, L2, C0) -> {Ra, Ma} = ln(L1, Rs, {M1, M2, M3}), {Rb, Mb} = ln(L2, Rs, {M1, M2, M3}), Fa = F(Ra, Ma), Fb = F(Rb, Mb),
                        X = 2 * dot(Ra, Ra), Y = 2 * dot(Ra, Rb), W = 2 * dot(Rb, Rb), Dt = X * W - Y * Y, B12 = maps:get({L1, L2}, B),
                        U = sub(sub(maps:get({0, L2}, B), B12), sc(Fa, C0)), V = sub(sub(maps:get({0, L1}, B), B12), sc(Fb, C0)),
                        {sc(1 / Dt, sub(sc(W, U), sc(Y, V))), sc(1 / Dt, sub(sc(X, V), sc(Y, U)))} end,
    {B2, B3} = C2(2, 3, Cb), {E1, E3} = C2(1, 3, Cc), {H1, H2} = C2(1, 2, Cd),
    % without line 0: momentum shifted by R1 (k -> k + r1), lines 1, 2, 3
    Z2 = vs(1.0, R2, -1.0, R1), Z3 = vs(1.0, R3, -1.0, R1), Xa = 2 * dot(Z2, Z2), Ya = 2 * dot(Z2, Z3), Wa = 2 * dot(Z3, Z3), Da = Xa * Wa - Ya * Ya,
    Fp = dot(Z2, Z2) - M2 + M1, Fq = dot(Z3, Z3) - M3 + M1, B23 = maps:get({2, 3}, B),
    Ua = sub(sub(maps:get({1, 3}, B), B23), sc(Fp, Ca)), Va = sub(sub(maps:get({1, 2}, B), B23), sc(Fq, Ca)),
    A2 = sc(1 / Da, sub(sc(Wa, Ua), sc(Ya, Va))), A3 = sc(1 / Da, sub(sc(Xa, Va), sc(Ya, Ua))), A1 = sc(-1.0, sum([Ca, A2, A3])),
    O = {0.0, 0.0},
    D00 = sc(0.5, sum([Ca, sc(2 * M0, D0) | [sc(Fk, V) || {Fk, V} <- lists:zip(Fs, Dv)]])),
    Cn = [[O, B2, B3], [E1, O, E3], [H1, H2, O]], C0i = [A1, A2, A3],
    Dij = [Ap([sum([lists:nth(I, lists:nth(K, Cn)), sc(-1.0, lists:nth(I, C0i)), sc(-lists:nth(K, Fs), lists:nth(I, Dv)), if K =:= I -> sc(-2.0, D00); true -> O end]) || K <- [1, 2, 3]]) || I <- [1, 2, 3]],
    {D0, Dv, D00, Dij}.
ln(I, Rs, Ms) -> {element(I, Rs), element(I, Ms)}.
inv(M) -> N = length(M), E = [[if I =:= J -> 1.0; true -> 0.0 end || J <- lists:seq(1, N)] || I <- lists:seq(1, N)], tr2([pq_ee_vertex:solve(M, [lists:nth(J, R) || R <- E]) || J <- lists:seq(1, N)]).
tr2([[] | _]) -> []; tr2(M) -> [[hd(R) || R <- M] | tr2([tl(R) || R <- M])].
%% S, T: T = (k1 - p1)^2 for direct, (k1 - p2)^2 for crossed is U = 2 M2 - S - T and has to be used in Sf
%% returns [{He, [L, R, DL, DR]}] for {coupling a, coupling b} of the f line = {{Al, Ar}, {Bl, Br}}, those of the electron taken out
box(Kind, S, T, #{t := Mf, ma := Ma, mb := Mb, mi := Mi}, Sf, {Cpa, Cpb}) ->
    {K1, K2, P1, P2} = kin(S, T, Mf), M = math:sqrt(Mf), Mn = math:sqrt(Mi), Q = vs(1.0, K1, 1.0, K2),
    R3 = case Kind of direct -> P1; crossed -> P2 end, Rs = {K1, Q, R3}, {D0, Dv, D00, Dij} = tens(Sf, vneg(Rs), {Ma, 0.0, Mb, Mi}),
    % k^rho -> sum r_i D_i with r = - k1, - q, - p
    Rl = [[-X || X <- V] || V <- tuple_to_list(Rs)],
    Dr = [sum([sc(lists:nth(R, V), D) || {V, D} <- lists:zip(Rl, Dv)]) || R <- [1, 2, 3, 4]],
    Drs = [[sum([if A =:= B -> sc(met(A - 1), D00); true -> {0.0, 0.0} end | [sc(lists:nth(A, V) * lists:nth(B, W), D) || {V, Row} <- lists:zip(Rl, Dij), {W, D} <- lists:zip(Rl, Row)]]) || B <- [1, 2, 3, 4]] || A <- [1, 2, 3, 4]],
    Gs = [g(X) || X <- [0, 1, 2, 3]], Cp = fun({A, B}) -> ma(ms(r(A), pr(l)), ms(r(B), pr(r))) end,
    Ga = [mm(X, Cp(Cpa)) || X <- Gs], Gb = [mm(X, Cp(Cpb)) || X <- Gs],
    % f line: numerator F0 + k_rho F1^rho
    {F0, Sg} = case Kind of direct -> {ma(sl(P1), one(Mn)), -1.0}; crossed -> {ma(ms(r(-1), sl(P2)), one(Mn)), 1.0} end,
    Lo = [ms(r(met(X) * Sg), g(X)) || X <- [0, 1, 2, 3]],
    Ub = [lists:nth(I, ma(sl(P1), one(M))) || I <- [1, 2]], Vv = [lists:nth(I, tr(ma(sl(P2), one(-M)))) || I <- [1, 2]],
    Lp = fun(H) -> [[ms2(U, H, V) || V <- Vv] || U <- Ub] end,
    Fl = fun(N, A, B) -> H = case Kind of direct -> mm(mm(lists:nth(A, Ga), N), lists:nth(B, Gb)); crossed -> mm(mm(lists:nth(B, Gb), N), lists:nth(A, Ga)) end, Lp(H) end,
    FF = [[{Fl(F0, A, B), [Fl(N, A, B) || N <- Lo]} || B <- [1, 2, 3, 4]] || A <- [1, 2, 3, 4]],
    [{He, begin
            % electron: bar v(k2) g_beta (k1 - k) g_alpha P u(k1), spinors: row of k2-slash, column of k1-slash
            {Row, Col} = espin(K1, K2, He), El = fun(N, A, B) -> ms2(Row, mm(mm(lists:nth(B, Gs), N), mm(lists:nth(A, Gs), pr(He))), Col) end,
            E0 = sl(K1), Eo = [ms(r(-met(X)), g(X)) || X <- [0, 1, 2, 3]],
            Tot = lists:foldl(fun(X, Acc) -> [[add(P, O) || {P, O} <- lists:zip(U, V)] || {U, V} <- lists:zip(X, Acc)] end, [[{0.0, 0.0} || _ <- [1, 2]] || _ <- [1, 2]],
                    [begin W = met(A - 1) * met(B - 1), {T0, T1} = lists:nth(B, lists:nth(A, FF)), X0 = El(E0, A, B), X1 = [El(N, A, B) || N <- Eo],
                            [[sc(W, sum([mul(mul(X0, D0), at(T0, I, J)) |
                                        [mul(at(T1r, I, J), mul(X0, Dx)) || {T1r, Dx} <- lists:zip(T1, Dr)] ++ [mul(mul(Xr, Dx), at(T0, I, J)) || {Xr, Dx} <- lists:zip(X1, Dr)]
                                            ++ [mul(mul(Xr, D), at(Ts, I, J)) || {Xr, RowD} <- lists:zip(X1, Drs), {Ts, D} <- lists:zip(T1, RowD)]])) || J <- [1, 2]] || I <- [1, 2]] end || A <- [1, 2, 3, 4], B <- [1, 2, 3, 4]]),
            % structures
            Jm = [ms2(Row, mm(G, pr(He)), Col) || G <- Gs], Dd = vs(1.0, P1, -1.0, P2),
            Vec = fun(H) -> mm2([ms(sc(met(X), lists:nth(X + 1, Jm)), mm(lists:nth(X + 1, Gs), pr(H))) || X <- [0, 1, 2, 3]]) end,
            Jd = sum([sc(met(X) * lists:nth(X + 1, Dd), lists:nth(X + 1, Jm)) || X <- [0, 1, 2, 3]]),
            St = [Lp(Vec(l)), Lp(Vec(r)), Lp(ms(sc(1 / M, Jd), pr(l))), Lp(ms(sc(1 / M, Jd), pr(r)))],
            csolve([[at(X, I, J) || X <- St] || I <- [1, 2], J <- [1, 2]], [at(Tot, I, J) || I <- [1, 2], J <- [1, 2]]) end} || He <- [l, r]].
vneg({A, B, C}) -> N = fun(V) -> [-X || X <- V] end, {N(A), N(B), N(C)}.
mm2(L) -> lists:foldl(fun ma/2, z(), L).
at(M, I, J) -> lists:nth(J, lists:nth(I, M)).
ms2(U, H, V) -> sum([mul(X, sum([mul(A, B) || {A, B} <- lists:zip(R, V)])) || {X, R} <- lists:zip(U, H)]).
%% k1 along +z, k2 along -z: nonzero row of k2-slash and column of k1-slash for a chirality; k-slash g0 basis
espin(K1, K2, H) -> A = sl(K1), B = sl(K2),
    Col = hd([C || C <- tr(A), big(ms3(pr(H), C))]), Row = hd([R || R <- B, big(R), lists:any(fun(G) -> big([ms2(R, mm(g(G), pr(H)), Col)]) end, [1, 2])]), {Row, Col}.
ms3(M, V) -> [sum([mul(A, B) || {A, B} <- lists:zip(R, V)]) || R <- M].
big(V) -> lists:any(fun({A, B}) -> abs(A) + abs(B) > 1.0e-9 end, V).
%% complex linear system
csolve(M, Y) -> A = [R ++ [B] || {R, B} <- lists:zip(M, Y)], cg(A, length(M), 1).
cg(A, N, K) when K > N -> [lists:last(R) || R <- A];
cg(A, N, K) -> {Up, Dn} = lists:split(K - 1, A), [P | Rest] = lists:sort(fun(X, Y) -> n(lists:nth(K, X)) >= n(lists:nth(K, Y)) end, Dn), D = lists:nth(K, P), P1 = [pq_ee_int:dv(X, D) || X <- P],
    E = fun(R) -> F = lists:nth(K, R), [sub(X, mul(F, Y)) || {X, Y} <- lists:zip(R, P1)] end, cg([E(R) || R <- Up] ++ [P1] ++ [E(R) || R <- Rest], N, K + 1).
n({A, B}) -> A * A + B * B.
%% scalar functions of a box with two equal heavy bosons
heavy(S, T, Mf, M2, Mi) ->
    L = fun(P, A, B) -> {_, X} = pq_ee_int:b0(P, A, B), X end, Z = {0, 1}, Ct = pq_ee_int:ct(T, Mf, M2, Mi),
    #{d0 => pq_ee_int:d0s(Mf, S, T, M2, Mi), c => {Ct, pq_ee_int:c0s(Mf, S, M2, Mi), Ct, pq_ee_int:c0s(0.0, S, M2, 0.0)},
            b => #{{0, 1} => L(Z, M2, Z), {1, 2} => L(Z, Z, M2), {0, 2} => L(S, M2, M2), {0, 3} => L(Mf, M2, Mi), {2, 3} => L(Mf, M2, Mi), {1, 3} => L(T, Z, Mi)}}.
%% scalar functions of a box with two photons; V = t (direct) or u (crossed), La: the photon's mass^2
photons(S, V, Mt, Me2, La) ->
    Lx = math:log(math:sqrt(Me2 * Mt) / (Mt - V)), So = pq_ee_int:soft(V, Mt, Me2, La), {_, Bt} = pq_ee_int:b0(V, {0, 1}, Mt),
    #{d0 => sc(-2 * Lx / (S * (Mt - V)), {math:log(La / S), math:pi()}), c => {So, pq_ee_int:c0s(Mt, S, 1.0e-13, Mt), So, pq_ee_int:ee(S, Me2)},
            b => #{{0, 1} => shell(Me2), {1, 2} => shell(Me2), {0, 2} => {2 - math:log(S), math:pi()}, {0, 3} => shell(Mt), {2, 3} => shell(Mt), {1, 3} => Bt}}.
%% B0(m^2; 0, m)
shell(M) -> {2 - math:log(M), 0.0}.
%% the triangles photon, f, Z and photon, electron, Z do not depend on the angle and take the longest
z_triangles(S, Mt, Me2, Z) -> {pq_ee_int:c0([S, Mt, Mt, {0, 1}, Z, Mt], 40), pq_ee_int:c0([Me2, Me2, S, {0, 1}, Me2, Z], 40)}.
%% scalar functions of a box with a photon and a Z boson; az: the photon is the first boson, za: the Z boson
photon_z(Kind, {Cf, Ce}, S, V, Mt, {Me2, La}, Z) ->
    Q = fun pq_cc_oneloop:q/1, So = pq_ee_int:soft(V, Mt, Me2, La), {Jr, Ji} = pq_oneloop:soft_box(Q(V), Q(Me2), Q(Mt), Q(S), Q(Me2), Q(Mt), Q(Z), 50),
    D0 = sc(1 / (Z - S), sub({pq_mp:to_float(Jr), pq_mp:to_float(Ji)}, So)), Hv = pq_ee_int:ct(V, Mt, Z, Mt),
    [{_, Bt}, {_, Bs}, {_, Bz}] = [pq_ee_int:b0(X, A, B) || {X, A, B} <- [{V, {0, 1}, Mt}, {S, {0, 1}, Z}, {Mt, Z, Mt}]], Be = {1 - math:log(Z), 0.0}, Ep = shell(Me2), Fp = shell(Mt),
    case Kind of
        az -> #{d0 => D0, c => {Hv, Cf, So, Ce}, b => #{{0, 1} => Ep, {1, 2} => Be, {0, 2} => Bs, {0, 3} => Fp, {2, 3} => Bz, {1, 3} => Bt}};
        za -> #{d0 => D0, c => {So, Cf, Hv, Ce}, b => #{{0, 1} => Be, {1, 2} => Ep, {0, 2} => Bs, {0, 3} => Bz, {2, 3} => Fp, {1, 3} => Bt}} end.
