%% Probe p-branes and Dp-branes in general backgrounds: hep-th/0211181 and hep-th/0206253, the membrane p = 2 and the D2-brane.
%% Reference: one Lagrangian on three tangent vectors, the action with the multipliers l0, l^i, k^i, whose momenta, energy, constraints and Euler-Lagrange equations
%% are formed by differences (exact for a quadratic function, else with the step 2^-60 or 2^-100 at 400 bits), and the Nambu-Goto and Dirac-Born-Infeld Lagrangians.
%% The generic background of m2_branes.erl and strings_b.erl: coordinates 0, 3, 4 (no field depends on them) and 1, 2, with g_MN, b_MN and the 3-form bilinear in x^1, x^2.
-module(probe_branes).
-export([ids/0, run/2]).
-import(bz, [f/1, a/2, s/2, m/2, m/1, sum/1, d/2, r/1, n/1, sq/1, ev/2, row/4, row/5]).
-import(m2_branes, [gmn/1, tens/1, cramer/2, add/2, sc/2, e/2, df/1, half/1, pt/0, mg/1]).
-import(probe_strings, [gg/3, up/2, gammas/1, nm/2, ya/1, ix/0, nth/2, dv/3]).
-import(strings_b, [bmn/1, bb/3, bten/1]).
ids() -> ["hep-th/0211181", "hep-th/0206253"].
run(Id, Dir) ->
    T = bz:load(Dir, [case C of $/ -> $_; _ -> C end || C <- Id]), E = fun(K, N) -> ev(maps:get(K, T), N) end, Tg = tags(Id), Sg = case Id of "hep-th/0211181" -> 1; _ -> -1 end,
    Fam = [fun() -> family(E, T, K, Tg, Sg) end || K <- ["s", "sd", "l", "ld", "a", "ad"]],
    {Title, Jobs} = case Id of
        "hep-th/0211181" -> {"Probe branes dynamics: exact solutions in general backgrounds", [fun() -> polyakov(E) end, fun() -> hamilton(E, Tg) end, fun() -> field(E, T, Tg) end, fun() -> dbrane(E, T, Tg) end] ++ Fam ++ [fun() -> routh(E, "a") end, fun() -> routh(E, "ad") end, fun() -> diagonal(E, Tg, Sg) end]};
        _ -> {"Probe branes dynamics in nonconstant background fields", [fun() -> field(E, T, Tg) end, fun() -> dbrane(E, T, Tg) end] ++ Fam ++ [fun() -> diagonal(E, Tg, Sg) end, fun() -> mirage(E) end]}
    end,
    bz:table(Id, Title, Jobs).
%% where a formula is printed: a label of the paper or a section
tags("hep-th/0211181") ->
    L = #{"La1" => "(oa)", "La2" => "(oa)", "c0" => "(pbic0)", "cj" => "(pbicj)", "pbem" => "(pbem)", "LD" => "(oda)", "Dc0" => "(Dpbic0)", "Dcj" => "(Dpbicj)", "Dck" => "(Dpbick)", "Dc0p" => "(Dpbic0')", "Dpbem" => "(Dpbem)", "dbi" => "(Decs)",
        "sL" => "(osga)", "sc0" => "(c0s)", "sci" => "(cis)", "sp0" => "(p0)", "sP" => "(gms)", "sU" => "(ecs)", "sA" => "(ems)", "se" => "(ems)", "sdc0" => "(Dpbic0's)", "sdcj" => "(Dpbicjs)", "sdck" => "(Dpbicjs)", "sdp0" => "(Dp0)", "sdP" => "(Dgms)", "sdU" => "(Decs)", "sdA" => "(Dems)", "sde" => "(Dems)",
        "lL" => "(olga)", "lc0" => "(c0l)", "lci" => "(cil)", "lp0" => "(p0l)", "lP" => "(gml)", "ldc0" => "(Dpbic0'l)", "ldcj" => "(Dpbicjl)", "ldck" => "(Dpbicjl)", "ldp0" => "(Dp0l)", "ldP" => "(Dgml)", "ac0" => "(c0g)", "aci" => "(cig)", "aUi" => "(emg)", "aAi" => "(emg)", "aei" => "(emga)",
        "adc0" => "(Dpbic0'g)", "adcj" => "(Dpbicjg)", "adck" => "(Dpbickg)", "adP" => "(gmgcd)", "adUi" => "(emgd)", "adAi" => "(emgd)", "adei" => "(emgad)", "t1" => "(tsol1)", "eed" => "(eed)", "fia" => "(fia)", "fir" => "(fir)"},
    fun(K) -> maps:get(K, L, case K of "s" ++ _ -> "S.3.1"; "l" ++ _ -> "S.3.2"; _ -> "S.3.3" end) end;
tags(_) -> fun("La1") -> "S.2"; ("c0") -> "S.2"; ("cj") -> "S.2"; ("pbem") -> "S.2"; ("LD") -> "S.3"; ("dbi") -> "S.3.1"; ("sd" ++ _) -> "S.3.1"; ("ld" ++ _) -> "S.3.2"; ("l" ++ _) -> "S.2.2"; (_) -> "S.2.1" end.

%%% the Lagrangian. C = {l0, {l1, l2}, {k1, k2}, T, exp(a Phi), {F01, F02, F12}} with F the constant field; 2 pi alpha' F + b is the total one
pal() -> f({3, 5}).                                                       % pi alpha'
par("p") -> {f({2, 3}), {f({3, 10}), f({-2, 5})}, {f(0), f(0)}, f({3, 8}), f(1), {f(0), f(0), f(0)}};
par("d") -> {f({2, 3}), {f({3, 10}), f({-2, 5})}, {f({1, 4}), f({5, 7})}, f({3, 8}), f({7, 5}), {f({2, 9}), f({-1, 3}), f({4, 7})}}.
wz(Y, U, V, W) -> G = fun(L, I) -> nth(I, L) end, sum([m(X, det3([[G(L, Q) || Q <- [I, J, K]] || L <- [U, V, W]])) || {{I, J, K}, X} <- m2_branes:bmn(Y)]).
det3([[A, B, C], [D, E, F], [G, H, I]]) -> sum([m(A, s(m(E, I), m(F, H))), n(m(B, s(m(D, I), m(F, G)))), m(C, s(m(D, H), m(E, G)))]).
cmb({P, Q}, X1, X2) -> add(sc(P, X1), sc(Q, X2)).
dt([X0, X1, X2], {_, L, _, _, _, _}) -> add(X0, sc(-1, cmb(L, X1, X2))).
det2(Y, X1, X2) -> s(m(gg(Y, X1, X1), gg(Y, X2, X2)), sq(gg(Y, X1, X2))).
lag(Y, [X0, X1, X2] = Xs, {Lz, {L1, L2}, {K1, K2} = K, T, Ph, {F1, F2, F3}} = C) ->
    D = dt(Xs, C), Kv = cmb(K, X1, X2), W = m([2, Lz, T]), FK = sum([m(K1, F1), m(K2, F2), m(s(m(L2, K1), m(L1, K2)), F3)]),
    a(d(sum([gg(Y, D, D), n(gg(Y, Kv, Kv)), n(m(sq(W), det2(Y, X1, X2))), m(2, bb(Y, D, Kv)), m([4, pal(), FK])]), m([4, Lz, Ph])), m(T, wz(Y, X0, X1, X2))).
%% the total field b + 2 pi alpha' F on the worldvolume, and the Dirac-Born-Infeld and Nambu-Goto Lagrangians
bw(Y, [X0, X1, X2], {_, _, _, _, _, {F1, F2, F3}}) -> P = m(2, pal()), [A, B, C] = [a(bb(Y, U, V), m(P, F)) || {U, V, F} <- [{X0, X1, F1}, {X0, X2, F2}, {X1, X2, F3}]], [[f(0), A, B], [n(A), f(0), C], [n(B), n(C), f(0)]].
ind(Y, Xs) -> [[gg(Y, U, V) || V <- Xs] || U <- Xs].
dbi(Y, [X0, X1, X2] = Xs, {_, _, _, T, Ph, _} = C) -> M = [add(P, Q) || {P, Q} <- lists:zip(ind(Y, Xs), bw(Y, Xs, C))], a(n(m(d(T, Ph), r(n(det3(M))))), m(T, wz(Y, X0, X1, X2))).
ng(Y, [X0, X1, X2] = Xs, {_, _, _, T, _, _}) -> a(n(m(T, r(n(det3(ind(Y, Xs)))))), m(T, wz(Y, X0, X1, X2))).
%% the multipliers that make the Lagrangian stationary; Dt: the determinant that multiplies (2 l0 T)^2
elim(Y, Xs, {_, _, {{mp, 0, _}, _} = K, T, Ph, F}, Dt) ->                % the p-brane: l only
    [[G00, G01, G02], [_, A, B], [_, _, D]] = ind(Y, Xs), {P, Q, R} = inv2(A, B, D), {L1, L2} = {a(m(P, G01), m(Q, G02)), a(m(Q, G01), m(R, G02))},
    {d(r(d(s(a(m(L1, G01), m(L2, G02)), G00), Dt)), m(2, T)), {L1, L2}, K, T, Ph, F};
elim(Y, Xs, {_, _, _, T, Ph, F} = C, Dt) ->
    [[G00, G01, G02], [_, A, B], [_, _, D]] = ind(Y, Xs), [[_, B1, B2], [_, _, B3] | _] = bw(Y, Xs, C), O = f(0),
    [L1, L2, K1, K2] = bz:gauss([[A, B, O, n(B3), G01], [B, D, B3, O, G02], [O, n(B3), A, B, B1], [B3, O, B, D, B2]]), Q = fun(P, R) -> sum([m(sq(P), A), m([2, P, R, B]), m(sq(R), D)]) end,
    {d(r(d(n(sum([G00, m([-2, L1, G01]), m([-2, L2, G02]), Q(L1, L2), Q(K1, K2)])), Dt)), m(2, T)), {L1, L2}, {K1, K2}, T, Ph, F}.
%% the constraints from the variation of the multipliers: {-4 l0^2 dL/dl0, [-2 l0 dL/dl^j], [2 l0 dL/dk^j]} exp(a Phi), and the simpler first one (l l + k k)
con(Y, Xs, {Lz, {L1, L2}, {K1, K2}, T, Ph, F}) ->
    Lg = fun(P, L, K) -> lag(Y, Xs, {P, L, K, T, Ph, F}) end, U = m([2, Lz, Ph]), C0 = n(m([2, Lz, U, df(fun(H) -> Lg(a(Lz, H), {L1, L2}, {K1, K2}) end)])),
    Cj = [n(m(U, half(fun(H) -> Lg(Lz, {a(L1, m(H, P)), a(L2, m(H, Q))}, {K1, K2}) end))) || {P, Q} <- [{1, 0}, {0, 1}]], Ck = [m(U, half(fun(H) -> Lg(Lz, {L1, L2}, {a(K1, m(H, P)), a(K2, m(H, Q))}) end)) || {P, Q} <- [{1, 0}, {0, 1}]],
    {C0, Cj, Ck, s(C0, m(2, dot([K1, K2], Ck)))}.
dot(U, V) -> sum([m(X, Y) || {X, Y} <- lists:zip(U, V)]).

%%% the names in the formulas; the indices 3, 4 of l, k and F are the worldvolume directions 1, 2 in static gauge
pnames({Lz, {L1, L2}, {K1, K2}, T, Ph, {F1, F2, F3}}) ->
    I = [{0, $0}, {1, $1}, {2, $2}, {1, $3}, {2, $4}], F = [[f(0), F1, F2], [n(F1), f(0), F3], [n(F2), n(F3), f(0)]],
    mg([#{"lz" => Lz, "T" => T, "ePh" => Ph, "eMi" => d(1, Ph), "pA" => pal(), "V" => vl(), "la_1" => L1, "la_2" => L2, "la_3" => L1, "la_4" => L2, "ka_1" => K1, "ka_2" => K2, "ka_3" => K1, "ka_4" => K2},
        maps:from_list([{"Fo_" ++ [P, Q], nth(B + 1, nth(A + 1, F))} || {A, P} <- I, {B, Q} <- I])]).
vl() -> f({9, 4}).
bnames(Y) -> maps:from_list([case K of "b_" ++ I -> {"bt_" ++ I, V}; _ -> {K, V} end || {K, V} <- maps:to_list(bten(Y))]).
back(Y) -> mg([tens(Y), bnames(Y), gammas(Y)]).
wv(Y, X1, X2) -> [wz(Y, e(I, 5), X1, X2) || I <- ix()].
ten2(K, L) -> maps:from_list([{K ++ [$_, $0 + I, $0 + J], X} || {I, R} <- lists:zip([0, 1, 2], L), {J, X} <- lists:zip([0, 1, 2], R)]).
inv3(M) -> C = [cramer(M, e(J, 3)) || J <- [1, 2, 3]], [[nth(I, X) || X <- C] || I <- [1, 2, 3]].
inv2(A, B, D) -> Q = s(m(A, D), sq(B)), {d(D, Q), n(d(B, Q)), d(A, Q)}.
%% the induced metric Gw, its inverse Gi, the inverse Gj of its spatial part, the determinants
world(Y, [X0, X1, X2] = Xs, C) ->
    M = [[_, _, _], [_, A, B], [_, _, D]] = ind(Y, Xs), {P, Q, R} = inv2(A, B, D),
    mg([ten2("Gw", M), ten2("Gi", inv3(M)), ten2("Bw", bw(Y, Xs, C)), #{"Gj_11" => P, "Gj_12" => Q, "Gj_21" => Q, "Gj_22" => R, "dG" => det3(M), "Gb" => det2(Y, X1, X2), "Wz" => wz(Y, X0, X1, X2)},
        maps:from_list([{"Xm_" ++ [N, $0 + I], V} || {I, X} <- lists:zip([0, 1, 2], Xs), {N, V} <- lists:zip("03412", X)]), nm("Dx", dt(Xs, C)), nm("Dm", wv(Y, X1, X2)), nm("Bp", wv(Y, X1, X2))]).

%%% Section 2 of hep-th/0211181: three tangent vectors at a point
tv() -> [[f({7, 3}), f({1, 5}), f({-1, 4}), f({1, 6}), f({2, 7})], [f({1, 7}), f({7, 4}), f({4, 5}), f({1, 3}), f({-1, 5})], [f({-1, 6}), f({2, 5}), f({-5, 3}), f({1, 4}), f({3, 7})]].
polyakov(E) ->
    Y = pt(), Xs = tv(), Gm = ind(Y, Xs), M0 = [[f({-3, 2}), f({1, 3}), f({2, 5})], [f({1, 3}), f({7, 4}), f({-1, 2})], [f({2, 5}), f({-1, 2}), f({9, 5})]], C = par("p"), {_, _, _, T, _, _} = C,
    P = fun(M) -> Gi = inv3(M), m(r(n(det3(M))), s(sum([dot(U, V) || {U, V} <- lists:zip(Gi, Gm)]), 1)) end, Sh = fun(H) -> [[A, B, D], [_, F, G], Z] = M0, [[A, a(B, H), D], [a(B, H), F, G], Z] end,
    N = ten2("Gw", Gm), Vs = world(Y, Xs, C),
    [row("(dc)", "metric gamma_mn by the Polyakov Lagrangian, 01", E("dc", maps:merge(N, ten2("Gi", inv3(M0)))), d(df(fun(H) -> P(Sh(H)) end), r(n(det3(M0))))), row("(dc)", "the same at gamma_mn = G_mn", E("dc", Vs), f(0)),
     row("S.2.1", "Polyakov Lagrangian at gamma_mn = G_mn", m([{-1, 2}, T, P(Gm)]), s(ng(Y, Xs, C), m(T, wz(Y, hd(Xs), nth(2, Xs), nth(3, Xs))))),
     row("(il)", "Lagrangian without the multipliers", E("il", maps:merge(Vs, pnames(C))), ng(Y, Xs, C)), row("(sg)", "G G^00 = det G_ij", m(maps:get("dG", Vs), maps:get("Gi_00", Vs)), E("sg1", Vs)), row("(sg)", "the determinant G", E("sg2", Vs), maps:get("dG", Vs))].
hamilton(E, _) ->
    Y = pt(), [X0, X1, X2] = Xs = tv(), {Lz, {L1, L2}, _, _, _, _} = C = par("p"), Gi = maps:from_list([{"gI_" ++ [nth(I, "03412"), nth(J, "03412")], X} || J <- ix(), {I, X} <- lists:zip(ix(), up(Y, e(J, 5)))]), N = mg([back(Y), Gi, world(Y, Xs, C), pnames(C)]),
    Mo = fun(L) -> [df(fun(H) -> L([add(X0, sc(H, e(K, 5))), X1, X2]) end) || K <- ix()] end, Pn = Mo(fun(X) -> ng(Y, X, C) end), Pl = Mo(fun(X) -> lag(Y, X, C) end), Cz = E("C0", maps:merge(N, nm("Pm", Pl))),
    [row("S.2.1", "momentum P_0 of the Nambu-Goto Lagrangian", E("Png", N), hd(Pn)), row("S.2.1", "constraint C_0 on these momenta", E("C0", maps:merge(N, nm("Pm", Pn))), f(0)), row("S.2.1", "constraint C_1 on these momenta", dot(Pn, X1), f(0)), row("S.2.1", "canonical Hamiltonian", s(dot(Pn, X0), ng(Y, Xs, C)), f(0)),
     row("(nm)", "momentum P_0 with the multipliers", E("nm", N), hd(Pl)), row("(oa)", "Lagrangian, first form, by the Hamiltonian", E("La1", N), sum([dot(Pl, X0), n(m(Lz, Cz)), n(m(L1, dot(Pl, X1))), n(m(L2, dot(Pl, X2)))])), row("(oa)", "Lagrangian, second form", E("La2", N), lag(Y, Xs, C))].
%% the actions on arbitrary fields of tau, xi^1, xi^2
xf([T, S, R]) -> [sum([m([A, T]), m(B, S), m(C, R), m([D, T, S]), m([G, S, R]), m([H, T, R]), m([{1, 7}, A, sq(T)]), m([{-1, 5}, B, sq(S)]), m([{1, 6}, C, sq(R)])]) || {A, B, C, D, G, H} <- [{{7, 3}, {1, 7}, {-1, 6}, {1, 5}, {-1, 7}, {1, 9}}, {{1, 5}, {7, 4}, {2, 5}, {-2, 7}, {1, 8}, {1, 3}}, {{-1, 4}, {4, 5}, {-5, 3}, {1, 8}, {1, 4}, {-1, 6}}, {{1, 6}, {1, 3}, {1, 4}, {1, 5}, {1, 7}, {1, 8}}, {{2, 7}, {-1, 5}, {3, 7}, {-1, 4}, {2, 9}, {1, 3}}]].
q0() -> [f({1, 2}), f({1, 3}), f({1, 4})].
d3(F, Q) -> [dv(F, Q, I) || I <- [1, 2, 3]].
rep(I, V, L) -> {A, [_ | C]} = lists:split(I, L), A ++ [V | C].
%% d_m dL/d(d_m X) - dL/dX
el(F, C, Q) ->
    M = fun(I) -> fun(P) -> Xs = d3(F, P), Y = ya(F(P)), [half(fun(H) -> lag(Y, rep(I, add(nth(I + 1, Xs), sc(H, e(K, 5))), Xs), C) end) || K <- ix()] end end, Xs = d3(F, Q), Y = ya(F(Q)),
    add(add(dv(M(0), Q, 1), dv(M(1), Q, 2)), add(dv(M(2), Q, 3), [f(0), f(0), f(0) | [n(df(fun(H) -> lag(add(Y, sc(H, e(K, 2))), Xs, C) end)) || K <- [1, 2]]])).
%% the second derivatives in the equations of motion: D D X, d_i(G G^ij d_j X), d_i d_j X, and H_L = the field strength of the 3-form on d0 X, d1 X, d2 X
second(F, {_, L, _, _, _, _}, Q) ->
    Dc = fun(P) -> [X0, X1, X2] = d3(F, P), add(X0, sc(-1, cmb(L, X1, X2))) end, [D0, D1, D2] = d3(Dc, Q), X2nd = fun(I, J) -> dv(fun(P) -> dv(F, P, I + 1) end, Q, J + 1) end,
    Fl = fun(I) -> fun(P) -> [_, X1, X2] = d3(F, P), Y = ya(F(P)), {A, B, D} = inv2(gg(Y, X1, X1), gg(Y, X1, X2), gg(Y, X2, X2)), sc(det2(Y, X1, X2), case I of 1 -> cmb({A, B}, X1, X2); 2 -> cmb({B, D}, X1, X2) end) end end,
    Y = ya(F(Q)), [X0, X1, X2] = d3(F, Q), Dw = fun(I, U, V, W) -> df(fun(H) -> wz(add(Y, sc(H, e(I, 2))), U, V, W) end) end, Al = fun(Z, U, V, W) -> sum([m(X, Dw(I, U, V, W)) || {I, X} <- lists:zip([1, 2], ya(Z))]) end,
    mg([nm("Dq", add(D0, sc(-1, cmb(L, D1, D2)))), nm("Pb", add(dv(Fl(1), Q, 2), dv(Fl(2), Q, 3))), maps:from_list([{"dK_" ++ [N, $0 + I, $0 + J], X} || I <- [1, 2], J <- [1, 2], {N, X} <- lists:zip("03412", X2nd(I, J))]),
        nm("Hl", [begin Z = e(I, 5), sum([Al(Z, X0, X1, X2), n(Al(X0, Z, X1, X2)), Al(X1, Z, X0, X2), n(Al(X2, Z, X0, X1))]) end || I <- ix()])]).
field(E, T, Tg) ->
    Q = q0(), F = fun xf/1, Xs = d3(F, Q), Y = ya(F(Q)), {Lz, _, _, _, _, _} = C = par("p"), N = mg([back(Y), world(Y, Xs, C), pnames(C)]), {C0, [Cj | _], _, _} = con(Y, Xs, C), Eq = nth(4, el(F, C, Q)), Ce = elim(Y, Xs, C, det2(Y, nth(2, Xs), nth(3, Xs))), K = case maps:is_key("La2", T) of true -> "La2"; _ -> "La1" end,
    L0 = setelement(4, C, f(0)), {_, {L1, L2}, _, _, _, _} = C, W = fun([P, S, R]) -> [U, Z] = [a(m(L1, P), S), a(m(L2, P), R)], [sum([m(A, U), m(B, Z), m([D, U, Z])]) || {A, B, D} <- [{{1, 3}, {2, 5}, 1}, {{-1, 4}, {1, 6}, {1, 2}}, {{2, 7}, {1, 5}, {1, 3}}, {{1, 9}, {-1, 5}, {1, 4}}, {{3, 7}, {1, 8}, {1, 6}}]] end,
    [row(Tg(K), "p-brane Lagrangian, multipliers eliminated: Nambu-Goto", E(K, mg([N, world(Y, Xs, Ce), pnames(Ce)])), ng(Y, Xs, C)), row(Tg("c0"), "constraint of lambda^0", E("c0", N), C0), row(Tg("cj"), "constraint of lambda^1", E("cj", N), Cj), row(Tg("pbem"), "equation of motion of X^1", E("pbem", maps:merge(N, second(F, C, Q))), m([2, Lz, Eq]))] ++
    case maps:is_key("La2", T) of true -> [row("S.4", "F(lambda^i tau + xi^i): equations and constraints, T = 0", f(0), begin X = d3(W, Q), Z = ya(W(Q)), D = dt(X, L0), sum([sq(V) || V <- el(W, L0, Q) ++ [gg(Z, D, U) || U <- X]]) end)]; _ -> [] end.
dbrane(E, T, Tg) ->
    Q = q0(), F = fun xf/1, Xs = d3(F, Q), Y = ya(F(Q)), {Lz, L, {K1, K2}, Te, Ph, {F1, F2, _}} = C = par("d"), Gb = det2(Y, nth(2, Xs), nth(3, Xs)), F12 = fun(P) -> nth(3, nth(2, bw(Y, Xs, P))) end,
    Cz = {Lz, L, {K1, K2}, Te, Ph, {F1, F2, n(d(bb(Y, nth(2, Xs), nth(3, Xs)), m(2, pal())))}}, Ld = fun(P, D) -> Ce = elim(Y, Xs, P, D), {E("LD", mg([world(Y, Xs, Ce), pnames(Ce)])), Ce} end, {V0, _} = Ld(Cz, Gb), {V1, _} = Ld(C, Gb), Fq = sq(F12(C)), {V2, Ce} = Ld(C, a(Gb, Fq)), W2 = fun(P) -> sq(m([2, element(1, P), Te])) end,
    %% a static configuration, its multipliers and its energy from the Dirac-Born-Infeld Lagrangian
    Yp = pt(), Vd = vd("s"), Xp = [add(e(1, 5), Vd), e(2, 5), e(3, 5)], Fp = sq(nth(3, nth(2, bw(Yp, Xp, C)))), Dp = s(m(gg(Yp, e(2, 5), e(2, 5)), gg(Yp, e(3, 5), e(3, 5))), sq(gg(Yp, e(2, 5), e(3, 5)))), Cp = elim(Yp, Xp, C, a(Dp, Fp)),
    En = m(vl(), s(df(fun(H) -> dbi(Yp, [add(e(1, 5), sc(a(1, H), Vd)) | tl(Xp)], C) end), dbi(Yp, Xp, C))), Np = mg([back(Yp), nm("Bp", wv(Yp, e(2, 5), e(3, 5))), pnames(Cp), #{"En" => En}]), Up = E("sdU", Np), Sg = case Tg("dbi") of "(" ++ _ -> 1; _ -> -1 end,
    [row(Tg("LD"), "D-brane Lagrangian, multipliers eliminated, F_12 = 0", V0, dbi(Y, Xs, Cz)), row(Tg("LD"), "the same, F_12 not zero: Dirac-Born-Infeld", V1, dbi(Y, Xs, C), s(V2, d(m(W2(Ce), Fq), m([4, element(1, Ce), Ph])))),
     row(Tg("dbi"), "static gauge potential on a Dirac-Born-Infeld motion", Up, m(Sg, gg(Yp, Vd, Vd)), s(Up, m([Sg, W2(Cp), Fp])))] ++
    case maps:is_key("Dc0", T) of
        true ->
            N = mg([back(Y), world(Y, Xs, C), pnames(C)]), {C0, [Cj | _], [Ck | _], Cs} = con(Y, Xs, C), Eq = nth(4, el(F, C, Q)),
            [row(Tg("Dc0"), "constraint of lambda^0", E("Dc0", N), C0), row(Tg("Dcj"), "constraint of lambda^1", E("Dcj", N), Cj), row(Tg("Dck"), "constraint of kappa^1", E("Dck", N), Ck), row(Tg("Dc0p"), "constraint of lambda^0 with that of kappa^i inserted", E("Dc0p", N), Cs),
             row(Tg("Dpbem"), "equation of motion of X^1", E("Dpbem", maps:merge(N, second(F, C, Q))), m([2, Lz, Ph, Eq]))];
        _ -> []
    end.

%%% Section 3: X^mu = L_0 tau + L_i xi^i + Y^mu(tau), X^a = Y^a(tau). The kinds: s static, l linear gauge, a the whole space-time; with d for the D-brane
vd("a" ++ _) -> [f({6, 5}), f({1, 2}), f({-2, 7}), f({3, 5}), f({-4, 7})];
vd(_) -> [f(0), f(0), f(0), f({3, 5}), f({-4, 7})].
acc("a" ++ _) -> [f({1, 4}), f({-2, 3}), f({2, 9}), f({5, 6}), f({1, 8})];
acc(_) -> [f(0), f(0), f(0), f({5, 6}), f({1, 8})].
lam("s" ++ _) -> [e(1, 5), e(2, 5), e(3, 5)];
lam(_) -> [[f({9, 5}), f({1, 2}), f({-1, 3}), f(0), f(0)], [f({1, 7}), f({7, 4}), f({4, 5}), f(0), f(0)], [f({-1, 6}), f({2, 5}), f({-5, 3}), f(0), f(0)]].
kind(K) -> case length(K) of 1 -> par("p"); 2 -> par("d") end.
red(K, Y, V) -> [L0, L1, L2] = lam(K), lag(Y, [add(L0, V), L1, L2], kind(K)).
momn(K, Y, V) -> [half(fun(H) -> red(K, Y, add(V, sc(H, e(I, 5)))) end) || I <- ix()].
fac(K) -> {Lz, _, _, _, Ph, _} = kind(K), m([2, Lz, Ph]).
%% 4 l0 exp(a Phi) times the energy density, and the potentials: g V V = U, A_N = 2 l0 exp(a Phi) p_N - g_NM V^M
energy(K, Y, V) -> m([2, fac(K), s(dot(momn(K, Y, V), V), red(K, Y, V))]).
potu(K, Y, V, En) -> s(a(gg(Y, V, V), m([2, fac(K), d(En, vl())])), energy(K, Y, V)).
pota(K, Y, V) -> [s(m(fac(K), P), gg(Y, e(I, 5), V)) || {I, P} <- lists:zip(ix(), momn(K, Y, V))].
elr(K, Y, V, W) -> At = fun(H) -> add(Y, add(sc(H, ya(V)), sc(d(sq(H), 2), ya(W)))) end,
    [m(fac(K), s(df(fun(H) -> nth(3 + I, momn(K, At(H), add(V, sc(H, W)))) end), df(fun(H) -> red(K, add(Y, sc(H, e(I, 2))), V) end))) || I <- [1, 2]].
names(K, Y, V) -> [L0, L1, L2] = lam(K), mg([back(Y), pnames(kind(K)), nm("Bp", wv(Y, L1, L2)), nm("Yd", V), maps:from_list([{"La_" ++ [C, $0 + I], X} || {I, L} <- [{0, L0}, {1, L1}, {2, L2}], {C, X} <- lists:zip("034", lists:sublist(L, 3))])]).
family(E, T, K, Tg, Sg) ->
    Y = pt(), V = vd(K), W = acc(K), N = names(K, Y, V), Fc = fac(K), P = momn(K, Y, V), [L0, L1, _] = lam(K), {_, {Q1, Q2}, _, _, _, _} = C = kind(K), {_, [C1, C2] = Cj, [K1, _], Cs} = con(Y, [add(L0, V) | tl(lam(K))], C), _ = C2,
    U0 = energy(K, Y, V), P0 = a(d(s(Cs, U0), 2), dot([Q1, Q2], Cj)), En = n(d(m(vl(), P0), Fc)), Nu = N#{"En" => En}, Un = fun(Z) -> potu(K, Z, V, En) end, Ui = fun(Z) -> potu(K, Z, V, f(0)) end, Av = fun(Z) -> pota(K, Z, V) end,
    Dy = fun(F, I) -> df(fun(H) -> F(add(Y, sc(H, e(I, 2)))) end) end, Du = fun(F) -> #{"dU_1" => m(Sg, Dy(F, 1)), "dU_2" => m(Sg, Dy(F, 2))} end, Da = [[f(0) || _ <- ix()], [f(0) || _ <- ix()], [f(0) || _ <- ix()] | [[Dy(fun(Z) -> nth(J, Av(Z)) end, I) || J <- ix()] || I <- [1, 2]]],
    Dn = fun(X) -> maps:from_list([{X ++ [$_, nth(I, "03412"), nth(J, "03412")], nth(J, nth(I, Da))} || I <- ix(), J <- ix()]) end,
    Need = lists:any(fun(X) -> maps:is_key(K ++ X, T) end, ["e1", "ei1"]), {El, Ne} = case Need of true -> {elr(K, Y, V, W), mg([Nu, nm("Yq", W), Du(case K of "a" ++ _ -> Ui; _ -> Un end), Dn("dAe"), Dn("dAn")])}; _ -> {[none, none], Nu} end,
    Br = case length(K) of 1 -> "p-brane, "; 2 -> "D-brane, " end ++ case K of "s" ++ _ -> "static: "; "l" ++ _ -> "linear: "; _ -> "general: " end, Mc = s(dot(P, L1), d(C1, Fc)), Av0 = Av(Y),
    %% hep-th/0211181, linear gauge of the D-brane: the sign of 2 k^i L_i^mu (L_0 - l^j L_j)^nu b_munu; U^in is printed without the constant 4 pi alpha' k^i (F_0i - l^j F_ji)
    {_, _, Kk, _, _, {F1, F2, F3}} = C, {K_1, K_2} = Kk, [_, La1, La2] = lam(K), Bq = m(4, bb(Y, cmb(Kk, La1, La2), add(L0, sc(-1, cmb({Q1, Q2}, La1, La2))))), Fk = m([4, pal(), sum([m(K_1, F1), m(K_2, F2), m(s(m(Q2, K_1), m(Q1, K_2)), F3)])]),
    Fx = fun(X, Z) -> case {K ++ X, Sg} of {"lden", _} -> [a(Z, Bq)]; {"ldU", 1} -> [s(Z, Bq)]; _ -> [none] end end,
    [begin Z = E(K ++ X, Ne), [Co] = Fx(X, Z), row(Tg(K ++ Y1), Br ++ What, Z, R, Co) end || {X, Y1, What, R} <- [{"L", "L", "reduced Lagrangian", m(vl(), red(K, Y, V))}, {"c0", "c0", "constraint of lambda^0", Cs}, {"ci", "ci", "constraint of lambda^1", C1}, {"cj", "cj", "constraint of lambda^1", C1}, {"ck", "ck", "constraint of kappa^1", case K of "sd" -> K1; _ -> n(K1) end},
         {"en", "en", "conserved energy", U0}, {"p0", "p0", "energy by the momentum of tau", P0}, {"P", "P", case K of "ad" -> "conserved momentum P_3"; _ -> "momentum P_1" end, m(Fc, nth(case K of "ad" -> 2; _ -> 4 end, P))}, {"P0", "P0", "momentum along Lambda_0 by the energy", dot(P, L0)}, {"Pi", "Pi", "momentum along Lambda_1 by F_ij", Mc},
         {"U", "U", "effective potential", m(Sg, potu(K, Y, V, En))}, {"A", "A", "effective gauge field A_1", nth(4, Av0)}, {"Ay", "A", "effective gauge field A_2", nth(5, Av0)}, {"e1", "e", "equation of motion of X^1", hd(El)}, {"e2", "e", "equation of motion of X^2", nth(2, El)},
         {"Ui", "Ui", "potential U^in, up to a constant", s(Ui(Y), Fk)}, {"Ai", "Ai", "gauge field A_1^in", nth(4, Av0)}, {"ei1", "ei", "equation of motion of Y^1", hd(El)}, {"ei2", "ei", "equation of motion of Y^2", nth(2, El)}], maps:is_key(K ++ X, T), hd(K) =/= $a orelse not lists:member(X, ["U", "A", "Ay", "e1", "e2"])].          % those are in routh/2

%%% the whole space-time with the conserved momenta P_mu: the effective metric h_ab and the potentials
hm(Y) -> [A, B] = [lists:nthtail(3, up(Y, e(I, 5))) || I <- [4, 5]], {P, Q, R} = inv2(hd(A), nth(2, A), nth(2, B)), [[P, Q], [Q, R]].
vmu(K, Y, [V1, V2], P) -> Z = [f(0), f(0), f(0), V1, V2], cramer([lists:sublist(R, 3) || R <- lists:sublist(gmn(Y), 3)], [m(fac(K), s(X, Q)) || {X, Q} <- lists:zip(P, lists:sublist(momn(K, Y, Z), 3))]) ++ [V1, V2].
routh(E, K) ->
    Y = pt(), V = vd(K), Fc = fac(K), P = lists:sublist(momn(K, Y, V), 3), [L0, L1, L2] = lam(K), C = kind(K), {_, La, _, _, _, _} = C, W = [f({5, 6}), f({1, 8})], N = maps:merge(names(K, Y, V), nm("Pm", P)), [V1, V2] = Vy = ya(V), D = case K of "ad" -> "D-brane, "; _ -> "p-brane, " end,
    Hv = fun(Z, U) -> [dot(R, U) || R <- hm(Z)] end, Ua = fun(Z) -> X = vmu(K, Z, Vy, P), {_, _, _, Cs} = con(Z, [add(L0, X), L1, L2], C), s(dot(Vy, Hv(Z, Vy)), Cs) end, Mo = fun(Z, U) -> [m(Fc, X) || X <- ya(momn(K, Z, vmu(K, Z, U, P)))] end, Aa = fun(Z) -> add(Mo(Z, Vy), sc(-1, Hv(Z, Vy))) end,
    Rt = fun(Z, U) -> X = vmu(K, Z, U, P), m(Fc, s(red(K, Z, X), dot(P, lists:sublist(X, 3)))) end, At = fun(H) -> {add(Y, add(sc(H, Vy), sc(d(sq(H), 2), W))), add(Vy, sc(H, W))} end, Dy = fun(F, I) -> df(fun(H) -> F(add(Y, sc(H, e(I, 2)))) end) end,
    El = [s(df(fun(H) -> {Z, U} = At(H), nth(I, Mo(Z, U)) end), Dy(fun(Z) -> Rt(Z, Vy) end, I)) || I <- [1, 2]], Dh = [[[Dy(fun(Z) -> nth(B, nth(A, hm(Z))) end, I) || B <- [1, 2]] || A <- [1, 2]] || I <- [1, 2]], Dg = fun(I, A, B) -> nth(B, nth(A, nth(I, Dh))) end,
    H = hm(Y), Ne = mg([N, maps:from_list([{"h_" ++ [$0 + A, $0 + B], nth(B, nth(A, H))} || A <- [1, 2], B <- [1, 2]] ++ [{"Gl_" ++ [$0 + A, $0 + B, $0 + G], d(sum([Dg(B, G, A), Dg(G, B, A), n(Dg(A, B, G))]), 2)} || A <- [1, 2], B <- [1, 2], G <- [1, 2]] ++ [{"dAe_" ++ [$0 + A, $0 + B], Dy(fun(Z) -> nth(B, Aa(Z)) end, A)} || A <- [1, 2], B <- [1, 2]] ++ [{"dU_" ++ [$0 + A], Dy(Ua, A)} || A <- [1, 2]]), nm("Yq", [f(0), f(0), f(0) | W])]), [A1, A2] = Aa(Y),
    %% the solution X^mu(X^a) at an arbitrary value of U / h_11
    Us = f({7, 4}), Gs = f({11, 5}), Vs = r(d(Us, Gs)), Xs = vmu(K, Y, [Vs, f(0)], P), Dm = n(d(nth(2, add(add(L0, Xs), sc(-1, cmb(La, L1, L2)))), Vs)), _ = {V1, V2}, {_, _, [K1, _], _} = con(Y, [add(L0, V), L1, L2], C),
    T = fun(X, Z) -> case K of "ad" -> Z; _ -> X end end,
    [row(T("(ymu)", "(ymud)"), D ++ "velocity of Y^3 by the momenta", E(T("ymu", "ymud"), N), nth(2, V))] ++ [row("S.3.3", "effective metric h_" ++ I, E(X, N), R) || {I, X, R} <- [{"11", "h", hd(hd(H))}, {"12", "hx", nth(2, hd(H))}, {"22", "hy", nth(2, nth(2, H))}], K =:= "a"] ++
    [row(T("(mgecf)", "(mgecfd)"), D ++ "effective potential U^A", E(K ++ "U", N), Ua(Y)), row(T("(mgecf)", "(mgecfd)"), D ++ "effective gauge field A_1^A", E(K ++ "A", N), A1), row(T("(mgecf)", "(mgecfd)"), D ++ "effective gauge field A_2^A", E(K ++ "Ay", N), A2),
     row(T("(mgemf)", "(mgemfd)"), D ++ "equation of motion of Y^1 with h_ab", E(K ++ "e1", Ne), hd(El)), row(T("(mgemf)", "(mgemfd)"), D ++ "equation of motion of Y^2 with h_ab", E(K ++ "e2", Ne), nth(2, El)), row(T("(xmus1)", "(xmusd1)"), D ++ "solution X^3 as a function of X^1", E(T("xm", "xmd"), N#{"Us" => Us, "Gs" => Gs}), Dm)] ++
    [row("S.3.4", "constraint of kappa^1 by the momenta", E("adk", N), K1) || K =:= "ad"].

%%% diagonal metric G_aa, one or three coordinates; Sg = -1: the potential is written as V = -U
dgg([X, Y, Z]) -> [sum([2, m({1, 3}, X), m({1, 5}, Y), m([{1, 7}, X, Z])]), sum([{7, 5}, m({1, 4}, X), m({1, 6}, sq(Z))]), sum([3, m({1, 5}, m(X, Y)), m({-1, 8}, Z)])].
dgu([X, Y, Z]) -> sum([m({3, 4}, X), m([{2, 7}, X, Y]), m({1, 5}, sq(Z)), m({-1, 6}, Y)]).
dga([X, Y, Z]) -> [a(m(X, Y), m({1, 3}, Z)), a(sq(X), m({2, 5}, Z)), sum([m({3, 7}, X), m(Y, Z)])].
diagonal(E, Tg, Sg) ->
    X = [f({1, 2}), f({2, 3}), f({3, 4})], V = [f({3, 5}), f({-4, 7}), f({5, 6})], G = dgg(X), D3 = fun(F, I) -> df(fun(H) -> F(add(X, sc(H, e(I, 3)))) end) end, Gd = fun(Z, U) -> sum([m([P, Q, Q]) || {P, Q} <- lists:zip(dgg(Z), U)]) end, U0 = s(Gd(X, V), dgu(X)), U = fun(Z) -> a(dgu(Z), U0) end,
    %% d(G_11 V^1)/dtau from the Euler-Lagrange equation of G V V / 2 + U / 2 + A V
    Lg = fun(Z, W) -> sum([d(Gd(Z, W), 2), d(U(Z), 2), dot(dga(Z), W)]) end, Dp = s(D3(fun(Z) -> Lg(Z, V) end, 1), dot([D3(fun(Z) -> hd(dga(Z)) end, I) || I <- [1, 2, 3]], V)), [G1 | _] = G, [V1 | _] = V, Us = U(X),
    N = #{"ya" => V1, "dT" => m([2, G1, V1, Dp]), "dGU" => m(Sg, D3(fun(Z) -> m(hd(dgg(Z)), U(Z)) end, 1)), "Gs" => G1}, Da = fun(A, B) -> D3(fun(Z) -> nth(B, dga(Z)) end, A) end,
    Ee = a(E("eedA", N), m(V1, sum([E("eedB", N#{"dR" => D3(fun(Z) -> Q = dgg(Z), d(hd(Q), nth(B, Q)) end, 1), "Gt" => nth(B, G), "yb" => nth(B, V), "Ff" => s(Da(1, B), Da(B, 1))}) || B <- [2, 3]]))),
    %% first integrals: velocities along Y^r (Gr) and two Y^alpha with constants D_alpha, on the effective constraint
    [Gr, Gb, Gc] = G, Vr = f({5, 7}), Ar = f({2, 9}), [Db, Dc] = [f({3, 2}), f({5, 3})], Sd = a(d(Db, Gb), d(Dc, Gc)), Uc = n(sum([m(Gr, sq(Vr)), m([4, Ar, Vr]), Sd])), Fi = fun(Gt, Dt) -> E("fia", #{"Gt" => Gt, "Da" => Dt, "Us" => m(Sg, Uc), "Ar" => Ar, "yr" => Vr}) end,
    Vv = fun(Gt, Dt) -> d(a(Dt, Fi(Gt, Dt)), sq(Gt)) end, Nr = #{"Gs" => Gr, "na" => f(2), "Us" => m(Sg, Uc), "Ar" => Ar, "yr" => Vr, "sD" => Sd},
    [row(Tg("t1"), "tau as a function of one coordinate", E("t1", #{"Us" => m(Sg, f({7, 4})), "Gs" => f({11, 5})}), r(d(f({11, 5}), f({7, 4})))), row(Tg("eed"), "equation of motion for a diagonal metric", Ee, f(0)),
     row(Tg("fia"), "first integrals on the effective constraint", sum([m(Gb, Vv(Gb, Db)), m(Gc, Vv(Gc, Dc)), m(Gr, sq(Vr))]), Uc)] ++
    case Sg of 1 -> [row(Tg("fir"), "first integral of Y^r", E("fir", Nr), sq(m(Gr, Vr)))]; _ -> [row(Tg("fir"), "first integral of Z^r = X^r-velocity + n A_r / g_rr", E("fir", Nr), sq(m(Gr, E("zr", Nr))))] end.

%%% Section 4 of hep-th/0206253: the induced metrics on the solutions of the constraints
mirage(E) ->
    Y = pt(), lists:append([begin
        V = vd(K), [L0, L1, _] = lam(K), C = kind(K), {_, {Q1, Q2}, _, _, _, _} = C, X0 = add(L0, V), {_, [C1, C2], _, Cs} = con(Y, [X0 | tl(lam(K))], C), N = names(K, Y, V), W = case length(K) of 1 -> "p-brane, "; _ -> "D-brane, " end ++ case K of "s" ++ _ -> "static gauge: "; _ -> "rotated gauge: " end,
        [row("S.4", W ++ "induced metric G_00", E(F, N), sum([gg(Y, X0, X0), n(Cs), m([-2, Q1, C1]), m([-2, Q2, C2])])), row("S.4", W ++ "induced metric G_01", E(F ++ "j", N), s(gg(Y, X0, L1), C1))]
    end || {K, F} <- [{"s", "m1"}, {"sd", "m2"}, {"l", "m3"}, {"ld", "m4"}]]).
