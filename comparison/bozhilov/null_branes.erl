%% Null p-branes in curved backgrounds: hep-th/9904208, hep-th/9909092, hep-th/9911210, hep-th/0108162. Reference for the general part: the Lagrangian G(D, D)/(4 l0), D = d_0 X - l^j d_j X, of a
%% membrane (p = 2) in the generic background of m2_branes.erl, its variations and Euler-Lagrange equations by differences; the Poisson brackets of the constraints as functional derivatives; the ghosts
%% by the cubic form of Omega^min. Reference for the orbits: the metric as printed, the conserved momenta (p_0, p_3) = C_1(-C^3, C^0), the null condition and the geodesic equation by differences.
-module(null_branes).
-export([ids/0, run/2, general/3, algebra/2, axis/1, example/2]).
-import(bz, [f/1, a/2, s/2, m/2, m/1, sum/1, d/2, r/1, n/1, sq/1, ip/2, sn/1, cs/1, ex/1, lg/1, pw/2, q/6, ev/2, row/4, row/5]).
-import(m2_branes, [gmn/1, tens/1, add/2, sc/2, e/2, df/1, half/1, pt/0, mg/1]).
-import(probe_strings, [gg/3, up/2, gammas/1, nm/2, ya/1, ix/0, nth/2, fld/1, dv/3]).
ids() -> ["hep-th/9904208", "hep-th/9909092", "hep-th/9911210", "hep-th/0108162"].
run(Id, Dir) ->
    T = bz:load(Dir, [case C of $/ -> $_; _ -> C end || C <- Id]), E = fun(K, N) -> ev(maps:get(K, T), N) end, Z = fun(P) -> fun(K, N) -> case maps:find(P ++ K, T) of {ok, X} -> ev(X, N); error -> f(0) end end end,
    Tags = case Id of
        "hep-th/9904208" -> fun(ev) -> "S.2"; (fs) -> "S.6"; (cj) -> "(Tx1)"; (am) -> "S.3"; (gh) -> "S.3"; (gf) -> "(eqxf)"; (_) -> none end;
        "hep-th/9909092" -> fun(ev) -> "S.2"; (fs) -> "S.2"; (cj) -> "(Tx2)"; (am) -> "S.2"; (gf) -> "(eqxf)"; (_) -> none end;
        "hep-th/9911210" -> fun(cj) -> "(Tx2)"; (gf) -> "(eqxf)"; (_) -> none end;
        "hep-th/0108162" -> fun(ev) -> "S.2.1"; (fs) -> "S.2.3"; (cj) -> "S.2.1"; (c0) -> "S.2.1"; (eq) -> "S.2.1"; (am) -> "S.2.2"; (gh) -> "S.2.2"; (gf) -> "S.2.3"; (_) -> none end
    end, Tag = fun(K, L) -> case Tags(K) of none -> L; X -> X end end,
    {Title, Jobs} = case Id of
        "hep-th/9904208" -> {"Null branes in curved backgrounds", [fun() -> algebra(E, Tag) end, fun() -> ghosts(E, Tag) end, fun() -> axis(E) end] ++ [fun() -> example(E, K) end || K <- ["m", "d", "s", "t", "k"]]};
        "hep-th/9909092" -> {"Null strings and membranes in Demianski-Newman background", [fun() -> algebra(E, Tag) end, fun() -> hameq(E) end, fun() -> demianski(E) end]};
        "hep-th/9911210" -> {"Null branes in string theory backgrounds", [fun() -> blocks(E) end, fun() -> integrands(E) end, fun() -> ordered() end, fun() -> soliton(E) end, fun() -> fivebrane(E) end]};
        "hep-th/0108162" -> {"Exact brane solutions in curved backgrounds", [fun() -> algebra(E, Tag) end, fun() -> ghosts(E, Tag) end, fun() -> reduced(E, Z("n")) end, fun() -> diagonal(E) end, fun() -> tensile(E, Z("s")) end, fun() -> cosmos(E) end, fun() -> kerr(E) end]}
    end,
    bz:table(Id, Title, [fun() -> general(E, Tag, Id) end | Jobs]).
nz(L) -> sum([sq(X) || X <- L]).
c(I) -> nth(I, "03412").
at(L, I) -> nth(I + 1, L).

%%% the general part: fields of tau, sigma^1, sigma^2 and multipliers that depend on them
xf([T, S, R]) -> add(fld([T, S]), [sum([m([A, R]), m([B, R, T]), m([C, R, S]), m([D, R, R])]) || {A, B, C, D} <- [{{1, 6}, {1, 5}, {-1, 7}, {1, 9}}, {{-2, 7}, {1, 8}, {1, 3}, {1, 5}}, {{3, 8}, {-1, 9}, {1, 4}, {-1, 6}}, {{1, 5}, {1, 7}, {1, 6}, {1, 8}}, {{-1, 4}, {2, 9}, {1, 7}, {1, 3}}]]).
lv([T, S, R]) -> [sum([{2, 3}, m({1, 5}, T), m({1, 7}, S), m({1, 9}, R)]), sum([{3, 10}, m({1, 4}, T), m({-1, 3}, S), m({1, 6}, R)]), sum([{-2, 5}, m({1, 8}, T), m({1, 5}, S), m({1, 3}, R)])].
q0() -> [f({1, 2}), f({2, 3}), f({1, 4})].
dd([X0, X1, X2], [_, L1, L2]) -> add(X0, add(sc(n(L1), X1), sc(n(L2), X2))).
lag(Y, Xs, [Lz | _] = L) -> D = dd(Xs, L), d(gg(Y, D, D), m(4, Lz)).
d3(F, Q) -> [dv(F, Q, I) || I <- [1, 2, 3]].
rep(I, V, L) -> {A, [_ | C]} = lists:split(I, L), A ++ [V | C].
%% d_m dL/d(d_m X) - dL/dX; La(Y, Xs, Q)
el(F, La, Q) ->
    M = fun(I) -> fun(P) -> Xs = d3(F, P), [half(fun(H) -> La(ya(F(P)), rep(I, add(at(Xs, I), sc(H, e(K, 5))), Xs), P) end) || K <- ix()] end end, Xs = d3(F, Q), Y = ya(F(Q)),
    add(add(dv(M(0), Q, 1), dv(M(1), Q, 2)), add(dv(M(2), Q, 3), [f(0), f(0), f(0) | [n(df(fun(H) -> La(add(Y, sc(H, e(K, 2))), Xs, Q) end)) || K <- [1, 2]]])).
inv(Y) -> maps:from_list([{"gI_" ++ [c(I), c(J)], X} || J <- ix(), {I, X} <- lists:zip(ix(), up(Y, e(J, 5)))]).
xm(Xs) -> mg([maps:from_list([{"Xm_" ++ [C, $0 + I], V} || {C, V} <- lists:zip("03412", at(Xs, I))]) || I <- [0, 1, 2]]).
la([Lz, L1, L2]) -> #{"lz" => Lz, "la_1" => L1, "la_2" => L2}.
general(E, Tag, Id) ->
    Q = q0(), F = fun xf/1, Xs = d3(F, Q), Y = ya(F(Q)), L = [Lz, L1, L2] = lv(Q), Dv = fun(P) -> dd(d3(F, P), lv(P)) end, D = Dv(Q), N = mg([tens(Y), gammas(Y), inv(Y), la(L), xm(Xs), nm("Dx", D)]), La = fun(Z, X, P) -> lag(Z, X, lv(P)) end, Eq = up(Y, el(F, La, Q)),
    Pa = add(dv(fun(P) -> sc(d(1, m(2, hd(lv(P)))), Dv(P)) end, Q, 1), sc(-1, add(dv(fun(P) -> [A, B, _] = lv(P), sc(d(B, m(2, A)), Dv(P)) end, Q, 2), dv(fun(P) -> [A, _, B] = lv(P), sc(d(B, m(2, A)), Dv(P)) end, Q, 3)))),
    Vv = fun([A, B, C]) -> W = m(2, r(A)), [d(-1, W), d(B, W), d(C, W)] end, V = Vv(L), Nv = maps:from_list([{"Vd_" ++ [$0 + I], X} || {I, X} <- lists:zip([0, 1, 2], V)]), Vx = fun(P) -> [A, B, C] = Vv(lv(P)), [X0, X1, X2] = d3(F, P), add(sc(A, X0), add(sc(B, X1), sc(C, X2))) end,
    Dd = add(add(dv(fun(P) -> sc(hd(Vv(lv(P))), Vx(P)) end, Q, 1), dv(fun(P) -> sc(at(Vv(lv(P)), 1), Vx(P)) end, Q, 2)), dv(fun(P) -> sc(at(Vv(lv(P)), 2), Vx(P)) end, Q, 3)),
    %% the Lagrangian as a function of V
    Lw = fun(U) -> [A, B, C] = U, [X0, X1, X2] = Xs, W = add(sc(A, X0), add(sc(B, X1), sc(C, X2))), gg(Y, W, W) end,
    Lm = fun(I) -> df(fun(H) -> lag(Y, Xs, rep(I, a(at(L, I), H), L)) end) end,
    %% constant multipliers
    Dc = fun(G) -> fun(P) -> dd(d3(G, P), L) end end, Dq = dd(d3(Dc(F), Q), L), Ec = el(F, fun(Z, X, _) -> lag(Z, X, L) end, Q), Ng = N#{"_" => 0}, Gf = fun(K) -> E("gf" ++ K, maps:merge(Ng, nm("Dq", Dq))) end, Low = Id =:= "hep-th/0108162", Rf = case Low of true -> Ec; false -> up(Y, Ec) end,
    W = fun([T, S, R]) -> [U, Z] = [a(m(L1, T), S), a(m(L2, T), R)], [sum([m(A, U), m(B, Z), m([C, U, Z])]) || {A, B, C} <- [{{1, 3}, {2, 5}, 1}, {{-1, 4}, {1, 6}, {1, 2}}, {{2, 7}, {1, 5}, {1, 3}}, {{1, 9}, {-1, 5}, {1, 4}}, {{3, 7}, {1, 8}, {1, 6}}]] end,
    [row("(a)", "Lagrangian by V^m", E("VL", mg([N, Nv, #{"Vd_0" => E("V0", N), "Vd_1" => E("Vj", N)}])), lag(Y, Xs, L)), row("(L)", "Lagrangian by the multipliers", E("LL", N), lag(Y, Xs, L)),
     row(Tag(eq, "(eqx)"), "equation of motion of X^0, varying multipliers", E("eqx0", maps:merge(N, nm("Pa", Pa))), hd(Eq)), row(Tag(eq, "(eqx)"), "equation of motion of X^1, varying multipliers", E("eqx1", maps:merge(N, nm("Pa", Pa))), nth(4, Eq))] ++
    case Id of "hep-th/9911210" -> []; _ -> [row(Tag(ev, ""), "equation of motion of X^0 by V^m", E("ev0", mg([N, Nv, nm("Dd", Dd)])), d(hd(Eq), 2)), row(Tag(ev, ""), "equation of motion of X^1 by V^m", E("ev1", mg([N, Nv, nm("Dd", Dd)])), d(nth(4, Eq), 2)), row(Tag(ev, ""), "equation of motion of V^1", E("evV", mg([N, Nv])), half(fun(H) -> d(Lw(add(V, [0, H, 0])), 2) end))] end ++
    [row(Tag(c0, "(Tx1)"), "constraint of the first multiplier", E("c0", N), n(m([4, sq(Lz), Lm(0)]))), row(Tag(cj, ""), "constraint of the multiplier with index 1", E("cj", N), n(m([2, Lz, Lm(1)]))),
     row(Tag(gf, ""), "equation of motion of X^0, constant multipliers", Gf("0"), m([2, Lz, hd(Rf)])), row(Tag(gf, ""), "equation of motion of X^1, constant multipliers", Gf("1"), m([2, Lz, nth(4, Rf)])),
     case Id of "hep-th/9911210" -> []; _ -> row(Tag(fs, ""), "F(l^k tau + sigma^k): equations of motion, constraints", f(0), nz(el(W, fun(Z, X, _) -> lag(Z, X, L) end, Q) ++ [begin X = d3(W, Q), Dw = dd(X, L), gg(ya(W(Q)), Dw, U) end || U <- d3(W, Q)])) end].

%%% the constraints T_0 = g^{MN} P_M P_N, T_j = P_N d_j X^N and their brackets, smeared with eps(sigma) and eta(sigma): the coefficient of eta. The fields at fixed tau
xs([S, R]) -> xf([f({1, 2}), S, R]).
ps([S, R]) -> [sum([A, m(B, S), m(C, R), m([D, S, R])]) || {A, B, C, D} <- [{{3, 5}, {1, 4}, {-1, 3}, {1, 7}}, {{-1, 2}, {2, 5}, {1, 6}, {1, 5}}, {{2, 7}, {-1, 5}, {1, 8}, {1, 3}}, {{4, 9}, {1, 7}, {2, 9}, {-1, 4}}, {{-3, 8}, {1, 3}, {1, 5}, {1, 6}}]].
ep([S, R]) -> sum([{2, 3}, m({3, 5}, S), m({-1, 4}, R), m([{1, 2}, S, R]), m({1, 7}, sq(S))]).
dot(U, V) -> sum([m(X, Y) || {X, Y} <- lists:zip(U, V)]).
dn(F, Q, I) -> hd(dv(fun(P) -> [F(P)] end, Q, I)).
algebra(E, Tag) ->
    [_, S, R] = q0(), Q = [S, R], Y = ya(xs(Q)), P = ps(Q), Xs = [X0 | _] = d3(fun xf/1, q0()), L = lv(q0()), N = mg([inv(Y), la(L), xm(Xs)]),
    %% the constraints on the momenta of the Lagrangian; its Legendre transform
    Pm = [half(fun(H) -> lag(Y, rep(0, add(X0, sc(H, e(K, 5))), Xs), L) end) || K <- ix()], Np = maps:merge(N, nm("Pm", Pm)), Lm = fun(I) -> n(df(fun(H) -> lag(Y, Xs, rep(I, a(at(L, I), H), L)) end)) end,
    T0 = fun(Z) -> [U, V] = [xs(Z), ps(Z)], dot(V, up(ya(U), V)) end, Tk = fun(K) -> fun(Z) -> dot(ps(Z), dv(fun xs/1, Z, K)) end end, Dx = fun(K) -> dv(fun xs/1, Q, K) end,
    Dt = [f(0), f(0), f(0) | [df(fun(H) -> dot(P, up(add(Y, sc(H, e(I, 2))), P)) end) || I <- [1, 2]]], E0 = ep(Q), Ap = fun(Z) -> sc(m(2, ep(Z)), up(ya(xs(Z)), ps(Z))) end, Bx = sc(-1, dv(fun(Z) -> sc(ep(Z), ps(Z)) end, Q, 1)), Bp = fun(Z) -> sc(ep(Z), dv(fun xs/1, Z, 1)) end,
    [row(Tag(am, ""), "T_0 by the momenta, from the first multiplier", E("T0", Np), Lm(0)), row(Tag(am, ""), "T_1 by the momenta, from the multiplier with index 1", E("Tj", maps:merge(Np, xm(Xs))), Lm(1)), row(Tag(am, ""), "canonical Hamiltonian", E("Hc", N#{"Tz" => Lm(0), "Dd_1" => Lm(1), "Dd_2" => Lm(2)}), s(dot(Pm, X0), lag(Y, Xs, L))),
     row("(CA)", "bracket of T_0 and T_1", E("b0j", #{"ta" => n(dn(fun(Z) -> m(ep(Z), T0(Z)) end, Q, 1)), "tb" => n(m(T0(Q), dn(fun ep/1, Q, 1)))}), s(m(E0, dot(Dt, Dx(1))), dot(dv(Ap, Q, 1), P))),
     row("(CA)", "bracket of T_1 and T_2", E("bjk", #{"ta" => n(dn(fun(Z) -> m(ep(Z), (Tk(2))(Z)) end, Q, 1)), "tb" => n(m((Tk(1))(Q), dn(fun ep/1, Q, 2)))}), s(dot(Bx, Dx(2)), dot(dv(Bp, Q, 2), P)))].

%%% the ghosts: functions eta = [eta^0, eta^1, eta^2] and P = [P_0, P_1, P_2] of sigma; every formula is linear in P and in each eta, in the printed order
eta(1, [S, R]) -> [sum([{1, 2}, m({1, 3}, S), m({2, 5}, R), m([{1, 4}, S, R])]), sum([{-1, 3}, m({1, 5}, S), m({3, 7}, R), m({1, 6}, sq(R))]), sum([{2, 7}, m({-2, 5}, S), m({1, 8}, R), m({1, 3}, sq(S))])];
eta(2, [S, R]) -> [sum([{3, 4}, m({-1, 5}, S), m({1, 7}, R), m({1, 5}, sq(S))]), sum([{1, 6}, m({2, 3}, S), m({-1, 4}, R), m([{1, 2}, S, R])]), sum([{-1, 5}, m({1, 4}, S), m({2, 9}, R), m({-1, 7}, sq(R))])];
eta(3, [S, R]) -> [sum([{-2, 5}, m({1, 6}, S), m({1, 4}, R), m({1, 8}, sq(R))]), sum([{3, 8}, m({-1, 3}, S), m({1, 9}, R), m({1, 7}, sq(S))]), sum([{1, 4}, m({2, 7}, S), m({1, 5}, R), m([{-1, 3}, S, R])])].
pg([S, R]) -> [sum([{4, 5}, m({1, 6}, S), m({-1, 3}, R), m([{1, 5}, S, R])]), sum([{-3, 7}, m({1, 2}, S), m({1, 4}, R), m({1, 9}, sq(S))]), sum([{5, 8}, m({-1, 7}, S), m({2, 5}, R), m({1, 6}, sq(R))])].
%% Omega^min with the first ghost V, dV = [d_1 V, d_2 V], and the second one U
om(E, [Pz, P1, P2], [Da, Db], [U0, U1, U2]) -> E("Om", #{"Pz" => Pz, "Ph_1" => P1, "Ph_2" => P2, "Fv" => a(at(Da, 1), at(Db, 2)), "Fz_1" => at(Da, 0), "Fz_2" => at(Db, 0), "Fe_11" => at(Da, 1), "Fe_12" => at(Db, 1), "Fe_21" => at(Da, 2), "Fe_22" => at(Db, 2), "Sz" => U0, "Sv_1" => U1, "Sv_2" => U2}).
j2(F, Q) -> [dv(F, Q, 1), dv(F, Q, 2)].
om2(E, F, G, Q) -> P = pg(Q), s(om(E, P, j2(F, Q), G(Q)), om(E, P, j2(G, Q), F(Q))).
br(E, F, G) -> fun(Q) -> [Df, Dg] = [j2(F, Q), j2(G, Q)], [s(om(E, e(I, 3), Df, G(Q)), om(E, e(I, 3), Dg, F(Q))) || I <- [1, 2, 3]] end.
gn(F, Q) -> [Pz, P1, P2] = pg(Q), [Dp, Dr] = j2(fun pg/1, Q), [Da, Db] = j2(F, Q), [E0, E1, E2] = F(Q),
    #{"Pz" => Pz, "Ph_1" => P1, "Ph_2" => P2, "dPz_1" => at(Dp, 0), "dPz_2" => at(Dr, 0), "dP_11" => at(Dp, 1), "dP_12" => at(Dr, 1), "dP_21" => at(Dp, 2), "dP_22" => at(Dr, 2), "dv" => a(at(Da, 1), at(Db, 2)), "ez" => E0, "eh_1" => E1, "eh_2" => E2, "dez_1" => at(Da, 0), "dez_2" => at(Db, 0), "dE_11" => at(Da, 1), "dE_12" => at(Db, 1), "dE_21" => at(Da, 2), "dE_22" => at(Db, 2)}.
ghosts(E, Tag) ->
    [_, S, R] = q0(), Q = [S, R], F = fun(Z) -> eta(1, Z) end, G = fun(Z) -> eta(2, Z) end, H = fun(Z) -> eta(3, Z) end, O = [f(0), f(0), f(0)],
    %% {Omega, P_J}: the derivative by eta^J from the right
    Tr = fun(J) -> Un = e(J + 1, 3), Dc = fun(Z) -> P = pg(Z), s(om(E, P, j2(F, Z), Un), om(E, P, [O, O], F(Z))) end, Dj = fun(I) -> fun(Z) -> n(om(E, pg(Z), rep(I - 1, Un, [O, O]), F(Z))) end end, s(Dc(Q), a(dn(Dj(1), Q, 1), dn(Dj(2), Q, 2))) end,
    Tg = fun(K, X, Z) -> E("G" ++ [$0 + K], gn(X, Z)) end, Ts = [Tr(J) || J <- [0, 1, 2]], [Lz, L1, L2] = lv(q0()),
    Half = fun(X, W) -> U = W(Q), Pk = fun(I) -> dn(fun(Z) -> [_, P1, P2] = pg(Z), [_, X1, X2] = X(Z), m(a(m(P1, X1), m(P2, X2)), at(W(Z), I)) end, Q, I) end, d(sum([m(Tg(K, X, Q), at(U, K)) || K <- [0, 1, 2]] ++ [Pk(1), Pk(2)]), 2) end,
    J1 = (br(E, br(E, F, G), H))(Q), J2 = (br(E, br(E, G, H), F))(Q), J3 = (br(E, br(E, H, F), G))(Q), {Md, Ch, Rh} = {f({5, 7}), f({-2, 9}), f({3, 4})}, Gf = fun(X) -> s(m(X, s(Md, Ch)), m([{1, 2}, Rh, sq(X)])) end,
    [row(Tag(gh, ""), "T_0 of the ghosts, from Omega^min", Tg(0, F, Q), hd(Ts)), row(Tag(gh, ""), "T_1 of the ghosts, from Omega^min", Tg(1, F, Q), at(Ts, 1)), row(Tag(gh, ""), "Omega^min by T_J of the ghosts and a derivative", s(Half(F, G), Half(G, F)), om2(E, F, G, Q)),
     row(Tag(gh, ""), "{Omega, Omega} = 0: Jacobi identity, component 0", hd(J1), n(a(hd(J2), hd(J3)))), row(Tag(gh, ""), "{Omega, Omega} = 0: Jacobi identity, component 1", at(J1, 1), n(a(at(J2, 1), at(J3, 1)))),
     row(Tag(gh, ""), "L_GH: the terms with the multipliers", E("GL", maps:merge(gn(F, Q), la([Lz, L1, L2]))), dot([Lz, L1, L2], Ts)), row(Tag(gh, ""), "L_GF by the elimination of pi", E("GF", #{"md" => Md, "chi" => Ch, "rho" => Rh}), n(d(sq(half(Gf)), m(2, a(Gf(f(1)), Gf(f(-1)))))))] ++ [diffeo(Tag)].
%% delta L = d_m(eps^m L) for V^m of type (1,0) and weight 1/2, X^M of weight 0
diffeo(Tag) ->
    Q = q0(), Ev = fun([T, S, R]) -> [sum([{1, 3}, m({1, 2}, T), m({2, 5}, S), m([{1, 4}, T, R])]), sum([{-1, 5}, m({1, 6}, T), m({1, 3}, R), m([{1, 7}, S, S])]), sum([{2, 7}, m({-1, 4}, S), m({1, 5}, R), m([{1, 2}, T, S])])] end, Vf = fun lv/1,
    L = fun(X, V, Y) -> W = add(sc(at(V, 0), at(X, 0)), add(sc(at(V, 1), at(X, 1)), sc(at(V, 2), at(X, 2)))), gg(Y, W, W) end, La = fun(P) -> L(d3(fun xf/1, P), Vf(P), ya(xf(P))) end,
    Dl = fun(P) -> W = Ev(P), Xs = d3(fun xf/1, P), add(sc(at(W, 0), at(Xs, 0)), add(sc(at(W, 1), at(Xs, 1)), sc(at(W, 2), at(Xs, 2)))) end, W = Ev(Q), Dw = d3(Ev, Q), V = Vf(Q), Dv = d3(Vf, Q), Tr = sum([at(at(Dw, I), I) || I <- [0, 1, 2]]),
    DV = [sum([m(at(W, L1), at(at(Dv, L1), I)) || L1 <- [0, 1, 2]] ++ [n(m(at(V, J), at(at(Dw, J), I))) || J <- [0, 1, 2]] ++ [m([{1, 2}, at(V, I), Tr])]) || I <- [0, 1, 2]], Xs = d3(fun xf/1, Q), Dx = d3(Dl, Q), Y = ya(xf(Q)),
    Va = df(fun(H) -> L([add(X, sc(H, Z)) || {X, Z} <- lists:zip(Xs, Dx)], add(V, sc(H, DV)), add(Y, sc(H, ya(Dl(Q))))) end),
    row(Tag(ev, ""), "invariance: the variation of L is d_m(eps^m L)", sum([dn(fun(P) -> m(at(Ev(P), I), La(P)) end, Q, I + 1) || I <- [0, 1, 2]]), Va).

%%% Hamiltonian equations of motion, and the null string in flat space with multipliers that depend on sigma
hameq(E) ->
    Q = q0(), F = fun xf/1, Y = ya(F(Q)), Pf = fun(P) -> L = [Lz | _] = lv(P), D = dd(d3(F, P), L), sc(d(1, m(2, Lz)), [gg(ya(F(P)), D, e(K, 5)) || K <- ix()]) end, L = lv(Q), P0 = Pf(Q),
    Dp = add(dv(Pf, Q, 1), sc(-1, add(dv(fun(P) -> sc(at(lv(P), 1), Pf(P)) end, Q, 2), dv(fun(P) -> sc(at(lv(P), 2), Pf(P)) end, Q, 3)))), Z = maps:map(fun(_, _) -> f(0) end, inv(Y)), Di = [Z, Z, Z | [maps:map(fun(K, _) -> df(fun(H) -> maps:get(K, inv(add(Y, sc(H, e(I, 2))))) end) end, Z) || I <- [1, 2]]],
    N = mg([inv(Y), la(L), nm("Pm", P0), nm("Dd", Dp)] ++ [maps:from_list([{"dI_" ++ [C | IJ], V} || {"gI_" ++ IJ, V} <- maps:to_list(M)]) || {C, M} <- lists:zip("03412", Di)]), Eq = el(F, fun(X, Xs, P) -> lag(X, Xs, lv(P)) end, Q), D = dd(d3(F, Q), L),
    %% mu^1 = (3/2) e^s, mu^0 = (2/5) e^s
    Z0 = [f({2, 7}), f({3, 5})], [_, S] = Z0, M1 = fun(X) -> m({3, 2}, ex(X)) end, M0 = fun(X) -> m({2, 5}, ex(X)) end, V = fun([T, X]) -> s(T, d(1, M1(X))) end, Is = fun(X) -> m({-8, 45}, ex(n(X))) end, G = fun(X) -> a(sq(X), d(X, 3)) end, H = fun(X) -> s(ip(X, 3), d(X, 5)) end,
    Xw = fun([T, X] = P) -> _ = T, E("fx", #{"gv" => G(V(P)), "fv" => H(V(P)), "Is" => Is(X)}) end, Pw = fun([_, X] = P) -> E("fp", #{"fv" => H(V(P)), "lo" => M1(X)}) end,
    [row("(hem)", "Hamiltonian equation for X^1", E("hx", N), nth(4, D)), row("(hem)", "Hamiltonian equation for p_0", E("hp0", N), hd(Eq)), row("(hem)", "Hamiltonian equation for p_1", E("hp1", N), nth(4, Eq)),
     row("S.2", "flat space: first equation on the general solution", s(dn(Xw, Z0, 1), m(M1(S), dn(Xw, Z0, 2))), m([2, M0(S), Pw(Z0)])), row("S.2", "flat space: second equation on the general solution", dn(Pw, Z0, 1), dn(fun([_, X] = P) -> m(M1(X), Pw(P)) end, Z0, 2))].

%%% stationary, axially symmetric metrics: G([x^1, x^2]) = {g00, g03, g33, g11, g22}; vectors in the order 0, 3, 1, 2
gq({A, B, C, G, H}, [U0, U3, U1, U2], [V0, V3, V1, V2]) -> sum([m([A, U0, V0]), m(B, a(m(U0, V3), m(U3, V0))), m([C, U3, V3]), m([G, U1, V1]), m([H, U2, V2])]).
low(G, U) -> [gq(G, U, e(I, 4)) || I <- [1, 2, 3, 4]].
raise({A, B, C, G, H}, [P0, P3, P1, P2]) -> D = s(m(A, C), sq(B)), [d(s(m(C, P0), m(B, P3)), D), d(s(m(A, P3), m(B, P0)), D), d(P1, G), d(P2, H)].
%% g_KN (dU^N/dtau + Gamma^N U U) at the velocities U and accelerations W
geo(G, Y, [_, _, X1, X2] = U, [_, _, W1, W2] = W) ->
    At = fun(H) -> add(Y, add(sc(H, [X1, X2]), sc(d(sq(H), 2), [W1, W2]))) end, F = fun(K) -> df(fun(H) -> at(low(G(At(H)), add(U, sc(H, W))), K) end) end, D = fun(I) -> df(fun(H) -> gq(G(add(Y, sc(H, e(I, 2)))), U, U) end) end, [F(0), F(1), s(F(2), d(D(1), 2)), s(F(3), d(D(2), 2))].
%% names of the components, the inverse and the derivatives
gn4({A, B, C, G, H}) -> D = s(m(A, C), sq(B)), #{"g_00" => A, "g_03" => B, "g_33" => C, "g_11" => G, "g_22" => H, "hzz" => d(C, D), "hzt" => n(d(B, D)), "htt" => d(A, D), "hoo" => d(1, G), "hww" => d(1, H), "h" => D}.
ge([X, Y]) -> {sum([{-7, 3}, d(X, 5), m([{1, 7}, Y, Y])]), sum([{1, 3}, m({1, 4}, Y), m([{1, 6}, X, Y])]), sum([{9, 4}, m({1, 3}, X), m([{1, 5}, X, X]), d(Y, 8)]), sum([{4, 3}, m({1, 6}, sq(Y)), d(X, 7)]), sum([{5, 2}, m({1, 9}, Y), m({1, 4}, X)])}.
cc() -> {f({6, 5}), f({2, 3}), f({5, 4})}.                                   % C_1, C^0, C^3
cn() -> {C1, C0, C3} = cc(), #{"C_1" => C1, "Ca" => C0, "Cb" => C3}.
mom() -> {C1, C0, C3} = cc(), [n(m(C1, C3)), m(C1, C0), f(0), f(0)].
gam4(G, Y) ->
    Df = [begin T1 = tuple_to_list(G(add(Y, sc(pq_mp:ldexp({mp, 1, 0}, -60), e(I, 2))))), T2 = tuple_to_list(G(add(Y, sc(n(pq_mp:ldexp({mp, 1, 0}, -60)), e(I, 2))))), list_to_tuple([d(s(P, Q), pq_mp:ldexp({mp, 1, 0}, -59)) || {P, Q} <- lists:zip(T1, T2)]) end || I <- [1, 2]], Z = {f(0), f(0), f(0), f(0), f(0)}, Dg = [Z, Z | Df], I4 = [1, 2, 3, 4],
    D = fun(K, M, N) -> gq(nth(K, Dg), e(M, 4), e(N, 4)) end, {G(Y), Dg, [[raise(G(Y), [d(sum([D(M, N, K), D(N, M, K), n(D(K, M, N))]), 2) || K <- I4]) || N <- I4] || M <- I4]}.
%% Ricci tensor, as a list of 16
ricci(G, Y) ->
    I4 = [1, 2, 3, 4], Gm = fun(Z) -> {_, _, L} = gam4(G, Z), L end, C = Gm(Y), H = pq_mp:ldexp({mp, 1, 0}, -100), Z = [[[f(0) || _ <- I4] || _ <- I4] || _ <- I4], Dc = [Z, Z | [begin [P, Q] = [Gm(add(Y, sc(S, e(I, 2)))) || S <- [H, n(H)]], [[[d(s(X1, X2), m(2, H)) || {X1, X2} <- lists:zip(U, V)] || {U, V} <- lists:zip(A, B)] || {A, B} <- lists:zip(P, Q)] end || I <- [1, 2]]],
    X = fun(K, M, N) -> nth(K, nth(N, nth(M, C))) end, Dx = fun(L, K, M, N) -> nth(K, nth(N, nth(M, nth(L, Dc)))) end,
    [sum([s(Dx(K, K, M, N), Dx(N, K, M, K)) || K <- I4] ++ [s(m(X(K, K, L), X(L, M, N)), m(X(K, N, L), X(L, M, K))) || K <- I4, L <- I4]) || M <- I4, N <- I4].
gl(G) -> [gq(G, e(M, 4), e(N, 4)) || M <- [1, 2, 3, 4], N <- [1, 2, 3, 4]].

axis(E) ->
    Y = [f({3, 7}), f({5, 9})], G = fun ge/1, U = [Uz, Ut, X1, X2] = [f({3, 5}), f({-2, 7}), f({4, 9}), f({5, 8})], W = [Au, Av, Ro, Rt] = [f({1, 6}), f({2, 3}), f({-3, 7}), f({1, 5})], {G0, [_, _, D1, D2], Gm} = gam4(G, Y), Low = geo(G, Y, U, W), [H0, H3, H1, H2] = raise(G0, Low), V = [Ya, Yd, Yb, Yc] = [f({1, 3}), f({3, 4}), f({-2, 5}), f({1, 8})],
    Ix = [{$0, 1}, {$3, 2}, {$1, 3}, {$2, 4}], Dn = fun(P, T) -> maps:from_list([{P ++ K, X} || {K, X} <- lists:zip(["zz", "zt", "tt", "oo", "ww"], tuple_to_list(T))]) end,
    N = mg([gn4(G0), Dn("dr", D1), Dn("dt", D2), #{"uz" => Uz, "ut" => Ut, "xo" => X1, "xt" => X2, "au" => Au, "av" => Av, "ro" => Ro, "rt" => Rt, "ya" => Ya, "yb" => Yb, "yc" => Yc, "yd" => Yd}, maps:from_list([{"GG_" ++ [K, M, L], nth(Ik, nth(Il, nth(Im, Gm)))} || {K, Ik} <- Ix, {M, Im} <- Ix, {L, Il} <- Ix])]), {_, _, _, G1, G2} = G0,
    [row("(l2)", "equation of motion of x^0", E("l2a", N), H0), row("(l2)", "equation of motion of x^1", E("l2b", N), H1), row("(l2)", "equation of motion of x^2", E("l2c", N), H2), row("(l2)", "equation of motion of x^3", E("l2d", N), H3), row("(l2)", "first constraint", E("l2e", N), gq(G0, U, U)), row("(l2)", "second constraint", E("l2f", N), gq(G0, U, V)),
     row("(l01)", "the ansatz: equation of motion of x^0", E("l01", N), H0), row("(l11)", "the ansatz: equation of motion of r", E("l11", N), m([2, G1, H1])), row("(l21)", "the ansatz: equation of motion of theta", E("l21", N), m([2, G2, H2])), row("(l31)", "the ansatz: equation of motion of x^3", E("l31", N), H3),
     row("(c11)", "the ansatz: first constraint", E("c11", N), gq(G0, U, U)), row("(c21)", "the ansatz: second constraint", E("c21", N), gq(G0, U, [Ya, Yd, f(0), f(0)]))] ++ first(E, "(s032)", "(su3)") ++
    begin P = mom(), Ur = raise(G0, P), {C1, C0, C3} = cc(), Nc = mg([N, cn()]), Wq = n(d(gq(G0, Ur, Ur), m(sq(C1), G1))), Rd = m(C1, r(Wq)), [T0, T3 | _] = Ur, Nw = Nc#{"Wq" => Wq}, _ = {C0, C3}, Gx = E("gx", Nw), Gp = E("gp", Nw),
        [row("(su3)", "dt/dtau, second form", E("u0b", Nc), T0), row("(su3)", "dphi/dtau, second form", E("u3b", Nc), T3), row("(r.2)", "(dr/dtau)^2, second form", E("r2b", Nc#{"thq" => sq(m(G2, X2))}), n(d(a(gq(G0, Ur, Ur), m(G2, sq(X2))), G1))),
         row("(GSC)", "W, from the null condition", E("gW", Nc), Wq), row("(GSC)", "dx^0/dr", Gx, d(T0, Rd), n(Gx)), row("(GSC)", "dx^3/dr", Gp, d(T3, Rd), n(Gp)), row("(GSC)", "C_1 dtau/dr", E("gc", Nw), d(C1, Rd))] end.
%% the first integrals, common to two papers: tags of the solution and of h
first(E, Ts, Tc) ->
    Y = [f({3, 7}), f({5, 9})], G0 = {_, _, _, G1, G2} = ge(Y), X2 = f({5, 8}), Ur = [T0, T3 | _] = raise(G0, mom()), Nc = mg([gn4(G0), cn()]), V = [f({4, 9}), f({5, 8})], At = fun(H) -> ge(add(Y, sc(H, V))) end, Dh = fun(I) -> df(fun(H) -> element(I, At(H)) end) end, {C1, C0, C3} = cc(), Gg = E("G", Nc),
    %% (t.2) for a metric with g_22/g_11 a function of r: -d_theta(g_22 G/h)
    Gh = fun(Th) -> N = mg([gn4(ge([hd(Y), Th])), cn()]), {m(maps:get("g_22", N), E("G", N)), maps:get("h", N)} end, {Ga, Ha} = Gh(nth(2, Y)), Dt = fun(F) -> df(fun(H) -> F(Gh(a(nth(2, Y), H))) end) end,
    [row(Ts, "the integrand of H, by d ln h", E("Hq", Nc#{"dzz" => Dh(1), "dzt" => Dh(2), "dtt" => Dh(3)}), df(fun(H) -> lg(n(maps:get("h", gn4(At(H))))) end)), row(Tc, "dt/dtau", E("u0a", Nc#{"h" => E("h", Nc)}), T0), row(Tc, "dphi/dtau", E("u3a", Nc#{"h" => E("h", Nc)}), T3),
     row("(t.2)", "G", Gg, gq(G0, [C0, C3, f(0), f(0)], [C0, C3, f(0), f(0)])), row("(r.2)", "(dr/dtau)^2", E("r2a", Nc#{"G" => Gg, "thq" => sq(m(G2, X2))}), n(d(a(gq(G0, Ur, Ur), m(G2, sq(X2))), G1))),
     row("(t.2)", "the integrand for theta", m(sq(C1), E("t2", #{"h" => Ha, "Gg" => Ga, "dh" => Dt(fun({_, H}) -> H end), "dGg" => Dt(fun({X, _}) -> X end)})), Dt(fun({X, H}) -> n(m(sq(C1), d(X, H))) end))].

%%% the examples. K: the first letter of the names of the formulas
par("n") -> #{"M" => f(1), "a" => f({1, 2}), "l" => f({1, 3})};
par(_) -> #{"M" => f(1), "a" => f({3, 5}), "l" => f({1, 3}), "k" => f({1, 50})}.
aux(E, "t", N) -> #{"delta" => E("tdel", N), "R" => r(E("tR", N))};
aux(E, "k", N) -> R = r(E("krh", N)), #{"rho" => R, "rho_0" => R, "Delta" => E("kDe", N)};
aux(E, "n", N) -> #{"eU" => E("neU", N), "RR" => E("nRR", N)};
aux(_, _, _) -> #{}.
env(E, K, [R, Th]) -> N = (par(K))#{"r" => f(R), "theta" => f(Th), "theta_0" => f(Th)}, maps:merge(N, aux(E, K, N)).
met(E, K, Y) -> N = env(E, K, Y), G = fun(I) -> E(K ++ "g" ++ I, N) end, {G("00"), case lists:member(K, ["t", "k", "n"]) of true -> G("03"); false -> f(0) end, G("33"), G("11"), G("22")}.
name("m") -> "Minkowski"; name("d") -> "de Sitter"; name("s") -> "Schwarzschild"; name("t") -> "Taub-NUT"; name("k") -> "Kerr"; name("n") -> "Demianski-Newman".
%% the equation of motion of theta at constant theta, multiplied by g_22
polar(E, K, Th, {C0, C3}) -> Y = [f(5), Th], G = met(E, K, Y), P = [n(C3), C0, f(0), f(0)], [U0, U3 | _] = U = raise(G, P), W = n(d(gq(G, U, U), element(4, G))), n(d(df(fun(H) -> gq(met(E, K, [f(5), a(Th, H)]), [U0, U3, r(W), f(0)], [U0, U3, r(W), f(0)]) end), 2)).
example(E, K) ->
    Y = [R, _] = [f(5), f(1)], G = met(E, K, Y), {_, _, _, G1, G2} = G, U = [T0, T3 | _] = raise(G, mom()), {C1, C0, C3} = cc(), C2 = f(7), N = mg([env(E, K, Y), cn(), #{"C_2" => C2}]), F = fun(X) -> E(K ++ X, N) end, Tx = name(K) ++ ": ", Uu = gq(G, U, U), Hd = F("hd"),
    Fc = case lists:member(K, ["t", "k"]) of true -> sq(G2); false -> f(1) end, Fn = case K of "t" -> "R^4 "; "k" -> "rho^4 "; _ -> "" end, Tag = case K of "s" -> "(S)"; "k" -> "(K)"; _ -> "S.5" end, Vt = case K of "s" -> "(S)"; _ -> "S.5" end,
    %% -C_1^2 g_22 G/h between two angles
    Tb = f({5, 4}), Gb = met(E, K, [R, Tb]), Ub = raise(Gb, mom()), Dth = s(m(element(5, G), n(Uu)), m(element(5, Gb), n(gq(Gb, Ub, Ub)))),
    Wq = n(d(Uu, m(sq(C1), G1))), Rd = m(C1, r(Wq)), Nw = case K of "t" -> N#{"Wq" => F("U")}; "k" -> N#{"Wq" => E("kV", N)}; _ -> N end, [Px, Pp, Pc] = [E(K ++ X, Nw) || X <- ["x", "p", "c"]], Co = fun(V) -> case K of "t" -> none; _ -> n(V) end end, _ = {C0, C3},
    [row("S.5", Tx ++ case K of "d" -> "Ricci tensor and 3k g_MN"; _ -> "Ricci tensor of the printed metric" end, f(0), nz(add(ricci(fun(Z) -> met(E, K, Z) end, Y), sc(case K of "d" -> f({-3, 50}); _ -> f(0) end, gl(G))))) || K =/= "m"] ++
    [row(Vt, Tx ++ "dt/dtau", F("td"), T0), row(Vt, Tx ++ "dphi/dtau", F("pd"), T3), row(Vt, Tx ++ Fn ++ "(dr/dtau)^2", F("rd"), n(m(Fc, d(a(Uu, d(Hd, G2)), G1)))), row(Vt, Tx ++ "g_22^2 (dtheta/dtau)^2, for two angles", s(Hd, E(K ++ "hd", mg([env(E, K, [R, Tb]), cn(), #{"C_2" => C2}]))), Dth)] ++
    case K of "t" -> [row("S.5", Tx ++ "U(r)", F("U"), m(sq(G2), Wq))]; "k" -> [row("(K)", Tx ++ "V(r)", F("V"), m(sq(G2), Wq))]; _ -> [] end ++
    [row(Tag, Tx ++ "dx^0/dr", Px, d(T0, Rd), Co(Px)), row(Tag, Tx ++ "dx^3/dr", Pp, d(T3, Rd), Co(Pp)), row(Tag, Tx ++ "C_1 dtau/dr", Pc, d(C1, Rd))] ++
    case K of
        "s" -> [row("(GSC)", Tx ++ "equation of theta at theta_0 = 1", f(0), polar(E, K, f(1), {C0, C3})), row("(GSC)", Tx ++ "equation of theta at theta_0 = pi/2", f(0), polar(E, K, d(bz:pi(), 2), {C0, C3}))];
        "t" -> Cq = f({4, 5}), Z = d(m([-2, {1, 3}, Cq]), 1), [row("(GSC)", Tx ++ "equation of theta, cos(theta_0) = -2l C^3/C^0", f(0), polar(E, K, bz:fn(arccos, [Z]), {f(1), Cq}))];
        "k" -> Cq = f(2), Z = r(d(f({1, 2}), m({3, 5}, Cq))), [row("(GSC)", Tx ++ "equation of theta, a C^3 sin^2(theta_0) = C^0", f(0), polar(E, K, bz:as(Z), {f({1, 2}), Cq}))];
        _ -> []
    end.
demianski(E) ->
    K = "n", Y = [R, Th] = [f(5), f(1)], N0 = env(E, K, Y), G = met(E, K, Y), {_, _, _, G1, _} = G, U = [T0, T3 | _] = raise(G, mom()), {C1, C0, C3} = cc(), N1 = maps:merge(N0, cn()), Aq = E("gA", N1), N = N1#{"Aq" => Aq}, Wq = n(d(gq(G, U, U), m(sq(C1), G1))), Rd = m(C1, r(Wq)), W = E("gW", N), Nw = N#{"Wq" => W}, Px = E("gx", Nw), Pp = E("gp", Nw),
    %% with l^2 for l in Mr + l
    Fix = fun(Z) -> {A, B, C, D, F} = met(E, K, Z), #{"a" := Aa, "l" := L, "RR" := Rr, "eU" := Eu, "theta" := T} = env(E, K, Z), S2 = sq(sn(T)), Om = a(d(n(B), Eu), d(m([2, s(sq(L), L), Aa, S2]), s(Rr, m(sq(Aa), S2)))), _ = {B, C}, {A, n(m(Om, Eu)), s(d(m(Rr, S2), Eu), m(sq(Om), Eu)), D, F} end, Rc = fun(F) -> nz(ricci(F, Y)) end,
    Rat = fun(T) -> {_, _, _, A, B} = met(E, K, [R, T]), d(B, A) end, Sp = fun(L) -> maps:merge(maps:merge(N0, L), aux(E, K, maps:merge(N0, L))) end, Gs = fun(I, L) -> E("ng" ++ I, Sp(L)) end, Z = f(0), M = f(1), A2 = f({1, 2}), S2 = sq(sn(Th)), Rh = a(sq(R), m(sq(A2), sq(cs(Th)))), _ = {C0, C3, Z},
    [case Ro of {"(r.2)", A, B, C, D, Ep} -> {"S.3", A, B, C, D, Ep}; _ -> Ro end || Ro <- first(E, "(s032)", "(s032)")] ++
    [setelement(5, row("(dnm)", "Ricci tensor of the printed metric, sum of squares", f(0), Rc(fun(X) -> met(E, K, X) end)), none), row("(dnm)", "the same with Mr + l^2 for Mr + l", f(0), Rc(Fix)), row("(dnm)", "g_03 for l = 0, by the Kerr metric", Gs("03", #{"l" => f(0)}), n(d(m([2, M, A2, R, S2]), Rh))),
     row("S.3", "g_22/g_11 does not depend on theta", Rat(f(1)), Rat(f({5, 4}))), row("(GSC)", "W, from the null condition", W, Wq), row("(GSC)", "dt/dr", Px, d(T0, Rd), n(Px)), row("(GSC)", "dphi/dr", Pp, d(T3, Rd), n(Pp)), row("(GSC)", "C_1 dtau/dr", E("gc", Nw), d(C1, Rd)), row("(GSC)", "equation of theta at theta_0 = 1", f(0), polar(E, K, f(1), {C0, C3}))].

%%% hep-th/9911210: the blocks (q, s), alpha = (1, 2) and i = (1, 2) with a diagonal metric; everything depends on y^1, y^2
bl([X, Y]) -> {{sum([-2, d(X, 5), m([{1, 7}, Y, Y])]), sum([{1, 3}, d(Y, 4), m([{1, 6}, X, Y])]), sum([2, d(X, 3), d(Y, 8)])}, {sum([{5, 3}, d(X, 4), d(Y, 6)]), sum([{1, 5}, d(Y, 3)]), sum([{7, 4}, d(m(X, Y), 3)])}, {sum([{3, 2}, d(X, 6), d(Y, 5)]), sum([{4, 3}, d(X, 7), d(sq(Y), 4)])}}.
two({A, B, C}, [P, Q]) -> D = s(m(A, C), sq(B)), [d(s(m(C, P), m(B, Q)), D), d(s(m(A, Q), m(B, P)), D)].
qf({A, B, C}, [P, Q]) -> sum([m(A, sq(P)), m([2, B, P, Q]), m(C, sq(Q))]).
k3() -> {f({3, 2}), f({4, 5}), f({2, 3})}.                                     % C, C^q, C^s
pa() -> [f({1, 2}), f({3, 7})].                                             % the momenta of y^alpha
kn({A, B, C}) -> {K, Cq, Cs} = k3(), D = s(m(A, C), sq(B)), #{"C" => K, "Ca" => Cq, "Cb" => Cs, "gqq" => A, "gqs" => B, "gss" => C, "h" => D, "hqq" => d(C, D), "hqs" => n(d(B, D)), "hss" => d(A, D)}.
blocks(E) ->
    Y = pt(), {Gq, Ga, {G1, G2}} = bl(Y), {K, Cq, Cs} = k3(), N = kn(Gq), Pq = [n(m(K, Cs)), m(K, Cq)], [Uq, Us] = two(Gq, Pq), V = [V1, V2] = [f({3, 5}), f({-4, 7})], W = [f({5, 6}), f({1, 8})], At = fun(H) -> add(Y, add(sc(H, V), sc(d(sq(H), 2), W))) end, Dq = fun(I) -> df(fun(H) -> {X, _, _} = bl(At(H)), element(I, X) end) end,
    {A0, B0, C0} = Gq, U1 = [f({1, 6}), f({5, 7})], Gg = E("G", N), Pot = fun(Z) -> {X, _, _} = bl(Z), M = kn(X), d(m(sq(K), E("G", M)), maps:get("h", M)) end, Va = fun(Z) -> {_, X, _} = bl(Z), dot(pa(), two(X, pa())) end, Ua = two(Ga, pa()), Dy = fun(F, I) -> df(fun(H) -> F(add(Y, sc(H, e(I, 2)))) end) end,
    %% the Lagrangian of y^1, y^2 with the potential U, plus a constant that puts the point on the constraint
    Uz = n(sum([m(G1, sq(V1)), m(G2, sq(V2)), Pot(Y), Va(Y)])), Vy = fun(Z) -> sum([Pot(Z), Va(Z), Uz]) end, Lg = fun(Z, [P, Q]) -> {_, _, {A, B}} = bl(Z), sum([m(A, sq(P)), m(B, sq(Q)), n(Vy(Z))]) end, Pm = fun(H) -> half(fun(X) -> Lg(At(H), add(add(V, sc(H, W)), sc(X, e(1, 2)))) end) end, El = s(df(Pm), df(fun(H) -> Lg(add(Y, sc(H, e(1, 2))), V) end)),
    G = fun(Z) -> {_, _, X} = bl(Z), X end, Ne = #{"dhh" => df(fun(H) -> sq(m(element(1, G(At(H))), a(V1, m(H, hd(W))))) end), "dhV" => Dy(fun(Z) -> m(element(1, G(Z)), Vy(Z)) end, 1), "dgk" => Dy(fun(Z) -> {A, B} = G(Z), d(A, B) end, 1), "gjj" => G2, "ya" => V1, "yb" => V2},
    Fq = fun(Z) -> {X, _, _} = bl(Z), qf(X, [Uq, Us]) end, Fa = fun(Z) -> {_, X, _} = bl(Z), qf(X, Ua) end,
    %% (fik), (fid) for two coordinates k
    U0 = a(Pot(Y), Va(Y)), [K1, K2] = [f({6, 5}), f({7, 3})], [C1, C2] = [f({9, 4}), f({8, 7})], Gr = f({5, 4}), Nk = N#{"G" => Gg, "V" => Va(Y)}, Fk = fun(Kk, Ck) -> d(E("fk", Nk#{"gkk" => Kk, "Ck" => Ck}), Kk) end,
    [row("(c2)", "second constraint on the ansatz", E("cs", N#{"ya" => hd(U1), "yb" => nth(2, U1)}), sum([m([A0, Cq, hd(U1)]), m(B0, a(m(Cq, nth(2, U1)), m(Cs, hd(U1)))), m([C0, Cs, nth(2, U1)])])), row("(sqs)", "dy^q/dtau", E("yq", N), Uq), row("(sqs)", "dy^s/dtau", E("ys", N), Us),
     row("(h)", "the integrand of H, by d ln h", E("Hq", N#{"dqq" => Dq(1), "dqs" => Dq(2), "dss" => Dq(3)}), df(fun(H) -> {X, _, _} = bl(At(H)), lg(n(maps:get("h", kn(X)))) end)), row("(c1a)", "C^2 G/h", d(m(sq(K), Gg), maps:get("h", N)), qf(Gq, [Uq, Us])),
     row("(eyi)", "the force on y^1", E("ein", #{"gii" => d(1, G1), "dU" => Dy(Pot, 1), "dA" => Dy(Fa, 1)}), n(d(a(Dy(Fq, 1), Dy(Fa, 1)), m(2, G1)))), row("(eyif)", "equation of motion for y^1", E("eif", Ne), m([G1, V1, El])),
     row("(fid)", "the constraint on (fik), (fid) for two coordinates k", sum([Fk(K1, C1), Fk(K2, C2), d(E("fr", Nk#{"grr" => Gr, "Sk" => a(d(C1, K1), d(C2, K2))}), Gr)]), n(U0))].
integrands(E) ->
    Y = pt(), {Gq, Ga, {G1, _}} = bl(Y), {K, Cq, Cs} = k3(), N0 = kn(Gq), Pq = [n(m(K, Cs)), m(K, Cq)], [Uq, Us] = two(Gq, Pq), Gg = E("G", N0), {Lz, T} = {f({2, 3}), f({1, 8})}, W2 = m([2, Lz, T]), Kk = f({7, 5}), Gt = sub4(Gq),
    %% the metric with a sign that makes the squares positive; the string: D = dy/dtau + W2 C, D^2 + W2^2 C^2 = 0
    N = N0#{"G" => Gg, "V" => n(dot(pa(), two(Ga, pa()))), "grr" => G1, "gkk" => Kk, "lz" => Lz, "T" => T}, Vx = maps:get("V", N), Rn = r(n(d(a(qf(Gq, [Uq, Us]), Vx), G1))), Wn = E("xW", N#{"Ck" => E("xC", N)}), Rt = r(n(d(sum([qf(Gq, [Uq, Us]), Vx, m(sq(W2), qf(Gq, [Cq, Cs]))]), G1))), Wt = E("tU", N#{"Ck" => E("tD", N)}), Nn = N#{"Wq" => Wn}, Nt = N#{"Wq" => Wt},
    %% (exsl): no y^alpha. G/h < 0: one of q, s is a time, h < 0; G/h < 0 with h > 0 needs g_rr < 0 for h > 0, G > 0
    Low = fun(Gm, Gr, Tx, Bad) -> M = (kn(Gm))#{"grr" => Gr}, M1 = M#{"G" => E("G", M)}, [Aq, As] = two(Gm, Pq), Rr = r(n(d(qf(Gm, [Aq, As]), Gr))), Fx = fun(V) -> case Bad of true -> n(V); false -> none end end, [Pa, Pb] = [E(X, M1) || X <- ["zq", "zs"]],
        [row("(exsl)", "dy^q/dy^r, " ++ Tx, Pa, d(Aq, Rr), Fx(Pa)), row("(exsl)", "dy^s/dy^r, " ++ Tx, Pb, d(As, Rr), Fx(Pb)), row("(exsl)", "dtau/dy^r, " ++ Tx, E("zt", M1), d(1, Rr))] end,
    [row("(exs)", "W_0, from the constraint", Wn, sq(Rn)), row("(exs)", "dy^q/dy^r", E("xq", Nn), d(Uq, Rn)), row("(exs)", "dy^s/dy^r", E("xs", Nn), d(Us, Rn)), row("(exs)", "dtau/dy^r", E("xt", Nn), d(1, Rn))] ++ Low(Gt, G1, "h < 0", true) ++ Low({f({5, 3}), f({1, 4}), f({7, 6})}, n(G1), "h > 0", false) ++
    [row("S.4", "string: U_0, from the constraint", Wt, sq(Rt)), row("S.4", "string: dy^q/dy^r", E("tq", Nt), d(s(Uq, m(W2, Cq)), Rt)), row("S.4", "string: dy^s/dy^r", E("ts", Nt), d(s(Us, m(W2, Cs)), Rt))].
sub4({_, B, C}) -> {f({-1, 2}), B, m(3, C)}.
%% (alpha) for a matrix g(t) that does not commute with its derivative: exp(-int g^-1 dg) C at t = 1, against g(1)^-1 g(0) C
ordered() ->
    G = fun(X) -> {a(2, X), d(sq(X), 2), s(3, d(X, 3))} end, C = [f(1), f({1, 2})], T = {v, t}, A = {'+', 2, T}, B = {'/', {'*', T, T}, 2}, D = {'-', 3, {'/', T, 3}}, De = {'-', {'*', A, D}, {'*', B, B}}, I = fun(X) -> q({'/', X, De}, t, #{}, 0, 1, []) end,
    %% g' = [[1, t], [t, -1/3]]
    Exp = fun(M) -> Go = fun Go(60, _, S) -> S; Go(K, P, S) -> P1 = sc(d(-1, K), [dot(R, P) || R <- M]), Go(K + 1, P1, add(S, P1)) end, Go(1, C, C) end,
    M = [[I({'-', D, {'*', B, T}}), I({'+', {'*', D, T}, {'/', B, 3}})], [I({'-', {'*', A, T}, B}), I({'-', {'/', {'-', 0, A}, 3}, {'*', B, T}})]], Low = fun({P, Q, R}, [X, Y]) -> [a(m(P, X), m(Q, Y)), a(m(Q, X), m(R, Y))] end, Di = fun(P, Q) -> [d(P, Q)] end,
    {A1, _, _} = G(f(1)), Me = q({'/', 1, A}, t, #{}, 0, 1, []),
    [row("(alpha)", "dy^alpha/dtau, one coordinate or a diagonal metric", ex(n(Me)), hd(Di(f(2), A1))), row("(alpha)", "dy^alpha/dtau, a metric that is not diagonal", hd(Exp(M)), hd(two(G(f(1)), Low(G(f(0)), C))))].
%% the solitonic brane: 3 + 1 dimensions along it (d~ = 4), d = 3, D = 9. {q, alpha, s, r, phi}
ce() -> {f({3, 2}), f({1, 4}), f({7, 5}), f({1, 3}), f({2, 5}), f({6, 7})}.               % C, C^0, C^(d~-1), C^1, C^2, C^(D-1)
soliton(E) ->
    {K, C0, Cs, A1, A2, Cn} = ce(), U = f({7, 4}), N = #{"k" => f({5, 3}), "dd" => f(3), "dt" => f(4), "r" => U, "u" => U, "Cn" => Cn}, Ea = E("eA", N), Eb = E("eB", N), [Uq, Us] = two({n(Ea), f(0), Ea}, [n(m(K, Cs)), m(K, C0)]), [V1, V2] = [d(X, Ea) || X <- [A1, A2]], Vp = d(Cn, m(Eb, sq(U))),
    Ec = s(sq(m(K, Cs)), sum([sq(m(K, C0)), sq(A1), sq(A2)])), Rd = r(n(d(sum([n(m(Ea, sq(Uq))), m(Ea, sum([sq(Us), sq(V1), sq(V2)])), m([Eb, sq(U), sq(Vp)])]), Eb))), M = N#{"Ec" => Ec}, D = fun(X) -> E("dm", M#{"Em" => X}) end,
    [row("(exsdv)", "dy^0/dr", D(m(K, Cs)), d(Uq, Rd)), row("(exsdv)", "dy^1/dr", D(A1), d(V1, Rd)), row("(exsdv)", "dy^3/dr", D(m(K, C0)), d(Us, Rd)), row("(exsdv)", "dphi/dr", E("dp", M), d(Vp, Rd)), row("(exsdv)", "dtau/dr", E("dt", M), d(1, Rd))].
%% the 5-brane, d = 2, d~ = 6: integrals from r_0 to r
fivebrane(E) ->
    {Ec, Cn, K, Em} = {f({19, 10}), f({7, 10}), f(3), f({4, 5})}, N0 = #{"Ec" => Ec, "Cn" => Cn, "k" => K, "Em" => Em, "dd" => f(2), "dt" => f(6)}, Cc = E("Cc", N0), {R0, R1, R2} = {f({4, 5}), f({13, 10}), f({13, 5})}, N = fun(R) -> N0#{"Cc" => Cc, "r" => R, "r_0" => R0, "Hr" => hr(s(1, d(K, Cc)))} end,
    U = {v, u}, Ur = {'^', U, -2}, Rt = {'^', {'-', Ec, {'*', s(sq(Cn), m(Ec, K)), Ur}}, {-1, 2}}, Hh = {'+', 1, {'*', K, Ur}}, I = fun(T, A, B) -> q(T, u, #{}, A, B, []) end, It = fun(A, B) -> I({'*', {'^', Hh, {3, 4}}, Rt}, A, B) end,
    T2 = fun(R, M) -> E("t2", M#{"r_0" => R, "Ff" => f1(n(d(sq(R), Cc)), n(d(sq(R), K)))}) end, T1 = fun(R) -> m(E("t1", N(R)), f2(a(1, d(sq(R), Cc)), n(d(sq(R), K)))) end, Tau = fun(R) -> M = N(R), sum([T1(R), T2(R0, M), E("t3", M), E("t4", M)]) end, Co = fun(R) -> M = N(R), s(T2(R0, M), T2(R, M)) end,
    [row("(expls)", "5-brane: y^mu(r) - y^mu_0", E("em", N(R1)), I({'*', Em, {'*', Hh, Rt}}, R0, R1)), row("(expls)", "5-brane: phi(r) - phi_0", E("ep", N(R1)), I({'*', Cn, {'*', Ur, Rt}}, R0, R1)), row("(expls)", "5-brane: tau(2r) - tau(r), the term with F_2", s(T1(R2), T1(R1)), It(R1, R2)),
     row("(expls)", "5-brane: tau(r) - tau_0", Tau(R1), It(R0, R1), Co(R1))].
%% F_1(1/4, 1/2, -3/4; 5/4; x, y) for x, y < 0: Euler's integral with t = w^4
f1(X, Y) -> W4 = {'^', {v, w}, 4}, q({'*', {'^', {'-', 1, {'*', X, W4}}, {-1, 2}}, {'^', {'-', 1, {'*', Y, W4}}, {3, 4}}}, w, #{}, 0, 1, []).
%% the real part of F_2(3/4, 1, -3/4; 3/2, 3/4; x, y) for x > 1, y < 0, the same on both sides of the cut. For c' = a the double series is (1-y)^(3/4) F_1(1; 3/2, -3/4; 3/2; x, x/(1-y));
%% its Euler integral is a primitive of s^(-3/4) (s+K)^(3/4) (s+1)^(-1/2)/2 from s = -1 to s = x - 1, with K = (1-x)/y; below s = 0, s^(-3/4) has the phase of (-1)^(-3/4)
f2(X, Y) ->
    X1 = s(X, 1), K = d(n(X1), Y), J = m([2, pw(X1, {1, 4}), pw(K, {3, 4}), f1(n(X1), n(d(X1, K)))]),
    Jm = m([{1, 2}, pw(K, {3, 4}), d(m(bz:g({1, 4}), bz:g({1, 2})), bz:g({3, 4})), hyp({-3, 4}, {1, 4}, {3, 4}, d(1, K))]), n(d(s(J, d(Jm, r(2))), m([pw(K, {3, 4}), pw(X1, {1, 4}), r(X)]))).
hyp(A, B, C, Z) -> ev({f, hyp2f1, [f(A), f(B), f(C), f(Z)]}, #{}).
%% the real part of z^(-1/4) 2F1(1/4, 3/2; 3/4; 1/z) for z < 0, by Pfaff's transformation
hr(Z) -> W = d(1, Z), d(m(pw(s(1, W), {-1, 4}), hyp({1, 4}, {-3, 4}, {3, 4}, d(W, s(W, 1)))), m(r(2), pw(n(Z), {1, 4}))).

%%% hep-th/0108162: the checks of probe_strings.erl for T = 0 and for the string; Tg: {what the label contains, tag}
has(T, X) -> string:find(T, X) =/= nomatch.
reduced(F, E) ->
    G = fun("le_K1", N) -> E("le_a1", N); ("kk", N) -> F("kk", N); (K, N) -> E(K, N) end, Pr = {f({2, 3}), f({3, 10}), f(0)}, L = lists:flatten([probe_strings:particle(G, Pr), nullsol(E)]),
    [setelement(1, setelement(2, R, "null: " ++ element(2, R)), case element(1, R) of "(c2a)" -> "(c2a)"; _ -> "S.2.3" end) || R <- L, not has(element(2, R), "isometries"), not has(element(2, R), "K = 0"), not has(element(2, R), "times -1")].
%% the solution for one varying coordinate y^1, with constants A_mu for which V < 0 < h_11
nullsol(E) ->
    Y = pt(), Am = [f(3), f({1, 5}), f({-1, 7})], N = mg([tens(Y), nm("Am", Am)]), H = E("h_a1b1", N), V = E("V", N), Yd = r(n(d(V, H))), G = gmn(Y), Vs = m2_branes:cramer([lists:sublist(R, 3) || R <- lists:sublist(G, 3)], [s(A, m(nth(4, R), Yd)) || {A, R} <- lists:zip(Am, lists:sublist(G, 3))]) ++ [Yd, f(0)], M = N#{"h_11" => H, "Vv" => V},
    [row("S.2.3", "dX^" ++ [I] ++ "/dX^A at fixed lambda^j tau + sigma^j", n(E("X_mu" ++ [I], M)), d(nth(K, Vs), Yd)) || {I, K} <- [{$0, 1}, {$3, 2}, {$4, 3}]] ++ [row("S.2.3", "dtau/dX^A", E("tau", M), d(1, Yd)), row("S.2.3", "the constraint on this solution", f(0), gg(Y, Vs, Vs))].
diagonal(E) ->
    [Yr, Ar, V, Hr] = [f({3, 5}), f({2, 7}), f({-9, 4}), f({5, 4})], [K1, K2] = [f({6, 5}), f({7, 3})], [D1, D2] = [f({9, 4}), f({1, 7})], N = #{"yr" => Yr, "ar" => Ar, "V" => V, "hr" => Hr}, Fa = fun(K, D) -> d(E("fa", N#{"hk" => K, "Dk" => D}), K) end,
    %% (h_rr dz^r)^2 = (h_rr dy^r + 2 a_r)^2 from the constraint, with (h dy)^2 of the other two coordinates by the first formula
    probe_strings:diagonal(E) ++ [row("(fia)", "(h_rr dz^r/dtau)^2, for two coordinates alpha", E("fr", N#{"Sk" => a(d(D1, K1), d(D2, K2))}), sum([m(Hr, s(n(V), a(Fa(K1, D1), Fa(K2, D2)))), m([4, Hr, Ar, Yr]), m(4, sq(Ar))]))].
tensile(E, S) ->
    G = fun("ell_K" ++ K, N) -> S("ell_L" ++ K, N); ("h_" ++ K, N) -> E("nh_" ++ K, N); (K, N) -> S(K, N) end,
    L = lists:flatten([probe_strings:action(G), probe_strings:ansatz(G), probe_strings:particle(G), probe_strings:solution(G)]), Q = [f({1, 2}), f({2, 3})], X = fld(Q), Y = ya(X), X1 = dv(fun probe_strings:fld/1, Q, 2), Xq = dv(fun(P) -> dv(fun probe_strings:fld/1, P, 2) end, Q, 2), {Lz, L1, T} = probe_strings:pr(),
    D = fun([Z0, Z1 | _]) -> add(Z0, sc(n(L1), Z1)) end, F3 = fun([P, R, _]) -> fld([P, R]) end, W2 = sq(m([2, Lz, T])), Low = el(F3, fun(Z, [_, Z1 | _] = Zs, _) -> d(s(gg(Z, D(Zs), D(Zs)), m(W2, gg(Z, Z1, Z1))), m(4, Lz)) end, Q ++ [f(0)]),
    Dx = fun(P) -> D(d3(F3, P)) end, N = mg([tens(Y), gammas(Y), #{"lz" => Lz, "T" => T}, nm("Xs", X1), nm("Xq", Xq), nm("Dx", Dx(Q ++ [f(0)])), nm("Dq", D(d3(Dx, Q ++ [f(0)])))]), Up = [E("selr_K" ++ [c(I)], N) || I <- ix()],
    %% the right side of the equation of motion has an upper index, the left side a lower one
    [begin Le = E("sell_L" ++ [c(I)], N), row("S.3", "string: equation of motion of X^" ++ [c(I)], s(Le, nth(I, Up)), m([2, Lz, nth(I, Low)]), s(Le, gg(Y, Up, e(I, 5)))) end || I <- [1, 4]] ++
    [setelement(1, setelement(2, R, "string: " ++ lists:flatten(string:replace(element(2, R), " (5)", ""))), "S.3") || R <- L, not lists:any(fun(Z) -> has(element(2, R), Z) end, ["isometries", "times -1", "equation of motion of X^0", "equation of motion of X^1, var", "motion of X^1", "Kaluza", "condition on", "reduced", "ansatz (8)", "on (9)", "momentum p_0 of L"])].
cosmos(E) ->
    %% string frame: q_i, K = sum q - 1, B^2 = 1 - sum q^2; Einstein frame: q~ = (q - K/2)/(1 - K/2), B~ = B/(1 - K/2), K~ = K/(1 - K/2)
    Q = [f({3, 10}), f({2, 5}), f({1, 5})], K = s(sum(Q), 1), B2 = s(1, nz(Q)), W = s(1, d(K, 2)), Qe = [d(s(X, d(K, 2)), W) || X <- Q],
    [setelement(1, R, "S.4") || R <- strings_d:series(E)] ++ [row("S.4", "Kasner exponents in Einstein frame, sum", f(1), sum(Qe)), row("S.4", "Kasner exponents in Einstein frame, sum of squares", sum([1, n(d(B2, sq(W))), n(m({1, 2}, sq(d(K, W))))]), nz(Qe))].
%% a string in the Kerr metric at theta_0; A.C = 0
kerr(E) ->
    K = "k", Y = [f(5), f(1)], G = met(E, K, Y), {_, _, _, G1, G2} = G, A0 = f({7, 2}), A3 = f({3, 5}), C0 = f({1, 6}), C3 = n(d(m(A0, C0), A3)), {Lz, T} = {f({2, 3}), f({1, 8})}, W2 = m([2, Lz, T]), P = [A0, A3, f(0), f(0)], Z = f(0), [U0, U3 | _] = U = raise(G, P), Cv = [C0, C3, Z, Z],
    Rd = r(n(d(a(gq(G, U, U), m(sq(W2), gq(G, Cv, Cv))), G1))), N = (env(E, K, Y))#{"Aa" => A0, "Ac" => A3, "Ca" => C0, "Cb" => C3, "lz" => Lz, "T" => T, "d" => f(9)}, D = E("jD", N), Nd = N#{"Dw" => D}, Tb = f({5, 4}), Gb = met(E, K, [f(5), Tb]), Ub = raise(Gb, P), E2 = E("E2", N),
    [row("S.4", "Kerr: Ricci tensor of the printed metric", f(0), nz(ricci(fun(X) -> met(E, K, X) end, Y))), row("S.4", "Kerr: D_2, from the constraint", D, n(d(m(sq(m(G2, Rd)), 1), maps:get("Delta", N)))), row("S.4", "Kerr: dI^0/dr", E("jx", Nd), d(U0, Rd)), row("S.4", "Kerr: dI^3/dr", E("jp", Nd), d(U3, Rd)), row("S.4", "Kerr: dI_0/dr", E("jt", Nd), d(1, Rd)),
     row("S.4", "Kerr orbit: E_2 between two angles", s(E2, E("E2", N#{"theta" => Tb})), s(m(element(5, Gb), gq(Gb, Ub, Ub)), m(G2, gq(G, U, U)))), row("S.4", "Kerr orbit: E_1, from the null condition", E("E1", N), n(d(m(sq(G2), d(a(gq(G, U, U), d(E2, G2)), G1)), sq(maps:get("Delta", N))))),
     row("S.4", "Kerr, T = 0: equation of theta at theta_0 = 1", Z, polar(E, K, f(1), {A3, n(A0)}))].
