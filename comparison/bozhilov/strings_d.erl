%% Strings with a 2-form field and D-strings in backgrounds with Killing vectors: hep-th/0103154. The part in common with hep-th/0008006 is that of probe_strings.erl.
%% Reference here: the Lagrangian [G(D, D) - A^2 G(X1, X1) + 2 F B(X0, X1)]/(4 l0), D = X0 - l1 X1, in the background of m2_branes.erl and strings_b.erl: A = F = 2 l0 T for
%% the string, A^2 = (2 l0 T)^2 + l2^2, F = l2 for the D-string. The examples: the velocities that follow from the first integrals and the constraint.
-module(strings_d).
-export([ids/0, run/2]).
-export([series/1]).                  % also for null_branes.erl
-export([two/5, sp/0, x0/2]).                                              % also for open_strings.erl
-import(bz, [f/1, a/2, s/2, m/2, m/1, sum/1, d/2, r/1, n/1, sq/1, ip/2, pw/2, ex/1, ev/2, q/6, row/4, row/5, erow/4, erow/5]).
-import(m2_branes, [gmn/1, tens/1, cramer/2, add/2, sc/2, e/2, df/1, half/1, pt/0, mg/1]).
-import(probe_strings, [gg/3, gammas/1, nm/2, lift/1, ya/1, ix/0, nth/2, dv/3, cp/0, v0/0, w0/0, am/0]).
-import(strings_b, [bb/3, bten/1]).
ids() -> ["hep-th/0103154"].
run(Id, Dir) ->
    T = bz:load(Dir, [case C of $/ -> $_; _ -> C end || C <- Id]), E = fun(K, N) -> ev(maps:get(K, T), N) end,
    Old = [fun() -> [renum(R) || R <- F(E)] end || F <- [fun probe_strings:action/1, fun probe_strings:ansatz/1, fun(X) -> [R || R <- probe_strings:particle(fun("kk", _) -> f(0); (K, N) -> X(K, N) end), element(1, R) =/= "S.5"] end, fun probe_strings:diagonal/1, fun probe_strings:solution/1]],
    bz:table(Id, "Exact string solutions in nontrivial backgrounds", Old ++ [fun() -> induced(E) end, fun() -> field(E) end, fun() -> einstein(E) end, fun() -> dstring(E) end, fun() -> kas(E) end, fun() -> asym(E) end, fun() -> series(E) end, fun() -> fstring(E) end, fun() -> jac(E) end, fun() -> ads5(E) end, fun() -> hole(E) end, fun() -> fixed() end]).
%% the numbers of the equations in the texts of the common rows
renum(R) -> setelement(2, R, lists:foldl(fun({X, Y}, T) -> lists:flatten(string:replace(T, X, Y)) end, element(2, R), [{"ansatz (8)", "ansatz (9)"}, {"ansatz (5)", "ansatz (6)"}, {"condition (7)", "condition (8)"}, {"on (9)", "on (10)"}, {"on (7)", "on (8)"}])).

%%% the generic background with B
pr() -> {f({2, 3}), f({3, 10}), f({3, 8}), f({1, 4})}.                    % l0, l1, T, l2
sp() -> {Lz, L1, T, _} = pr(), W = m([2, Lz, T]), {Lz, L1, W, W}.
dp() -> {Lz, L1, T, L2} = pr(), {Lz, L1, r(a(sq(m([2, Lz, T])), sq(L2))), L2}.
par() -> {Lz, L1, T, L2} = pr(), #{"lz" => Lz, "la_1" => L1, "T" => T, "la_2" => L2, "Apm" => element(3, dp())}.
lag(Y, X0, X1, {Lz, L1, A, F}) -> D = add(X0, sc(n(L1), X1)), d(sum([gg(Y, D, D), n(m(sq(A), gg(Y, X1, X1))), m([2, F, bb(Y, X0, X1)])]), m(4, Lz)).
env(Y) -> mg([tens(Y), bten(Y), gammas(Y), par(), nm("Cp", cp()), nm("Am", am())]).
mom(Y, X0, X1, Pr) -> [half(fun(Q) -> lag(Y, add(X0, sc(Q, e(K, 5))), X1, Pr) end) || K <- ix()].
dx(Y, X0, X1, Pr) -> [f(0), f(0), f(0) | [df(fun(H) -> lag(add(Y, sc(H, e(I, 2))), X0, X1, Pr) end) || I <- [1, 2]]].
%% 2 l0 times the Euler-Lagrange expression of arbitrary fields F(tau, sigma)
el(F, P, {Lz, _, _, _} = Pr) ->
    At = fun(Q) -> {ya(F(Q)), dv(F, Q, 1), dv(F, Q, 2)} end, M0 = fun(Q) -> {Y, X0, X1} = At(Q), mom(Y, X0, X1, Pr) end, M1 = fun(Q) -> {Y, X0, X1} = At(Q), [half(fun(H) -> lag(Y, X0, add(X1, sc(H, e(K, 5))), Pr) end) || K <- ix()] end,
    {Y, X0, X1} = At(P), sc(m(2, Lz), add(dv(M0, P, 1), add(dv(M1, P, 2), sc(-1, dx(Y, X0, X1, Pr))))).
%% on the ansatz X^mu = C^mu [(l1 + A) tau + sigma] + y^mu(tau): X0 = (l1 + A) C + v. The path v(H), 2 l0 times the Euler-Lagrange expression
x0(V, {_, L1, A, _}) -> add(V, sc(a(L1, A), cp())).
ela(V, Va, Wa, {Lz, _, _, _} = Pr) -> Y = pt(), At = fun(H) -> add(Y, add(sc(H, Va), sc(d(sq(H), 2), Wa))) end, sc(m(2, Lz), add([df(fun(H) -> nth(K, mom(At(H), x0(V(H), Pr), cp(), Pr)) end) || K <- ix()], sc(-1, dx(Y, x0(V(f(0)), Pr), cp(), Pr)))).
%% the velocities of the isometric coordinates for 2 l0 p_mu = Am
ve(Y, Va, {Lz, _, _, _} = Pr) -> V = lift(Va), M = lists:sublist(sc(m(2, Lz), mom(Y, x0(V, Pr), cp(), Pr)), 3), cramer([lists:sublist(R, 3) || R <- lists:sublist(gmn(Y), 3)], add(am(), sc(-1, M))) ++ Va.
hs(E, N) -> #{"h_11" => E("h_a1b1", N), "h_12" => E("h_a1b2", N), "h_21" => E("h_a1b2", N), "h_22" => E("h_a2b2", N)}.
%% the rows for both strings; P: the prefix of the formulas
two(E, P, Pr, {Te, Tr, Tc, Tm, Tn, Ts}, Nm) ->
    Y = pt(), {_, L1, A, F} = Pr, Q = [f({1, 2}), f({2, 3})], Fl = fun probe_strings:fld/1, X = Fl(Q), Yf = ya(X), X0 = dv(Fl, Q, 1), X1 = dv(Fl, Q, 2), D2 = fun(I, J) -> dv(fun(Z) -> dv(Fl, Z, I) end, Q, J) end, Xq = D2(2, 2),
    Nf = mg([env(Yf), nm("Dx", add(X0, sc(n(L1), X1))), nm("Xs", X1), nm("Xq", Xq), nm("Dq", add(D2(1, 1), add(sc(m(-2, L1), D2(1, 2)), sc(sq(L1), Xq)))), maps:from_list([{"Xm_" ++ [C, $0], V} || {C, V} <- lists:zip("03412", X0)])]), El = el(Fl, Q, Pr),
    V = v0(), W = w0(), {Va, Wa} = {ya(V), ya(W)}, N = env(Y), Nv = mg([N, nm("Yd", V), nm("Yq", W)]), Er = ela(fun(H) -> add(V, sc(H, W)) end, Va, Wa, Pr), Mo = sc(m(2, element(1, Pr)), mom(Y, x0(V, Pr), cp(), Pr)),
    Vt = fun(H) -> ve(add(Y, add(sc(H, Va), sc(d(sq(H), 2), Wa))), add(Va, sc(H, Wa)), Pr) end, Vs = Vt(f(0)), Ee = ela(Vt, Va, Wa, Pr), Hs = hs(E, N), Pot = fun(Z) -> E(P ++ "V", env(Z)) end, Sh = fun(H, I) -> add(Y, sc(H, e(I, 2))) end,
    Da = maps:from_list([{"dAe_" ++ [$0 + I, $0 + J], df(fun(H) -> E(P ++ "A_a" ++ [$0 + J], env(Sh(H, I))) end)} || I <- [1, 2], J <- [1, 2]] ++ [{"dU_" ++ [$0 + I], df(fun(H) -> Pot(Sh(H, I)) end)} || I <- [1, 2]]),
    Dh = maps:from_list([{"dh_" ++ [$0 + I | K], df(fun(H) -> maps:get("h_" ++ K, hs(E, tens(Sh(H, I)))) end)} || I <- [1, 2], K <- ["11", "12", "21", "22"]]),
    Dy = fun(I) -> df(fun(H) -> G = hs(E, tens(add(Y, add(sc(H, Va), sc(d(sq(H), 2), Wa))))), sum([m(maps:get("h_" ++ [$0 + I, $0 + J], G), nth(J, add(Va, sc(H, Wa)))) || J <- [1, 2]]) end) end, M = mg([N, Hs, Da, Dh, nm("Yd", Vs)]),
    {H11, Vv} = {maps:get("h_11", Hs), Pot(Y)}, Yd = r(n(d(Vv, H11))), V1 = ve(Y, [Yd, f(0)], Pr), M1 = mg([N, Hs, #{"Vv" => Vv}]), _ = F,
    [row(Te, "equation of motion" ++ Nm ++ ", L = " ++ [C], s(E(P ++ "em_L" ++ [C], Nf), E(P ++ "er_L" ++ [C], Nf)), nth(I, El)) || {C, I} <- [{$0, 1}, {$1, 4}]] ++
    [row(Tr, "equation of motion on the ansatz" ++ Nm ++ ", K = " ++ [C], E(P ++ "rem_K" ++ [C], Nv), nth(I, Er)) || {C, I} <- [{$0, 1}, {$1, 4}]] ++
    [row(Tc, "2 lambda^0 times the momentum p_" ++ [C] ++ Nm, E(P ++ "cm_mu" ++ [C], Nv), nth(I, Mo)) || {C, I} <- [{$0, 1}, {$3, 2}]] ++
    [row(Tm, "reduced equation of motion" ++ Nm ++ ", a = " ++ [$0 + I], s(E("Bell_a" ++ [$0 + I], M#{"dhy" => Dy(I)}), E("Belr_a" ++ [$0 + I], M)), m(2, nth(I + 3, Ee))) || I <- [1, 2]] ++
    [row(Tn, "constraint by h_ab and V" ++ Nm, E("Bc2a", M#{"Vv" => Vv}), gg(Y, Vs, Vs))] ++
    [row(Ts, "dX^" ++ [C] ++ "/dX^A at fixed lambda^1 tau + sigma" ++ Nm, n(E(P ++ "X_mu" ++ [C], M1)), d(a(nth(I, V1), m(A, nth(I, cp()))), Yd)) || {C, I} <- [{$0, 1}, {$3, 2}, {$4, 3}]] ++
    [row(Ts, "dtau/dX^A" ++ Nm, E(P ++ "tau", M1), d(1, Yd)), row(Ts, "the constraint on this solution" ++ Nm, f(0), gg(Y, V1, V1))].
field(E) -> two(E, "B", sp(), {"(emB)", "(remB)", "(cmB)", "(emaB)", "(c2aB)", "(esecB)"}, ", with B").
%% the induced metric on a solution of both constraints
induced(E) ->
    Y = pt(), {_, L1, _, _} = Pr = {f({2, 3}), f({3, 10}), f({1, 2}), f(0)}, N = env(Y), V = E("V", N), Yd = r(n(d(V, E("h_a1b1", N)))), Vs = ve(Y, [Yd, f(0)], Pr), X0 = x0(Vs, Pr), C = cp(), G = E("Gi11", N), M = N#{"Goo" => G}, _ = L1,
    [row("S.4", "induced metric G_00 on the solution", E("Gi00", M), gg(Y, X0, X0)), row("S.4", "induced metric G_01 on the solution", E("Gi01", M), gg(Y, X0, C)), row("S.4", "induced metric G_11", G, gg(Y, C, C))].
%% the solution with the metric g = exp(a phi/2) g^E, phi = 3/7, D = 10
einstein(E) ->
    Y = pt(), Ph = f({3, 7}), Aa = E("aD", #{"D" => 10}), K = ex(d(m(Aa, Ph), 2)), N = env(Y), Pr = sp(), Ne = maps:map(fun([$g, $_ | _], X) -> d(X, K); ([$g, $i, $_ | _], X) -> m(X, K); (_, X) -> X end, N), Ve = E("EV", Ne#{"Ep" => K, "Em" => d(1, K)}), He = E("h_a1b1", Ne),
    V = E("BV", N), Yd = r(n(d(V, E("h_a1b1", N)))), V1 = ve(Y, [Yd, f(0)], Pr), W = element(3, Pr),
    [row("S.4", "V_B by the Einstein frame metric", Ve, V), row("S.4", "dX^0/dX^A by the Einstein frame metric", n(E("BX_mu0", Ne#{"h_11" => He, "Vv" => m(K, Ve)})), d(a(hd(V1), m(W, hd(cp()))), Yd)), row("S.4", "dtau/dX^A by the Einstein frame metric", E("Btau", Ne#{"h_11" => He, "Vv" => d(Ve, K)}), d(1, Yd))].

%%% the D-string: the action with K^mn = gamma^mn + omega^mn, its value at the solution of the constraints and that of Dirac, Born and Infeld
dstring(E) ->
    Q = [f({1, 2}), f({2, 3})], Fl = fun probe_strings:fld/1, X = Fl(Q), Y = ya(X), X0 = dv(Fl, Q, 1), X1 = dv(Fl, Q, 2), {Lz, L1, T, L2} = pr(), Gs = f({4, 5}), Fz = f({5, 7}), Ef = f({6, 7}), G = fun(U, V) -> gg(Y, U, V) end, M01 = a(bb(Y, X0, X1), d(Fz, m(Gs, T))),
    La = fun({Z, P, R}) -> K = [f(-1), s(P, R), a(P, R), s(sq(m([2, Z, T])), m(a(P, R), s(P, R)))], [K0, Kp, Km, K1] = K, Dt = d(1, s(m(K0, K1), m(Kp, Km))),
        m([{-1, 2}, T, Ef, r(n(Dt)), sum([m(K0, G(X0, X0)), m(Kp, a(G(X0, X1), M01)), m(Km, s(G(X0, X1), M01)), m(K1, G(X1, X1))])]) end,
    N = mg([env(Y), nm("Dx", add(X0, sc(n(L1), X1))), nm("Xs", X1), maps:from_list([{"Xm_" ++ [C, $0], V} || {C, V} <- lists:zip("03412", X0)]), #{"gs" => Gs, "Fzo" => Fz, "Ef" => Ef}]),
    P0 = {Lz, L1, L2}, Dz = df(fun(H) -> La({a(Lz, H), L1, L2}) end), D1 = df(fun(H) -> La({Lz, a(L1, H), L2}) end), Dw = df(fun(H) -> La({Lz, L1, a(L2, H)}) end),
    %% -4 l0^2 dL/dl0 minus 2 l2 times the third constraint
    C0 = s(n(d(m([4, sq(Lz), Dz]), Ef)), d(m([4, Lz, L2, Dw]), Ef)),
    %% a timelike and a spacelike vector for the value on the constraints
    [U0, U1] = [[f(1), f({1, 5}), f({1, 7}), f({1, 9}), f({-1, 8})], [f({1, 9}), f(1), f({1, 3}), f({2, 7}), f({1, 6})]], [G0, Gm, G1] = [G(U0, U0), G(U0, U1), G(U1, U1)], Bm = a(bb(Y, U0, U1), d(f({1, 9}), m(Gs, T))), L2s = d(Bm, G1), L1s = d(Gm, G1),
    Dd = s(G0, d(sq(Gm), G1)), Lzs = d(r(s(n(d(Dd, G1)), sq(L2s))), m(2, T)), Ns = mg([env(Y), #{"lz" => Lzs, "la_1" => L1s, "la_2" => L2s, "Fzo" => f({1, 9}), "gs" => Gs, "Ef" => Ef}, nm("Dx", add(U0, sc(n(L1s), U1))), nm("Xs", U1), maps:from_list([{"Xm_" ++ [C, $0], V} || {C, V} <- lists:zip("03412", U0)])]),
    Pr = dp(), {_, _, A, _} = Pr, Wp = fun([P, R]) -> U = a(m(a(L1, A), P), R), add(Fl([U, m(U, {1, 3})]), [f(0), f(0), f(0), f({1, 9}), f({1, 9})]) end,
    N1 = env(pt()), Vv = E("DV", N1), Yd = r(n(d(Vv, E("h_a1b1", N1)))), V1 = ve(pt(), [Yd, f(0)], Pr), X0s = x0(V1, Pr), Cv = cp(),
    [row("S.5", "D-string Lagrangian from (29), (30)", E("DL", N), La(P0)), row("S.5", "first constraint of the D-string", E("Dc0", N), C0), row("S.5", "second constraint of the D-string", E("Dc1", N), n(d(m([2, Lz, D1]), Ef))), row("S.5", "third constraint of the D-string", E("Dc2", N), d(m([2, Lz, Dw]), Ef)),
     row("S.5", "Lagrangian on the constraints and the DBI form", E("DL", Ns), n(m([T, Ef, r(n(s(m(G0, G1), m(a(Gm, Bm), s(Gm, Bm)))))]))), row("S.5", "F[(l^1 + A)tau + sigma]: equation of motion of X^1", f(0), nth(4, el(Wp, Q, Pr)))] ++
    two(E, "D", Pr, {"(emD)", "S.5", "S.5", "S.5", "S.5", "(esecD)"}, ", D-string") ++
    [row("(esecD)", "F_01/(g_s T_D) on the solution", E("DF", mg([N1, #{"h_11" => E("h_a1b1", N1), "Vv" => Vv}])), s(m(L2, gg(pt(), Cv, Cv)), bb(pt(), X0s, Cv)))].

%%% the Kasner metric, q = (2/3, 2/3, -1/3): V = Q u^(-4/3) + A3^2 u^(2/3) + W^2 (Cs u^(4/3) + C3^2 u^(-2/3)), Q = A1^2 + A2^2, Cs = C1^2 + C2^2
kas(E) -> [case R of {"S.4", _, _, _, _, _} -> setelement(1, R, "S.6") end || R <- probe_strings:kasner(fun("I", #{"u" := U} = N) -> E("Iq", N#{"u" => U}); (K, N) -> E(K, N) end)].
ka() -> {f({3, 5}), f({4, 5}), f({9, 10}), f({1, 2}), f({2, 3}), f({7, 8})}.
%% int_0^t u^(-2q) V^(-1/2) du with u = t x^3
kint(Q3, T, W) ->
    {A1, A2, A3, C1, C2, C3} = ka(), X = {v, x}, Pw = fun(K, N) -> {'*', K, {'^', X, N}} end, R = pw(T, {1, 3}), Q = a(sq(A1), sq(A2)), Cs = a(sq(C1), sq(C2)), W2 = sq(W),
    %% V x^4 t^(4/3)
    V = {'+', {'+', Q, Pw(m(sq(A3), ip(R, 6)), 6)}, {'+', Pw(m([W2, Cs, ip(R, 8)]), 8), Pw(m([W2, sq(C3), ip(R, 2)]), 2)}},
    m([3, ip(R, 5 - 2 * Q3), q({'*', {'^', X, 4 - 2 * Q3}, {'^', V, {-1, 2}}}, x, #{}, 0, 1, [pq_mp:ldexp({mp, 1, 0}, -K) || K <- [60, 50, 40, 32, 25, 20, 15, 10, 5]])]).
asym(E) ->
    {A1, A2, A3, C1, C2, C3} = ka(), Two = fun(K) -> pq_mp:ldexp({mp, 1, 0}, K) end, Lz = f({2, 3}), T = Two(60), W = m([2, Lz, T]), Cq = d(a(sq(C1), sq(C2)), sq(C3)), N = #{"Aa" => A1, "Ab" => A2, "Ac" => A3, "Cc" => C3, "C" => r(Cq), "lz" => Lz, "T" => T}, Sm = Two(-40), La = Two(90),
    I = fun(Q, X, V) -> kint(Q, X, V) end, R = fun(Tx, K, M, Rf) -> erow("S.6", Tx, E(K, maps:merge(N, M)), Rf) end, [Z0, Z1] = [I(0, Sm, 0), I(2, Sm, 0)], [Y0, Y3] = [I(0, La, 0), I(-1, La, 0)], [S0, B0, B3] = [I(0, Sm, W), I(0, La, W), I(-1, La, W)], P5 = E("a5", N#{"ta" => Z0}),
    [R("T = 0, t -> 0: tau - tau_0", "a1", #{"t" => Sm}, Z0), R("T = 0, t -> 0: the term of X^1 with A_1", "a2", #{"t" => Sm}, m(A1, Z1)), R("T = 0, t -> infinity: tau - tau_0", "a3", #{"t" => La}, Y0), R("T = 0, t -> infinity: the last term of X^3", "a4", #{"t" => La}, m(A3, Y3)),
     erow("S.6", "T = 0, tau -> tau_0: t", P5, Sm, m(P5, pw({3, 5}, {2, 5}))), R("T = 0, tau -> tau_0: the term of X^1 with A_1", "a6", #{"ta" => Z0}, m(A1, Z1)), R("T = 0, tau -> infinity: t", "a7", #{"tau" => Y0}, La), R("T = 0, tau -> infinity: the last term of X^3", "a8", #{"tau" => Y0}, m(A3, Y3)),
     R("T large, t -> 0: tau - tau_0", "b1", #{"t" => Sm}, S0), R("T large, t -> infinity: tau - tau_0", "b2", #{"t" => La}, B0), R("T large, t -> infinity: the last term of X^3", "b3", #{"t" => La}, m(A3, B3)), R("T large, tau -> tau_0: t", "b4", #{"ta" => S0}, Sm), R("T large, tau -> infinity: t", "b5", #{"tau" => B0}, La),
     R("T large, tau -> infinity: the last term of X^3", "b6", #{"tau" => B0}, m(A3, B3))].
%% any exponents, T = 0: the series against the integral from 4/5 to 1
series(E) ->
    [Aa, Ab, Ac] = [f({3, 5}), f({4, 5}), f({1, 5})], {Lo, Hi} = {f({4, 5}), f(1)}, [Ha, Lb, Lc] = [{12, 13}, {4, 13}, {-3, 13}],
    J = fun(X, [Q1, Q2, Q3], [P, R, U], Qm) -> N = #{"Aa" => P, "Ab" => R, "Ac" => U, "q_1" => f(Q1), "q_2" => f(Q2), "q_3" => f(Q3), "qm" => f(Qm)}, sum([begin Nk = N#{"k" => K, "kf" => fac(K)}, Pq = E("Sp" ++ X, Nk), s(E("Sr" ++ X, Nk#{"Pq" => Pq, "t" => Hi}), E("Sr" ++ X, Nk#{"Pq" => Pq, "t" => Lo})) end || K <- lists:seq(0, 32)]) end,
    I = fun([Q1, Q2, Q3], [P, R, U], Qm) -> Z = fun(K, Q) -> {'*', sq(K), {'^', {v, u}, m(-2, Q)}} end, q({'*', {'^', {v, u}, m(-2, Qm)}, {'^', {'+', Z(P, Q1), {'+', Z(R, Q2), Z(U, Q3)}}, {-1, 2}}}, u, #{}, Lo, Hi, []) end,
    A1 = [d(Aa, 2), Ab, Ac], A2 = [Ab, d(Aa, 2), Ac], Qa = [Ha, Lb, Lc], Qb = [Lb, Ha, Lc], T1 = J("1", Qa, A1, {12, 13}), T0 = J("1", Qa, A1, 0),
    [row("S.6", "T = 0, q_1 > q_2: I^0(1) - I^0(4/5)", T0, I(Qa, A1, 0), n(T0)), row("S.6", "T = 0, q_1 > q_2: I^1(1) - I^1(4/5)", T1, I(Qa, A1, {12, 13}), n(T1)),
     row("S.6", "T = 0, q_1 < q_2: I^0(1) - I^0(4/5)", J("2", Qb, A2, 0), I(Qb, A2, 0)), row("S.6", "T = 0, q_1 < q_2: I^1(1) - I^1(4/5)", J("2", Qb, A2, {4, 13}), I(Qb, A2, {4, 13}))].
fac(K) -> f(lists:foldl(fun(X, Y) -> X * Y end, 1, lists:seq(1, K))).

%%% examples: {dX/dtau - l1 C, dr/dtau} for the metric G (matrix of the isometric part), H = g_rr, the field B (matrix), the constants C, A, the parameters
vels(G, H, B, C, Am, Aq, F) ->
    Mv = fun(M, V) -> [sum([m(X, Z) || {X, Z} <- lists:zip(R, V)]) || R <- M] end, U = bz:gauss([R ++ [X] || {R, X} <- lists:zip(G, add(Am, sc(n(F), Mv(B, C))))]), V = add(U, sc(n(Aq), C)), {U, r(n(d(dot(V, Mv(G, V)), H)))}.
dot(P, V) -> sum([m(X, Z) || {X, Z} <- lists:zip(P, V)]).
diag(L) -> N = length(L), [[case I of J -> f(X); _ -> f(0) end || J <- lists:seq(1, N)] || {I, X} <- lists:zip(lists:seq(1, N), L)].
%% the field of a fundamental string: string frame, D = 1 + k/r^6: g_mn = e^(phi0/2) eta/D, g_33 = e^(phi0/2) r^2 s^2, g_rr = e^(phi0/2), B_01 as printed
fs() -> {f({1, 5}), f({2, 3}), f({4, 7})}.                                  % phi_0, k, s
fc() -> [B0, B1, B3] = [f(3), f({6, 5}), f({5, 4})], [C0, C1] = [f({1, 2}), f({2, 3})], {[B0, B1, B3], [C0, C1, d(n(a(m(B0, C0), m(B1, C1))), B3)]}.
fstring(E) ->
    {P0, K, Sn} = fs(), U = f({7, 4}), {[B0, B1, B3] = Bv, [C0, C1, C3] = Cv} = fc(), Lz = f({2, 3}), T = f({1, 8}), W = m([2, Lz, T]), De = fun(R) -> a(1, d(K, ip(R, 6))) end, Ph = fun(R) -> s(P0, d(bz:lg(De(R)), 2)) end, Bf = fun(R) -> E("fB", #{"phi" => Ph(R), "phi_0" => P0}) end, D = De(U), Eh = ex(d(P0, 2)), Z = Bf(U),
    {V, Rd} = vels(diag([n(d(Eh, D)), d(Eh, D), m([Eh, sq(U), sq(Sn)])]), Eh, [[f(0), Z, f(0)], [n(Z), f(0), f(0)], [f(0), f(0), f(0)]], Cv, Bv, W, W), N0 = #{"Ba" => B0, "Bb" => B1, "Bc" => B3, "Ca" => C0, "Cb" => C1, "Cd" => C3, "T" => T, "lz" => Lz, "phi_0" => P0, "k" => K, "s" => Sn, "u" => U}, Wq = E("fW", N0), N = N0#{"Wq" => Wq}, [V0, V1, V3] = [d(X, Rd) || X <- V],
    %% r^7 sqrt(-g_01) e^(-2 phi) H^{r01}: constant for a solution of the field equations; proportional to r^7 D^2 dB_01/dr
    Fl = fun(G) -> Q = fun(R) -> m([ip(R, 7), sq(De(R)), bz:grad(fun([X]) -> G(X) end, [R], 1)]) end, d(Q(m(2, U)), Q(U)) end,
    [row("S.6", "field of a string: flux of H at 2r over that at r", Fl(Bf), f(1), Fl(fun(R) -> n(ex(m(2, s(Ph(R), m({3, 4}, P0))))) end)), row("S.6", "W(u), from (dr/dtau)^2", Wq, m(sq(Rd), ex(P0))), row("S.6", "integrand of I^0(r)", n(E("fI", N#{"Bn" => B0, "eC" => C1})), V0),
     row("S.6", "integrand of I^1(r)", E("fI", N#{"Bn" => B1, "eC" => n(C0)}), V1), row("S.6", "integrand of I^3(r)", E("fI3", N), V3), row("S.6", "integrand of tau(r)", E("ft", N), d(1, Rd))].
%% T = 0: the series with Jacobi polynomials against the integral of u^(-b) W^(-1/2) from 3 to 5
jac(E) ->
    {P0, K, Sn} = fs(), {[B0, B1, B3], _} = fc(), {Lo, Hi} = {f(3), f(5)}, N = #{"Ba" => B0, "Bb" => B1, "Bc" => B3, "s" => Sn, "k" => K, "r" => Hi, "r_0" => Lo}, De = E("fd", N), Dq = s(sq(B0), sq(B1)), U = {v, u},
    I = fun(B) -> q({'*', {'^', U, -B}, {'^', {'-', {'*', Dq, {'+', 1, {'*', K, {'^', U, -6}}}}, {'*', sq(d(B3, Sn)), {'^', U, -2}}}, {-1, 2}}}, u, #{}, Lo, Hi, []) end,
    J = fun(B) -> M = N#{"beta" => f(B), "delta" => De}, m(E("fJ0", M), sum([s(E("fJ1", M#{"n" => Q}), E("fJ2", M#{"n" => Q})) || Q <- lists:seq(0, 32)])) end, J0 = J(0),
    [row("S.6", "J^" ++ integer_to_list(B) ++ "(5), r_0 = 3", J(B), I(B)) || B <- [0, 2, 6]] ++ [row("S.6", "limit T -> 0 of tau(r) - tau_0", J0, m(ex(d(P0, 2)), I(0)), m(ex(d(P0, 2)), J0))].
%% a D-string in AdS5
ads5(E) ->
    {Lz, _, T, L2} = pr(), Aq = element(3, dp()), Gs = f({4, 5}), [B0, C0, C2] = [f(3), f({1, 6}), f({2, 5})], B2 = n(d(m(B0, C0), C2)), Rr = f({3, 2}), U = f(2), C = f({3, 5}), _ = Lz,
    N0 = #{"Ba" => B0, "Bb" => B2, "Ca" => C0, "Cb" => C2, "Apm" => Aq, "R" => Rr, "T" => T, "gs" => Gs, "ltw" => L2}, Gz = fun(R) -> n(a(1, sq(d(R, Rr)))) end, Zr = [[f(0), f(0)], [f(0), f(0)]], {[V0, V2], Rd} = vels(diag([Gz(U), sq(m(U, C))]), n(d(1, Gz(U))), Zr, [C0, C2], [B0, B2], Aq, L2),
    N = N0#{"u" => U, "r" => U, "c" => C}, M = N#{"gV" => E("rV", N)}, F = fun(R, S2) -> m([Gs, T, L2, a(m(sq(C0), Gz(R)), m([sq(C2), sq(R), S2]))]) end,
    %% as a function of theta at r = 2, sin(psi) = 4/5
    Th = f(1), Si = bz:sn(Th), Vr = m(U, {4, 5}), {[W0, W2], Td} = vels(diag([Gz(U), sq(m(Vr, Si))]), sq(Vr), Zr, [C0, C2], [B0, B2], Aq, L2), Nt = N0#{"u" => Th, "theta" => Th, "varrho" => Vr, "Gz" => Gz(U), "Gr" => n(d(1, Gz(U)))}, Mt = Nt#{"gV" => n(E("hV", Nt))}, H0 = E("h0", Mt),
    [row("S.6", "AdS5: g_00 V_D, from (dr/dtau)^2", E("rV", N), sq(Rd)), row("S.6", "AdS5: integrand of X^0(r)", E("r0", M), d(V0, Rd)), row("S.6", "AdS5: integrand of X^2(r)", E("r2", M), d(V2, Rd)), row("S.6", "AdS5: integrand of tau(r)", E("rt", M), d(1, Rd)), row("S.6", "AdS5: F_01(r)", E("rF", M), F(U, sq(C))),
     row("S.6", "AdS5: -V_D for theta, from (dtheta/dtau)^2", E("hV", Nt), sq(m(Td, Vr))), row("S.6", "AdS5: integrand of X^0(theta)", H0, d(W0, Td), n(H0)), row("S.6", "AdS5: integrand of X^2(theta)", E("h2", Mt), d(W2, Td)), row("S.6", "AdS5: integrand of tau(theta)", E("ht", Mt), d(1, Td)), row("S.6", "AdS5: F_01(theta)", E("hF", Mt), F(U, sq(m({4, 5}, Si))))].
%% a D-string in the black string metric with alpha = gamma = 0: coordinates 0, 9, 2, 5, 6, 7, 8
hole(E) ->
    Aq = element(3, dp()), L2 = element(4, pr()), U = f(2), [Ch, Sh] = [f({5, 3}), f({4, 3})], Q = d(1, sq(U)), C = f({3, 5}), [Gz, Gn, Gm] = [s(m(Q, sq(Ch)), 1), a(1, m(Q, sq(Sh))), m([Q, Ch, Sh])], Gr = d(1, s(1, Q)), Cv = [C0, C9, C2 | Cl] = [f({1, 2}), f({1, 3}), f({1, 5}), f({1, 7}), f({-1, 6}), f({1, 9}), f({2, 9})],
    [_, B9, B2 | Bl] = Bt = [f(0), f({4, 5}), f({1, 4}), f({1, 3}), f({1, 5}), f({-2, 7}), f({1, 8})], B0 = n(d(dot(Bt, Cv), C0)), Bv = [B0 | tl(Bt)], Zr = fun(X) -> X ++ [f(0) || _ <- lists:seq(1, 5)] end, G = [Zr([Gz, Gm]), Zr([Gm, Gn]) | [[f(0), f(0) | R] || R <- diag([sq(m(U, C)), 1, 1, 1, 1])]],
    {[V0, V9, V2, V5 | _], Rd} = vels(G, Gr, [[f(0) || _ <- Cv] || _ <- Cv], Cv, Bv, Aq, L2), N = #{"Ba" => B0, "Bb" => B2, "Bc" => B9, "Ca" => C0, "Cb" => C2, "Cd" => C9, "Apm" => Aq, "u" => U, "c" => C, "Gz" => Gz, "Gm" => Gm, "Gn" => Gn, "Gr" => Gr, "Sl" => a(m(sq(Aq), dot(Cl, Cl)), dot(Bl, Bl))}, M = N#{"Wq" => E("nW", N)},
    [row("S.6", "black string: W(u), from (dr/dtau)^2", E("nW", N), sq(Rd)), row("S.6", "black string: integrand of I^0", E("n0", M), d(V0, Rd)), row("S.6", "black string: integrand of I^9", E("n9", M), d(V9, Rd)), row("S.6", "black string: integrand of I^2", E("nl", M#{"Bl" => B2, "Gl" => sq(m(U, C))}), d(V2, Rd)),
     row("S.6", "black string: integrand of I^5", E("nl", M#{"Bl" => hd(Bl), "Gl" => f(1)}), d(V5, Rd)), row("S.6", "black string: integrand of tau", E("nt", M), d(1, Rd))].
%% coordinates that the examples keep constant: their equation of motion is the derivative of g_mn (V^m V^n - A^2 C^m C^n) by them, V the velocities of all coordinates and A = 2 l0 T for the string
held(Tag, What, Gl, Y0, V, Aq, C, P) -> row(Tag, What, f(0), bz:grad(fun([Y]) -> Gd = Gl(Y), s(dot([sq(X) || X <- V], Gd), m(sq(Aq), dot([sq(X) || X <- C ++ [f(0)]], Gd))) end, [Y0], P)).
fixed() ->
    Eq = d(bz:pi(), 2), {P0, K, _} = fs(), U = f({7, 4}), {[_, _, B3] = Bv, Cv} = fc(), W = m([2, f({2, 3}), f({1, 8})]), De = a(1, d(K, ip(U, 6))), Eh = ex(d(P0, 2)), Bz = n(ex(n(m(2, s(s(P0, d(bz:lg(De), 2)), m({3, 4}, P0)))))), _ = B3,
    Sph = fun(Y) -> G = [n(d(Eh, De)), d(Eh, De), m([Eh, sq(U), sq(bz:sn(Y))]), Eh], G end,
    Fs = fun(Tx, Y) -> G = Sph(Y), {V, Rd} = vels(diag(lists:sublist(G, 3)), Eh, [[f(0), Bz, f(0)], [n(Bz), f(0), f(0)], [f(0), f(0), f(0)]], Cv, Bv, W, W), held("S.6", "string field: equation of the angle y at " ++ Tx, Sph, Y, V ++ [Rd], W, Cv, 1) end,
    {_, _, _, L2} = pr(), Aq = element(3, dp()), [B0, C0, C2] = [f(3), f({1, 6}), f({2, 5})], Ca = [C0, C2], Ba = [B0, n(d(m(B0, C0), C2))], Rr = f({3, 2}), R0 = f(2), Zr = [[f(0), f(0)], [f(0), f(0)]], H = fun(R) -> a(1, sq(d(R, Rr))) end,
    Ar = fun(Tx, Y) -> G = fun(Z) -> [n(H(R0)), sq(m(R0, bz:sn(Z))), d(1, H(R0))] end, {V, Rd} = vels(diag(lists:sublist(G(Y), 2)), d(1, H(R0)), Zr, Ca, Ba, Aq, L2), held("S.6", "AdS5, r varies: equation of the angle x^3 at " ++ Tx, G, Y, V ++ [Rd], Aq, Ca, 1) end,
    At = fun(Tx, Th) -> G = fun(R) -> [n(H(R)), sq(m([R, {4, 5}, bz:sn(Th)])), sq(m(R, {4, 5}))] end, {V, Td} = vels(diag(lists:sublist(G(R0), 2)), lists:last(G(R0)), Zr, Ca, Ba, Aq, L2), held("S.6", "AdS5, theta varies: equation of r at r_0, theta = " ++ Tx, G, R0, V ++ [Td], Aq, Ca, 1) end,
    [Fs("1", f(1)), Fs("pi/2", Eq), Ar("1", f(1)), Ar("pi/2", Eq), At("1", f(1)), At("pi/2", Eq)].
