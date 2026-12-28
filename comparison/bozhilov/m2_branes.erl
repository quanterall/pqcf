%% M2-branes that depend on one worldvolume coordinate: hep-th/0507149 (generic background, AdS4 x S7) and hep-th/0309215 (AdS7 x S4).
%% Reference: the gauge-fixed action (1/(4 l0)) [G_00 - 2 l^j G_0j + l^i l^j G_ij - (2 l0 T)^2 det G_ij] + T B_012 on three tangent vectors, its momenta and its
%% Euler-Lagrange equations by differences (exact for a quadratic function, else with the step 2^-60 at 400 bits). The generic background has the
%% coordinates 0, 3, 4 (no field depends on them) and 1, 2 with g_MN and b_MNP bilinear in x^1, x^2. The formulas with indices are written out by einstein.py.
-module(m2_branes).
-export([ids/0, run/2]).
-export([gmn/1, bmn/1, tens/1, cramer/2, add/2, sc/2, e/2, df/1, half/1, pt/0, mg/1, g/2]).           % also for probe_strings.erl
-import(bz, [f/1, a/2, s/2, m/2, m/1, sum/1, d/2, r/1, n/1, sq/1, ip/2, sn/1, cs/1, lg/1, ex/1, ev/2, row/4, row/5]).

ids() -> ["hep-th/0507149", "hep-th/0309215"].
g(K, M) -> f(maps:get(K, M)).
h0() -> pq_mp:ldexp({mp, 1, 0}, -60).
vol() -> m(4, sq(bz:pi())).
df(F) -> H = h0(), d(s(F(H), F(n(H))), m(2, H)).                           % F'(0)
half(F) -> d(s(F(f(1)), F(f(-1))), 2).                                      % the same, exact for a quadratic F
add(X, Y) -> [a(P, Q) || {P, Q} <- lists:zip(X, Y)].
sc(K, X) -> [m(K, P) || P <- X].
e(I, N) -> [f(case J of I -> 1; _ -> 0 end) || J <- lists:seq(1, N)].
det2({A, B, C}) -> s(m(A, C), sq(B)).

%%% the action. Bg = {G, B}: G(U, V) = U.g.V, B(U, V, W) = b_MNP U^M V^N W^P
%% Pr = {l0, l1, l2, T}
lag({G, B}, [X0, X1, X2], {Lz, L1, L2, T}) ->
    D0 = add(X0, add(sc(n(L1), X1), sc(n(L2), X2))),
    a(d(s(G(D0, D0), m(sq(m([2, Lz, T])), det2({G(X1, X1), G(X1, X2), G(X2, X2)}))), m(4, Lz)), m(T, B(X0, X1, X2))).
%% the momentum density conjugate to d_K X^I
mom(Bg, Xs, Pr, K, I) -> N = length(hd(Xs)), {A, [X | C]} = lists:split(K, Xs), half(fun(H) -> lag(Bg, A ++ [add(X, sc(H, e(I, N))) | C], Pr) end).
%% {(0), (0j)} from the variation of the multipliers: -4 l0^2 dL/dl0, -2 l0 dL/dl^j
con(Bg, Xs, {Lz, L1, L2, T}) ->
    {n(m([4, sq(Lz), df(fun(H) -> lag(Bg, Xs, {a(Lz, H), L1, L2, T}) end)])), n(m([2, Lz, half(fun(H) -> lag(Bg, Xs, {Lz, a(L1, H), L2, T}) end)])), n(m([2, Lz, half(fun(H) -> lag(Bg, Xs, {Lz, L1, a(L2, H), T}) end)]))}.
%% the multipliers that solve the constraints on these vectors
onshell({G, _}, [X0, X1, X2], T) ->
    {A, B, C} = M = {G(X1, X1), G(X1, X2), G(X2, X2)}, D = det2(M), P = G(X0, X1), Q = G(X0, X2),
    L1 = d(s(m(P, C), m(Q, B)), D), L2 = d(s(m(Q, A), m(P, B)), D), D0 = add(X0, add(sc(n(L1), X1), sc(n(L2), X2))), {d(r(n(d(G(D0, D0), D))), m(2, T)), L1, L2, T}.
ng({G, B}, Xs, T) -> [[A, C, D], [_, F, H], [_, _, K]] = [[G(U, V) || V <- Xs] || U <- Xs], [X, Y, Z] = Xs,
    m(T, s(B(X, Y, Z), r(n(sum([m(A, det2({F, H, K})), n(m(C, s(m(C, K), m(H, D)))), m(D, s(m(C, H), m(F, D)))]))))).
diag(L) -> {fun(U, V) -> sum([m([P, Q, W]) || {P, Q, W} <- lists:zip3(L, U, V)]) end, fun(_, _, _) -> f(0) end}.

%%% the generic background at x^1, x^2; the vectors are ordered 0, 3, 4, 1, 2
ix() -> [$0, $3, $4, $1, $2].
sym(L) -> fun(I, J) -> K = max(I, J), lists:nth(K * (K - 1) div 2 + min(I, J), L) end.
gmn([X, Y]) ->
    C = sym([{-9, 2}, {1, 3}, 2, {1, 7}, {-1, 5}, {5, 2}, {1, 5}, {1, 4}, {2, 9}, {7, 3}, {2, 7}, {-1, 3}, {1, 8}, {1, 6}, {8, 5}]), D = sym([{1, 4}, {1, 7}, {1, 3}, {-1, 6}, {1, 9}, {1, 2}, {-1, 5}, {1, 8}, {1, 7}, {2, 5}, {1, 9}, {1, 5}, {-1, 4}, {-1, 7}, {1, 4}]),
    F = sym([{-1, 5}, {1, 8}, {1, 2}, {1, 5}, {-1, 7}, {1, 3}, {1, 6}, {-1, 9}, {1, 4}, {1, 3}, {-1, 4}, {1, 7}, {1, 9}, {1, 5}, {3, 7}]), XY = m(X, Y), I5 = [1, 2, 3, 4, 5],
    [[sum([C(I, J), m(D(I, J), X), m(F(I, J), Y), m([d(D(I, J), 3), F(I, J), XY])]) || J <- I5] || I <- I5].
bmn([X, Y]) -> [{T, sum([P, m(Q, X), m(R, Y), m([P, Q, X, Y])])} || {T, P, Q, R} <- [{{1, 2, 3}, {4, 7}, {-1, 2}, {1, 3}}, {{1, 2, 4}, {3, 7}, {1, 2}, {-1, 3}}, {{1, 2, 5}, {-2, 5}, {1, 3}, {1, 4}}, {{1, 3, 4}, {1, 2}, {1, 5}, {1, 6}}, {{1, 3, 5}, {-1, 3}, {2, 7}, {1, 5}},
    {{2, 3, 4}, {2, 9}, {-1, 4}, {1, 2}}, {{2, 3, 5}, {3, 8}, {1, 6}, {-1, 5}}, {{1, 4, 5}, {1, 6}, {-3, 4}, {2, 3}}, {{2, 4, 5}, {5, 8}, {1, 5}, {1, 2}}, {{3, 4, 5}, {-1, 5}, {1, 3}, {2, 5}}]].
gen(Z) -> {fun(U, V) -> sum([m([P, Q, W]) || {P, L} <- lists:zip(U, gmn(Z)), {Q, W} <- lists:zip(V, L)]) end,
           fun(U, V, W) -> sum([m(X, det3([lists:nth(Q, U) || Q <- [I, J, K]], [lists:nth(Q, V) || Q <- [I, J, K]], [lists:nth(Q, W) || Q <- [I, J, K]])) || {{I, J, K}, X} <- bmn(Z)]) end}.
det3([A, B, C], [D, E, F], [G, H, I]) -> sum([m(A, s(m(E, I), m(F, H))), n(m(B, s(m(D, I), m(F, G)))), m(C, s(m(D, H), m(E, G)))]).
nob({G, _}) -> {G, fun(_, _, _) -> f(0) end}.
%% the names of the formulas: g_MN, gi_MN (inverse of g_mu nu), b_MNP
tens(Z) ->
    {G, B} = gen(Z), I = lists:zip(ix(), [e(K, 5) || K <- [1, 2, 3, 4, 5]]), Gs = maps:from_list([{"g_" ++ [P, Q], G(U, V)} || {P, U} <- I, {Q, V} <- I]), A = [[g("g_" ++ [P, Q], Gs) || Q <- "034"] || P <- "034"],
    maps:merge(maps:merge(Gs, maps:from_list([{"gi_" ++ [P, Q], X} || {Q, K} <- [{$0, 1}, {$3, 2}, {$4, 3}], {P, X} <- lists:zip("034", cramer(A, e(K, 3)))])), maps:from_list([{"b_" ++ [P, Q, R], B(U, V, W)} || {P, U} <- I, {Q, V} <- I, {R, W} <- I])).
cramer([[A1, A2, A3], [B1, B2, B3], [C1, C2, C3]], [R1, R2, R3]) -> D = det3([A1, A2, A3], [B1, B2, B3], [C1, C2, C3]),
    [d(det3([R1, A2, A3], [R2, B2, B3], [R3, C2, C3]), D), d(det3([A1, R1, A3], [B1, R2, B3], [C1, R3, C3]), D), d(det3([A1, A2, R1], [B1, B2, R2], [C1, C2, R3]), D)].
mult({Lz, L1, L2, T}) -> #{"lz" => Lz, "la_1" => L1, "la_2" => L2, "T_2" => T}.
las(Nm, Xs) -> maps:from_list([{"La_" ++ [P, $0 + K], V} || {K, X} <- lists:zip([0, 1, 2], Xs), {P, V} <- lists:zip(Nm, X)]).
two(K, [A, B]) -> #{K ++ "_1" => A, K ++ "_2" => B}.
mg(L) -> lists:foldl(fun(X, Y) -> maps:merge(Y, X) end, #{}, L).
%% the coefficients of a function (1/(4 l0)) [k_ab v^a v^b + 2 A_a v^a + U]: {k_11, k_12, k_22, A_1, A_2, U}
quad(F, Lz) ->
    Q = fun(X, Y) -> m([4, Lz, F([f(X), f(Y)])]) end, O = Q(0, 0), {A, B, C, D} = {Q(1, 0), Q(-1, 0), Q(0, 1), Q(0, -1)},
    {d(s(a(A, B), m(2, O)), 2), d(sum([Q(1, 1), n(A), n(C), O]), 2), d(s(a(C, D), m(2, O)), 2), d(s(A, B), 4), d(s(C, D), 4), O}.
%% 2 l0 (d/ds dF/dv^a - dF/dz^a) for F(z, v) on the path z + v s + w s^2/2
el(F, Lz, Z, V, W, I) ->
    E = e(I, 2), P = fun(H) -> Z1 = add(Z, add(sc(H, V), sc(d(sq(H), 2), W))), V1 = add(V, sc(H, W)), half(fun(K) -> F(Z1, add(V1, sc(K, E))) end) end,
    m([2, Lz, s(df(P), df(fun(H) -> F(add(Z, sc(H, E)), V) end))]).
%% d_c of a printed function of z
dz(F, Z, C) -> df(fun(H) -> F(add(Z, sc(H, e(C, 2)))) end).
pt() -> [f({3, 7}), f({5, 9})].
%% (0), (0j), (1/2) dU and so on of the printed equations of motion with the potentials K, A, U given as functions of z
eom(Nm, K, A, U, Z) ->
    I = [1, 2], S = fun(X) -> $0 + X end, Tr = fun(1, 1) -> "a1b1"; (2, 2) -> "a2b2"; (_, _) -> "a1b2" end,
    mg([#{Nm ++ [$_, S(P), S(Q)] => K(Tr(P, Q), Z) || P <- I, Q <- I}, #{"d" ++ Nm ++ [$_, S(C), S(P), S(Q)] => dz(fun(Y) -> K(Tr(P, Q), Y) end, Z, C) || C <- I, P <- I, Q <- I},
        #{"dAe_" ++ [S(C), S(P)] => dz(fun(Y) -> A("a" ++ [S(P)], Y) end, Z, C) || C <- I, P <- I}, #{"dU_" ++ [S(C)] => dz(U, Z, C) || C <- I}]).

%%% hep-th/0507149, Section 2: X^mu = La^mu_m xi^m, X^a = Z^a(sigma)
gp() -> [[f({6, 5}), f({2, 3}), f({1, 7})], [f({1, 2}), f({7, 4}), f({1, 5})], [f({-1, 3}), f({4, 5}), f({5, 4})]].
v0() -> [f({3, 5}), f({-4, 7})].
w0() -> [f({5, 6}), f({2, 9})].
pr0() -> {f({2, 3}), f({3, 10}), f({-1, 5}), f({3, 8})}.
o2() -> [f(0), f(0)].
generic(E) ->
    Z = pt(), V = v0(), W = w0(), [L0, L1, L2] = gp(), {Lz, _, _, T} = Pr = pr0(), Bg = {G, _} = gen(Z), Xs = [X0, X1, X2] = [L0 ++ o2(), L1 ++ o2(), L2 ++ V],
    Env = fun(Y, P) -> mg([tens(Y), mult(P), las("034", [L0, L1, L2]), two("Zp", V), two("Zq", W)]) end, N = Env(Z, Pr),
    Ys = [[f({9, 7}), f({1, 5}), f({1, 3}), f({2, 5}), f({1, 9})], [f({1, 4}), f({6, 5}), f({-1, 3}), f({1, 2}), f({2, 5})], [f({2, 7}), f({1, 6}), f({7, 5}), f({3, 4}), f({-1, 8})]],
    Gm = fun(Q) -> maps:from_list([{"G_" ++ [$0 + I, $0 + J], G(A, B)} || {I, A} <- lists:zip([0, 1, 2], Q), {J, B} <- lists:zip([0, 1, 2], Q)]) end,
    {C0, C1, C2} = con(Bg, Ys, Pr), {_, O1, O2, _} = onshell(Bg, Ys, T), Os = {Lz, O1, O2, T}, Gy = maps:merge(Gm(Ys), mult(Pr)), Gs = maps:merge(Gm(Ys), mult(Os)), Gx = Gm(Xs),
    F = fun(Y, U) -> lag(gen(Y), [X0, X1, L2 ++ U], Pr) end, {K11, K12, K22, A1, A2, V0} = quad(fun(U) -> F(Z, U) end, Lz),
    Pk = fun(I, Y) -> E("K_" ++ I, Env(Y, Pr)) end, Pa = fun(I, Y) -> E("A_" ++ I, Env(Y, Pr)) end, Pv = fun(Y) -> E("V", Env(Y, Pr)) end,
    Lp = E("L", mg([N, eom("K", Pk, Pa, Pv, Z), two("Ae", [Pa("a1", Z), Pa("a2", Z)]), #{"Vv" => Pv(Z)}])), M = maps:merge(N, eom("K", Pk, Pa, Pv, Z)),
    So = onshell(Bg, Xs, T), No = Env(Z, So), Sz = element(1, So), Pc = fun(I) -> m([2, Sz, mom(Bg, Xs, So, 2, I)]) end, Ke = fun(I) -> E("K_" ++ I, No) end, Vo = E("V", No),
    Uo = E("U", No#{"Vv" => Vo, "Pc_0" => d(Pc(1), m(2, Sz)), "Pc_3" => d(Pc(2), m(2, Sz)), "Pc_4" => d(Pc(3), m(2, Sz))}), Pr2 = {Lz, element(2, Pr), f(0), T}, N2 = Env(Z, Pr2),
    D0 = fun({_, P, Q, _}) -> add(X0, add(sc(n(P), X1), sc(n(Q), X2))) end, R2 = n(G(D0(Pr), X2)), P2 = E("c02", N), Lx = L2 ++ o2(),
    [row("(0)", "constraint of lambda^0, from dL/dlambda^0", E("c0", Gy), C0), row("(0j)", "constraint of lambda^1, from dL/dlambda^1", E("cj_j1", Gy), C1), row("(0j)", "constraint of lambda^2, from dL/dlambda^2", E("cj_j2", Gy), C2),
     row("(00)", "the same with (2.6) used", E("c00", Gs#{"Gt" => g("G_00", Gs)}), element(1, con(Bg, Ys, Os)))] ++
    [row("(if)", "induced metric G_" ++ K, E("G" ++ K, N), maps:get("G_" ++ K, Gx)) || K <- ["00", "11", "22", "01", "02", "12"]] ++
    [row("(if)", "B_012", E("B", N), (element(2, Bg))(X0, X1, X2)), row("(old)", "Lagrangian", Lp, F(Z, V)),
     row("S.2", "K_11", Pk("a1b1", Z), K11), row("S.2", "K_12", Pk("a1b2", Z), K12), row("S.2", "K_22", Pk("a2b2", Z), K22), row("S.2", "A_1", Pa("a1", Z), A1), row("S.2", "A_2", Pa("a2", Z), A2), row("S.2", "V", Pv(Z), n(V0)),
     row("(cm)", "2 lambda^0 P^2_0", E("Pc_mu0", N), m([2, Lz, mom(Bg, Xs, Pr, 2, 1)])), row("(cm)", "2 lambda^0 P^2_3", E("Pc_mu3", N), m([2, Lz, mom(Bg, Xs, Pr, 2, 2)])), row("(cm)", "2 lambda^0 P^2_4", E("Pc_mu4", N), m([2, Lz, mom(Bg, Xs, Pr, 2, 3)])),
     row("(cmom)", "2 lambda^0 P_0, density", E("P_mu0", N), m([2, Lz, mom(Bg, Xs, Pr, 0, 1)])), row("(cmom)", "2 lambda^0 P_3, density", E("P_mu3", N), m([2, Lz, mom(Bg, Xs, Pr, 0, 2)])), row("(cmom)", "2 lambda^0 P_4, density", E("P_mu4", N), m([2, Lz, mom(Bg, Xs, Pr, 0, 3)])),
     row("(ema)", "equation of motion, a = 1", E("ema_a1", M), el(F, Lz, Z, V, W, 1)), row("(ema)", "equation of motion, a = 2", E("ema_a2", M), el(F, Lz, Z, V, W, 2)),
     row("(00e)", "K_ab Z'^a Z'^b + U on the constraints", E("c00e", maps:merge(No, #{"K_11" => Ke("a1b1"), "K_12" => Ke("a1b2"), "K_21" => Ke("a1b2"), "K_22" => Ke("a2b2"), "Uu" => Uo})), f(0)),
     row("(01)", "constraint, -(G_01 - lambda^i G_i1)", E("c01", N), n(G(D0(Pr), X1))), row("(02)", "constraint, -(G_02 - lambda^i G_i2)", P2, R2, s(P2, m(2, G(lists:sublist(D0(Pr), 3) ++ o2(), Lx)))),
     row("S.2", "second constraint for lambda^2 = 0", E("c02g", N2), G(D0(Pr2), X2), a(E("c02g", N2), m(2, G(D0(Pr2), Lx))))].

%%% Section 3: AdS4 x S7, coordinates t, rho, alpha, beta, phi, psi at xi = 0, theta = 0
ads4(Rh, Al, #{"l_11" := L, "B" := B, "k" := K}) ->
    Sh = sh(Rh), Ch = ch(Rh), Sa = sn(Al),
    {fun([T, R, A, Be, P, Q], [T1, R1, A1, Be1, P1, Q1]) -> m(sq(L), sum([n(m([sq(Ch), T, T1])), m(R, R1), m(sq(Sh), a(m(A, A1), m([sq(Sa), Be, Be1]))), m([sq(B), a(P, Q), a(P1, Q1)])])) end,
     fun([T, _, A, Be, _, _], [T1, _, A1, Be1, _, _], [T2, _, A2, Be2, _, _]) -> n(m([d(K, 3), ip(Sh, 3), Sa, det3([T, A, Be], [T1, A1, Be1], [T2, A2, Be2])])) end}.
sh(X) -> d(s(ex(X), ex(n(X))), 2).
ch(X) -> d(a(ex(X), ex(n(X))), 2).
%% 3 x [t, beta, phi, psi], rho' = R, alpha' = A
vec([[T0, B0, P0, Q0], [T1, B1, P1, Q1], [T2, B2, P2, Q2]], R, A) -> [[T0, f(0), f(0), B0, P0, Q0], [T1, f(0), f(0), B1, P1, Q1], [T2, R, A, B2, P2, Q2]].
qf(X) -> [[f(Y) || Y <- L] || L <- X].
example(E) ->
    Ba = #{"l_11" => f({5, 4}), "B" => f({7, 5}), "k" => f({8, 3}), "T_2" => f({3, 10}), "lz" => f({2, 3})}, Rh = f({4, 5}), Al = f({7, 10}), Rp = f({3, 5}), Ap = f({-4, 7}), T = g("T_2", Ba), Lz = g("lz", Ba), Pr = {Lz, f(0), f(0), T}, L = g("l_11", Ba), B = g("B", Ba),
    Nv = fun(La, R, A, X, Y) -> mg([Ba, las("0345", La), #{"ch" => ch(R), "sh" => sh(R), "sa" => sn(A), "rp" => X, "ap" => Y}]) end,
    La = qf([[{6, 5}, {2, 3}, {1, 4}, {3, 7}], [0, {1, 2}, {2, 5}, {1, 3}], [0, {-1, 3}, {1, 6}, {4, 5}]]), [X0, X1, X2] = vec(La, Rp, Ap), {G, Bf} = ads4(Rh, Al, Ba), N = Nv(La, Rh, Al, Rp, Ap),
    %% (Ia): La^3_i = 0, La^5_i = -La^4_i, G_00 = 0
    Li = qf([[{6, 5}, {2, 3}, {3, 4}, {3, 7}], [0, 0, {2, 5}, {-2, 5}], [0, 0, {1, 6}, {-1, 6}]]), Ro = as(E("orbit", Nv(Li, Rh, Al, Rp, Ap))), Go = {G1, _} = ads4(Ro, Al, Ba), Xi = vec(Li, f(0), f(0)), [Pe, _, _, Ps, Pp, _] = [mom(Go, Xi, Pr, 0, I) || I <- [1, 2, 3, 4, 5, 6]],
    V = vol(), Ei = n(m(V, Pe)), Pj = fun(J2) -> a(m(g("La_30", las("0345", Li)), m(V, Ps)), m(d(m(2, Lz), sq(m(L, B))), J2)) end, Jq = sq(m(V, Pp)),
    %% (Ib): La^3_i = 0, La^5_0 = -La^4_0
    Lb = [[Tz, Bz, _, _], [_, _, P1, Q1], _] = qf([[{6, 5}, {2, 3}, {1, 4}, {-1, 4}], [0, 0, {2, 5}, {1, 3}], [0, 0, {1, 6}, {4, 5}]]), Xb = vec(Lb, Rp, Ap), Nb = Nv(Lb, Rh, Al, Rp, Ap), Bg = ads4(Rh, Al, Ba),
    F = fun([R, A], [U, W]) -> lag(ads4(R, A, Ba), vec(Lb, U, W), Pr) end, {K11, _, K22, _, _, U0} = quad(fun(U) -> F([Rh, Al], U) end, Lz), Kq = n(K11), K = r(Kq),
    [row("S.3", "induced metric G_" ++ I, E("e" ++ I, N), R) || {I, R} <- [{"00", G(X0, X0)}, {"11", G(X1, X1)}, {"22", G(X2, X2)}, {"01", G(X0, X1)}, {"02", G(X0, X2)}, {"12", G(X1, X2)}]] ++
    [row("S.3", "B_012", E("eB", N), Bf(X0, X1, X2)), row("S.3", "(Ia): G_00 on the trajectory rho(alpha)", G1(hd(Xi), hd(Xi)), f(0)),
     row("S.3", "(Ia): Lambda_0^0 E by S and J", E("EJ", mg([Ba, las("0345", Li), #{"S" => m(V, Ps), "J" => m(V, Pp)}])), m(hd(hd(Li)), Ei), Pj(d(Jq, V))),
     row("S.3", "(Ib): Nambu-Goto Lagrangian", E("NG", Nb), ng(Bg, Xb, T)), row("S.3", "(Ib): Lagrangian", E("Lb", Nb), F([Rh, Al], [Rp, Ap])), row("S.3", "(Ib): K_11", E("K11", Nb), K11), row("S.3", "(Ib): K_22", E("K22", Nb#{"K" => K}), K22), row("S.3", "(Ib): V", E("Vb", Nb), n(U0)),
     row("S.3", "(Ib): E, density", E("Eb", Nb), n(mom(Bg, Xb, Pr, 0, 1))), row("S.3", "(Ib): S, density", E("Sb", Nb), mom(Bg, Xb, Pr, 0, 4))] ++ solutions(E, Nb, K, F, {Tz, Bz, P1, Q1}).
as(X) -> lg(a(X, r(a(sq(X), 1)))).
%% V(rho, alpha) = l^2 [cosh^2 Lz^2 - Lb^2 sinh^2 sin^2]; the motion K^2 (rho'^2 + sinh^2 alpha'^2) = V
solutions(E, Nb, K, F, {Tz, Bz, P1, Q1}) ->
    L = g("l_11", Nb), Lz = g("lz", Nb), Ve = fun(R, A, Be) -> m(sq(L), s(sq(m(ch(R), Tz)), sq(m([Be, sh(R), sn(A)])))) end, Ar = E("Ar", Nb), Sg = d(Ar, 3), Kq = sq(K),
    Nq = fun(Be, A) -> Nb#{"La_30" => Be, "sa" => sn(A), "A_rho" => Ar, "sigma" => Sg} end, Al = f({7, 10}),
    At = fun(Fm, Env, H) -> E(Fm, Env#{"sigma" => a(g("sigma", Env), H)}) end, Dr = fun(Fm, Env, Tr) -> df(fun(H) -> Tr(At(Fm, Env, H)) end) end, Id = fun(X) -> X end, Th = fun(X) -> d(lg(d(a(1, X), s(1, X))), 2) end,
    Rp = fun(R, A, Be) -> r(d(Ve(R, A, Be), Kq)) end, N1 = Nq(f(0), f(0)),
    %% alpha = alpha_0: Lb sin(alpha_0) < La_0 and > La_0
    N2 = Nq(Bz, Al), M2 = E("k2", N2), N2p = N2#{"kk" => M2}, N2c = N2#{"kk" => s(1, M2)}, S2 = fun(Nn) -> R = E("s2", Nn), {Dr("s2", Nn, Id), Rp(R, Al, Bz)} end, {D2, R2} = S2(N2p), {D2c, R2c} = S2(N2c),
    B3 = f({9, 4}), N3 = Nq(B3, Al), M3 = E("k3", N3), N3p = N3#{"k" => r(M3), "kk" => M3}, N3c = N3p#{"kk" => d(1, a(1, M3))}, S3 = fun(Nn) -> {Dr("s3", Nn, Th), Rp(Th(E("s3", Nn)), Al, B3)} end, {D3, R3} = S3(N3p), {D3c, R3c} = S3(N3c),
    %% rho = rho_0
    Ro = f({4, 5}), N4 = (Nq(Bz, Al))#{"thz" => d(sh(Ro), ch(Ro))}, N4k = N4#{"k" => r(E("k4", N4)), "A_alpha" => E("Aa", N4)}, A4 = E("s4", N4k),
    %% the equations of motion at any point
    Rh = f({4, 5}), [U, W] = [f({3, 5}), f({-4, 7})], [Uu, Ww] = [f({5, 6}), f({2, 9})], K1 = n(Kq), K2 = n(m(Kq, sq(sh(Rh)))), K2r = n(m([2, Kq, sh(Rh), ch(Rh)])), Vr = dz(fun([X, Y]) -> Ve(X, Y, Bz) end, [Rh, Al], 1), Va = dz(fun([X, Y]) -> Ve(X, Y, Bz) end, [Rh, Al], 2),
    Nm = #{"ap" => W, "Kbr" => K2r, "Vr" => Vr, "Va" => Va, "dka" => m(K1, Uu), "dkb" => a(m([K2r, U, W]), m(K2, Ww))},
    %% and on the constraint, alpha' = W, with the accelerations of the equations of motion
    Us = r(s(d(Ve(Rh, Al, Bz), Kq), sq(m(sh(Rh), W)))), Ua = d(s(d(m(K2r, sq(W)), 2), d(Vr, 2)), K1), Wa = d(n(a(d(Va, 2), m([K2r, Us, W]))), K2), Qb = m(K2, W),
    Ns = #{"ap" => W, "rp" => Us, "K_22" => K2, "Kvr" => m(K1, Vr), "Kqr" => n(d(m(2, ch(Rh)), ip(sh(Rh), 3))), "dqa" => m([2, sq(K1), Us, Ua]), "Kva" => m(K2, Va), "dqb" => m([2, Qb, a(m([K2r, Us, W]), m(K2, Wa))])},
    [row("S.3", "alpha = 0: drho/dsigma", Dr("s1", N1, Id), Rp(E("s1", N1), f(0), f(0))), row("S.3", "alpha = alpha_0, first solution: drho/dsigma", D2, R2, a(R2, s(D2c, R2c))), row("S.3", "alpha = alpha_0, second solution: drho/dsigma", D3, R3, a(R3, s(D3c, R3c))),
     row("S.3", "rho = rho_0: dalpha/dsigma", Dr("s4", N4k, Id), d(Rp(Ro, A4, Bz), sh(Ro))), row("(a1)", "equation of motion of rho", E("a1", Nm), el(F, Lz, [Rh, Al], [U, W], [Uu, Ww], 1)), row("(a2)", "equation of motion of alpha", E("a2", Nm), el(F, Lz, [Rh, Al], [U, W], [Uu, Ww], 2)),
     row("S.3", "(a1) with the constraint, for (K_11 rho')^2", E("fi1", Ns), f(0)), row("S.3", "(a2) with the constraint, for (K_22 alpha')^2", E("fi2", Ns), f(0))] ++ general(E, Nb, L, Tz, {P1, Q1}).
%% La_0^3 = 0, both coordinates: a longer string of windings makes K large, so that cn(C sigma) has no zero up to 2 pi
general(E, Nb, L, Tz, {P1, Q1}) ->
    Lz = g("lz", Nb), Mt = Nb#{"La_41" => m(20, P1), "La_51" => m(20, Q1)}, K = r(n(E("K11", Mt))), De = m([d(3, 5), L, Tz, K]), N0 = #{"K" => K, "d" => De, "l_11" => L, "La_00" => Tz, "lz" => Lz}, A = E("Ac", N0), C = E("Cc", N0), Km = E("k5", N0), M = sq(Km), Om = d(m(L, Tz), K),
    N1 = N0#{"A" => A, "C" => C, "kk" => M, "k" => Km, "sigma" => f({5, 2})}, Fm = fun(H) -> E("s5", N1#{"sigma" => a(f({5, 2}), H)}) end, Cc = Fm(f(0)), Sh = r(s(sq(Cc), 1)), Rp = r(s(sq(m(Om, Cc)), sq(d(De, m(sq(K), Sh))))),
    %% alpha(rho) from dalpha/drho = alpha'/rho', with cosh(rho) = A + x^2
    X = {v, x}, Ct = {'+', {v, "A"}, {'*', X, X}}, Tr = {'let', c, Ct, {'/', 2, {'*', {'-', {'*', {v, c}, {v, c}}, 1}, {f, sqrt, [{'*', {'+', {v, c}, {v, "A"}}, {'-', {'+', {'*', {v, c}, {v, c}}, {'*', {v, "A"}, {v, "A"}}}, 1}}]}}}},
    Or = m(d(De, m(sq(K), Om)), bz:q(Tr, x, #{"A" => A}, 0, r(s(Cc, A)), [])), Ph = s(d(bz:pi(), 2), bz:as(d(A, Cc))), N2 = N1#{"varphi" => Ph},
    %% the energy: 2 pi int_0^(2 pi) l^2 La_0 cosh^2/(2 l0) dsigma with phi = am(C sigma)
    Pi = bz:pi(), P2 = bz:as(bz:fn(jsn, [m([2, Pi, C]), M])), Sp = {f, sin, [{v, p}]}, Cp = {f, cos, [{v, p}]}, Pf = d(m(sq(L), Tz), m(2, Lz)),
    En = m([2, Pi, Pf, d(sq(A), C), bz:q({'/', 1, {'*', {'*', Cp, Cp}, {f, sqrt, [{'-', 1, {'*', {v, "M"}, {'*', Sp, Sp}}}]}}}, p, #{"M" => M}, 0, P2, [])]), Ez = m(vol(), Pf), Pe = E("Es", N1#{"E_0" => Ez}),
    Fc = d(m([Pi, C, sq(K)]), m([2, Lz, Tz])), Br = a(d(s(Pe, m(sq(A), Ez)), Fc), bz:el_e(M)),
    [row("S.3", "general solution: dcosh(rho)/dsigma", df(Fm), m(Sh, Rp)), row("S.3", "the trajectory alpha(rho)", E("orb", N2), Or), row("S.3", "energy of the general solution", Pe, En, a(m(sq(A), Ez), m([2, Fc, s(Br, bz:fn(incE, [P2, M]))])))].

%%% hep-th/0309215, the appendix: linear gauges, X^mu = La^mu_m xi^m, X^a = Y^a(tau), and general gauges, X^mu = La^mu_i xi^i + Y^mu(tau)
appendix(E) ->
    Z = pt(), V = v0(), W = w0(), [L0, L1, L2] = gp(), {Lz, M1, M2, T} = Pr = pr0(), Bg = {G, _} = gen(Z), Vo = vol(), X1 = L1 ++ o2(), X2 = L2 ++ o2(), Xs = [L0 ++ V, X1, X2], Lt = [L0, L1, L2],
    Env = fun(Y, P) -> mg([tens(Y), mult(P), las("034", Lt), two("Yd", V), two("Yq", W), #{"vol" => Vo, "ev" => f({7, 9})}]) end, N = Env(Z, Pr),
    F = fun(Y, U) -> lag(gen(Y), [L0 ++ U, X1, X2], Pr) end, {C0, C1, C2} = con(Bg, Xs, Pr), En = fun(Q) -> s(sum([m(lists:nth(I, V), mom(Bg, Xs, Q, 0, 3 + I)) || I <- [1, 2]]), lag(Bg, Xs, Q)) end,
    So = onshell(Bg, Xs, T), No = (Env(Z, So))#{"ev" => En(So)}, Sz = element(1, So), Gv = G([f(0), f(0), f(0) | V], [f(0), f(0), f(0) | V]), Pm = fun(Q, I) -> m([2, element(1, Q), mom(Bg, Xs, Q, 0, I)]) end,
    Gm = [{"M0", 1}, {"M3", 2}, {"M4", 3}, {"M1", 4}, {"M2", 5}], Qs = [E("gml_" ++ K, No) || K <- ["M0", "M3", "M4"]], Ct = fun(L) -> dot(L, Qs) end,
    Pg = fun(I, Y) -> [_, _, _, C, D] = gmn(Y), lists:nth(case lists:last(I) of $1 -> 4; $2 -> 5 end, case lists:nth(2, I) of $1 -> C; $2 -> D end) end, Pa = fun(I, Y) -> E("AL_" ++ I, Env(Y, Pr)) end, Pu = fun(Y) -> E("UL", Env(Y, Pr)) end, Ml = maps:merge(eom("g", Pg, Pa, Pu, Z), N),
    O = [f(0), f(0)], A0 = fun(I) -> m([2, Lz, mom(Bg, [L0 ++ O, X1, X2], Pr, 0, 3 + I)]) end,
    [row("(olga)", "linear gauges: Lagrangian", E("L", N), m(Vo, F(Z, V))), row("(c0l)", "linear gauges: constraint of lambda^0", E("c0l", N), C0), row("(cil)", "linear gauges: constraint of lambda^1", E("cil_i1", N), C1), row("(cil)", "linear gauges: constraint of lambda^2", E("cil_i2", N), C2),
     row("S.A.1", "linear gauges: 4 lambda^0 E/V", E("En", N), m([4, Lz, En(Pr)])), row("(p0l)", "linear gauges: -2 lambda^0 E/V on the constraints", E("p0l", No), n(m([2, Sz, En(So)])))] ++
    [row("(gml)", "linear gauges: 2 lambda^0 P_M, " ++ K, E("gml_" ++ K, N), Pm(Pr, I)) || {K, I} <- Gm] ++
    [row("(cc)", "Lambda_1.P on the constraints", Ct(L1), f(0)), row("(cc)", "Lambda_2.P on the constraints", Ct(L2), f(0)), row("(ecl)", "linear gauges: U^L on the constraints", E("UL", No), Gv), row("S.A.1", "linear gauges: A^L_1", E("AL_a1", N), A0(1)), row("S.A.1", "linear gauges: A^L_2", E("AL_a2", N), A0(2)),
     row("(eml)", "linear gauges: equation of motion, a = 1", E("eml_a1", Ml), el(F, Lz, Z, V, W, 1)), row("(eml)", "linear gauges: equation of motion, a = 2", E("eml_a2", Ml), el(F, Lz, Z, V, W, 2))] ++
    begin
        Yd = L0 ++ V, Nm = "034", I3 = [1, 2, 3], Np = maps:merge(N, maps:from_list(lists:zip(["Yd_" ++ [C] || C <- Nm], L0))), Pp = [d(Pm(Pr, I), m(2, Lz)) || I <- I3], Pd = maps:from_list(lists:zip(["Pd_" ++ [C] || C <- Nm], Pp)), Nq = maps:merge(N, Pd),
        Zr = lists:duplicate(5, f(0)), Rt = fun(Y, U) -> routh(Y, U, X1, X2, Pr, Pp) end, {H11, H12, H22, B1, B2, Ur0} = quad(fun(U) -> Rt(Z, U) end, Lz), Ho = d(1, hd(V)), Sh = add(sc(M1, L1), sc(M2, L2)),
        Ur = a(Ur0, m([4, Lz, dot(Sh, Pp)])),                                      % a constant that the constraints (ccs) make zero
        En2 = fun(Y) -> maps:merge(Env(Y, Pr), Pd) end, Ph = fun(I, Y) -> E("hab_" ++ I, En2(Y)) end, Pb = fun(I, Y) -> E("AA_" ++ I, En2(Y)) end, Px = fun(Y) -> E("UA0", En2(Y)) end, Mg = maps:merge(Nq, eom("h", Ph, Pb, Px, Z)),
        Pz = maps:from_list([{"Pd_" ++ [C], d(Pm(So, I), m(2, Sz))} || {C, I} <- lists:zip(Nm, I3)]), [Xa, Xb, Xc] = [s(P, Q) || {P, Q} <- lists:zip(vel(Z, [hd(V), f(0)], X1, X2, Pr, Pp), Sh)],
        [row("S.A.2", "general gauges: Lagrangian", E("LA", Np), m(Vo, lag(Bg, [Yd, X1, X2], Pr))), row("(c0g)", "general gauges: constraint of lambda^0", E("c0g", Np), C0), row("(cig)", "general gauges: constraint of lambda^1", E("cig_i1", Np), C1), row("(cig)", "general gauges: constraint of lambda^2", E("cig_i2", Np), C2),
         row("(gmgc)", "general gauges: 2 lambda^0 P_0", E("gm_mu0", Np), Pm(Pr, 1)), row("(gmgc)", "general gauges: 2 lambda^0 P_3", E("gm_mu3", Np), Pm(Pr, 2)), row("(gmgc)", "general gauges: 2 lambda^0 P_4", E("gm_mu4", Np), Pm(Pr, 3)), row("S.A.2", "general gauges: U^in", E("Uin", N), m([4, Lz, lag(Bg, [Zr, X1, X2], Pr)])),
         row("S.A.2", "general gauges: A^in_0", E("Ain_N0", N), m([2, Lz, mom(Bg, [Zr, X1, X2], Pr, 0, 1)])), row("S.A.2", "general gauges: A^in_1", E("Ain_N1", N), m([2, Lz, mom(Bg, [Zr, X1, X2], Pr, 0, 4)])),
         row("(ymu)", "dY^0/dtau by the momenta", E("ymu_mu0", Nq), hd(L0)), row("(ymu)", "dY^3/dtau by the momenta", E("ymu_mu3", Nq), lists:nth(2, L0)), row("(ymu)", "dY^4/dtau by the momenta", E("ymu_mu4", Nq), lists:nth(3, L0)), row("S.A.2", "effective metric h_11", Ph("a1b1", Z), H11), row("S.A.2", "effective metric h_12", Ph("a1b2", Z), H12), row("S.A.2", "effective metric h_22", Ph("a2b2", Z), H22),
         row("S.A.2", "U^A", Px(Z), Ur), row("S.A.2", "U^A on the constraints", E("UA0", maps:merge(No, Pz)), sum([m(H11, sq(hd(V))), m([2, H12, hd(V), lists:last(V)]), m(H22, sq(lists:last(V)))])), row("S.A.2", "A^A_1", Pb("a1", Z), B1), row("S.A.2", "A^A_2", Pb("a2", Z), B2),
         row("S.A.2", "general gauges: equation of motion, a = 1", E("emA_a1", Mg), el(Rt, Lz, Z, V, W, 1)), row("S.A.2", "general gauges: equation of motion, a = 2", E("emA_a2", Mg), el(Rt, Lz, Z, V, W, 2)),
         row("(xmus1)", "integrand of X^0(X^1)", E("xm_mu0", Nq#{"ho" => Ho}), d(Xa, hd(V))), row("(xmus1)", "integrand of X^3(X^1)", E("xm_mu3", Nq#{"ho" => Ho}), d(Xb, hd(V))), row("(xmus1)", "integrand of X^4(X^1)", E("xm_mu4", Nq#{"ho" => Ho}), d(Xc, hd(V)))]
    end.
%% the velocities of Y^0, Y^3, Y^4 with these momenta: the momenta are linear in them
vel(Z, U, X1, X2, Pr, Pp) ->
    Bg = gen(Z), I3 = [1, 2, 3], P = fun(A, I) -> mom(Bg, [A ++ U, X1, X2], Pr, 0, I) end, O = [P([f(0), f(0), f(0)], I) || I <- I3], cramer([[s(P(e(J, 3), I), Oi) || J <- I3] || {I, Oi} <- lists:zip(I3, O)], [s(X, Y) || {X, Y} <- lists:zip(Pp, O)]).
routh(Z, U, X1, X2, Pr, Pp) -> A = vel(Z, U, X1, X2, Pr, Pp), s(lag(gen(Z), [A ++ U, X1, X2], Pr), dot(Pp, A)).
dot(X, Y) -> sum([m(P, Q) || {P, Q} <- lists:zip(X, Y)]).

%%% AdS7 x S4, coordinates t, rho, psi_1, psi_2, psi_5, alpha, theta: ds^2/(2 l_p R)^2
ads7(Lr, Rh, Ps, Al) -> Q = sq(m(2, Lr)), S = sq(sh(Rh)), diag([m(Q, X) || X <- [n(sq(ch(Rh))), 1, S, m(S, sq(cs(Ps))), m(S, sq(sn(Ps))), {1, 4}, d(sq(cs(Al)), 4)]]).
z7() -> [f(0) || _ <- lists:seq(1, 7)].
examples(E) ->
    Lr = f({5, 7}), Rh = f({4, 5}), Rd = f({3, 5}), T = f({3, 10}), Lz = f({2, 3}), V = vol(), Pi4 = d(bz:pi(), 4), A = f({6, 5}), Mm = f({3, 4}), R2 = r(2), {M1, M2} = {f({3, 10}), f({-1, 5})}, Q = sq(m(2, Lr)), Ch = ch(Rh), Sh = sh(Rh),
    N = #{"lR" => Lr, "ch" => Ch, "sh" => Sh, "rd" => Rd, "T_2" => T, "lz" => Lz, "a" => A, "m" => Mm, "ql" => M1, "qm" => M2}, Bg = {G, _} = ads7(Lr, Rh, Pi4, f(0)), Un = fun(I, X) -> sc(X, e(I, 7)) end,
    Xa = fun(U) -> [add(Un(1, f(1)), Un(2, U)), Un(4, m(R2, A)), Un(5, m(R2, Mm))] end, Xs = [X0, X1, X2] = Xa(Rd), Pr = {Lz, M1, M2, T}, P0 = {Lz, f(0), f(0), T}, [Ka, Om, Nu] = [f({9, 5}), f({7, 3}), f({3, 7})], Lp = f({4, 9}),
    %% on the constraint rho'^2 = cosh^2 - (2 l0 T)^2 (2 l_p R)^2 a^2 m^2 sinh^4
    Dy = r(s(sq(Ch), m([sq(m([2, Lz, T, A, Mm])), Q, ip(Sh, 4)]))), Xy = Xa(Dy), Ee = fun(Bx, Xx, Px) -> m(V, s(m(lists:nth(2, hd(Xx)), mom(Bx, Xx, Px, 0, 2)), lag(Bx, Xx, Px))) end, Et = Ee(Bg, Xy, P0),
    %% X = psi_1 also moves; Delta = La_1^3 La_2^4 - La_1^4 La_2^3
    Ps = f({7, 10}), Ad = f({-2, 5}), [L13, L14, L23, L24] = [f(X) || X <- [{1, 2}, {2, 5}, {-1, 3}, {4, 5}]], De = s(m(L13, L24), m(L14, L23)), B2 = ads7(Lr, Rh, Ps, f(0)), Y1 = add(Un(4, L13), Un(5, L14)), Y2 = add(Un(4, L23), Un(5, L24)), Ys = [add(Un(1, f(1)), add(Un(2, Rd), Un(3, Ad))), Y1, Y2],
    N2 = N#{"Delta" => De, "ad" => Ad, "sa" => sn(Ps), "ca" => cs(Ps)}, Ex = f({11, 4}), Dt = f({-13, 5}), D2 = E("D2", N2#{"E" => Ex, "d" => f({3, 8})}), N3 = N2#{"E" => Ex, "Dt" => Dt}, U2 = s(d(m([4, Lz, Ex]), V), a(m(Q, sq(Ch)), m([sq(m([2, Lz, T, De, Sh, Sh, sn(Ps), cs(Ps)])), sq(Q)]))),
    Rb = f({11, 10}), S0 = fun(X) -> lag(ads7(Lr, Rh, Ps, f(0)), [hd(Ys), Un(4, X), Un(5, f(0))], P0) end,
    [row("S.2", "E by S and J of the boosted membrane, integrands", E("q0", #{"kappa" => Ka, "omega" => Om, "nu" => Nu, "S" => m(Om, sq(Sh)), "J" => Nu}), m(Ka, sq(Ch))), row("(ma14)", "pulsating membrane: action with T_2 = 1/((2 pi)^2 l_p^3)", E("ma", N#{"R" => d(Lr, Lp)}), m(V, ng(Bg, Xs, d(1, m(V, ip(Lp, 3)))))),
     row("S.3.1", "pulsating membrane: G_00", E("a00", N), G(X0, X0)), row("S.3.1", "pulsating membrane: G_11", E("a11", N), G(X1, X1)), row("S.3.1", "pulsating membrane: G_22", E("a22", N), G(X2, X2)), row("S.3.1", "pulsating membrane: Nambu-Goto action", E("aNG", N), m(V, ng(Bg, Xs, T))),
     row("(oelg1)", "pulsating membrane: action", E("S1", N), m(V, lag(Bg, Xs, Pr))), row("S.3.1", "pulsating membrane: P_0", E("P0", N), mom(Bg, Xs, Pr, 0, 1)), row("S.3.1", "pulsating membrane: P_2", E("P2", N), mom(Bg, Xs, Pr, 0, 4)), row("S.3.1", "pulsating membrane: P_3", E("P3", N), mom(Bg, Xs, Pr, 0, 5)),
     row("(tsol14)", "pulsating membrane: (drho/dtau)^2, E of the same time", E("t1", N#{"E" => Et}), sq(Dy)), row("S.3.1", "pulsating membrane: E(rho = 11/10)/E(rho = 4/5)", f(1), d(sq(ch(Rb)), sq(Ch))),
     row("(oelg2)", "psi_1(tau): action", E("S2", N2), m(V, lag(B2, Ys, P0))), row("(nga2)", "psi_1(tau): Nambu-Goto action", E("NG2", N2), m(V, ng(B2, Ys, T))), row("S.3.1", "psi_1(tau): E", E("E2", N2), n(m(V, mom(B2, Ys, P0, 0, 1)))), row("S.3.1", "psi_1(tau): action for Delta = 0", E("S0", N2), m(V, S0(f({1, 2})))),
     row("(fip1)", "psi_1(tau): the first integrals solve the constraint", a(d(E("f1", N3), Q), d(E("p1", N3), m(Q, sq(Sh)))), U2), row("S.3.1", "psi_1(tau): the constant of (fip1) for this D_2", E("p1", N3#{"Dt" => D2, "Delta" => f(0)}), sq(f({3, 8})))] ++ four(E, N, Lr) ++ gauges(E, N, Lr).

%%% t, psi_2, psi_5, theta linear in tau, delta, sigma; rho(tau), alpha(tau): the names 0, 2, 3, 5 of the paper are the places 1, 4, 5, 7
mu() -> [1, 4, 5, 7].
put7(L) -> lists:foldl(fun({I, X}, Y) -> add(Y, sc(X, e(I, 7))) end, z7(), lists:zip(mu(), L)).
dl(L1, L2) -> maps:from_list([{"Dl_" ++ [P, Q], s(m(lists:nth(I, L1), lists:nth(J, L2)), m(lists:nth(J, L1), lists:nth(I, L2)))} || {P, I} <- lists:zip("0235", [1, 2, 3, 4]), {Q, J} <- lists:zip("0235", [1, 2, 3, 4])]).
dets(G, D) -> [Gt, G2, G3, G5] = G, sum([m([sq(g("Dl_" ++ [P, Q], D)), X, Y]) || {{P, X}, {Q, Y}} <- [{{$0, Gt}, {$2, G2}}, {{$0, Gt}, {$3, G3}}, {{$0, Gt}, {$5, G5}}, {{$2, G2}, {$3, G3}}, {{$2, G2}, {$5, G5}}, {{$3, G3}, {$5, G5}}]]).
g4(Lr, Rh, Al) -> {G, _} = ads7(Lr, Rh, d(bz:pi(), 4), Al), [G(e(I, 7), e(I, 7)) || I <- mu()].
four(E, N, Lr) ->
    V = vol(), Rh = f({4, 5}), Al = f({2, 5}), Q = sq(m(2, Lr)), T = g("T_2", N), Lz = g("lz", N), {Rd, Ad} = {f({3, 5}), f({7, 6})}, Bg = ads7(Lr, Rh, d(bz:pi(), 4), Al),
    L0 = qv([{9, 5}, {1, 3}, {-1, 4}, {2, 7}]), L1 = qv([{1, 5}, {5, 4}, {1, 3}, {1, 2}]), L2 = qv([{-1, 6}, {1, 4}, {4, 3}, {2, 5}]), X0 = add(put7(L0), add(sc(Rd, e(2, 7)), sc(Ad, e(6, 7)))), Xs = [X0, put7(L1), put7(L2)], So = {Sz, _, _, _} = onshell(Bg, Xs, T),
    P = [mom(Bg, Xs, So, 0, I) || I <- mu()], [Pz, P2, P3, P5] = P, Ev = n(sum([m(X, Y) || {X, Y} <- lists:zip(L0, P)])), Ee = m(V, Ev), D = dl(L1, L2), Nd = maps:merge(N, D), Nc = Nd#{"ca" => cs(Al)}, Pm = #{"Pm_0" => Pz, "Pm_2" => P2, "Pm_3" => P3, "Pm_5" => P5},
    A7 = mg([Pm, las("0235", [L0, L1, L2]), #{"E" => Ee}, maps:from_list([{"D_" ++ [K, J], X} || {[K, J], X} <- dd(L0, L1)]), maps:from_list([{"d_" ++ [K, J], X} || {[K, J], X} <- dd(L0, L2)])]), Ac = A7#{"E" => Ev},
    U = a(m(Q, sq(Rd)), m(d(Q, 4), sq(Ad))), En = m(V, s(a(m(Rd, mom(Bg, Xs, So, 0, 2)), m(Ad, mom(Bg, Xs, So, 0, 6))), lag(Bg, Xs, So))),
    %% the integrable case Delta_25^2 + Delta_35^2 = 2 Delta_05^2, with the Delta and E as free numbers
    Dn = #{"Dl_02" => f({1, 2}), "Dl_03" => f({3, 4}), "Dl_05" => f({4, 5}), "Dl_23" => f({2, 3}), "Dl_25" => m({4, 5}, r(d(3, 2))), "Dl_35" => m({4, 5}, r(d(1, 2)))}, Nf = mg([Nc, Dn, #{"E" => f({9, 4}), "d" => f({1, 20})}]),
    Uf = s(d(m([2, Lz, f({9, 4})]), V), m(sq(m([2, Lz, T])), dets(g4(Lr, Rh, Al), Dn))), D4 = E("D4", Nf), G1 = Q, G4 = d(Q, 4), F1 = E("F1a", #{"D_4" => D4}), F4 = E("F4a", Nf),
    Oe = maps:from_list([{"La_" ++ [I, J], f(0)} || I <- "34", J <- "012"] ++ [{"g_" ++ [I, J], f(0)} || I <- "034", J <- "034", {I, J} =/= {$0, $0}]), [G0, G2, G3, G5] = g4(Lr, Rh, Al), E3 = lists:foldl(fun({I, Gi}, S) -> a(S, E("E3", mg([mult(So), #{"La_00" => lists:nth(I, L0), "La_01" => lists:nth(I, L1), "La_02" => lists:nth(I, L2), "g_00" => Gi}, Oe])))  end, f(0), lists:zip([1, 2, 3, 4], [G0, G2, G3, G5])),
    [row("S.3.1", "alpha(tau): E by the momenta", E3, En), row("S.3.1", "alpha(tau): Lambda_1^5", E("l1", A7), lists:nth(4, L1), E("l1", Ac)), row("S.3.1", "alpha(tau): Lambda_2^5", E("l2", A7), lists:nth(4, L2), E("l2", Ac)), row("S.3.1", "alpha(tau): P_0", E("p0", A7), Pz, E("p0", Ac)),
     row("S.3.1", "alpha(tau): U on the constraints", E("U3", Nc#{"E" => En, "lz" => Sz}), U), row("(fir2)", "alpha(tau): the first integrals solve the constraint", a(d(F1, G1), d(F4, G4)), Uf), row("S.3.1", "alpha(tau): dtau/drho", E("ut", #{"lR" => Lr, "Fa" => F1}), d(G1, r(F1))), row("S.3.1", "alpha(tau): dtau/dalpha", E("ua", #{"lR" => Lr, "Fd" => F4}), d(G4, r(F4)))].
qv(L) -> [f(X) || X <- L].
dd([A0, A2, A3, _], [B0, B2, B3, _]) -> [{"02", s(m(A0, B2), m(A2, B0))}, {"03", s(m(A0, B3), m(A3, B0))}].

%%% general gauges: Y^mu(tau) with the momenta p_mu; Y'^mu - l^i La_i^mu = 2 l0 g^(mu mu) p_mu/V
gauges(E, N, Lr) ->
    V = vol(), Rh = f({4, 5}), Al = f({2, 5}), Q = sq(m(2, Lr)), T = f({1, 50}), Lz = g("lz", N), Pr = {Lz, L1x, L2x, T} = {Lz, f({3, 10}), f({-1, 5}), T}, [Eo, P2, P3, P5] = qv([{19, 2}, {5, 4}, {-7, 5}, {4, 3}]), Zg = pt(),
    %% (cmu) in the generic background without Y'^a
    [_, W1, W2] = gp(), Yv = qv([{4, 3}, {-2, 5}, {3, 4}]), Pc = fun(I) -> mom(nob(gen(Zg)), [Yv ++ o2(), W1 ++ o2(), W2 ++ o2()], Pr, 0, I) end, Nu = mg([tens(Zg), mult(Pr), las("034", [Yv, W1, W2]), #{"Yd_0" => hd(Yv), "Yd_3" => lists:nth(2, Yv), "Yd_4" => lists:last(Yv)}]),
    Bg = ads7(Lr, Rh, d(bz:pi(), 4), Al), A1 = [B1, B2, B3, _] = qv([{1, 5}, {5, 4}, {1, 3}, {1, 2}]), A2 = [C1, C2, C3, _] = qv([{-1, 6}, {1, 4}, {4, 3}, {2, 5}]), Yt = f({8, 5}), Et = n(m(V, mom(Bg, [put7([Yt, 0, 0, 0]), put7(A1), put7(A2)], Pr, 0, 1))),
    Ne = N#{"T_2" => T, "E" => Eo, "p_2" => P2, "p_3" => P3, "p_5" => P5, "ca" => cs(Al)}, La = las("0235", [z4(), A1, A2]), Nl = maps:merge(Ne, La), [M1, M2, N1, N2] = [E(K, Nl) || K <- ["m1", "m2", "n1", "n2"]], Dot = fun(X) -> sum([m(P, Y) || {P, Y} <- lists:zip([n(Eo), P2, P3, P5], X)]) end,
    %% three coordinates, La_i^3 from (ccs)
    D3 = dl([B1, B2, M1, f(0)], [C1, C2, M2, f(0)]), N3 = maps:merge(Ne, D3), G4 = g4(Lr, Rh, Al), Vel = fun(I) -> d(m([2, Lz, lists:nth(I, [n(Eo), P2, P3, P5])]), m(V, lists:nth(I, G4))) end,
    Uo = fun(Dx, K) -> s(n(sum([m(sq(Vel(I)), lists:nth(I, G4)) || I <- lists:seq(1, K)])), m(sq(m([2, Lz, T])), dets(G4, Dx))) end, U3 = Uo(D3, 3), Rd = r(d(U3, Q)), W = E("W", N3), Nw = N3#{"W" => W},
    %% four coordinates
    D4 = dl([B1, B2, B3, N1], [C1, C2, C3, N2]), N4 = maps:merge(Ne, D4), U4 = Uo(D4, 4), R4 = r(d(U4, Q)), A4 = r(d(m(4, U4), Q)), UA = E("UA", N4), Nh = N4#{"U" => UA, "tq" => d(1, R4), "caz" => cs(Al)}, Nk = N4#{"U" => UA, "tq" => d(1, A4), "chz" => ch(Rh), "shz" => sh(Rh)},
    %% the integrable case, F_4 = g_44 U_alpha + d, F_1 = g_11 (U_rho - d/g_44)
    Dn = #{"Dl_02" => f({7, 2}), "Dl_03" => f({5, 2}), "Dl_05" => f({4, 5}), "Dl_23" => f({2, 3}), "Dl_25" => m({4, 5}, r(d(3, 2))), "Dl_35" => m({4, 5}, r(d(1, 2)))}, Do = f({1, 200}), Nf = mg([Ne, Dn, #{"d" => Do}]), Dz = Dn#{"Dl_05" => f(0), "Dl_25" => f(0), "Dl_35" => f(0)},
    Ur = Uo(Dz, 3), Ua = s(Uo(Dn, 4), Ur), Ga = d(Q, 4), F4 = a(m(Ga, Ua), Do), F1 = m(Q, s(Ur, d(Do, Ga))), Pf1 = E("F1", Nf), F1c = s(Pf1, m([2, sq(d(m(2, Lz), V)), d(m(2, a(sq(P2), sq(P3))), sq(sh(Rh)))])), Nv = Ne#{"Fa" => F1, "Fd" => F4}, Vr = d(r(F1), Q), Va = d(r(F4), Ga),
    [row("(cmu)", "P_0", E("Pg_mu0", Nu), Pc(1)), row("(cmu)", "P_3", E("Pg_mu3", Nu), Pc(2)), row("(ce)", "E", E("E4", N#{"Yz" => Yt, "ll" => a(m(L1x, B1), m(L2x, C1))}), Et),
     row("S.3.2", "first ansatz: Lambda_1.p with Lambda_1^3", Dot([B1, B2, M1, 0]), f(0)), row("S.3.2", "first ansatz: Lambda_2.p with Lambda_2^3", Dot([C1, C2, M2, 0]), f(0)), row("S.3.2", "E = p_2 Delta_23/Delta_03", E("r1", N3), Eo), row("S.3.2", "E = -p_3 Delta_23/Delta_02", E("r2", N3), Eo),
     row("S.3.2", "first ansatz: W(rho)", W, d(sq(Rd), m(4, sq(Lz)))), row("S.3.2", "first ansatz: dtau/drho", E("gt", Nw), d(1, Rd)), row("S.3.2", "first ansatz: integrand of X^0", E("g0", Nw), d(Vel(1), Rd)), row("S.3.2", "first ansatz: integrand of X^2", E("g2", Nw), d(Vel(2), Rd)), row("S.3.2", "first ansatz: integrand of X^3", E("g3", Nw), d(Vel(3), Rd)),
     row("S.3.2", "second ansatz: Lambda_1.p with Lambda_1^5", Dot([B1, B2, B3, N1]), f(0)), row("S.3.2", "second ansatz: Lambda_2.p with Lambda_2^5", Dot([C1, C2, C3, N2]), f(0)), row("S.3.2", "second ansatz: U^A(rho, alpha)", UA, U4)] ++
    [row("S.3.2", "alpha fixed: " ++ X, E(K, Nh), R) || {K, X, R} <- [{"ht", "dtau/drho", d(1, R4)}, {"h0", "integrand of X^0", d(Vel(1), R4)}, {"h2", "integrand of X^2", d(Vel(2), R4)}, {"h3", "integrand of X^3", d(Vel(3), R4)}, {"h5", "integrand of X^5", d(Vel(4), R4)}]] ++
    [row("S.3.2", "rho fixed: " ++ X, E(K, Nk), R) || {K, X, R} <- [{"kt", "dtau/dalpha", d(1, A4)}, {"k0", "integrand of X^0", d(Vel(1), A4)}, {"k2", "integrand of X^2", d(Vel(2), A4)}, {"k3", "integrand of X^3", d(Vel(3), A4)}, {"k5", "integrand of X^5", d(Vel(4), A4)}]] ++
    [row("S.3.2", "both vary: -4 D_4(rho)", n(m(4, E("D4g", Nf))), F1), row("(fir3)", "both vary: F_1(rho)", Pf1, F1, F1c), row("(fia3)", "both vary: F_4(alpha)", E("F4", Nf), F4), row("S.3.2", "both vary: dtau/drho", E("vt", Nv), d(1, Vr)), row("S.3.2", "both vary: dtau/dalpha", E("va", Nv), d(1, Va)),
     row("S.3.2", "both vary: integrand of X^0", E("v0", Nv), d(Vel(1), Vr)), row("S.3.2", "both vary: integrand of X^2", E("v2", Nv), d(Vel(2), Vr)), row("S.3.2", "both vary: integrand of X^3", E("v3", Nv), d(Vel(3), Vr)), row("S.3.2", "both vary: integrand of X^5", E("v5", Nv), d(Vel(4), Va))].
z4() -> [f(0), f(0), f(0), f(0)].

title("hep-th/0507149") -> "Membrane solutions in M-theory";
title("hep-th/0309215") -> "M2-brane solutions in AdS7 x S4".
jobs("hep-th/0507149", E) -> [fun() -> generic(E) end, fun() -> example(E) end];
jobs("hep-th/0309215", E) -> [fun() -> examples(E) end, fun() -> appendix(E) end].
run(Id, Dir) ->
    "hep-th/" ++ No = Id, T = bz:load(Dir, "hep-th_" ++ No), E = fun(N, Env) -> ev(maps:get(N, T), maps:filter(fun(K, _) -> is_list(K) end, Env)) end,
    bz:table(Id, title(Id), jobs(Id, E)).
