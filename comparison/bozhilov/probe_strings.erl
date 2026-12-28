%% Strings in backgrounds with Killing vectors: hep-th/0008006. Reference: the gauge-fixed Lagrangian [G(D, D) - (2 l0 T)^2 G(X1, X1)]/(4 l0), D = X0 - l1 X1,
%% its variations and its Euler-Lagrange equations by differences, in the generic background of m2_branes.erl: coordinates 0, 3, 4 (isometries) and 1, 2.
-module(probe_strings).
-export([ids/0, run/2]).
-export([gg/3, up/2, gammas/1, nm/2, lift/1, ya/1, ix/0, nth/2, fld/1, dv/3]).           % also for strings_b.erl
-export([action/1, ansatz/1, particle/1, particle/2, diagonal/1, solution/1, solution/2, kasner/1, cp/0, v0/0, w0/0, am/0, pr/0]).    % also for strings_d.erl
-import(bz, [f/1, a/2, s/2, m/2, m/1, sum/1, d/2, r/1, n/1, sq/1, ip/2, ev/2, q/6, grad/3, row/4, row/5, erow/4]).
-import(m2_branes, [gmn/1, tens/1, cramer/2, add/2, sc/2, e/2, df/1, pt/0, mg/1, g/2]).
ids() -> ["hep-th/0008006"].
run(Id, Dir) ->
    T = bz:load(Dir, [case C of $/ -> $_; _ -> C end || C <- Id]), E = fun(K, N) -> ev(maps:get(K, T), N) end,
    bz:table(Id, "Exact string solutions in curved backgrounds", [fun() -> action(E) end, fun() -> ansatz(E) end, fun() -> particle(E) end, fun() -> diagonal(E) end, fun() -> solution(E) end, fun() -> kasner(E) end]).

pr() -> {f({2, 3}), f({3, 10}), f({3, 8})}.                                % l0, l1, T
par({Lz, L1, T}) -> #{"lz" => Lz, "la_1" => L1, "T" => T}.
gg(Y, U, V) -> sum([m([P, Q, W]) || {P, L} <- lists:zip(U, gmn(Y)), {Q, W} <- lists:zip(V, L)]).
lag(Y, X0, X1, {Lz, L1, T}) -> D = add(X0, sc(n(L1), X1)), d(s(gg(Y, D, D), m(sq(m([2, Lz, T])), gg(Y, X1, X1))), m(4, Lz)).
nm(K, L) -> maps:from_list([{K ++ [$_, C], X} || {C, X} <- lists:zip(lists:sublist("03412", length(L)), L)]).
lift([X, Y]) -> [f(0), f(0), f(0), X, Y].
ya(L) -> lists:nthtail(3, L).
ix() -> [1, 2, 3, 4, 5].
nth(I, L) -> lists:nth(I, L).
%% g^-1 V
up(Y, V) -> bz:gauss([R ++ [X] || {R, X} <- lists:zip(gmn(Y), V)]).
%% Gamma_{K,MN} and Gamma^K_{MN}
gammas(Y) ->
    Z = lists:duplicate(5, lists:duplicate(5, f(0))), Dg = [Z, Z, Z | [[[df(fun(H) -> nth(N, nth(M, gmn(add(Y, sc(H, e(A, 2)))))) end) || N <- ix()] || M <- ix()] || A <- [1, 2]]],
    D = fun(K, M, N) -> nth(N, nth(M, nth(K, Dg))) end, C = fun(I) -> nth(I, "03412") end,
    L = [{{M, N}, V, up(Y, V)} || M <- ix(), N <- ix(), V <- [[d(sum([D(M, N, K), D(N, M, K), n(D(K, M, N))]), 2) || K <- ix()]]],
    maps:from_list([{[$G, T, $u, $_, C(K), C(M), C(N)], f(0)} || T <- "", K <- ix(), M <- ix(), N <- ix()] ++ [{"Gl_" ++ [C(K), C(M), C(N)], nth(K, V)} || {{M, N}, V, _} <- L, K <- ix()] ++ [{"Gu_" ++ [C(K), C(M), C(N)], nth(K, U)} || {{M, N}, _, U} <- L, K <- ix()]).

%%% Section 2: arbitrary fields X^M(tau, sigma), with multipliers that depend on tau, sigma or not
fld([T, S]) -> [sum([m([C, ip(T, I), ip(S, J)]) || {C, I, J} <- L]) || L <- [[{{1, 3}, 1, 0}, {{2, 5}, 0, 1}, {{1, 7}, 2, 0}, {{-1, 4}, 1, 1}], [{{-3, 4}, 1, 0}, {{1, 6}, 0, 1}, {{2, 7}, 1, 1}, {{1, 5}, 0, 2}],
    [{{1, 2}, 1, 0}, {{-4, 5}, 0, 1}, {{1, 3}, 2, 0}, {{1, 8}, 1, 2}], [{{3, 7}, 0, 0}, {{2, 9}, 1, 0}, {{3, 8}, 0, 1}, {{1, 5}, 1, 1}, {{-1, 6}, 0, 2}], [{{5, 9}, 0, 0}, {{-1, 3}, 1, 0}, {{1, 7}, 0, 1}, {{2, 5}, 2, 0}, {{1, 4}, 1, 1}]]].
dv(F, P, I) -> H = pq_mp:ldexp({mp, 1, 0}, -100), {A, [B | C]} = lists:split(I - 1, P), [d(s(X, Y), m(2, H)) || {X, Y} <- lists:zip(F(A ++ [a(B, H) | C]), F(A ++ [s(B, H) | C]))].
%% d_0 dL/dX0 + d_1 dL/dX1 - dL/dX for fields F and multipliers L
el(F, L, P) ->
    La = fun(Q, X, X0, X1) -> lag(ya(X), X0, X1, L(Q)) end, At = fun(Q) -> {F(Q), dv(F, Q, 1), dv(F, Q, 2)} end,
    M0 = fun(Q) -> {X, X0, X1} = At(Q), [half(fun(H) -> La(Q, X, add(X0, sc(H, e(K, 5))), X1) end) || K <- ix()] end, M1 = fun(Q) -> {X, X0, X1} = At(Q), [half(fun(H) -> La(Q, X, X0, add(X1, sc(H, e(K, 5)))) end) || K <- ix()] end,
    {X, X0, X1} = At(P), add(dv(M0, P, 1), add(dv(M1, P, 2), [n(df(fun(H) -> La(P, add(X, sc(H, e(K, 5))), X0, X1) end)) || K <- ix()])).
half(F) -> d(s(F(f(1)), F(f(-1))), 2).
action(E) ->
    P = [f({1, 2}), f({2, 3})], {Lz, L1, T} = Pr = pr(), X = fld(P), Y = ya(X), X0 = dv(fun fld/1, P, 1), X1 = dv(fun fld/1, P, 2), D = add(X0, sc(n(L1), X1)), W = m([2, Lz, T]),
    D2 = fun(F, I, J) -> dv(fun(Q) -> dv(F, Q, I) end, P, J) end, Xq = D2(fun fld/1, 2, 2), Dq = add(D2(fun fld/1, 1, 1), add(sc(m(-2, L1), D2(fun fld/1, 1, 2)), sc(sq(L1), Xq))),
    N = mg([tens(Y), gammas(Y), par(Pr), nm("Dx", D), nm("Xs", X1), nm("Xq", Xq), nm("Dq", Dq)]), Gam = E("gam", N), Sg = r(a(Gam, sq(L1))),
    Lv = fun([Q, R]) -> {sum([Lz, m({1, 5}, Q), m({1, 7}, R)]), sum([L1, m({1, 4}, Q), m({-1, 3}, R)]), T} end, {Z0, Z1, _} = Lp = Lv(P), Dl = fun(Q) -> {_, B, _} = Lv(Q), add(dv(fun fld/1, Q, 1), sc(n(B), dv(fun fld/1, Q, 2))) end,
    Pa = dv(fun(Q) -> {A, _, _} = Lv(Q), sc(d(1, m(2, A)), Dl(Q)) end, P, 1), Pb = dv(fun(Q) -> {A, B, _} = Lv(Q), sc(d(B, m(2, A)), Dl(Q)) end, P, 2),
    Ng = mg([N, par(Lp), nm("Dx", Dl(P)), nm("Pa", Pa), nm("Pb", Pb), #{"dla" => d({1, 7}, Z0)}]), _ = Z1, Eg = up(Y, el(fun fld/1, Lv, P)), Ec = up(Y, el(fun fld/1, fun(_) -> Pr end, P)),
    Wp = fun([Q, R]) -> U = a(m(a(L1, W), Q), R), fld([U, m(U, {1, 3})]) end, Fw = fun(Q) -> add(Wp(Q), [f(0), f(0), f(0), f({1, 9}), f({1, 9})]) end,
    G = fun(A, B) -> gg(Y, A, B) end, Lz1 = fun(H) -> lag(Y, X0, X1, {a(Lz, H), L1, T}) end, Lo1 = fun(H) -> lag(Y, X0, X1, {Lz, a(L1, H), T}) end,
    [row("S.2", "Lagrangian, by the inverse metric gamma^mn", E("L", N), m([{-1, 2}, T, d(1, Sg), sum([n(G(X0, X0)), m([2, L1, G(X0, X1)]), m(Gam, G(X1, X1))])])),
     row("S.2", "equation of motion of X^0, varying lambda^m", s(E("em_K0", Ng), E("er_K0", Ng)), hd(Eg)), row("S.2", "equation of motion of X^1, varying lambda^m", s(E("em_K1", Ng), E("er_K1", Ng)), nth(4, Eg)),
     row("(c1)", "constraint of lambda^0", s(E("c1l", N), E("c1r", N)), n(m([4, sq(Lz), df(Lz1)]))), row("(c2)", "constraint of lambda^1", E("c2", N), n(m([2, Lz, df(Lo1)]))),
     row("(ele)", "equation of motion of X^0", s(E("ell_K0", N), E("elr_K0", N)), m([2, Lz, hd(Ec)])), row("(ele)", "equation of motion of X^1", s(E("ell_K1", N), E("elr_K1", N)), m([2, Lz, nth(4, Ec)])),
     row("S.2", "F(w_+): equation of motion of X^1", f(0), nth(4, el(Fw, fun(_) -> Pr end, P)))].

%%% the two ansatzes at arbitrary C, velocities and accelerations
cp() -> [f({4, 5}), f({-1, 3}), f({3, 7}), f(0), f(0)].
v0() -> [f({6, 5}), f({1, 2}), f({-2, 7}), f({3, 5}), f({-4, 7})].
w0() -> [f({1, 4}), f({-2, 3}), f({2, 9}), f({5, 6}), f({1, 8})].
%% V with the component 0 changed so that C.g.V = -K C.g.C
fixed(Y, V, K) -> C = cp(), Q = d(n(a(gg(Y, C, V), m(K, gg(Y, C, C)))), gg(Y, C, e(1, 5))), add(V, sc(Q, e(1, 5))).
ansatz(E) ->
    Y = pt(), {Lz, L1, T} = Pr = pr(), W = m([2, Lz, T]), C = cp(), V = v0(), N0 = mg([tens(Y), par(Pr), nm("Cp", C)]), G = fun(A, B) -> gg(Y, A, B) end,
    Con = fun(X0, X1) -> D = add(X0, sc(n(L1), X1)), {a(G(D, D), m(sq(W), G(X1, X1))), G(D, X1)} end, X0t = fun(U) -> add(U, sc(a(L1, W), C)) end,
    {A1, A2} = Con(X0t(V), C), N = maps:merge(N0, nm("Yd", V)), T1 = E("t1", N), T2 = E("t2", N), Vf = fixed(Y, V, W), Lt = lag(Y, X0t(Vf), C, Pr), Nf = maps:merge(N0, nm("Yd", Vf)),
    Z = V, Nz = maps:merge(N0, nm("Zp", Z)), X0s = sc(a(L1, W), C), {B1, B2} = Con(X0s, add(C, Z)), Ka = d(W, s(W, L1)), Zf = fixed(Y, V, Ka), Ns = maps:merge(N0, nm("Zp", Zf)), {D1, D2} = Con(X0s, add(C, Zf)),
    Ye = accel(Y, tl(tl(tl(V))), Pr), Gp = fun(H) -> Yh = add(Y, sc(H, ya(V))), hd([sum([m(P, Q) || {P, Q} <- lists:zip(R, add(ve(Y, V, Pr), sc(H, Ye)))]) || R <- [hd(gmn(Yh))]]) end,
    [row("S.2", "first constraint for the ansatz (5)", T1, A1, s(m(2, T1), G(V, V))), row("S.2", "second constraint for the ansatz (5)", T2, A2), row("(tc2)", "the condition on the constraint surface", E("tc2", Nf), f(0)),
     row("S.2", "reduced Lagrangian L(tau) on (7)", E("Lt", Nf), Lt), row("S.2", "d/dtau of the momentum p_0 of L(tau), times 2 lambda^0", f(0), df(Gp)),
     row("S.2", "first constraint for the ansatz (8)", E("s1", Nz), B1), row("S.2", "second constraint for the ansatz (8)", E("s2", Nz), n(B2)),
     row("(sc2')", "first constraint on (9), by g_MN z'^M z'^N", m(a(sq(W), sq(L1)), G(Zf, Zf)), D1), row("(sc2')", "second constraint on (9), by g_MN z'^M z'^N", m(n(L1), G(Zf, Zf)), D2), row("(sc2')", "the condition on the constraint surface", E("sc2", Ns), f(0)),
     row("S.2", "reduced Lagrangian L(sigma) on (9)", E("Ls", Ns), lag(Y, X0s, add(C, Zf), Pr))].

%%% Section 3: the reduced equations. The constants A_mu with C.A = 0
am() -> [A, B] = [f({1, 3}), f({-1, 5})], [C0, C3, C4 | _] = cp(), [A, B, d(n(a(m(C0, A), m(C3, B))), C4)].
%% dy^mu/dtau from the first integrals: g_mu nu (yd^nu + W C^nu) = A_mu - g_mu a yd^a
ve(Y, V, {Lz, _, T}) -> Vl = lift(ya(V)), G = gmn(Y), M3 = [lists:sublist(R, 3) || R <- lists:sublist(G, 3)], Rh = [s(A, sum([m(P, Q) || {P, Q} <- lists:zip(R, Vl)])) || {A, R} <- lists:zip(am(), lists:sublist(G, 3))],
    [s(X, m([2, Lz, T, C])) || {X, C} <- lists:zip(cramer(M3, Rh), lists:sublist(cp(), 3))] ++ ya(V).
accel(Y, V, Pr) -> W = ya(w0()), F = fun(H) -> lists:sublist(ve(add(Y, add(sc(H, V), sc(d(sq(H), 2), W))), lift(add(V, sc(H, W))), Pr), 3) end, [df(fun(H) -> nth(I, F(H)) end) || I <- [1, 2, 3]] ++ W.
env3(Y, Pr) -> mg([tens(Y), par(Pr), nm("Cp", cp()), nm("Am", am())]).
hh(E, Y, Pr) -> N = env3(Y, Pr), H = fun(K) -> E("h_" ++ K, N) end, {H("a1b1"), H("a1b2"), H("a2b2"), E("V", N)}.
particle(E) -> particle(E, pr()).
particle(E, {Lz, L1, T} = Pr) ->
    Y = pt(), W = m([2, Lz, T]), C = cp(), Va = ya(v0()), Wa = ya(w0()), At = fun(H) -> add(Y, add(sc(H, Va), sc(d(sq(H), 2), Wa))) end, Vt = fun(H) -> add(Va, sc(H, Wa)) end,
    %% 2 l0 times the Euler-Lagrange expression along a path: velocities U(H), at the ansatz
    El = fun(U, K) -> P = fun(H) -> half(fun(Q) -> lag(At(H), add(add(U(H), sc(a(L1, W), C)), sc(Q, e(K, 5))), C, Pr) end) end, X0 = add(U(f(0)), sc(a(L1, W), C)),
        m([2, Lz, s(df(P), case K > 3 of true -> df(fun(H) -> lag(add(Y, sc(H, e(K - 3, 2))), X0, C, Pr) end); false -> 0 end)]) end,
    V = v0(), Ac = w0(), U1 = fun(H) -> add(V, sc(H, Ac)) end, N = mg([env3(Y, Pr), gammas(Y), nm("Yd", V), nm("Yq", Ac)]), Mo = fun(K) -> half(fun(Q) -> m([2, Lz, lag(Y, add(add(V, sc(a(L1, W), C)), sc(Q, e(K, 5))), C, Pr)]) end) end,
    U2 = fun(H) -> ve(At(H), lift(Vt(H)), Pr) end, Vs = U2(f(0)), Hv = hh(E, Y, Pr), {H11, H12, H22, Vv} = Hv, Dh = [begin {A, B, D, P} = list_to_tuple([df(fun(H) -> element(I, hh(E, add(Y, sc(H, e(J, 2))), Pr)) end) || I <- [1, 2, 3, 4]]), {J, A, B, D, P} end || J <- [1, 2]],
    Ae = fun(Q) -> M = tens(Q), [sum([m([g("g_" ++ [X, I], M), g("gi_" ++ [I, J], M), B]) || I <- "034", {J, B} <- lists:zip("034", am())]) || X <- "12"] end, Da = maps:from_list([{"dAe_" ++ [$0 + J, $0 + K], df(fun(H) -> nth(K, Ae(add(Y, sc(H, e(J, 2))))) end)} || J <- [1, 2], K <- [1, 2]]),
    Hy = fun(I) -> df(fun(H) -> {A, B, D, _} = hh(E, At(H), Pr), [P, Q] = Vt(H), case I of 1 -> a(m(A, P), m(B, Q)); 2 -> a(m(B, P), m(D, Q)) end end) end,
    M = mg([N, Da, nm("Yd", Vs), #{"Vv" => Vv, "h_11" => H11, "h_12" => H12, "h_21" => H12, "h_22" => H22} | [#{"dh_" ++ [$0 + J | "11"] => A, "dh_" ++ [$0 + J | "12"] => B, "dh_" ++ [$0 + J | "21"] => B, "dh_" ++ [$0 + J | "22"] => D, "dU_" ++ [$0 + J] => P} || {J, A, B, D, P} <- Dh]]),
    Em = fun(K, I) -> s(E("emal_" ++ K, M#{"dhy" => Hy(I)}), E("emar_" ++ K, M)) end, Kk = maps:from_list([{"Kk_" ++ [I, X], sum([m(g("gi_" ++ [I, J], N), g("g_" ++ [J, X], N)) || J <- "034"])} || I <- "034", X <- "12"]),
    [row("(le)", "equation of motion on the ansatz, K = 0", E("le_K0", N), El(U1, 1)), row("(le)", "equation of motion on the ansatz, K = 1", E("le_K1", N), El(U1, 4))] ++
    [row("(fi)", "2 lambda^0 times the momentum p_" ++ [I], E("fi_mu" ++ [I], N), Mo(K)) || {I, K} <- [{$0, 1}, {$3, 2}, {$4, 3}]] ++
    [row("S.3", "C^mu A_mu, times -1: the condition (7)", f(0), gg(Y, C, add(Vs, sc(W, C)))), row("(ema)", "equation of motion, a = 1", Em("a1", 1), m(2, El(U2, 4))), row("(ema)", "equation of motion, a = 2", Em("a2", 2), m(2, El(U2, 5))),
     row("(c2a)", "constraint by h_ab and V", E("c2a", M), gg(Y, Vs, Vs)), row("S.5", "Kaluza-Klein form of the metric", E("kk", maps:merge(M, Kk)), gg(Y, Vs, Vs))] ++ two(E, Y).
%% h_ab when only X^0 and X^3 are isometries, from the inverse of the 2 x 2 block
two(E, Y) ->
    N = tens(Y), G = fun(I, J) -> g("g_" ++ [I, J], N) end, D = s(m(G($0, $0), G($3, $3)), sq(G($0, $3))), [A, B] = [fun(X) -> G(X, $0) end, fun(X) -> G(X, $3) end],
    H = fun(X, Z) -> s(G(X, Z), d(sum([m([A(X), G($3, $3), A(Z)]), n(m(G($0, $3), a(m(A(X), B(Z)), m(B(X), A(Z))))), m([B(X), G($0, $0), B(Z)])]), D)) end, P = E("h2_a1b2", N),
    [row("S.3", "h_11 for two isometries", E("h2_a1b1", N), H($1, $1)), row("S.3", "h_12 for two isometries", P, H($1, $2), a(P, d(m(G($0, $3), s(m(B($1), A($2)), m(A($1), B($2)))), D)))].

%%% (15) for a diagonal h_ab: any h_11, h_22, V, A_1, A_2 of y^1, y^2, with the constraint at the point
diagonal(E) ->
    Y = pt(), V = [V1, V2] = [f({3, 5}), f({-4, 7})], W = ya(w0()), F = fun([P, Q]) -> [sum([2, m({1, 3}, P), m([{1, 5}, P, Q])]), sum([-3, m({1, 4}, Q), m([{2, 7}, P, P])]), sum([m({1, 2}, P), m({1, 6}, sq(Q))]), a(m({1, 3}, sq(P)), m(P, Q)), s(m(P, sq(Q)), m({2, 5}, Q))] end,
    [H1, H2, U, _, _] = F(Y), U0 = n(sum([m(H1, sq(V1)), m(H2, sq(V2)), U])), Vy = fun(Z) -> a(nth(3, F(Z)), U0) end, Dy = fun(G, I) -> df(fun(H) -> G(add(Y, sc(H, e(I, 2)))) end) end, At = fun(H) -> add(Y, add(sc(H, V), sc(d(sq(H), 2), W))) end,
    Hv = fun(H) -> m(hd(F(At(H))), a(V1, m(H, hd(W)))) end, Cu = s(Dy(fun(Z) -> nth(5, F(Z)) end, 1), Dy(fun(Z) -> nth(4, F(Z)) end, 2)),
    N = #{"dhh" => df(fun(H) -> sq(Hv(H)) end), "dhV" => Dy(fun(Z) -> m(hd(F(Z)), Vy(Z)) end, 1), "dgk" => Dy(fun(Z) -> [P, Q | _] = F(Z), d(P, Q) end, 1), "h_aa" => H1, "h_bb" => H2, "ya" => V1, "yb" => V2, "cu" => m(2, Cu)},
    Lg = fun(Z, [P, Q]) -> [A, B, _, C, D] = F(Z), sum([m(A, sq(P)), m(B, sq(Q)), n(Vy(Z)), m([2, C, P]), m([2, D, Q])]) end,
    Pm = fun(H) -> half(fun(K) -> Lg(At(H), add(add(V, sc(H, W)), sc(K, e(1, 2)))) end) end, El = s(df(Pm), df(fun(H) -> Lg(add(Y, sc(H, e(1, 2))), V) end)),
    [row("(emat)", "equation of motion for diagonal h_ab, a = 1", E("emat_a1", N), m([H1, V1, El]))].

%%% (18): y^2 fixed. The derivatives by X^1 of the solution against the velocities from the first integrals and the constraint
solution(E) -> solution(E, pr()).
solution(E, {Lz, _, T} = Pr) ->
    Y = pt(), W = m([2, Lz, T]), {H11, _, _, V} = hh(E, Y, Pr), Yd = r(n(d(V, H11))), Vs = ve(Y, lift([Yd, f(0)]), Pr), N = mg([env3(Y, Pr), #{"h_11" => H11, "Vv" => V}]),
    [row("(esec)", "dX^" ++ [I] ++ "/dX^A at fixed lambda^1 tau + sigma", n(E("X_mu" ++ [I], N)), d(a(nth(K, Vs), m(W, nth(K, cp()))), Yd)) || {I, K} <- [{$0, 1}, {$3, 2}, {$4, 3}]] ++
    [row("(esec)", "dtau/dX^A", E("tau", N), d(1, Yd)), row("(esec)", "the constraint on this solution", f(0), gg(Y, Vs, Vs))].

%%% Section 4: the Kasner metric, q = (2/3, 2/3, -1/3)
kasner(E) ->
    [Aa, Ab, Ac] = [f({3, 5}), f({4, 5}), f({9, 10})], [Ca, Cb, Cc] = [f({1, 2}), f({2, 3}), f({7, 8})], Lz = f({2, 3}), {Ti, Tf} = {f({1, 2}), f(3)}, Q3 = {2, 3},
    Vv = fun(T) -> U = {v, u}, P = fun(K, X) -> {'*', K, {'^', U, X}} end, W2 = sq(m([2, Lz, T])), {'+', P(a(sq(Aa), sq(Ab)), d(-4, 3)), {'+', P(sq(Ac), d(2, 3)), {'+', P(m(W2, a(sq(Ca), sq(Cb))), d(4, 3)), P(m(W2, sq(Cc)), d(-2, 3))}}} end,
    I = fun(Qm, T) -> q({'*', {'^', {v, u}, m(-2, Qm)}, {'^', Vv(T), {-1, 2}}}, u, #{}, Ti, Tf, []) end, A2 = E("Aq", #{"Aa" => Aa, "Ab" => Ab, "Ac" => Ac}), C2 = E("Cq", #{"Ca" => Ca, "Cb" => Cb, "Cc" => Cc}),
    N = #{"Aa" => Aa, "Ab" => Ab, "Cc" => Cc, "Aq" => A2, "A" => r(A2), "Cq" => C2, "C" => r(C2), "t" => Tf, "t_0" => Ti, "lz" => Lz, "T" => pq_mp:ldexp({mp, 1, 0}, 40)}, Bt = pq_mp:ldexp({mp, 1, 0}, 40),
    Vn = fun(U, T) -> sum([m(a(sq(Aa), sq(Ab)), bz:pw(U, d(-4, 3))), m(sq(Ac), bz:pw(U, Q3)), m(sq(m([2, Lz, T])), a(m(a(sq(Ca), sq(Cb)), bz:pw(U, d(4, 3))), m(sq(Cc), bz:pw(U, d(-2, 3)))))]) end, Up = f({5, 4}),
    Sh = fun(Qm) -> n(m([d(bz:pw(Tf, s(Q3, m(2, Qm))), m(s(Qm, {1, 3}), r(A2))), d(1, r(a(sq(Aa), sq(Ab)))), bz:ev({f, hyp2f1, [f({1, 2}), s(Qm, {1, 3}), a(Qm, Q3), n(d(1, m(A2, sq(Tf))))]}, #{})])) end,
    [row("S.4", "integrand of I^3", E("I", #{"u" => Up, "qm" => f({-1, 3}), "Vv" => Vn(Up, f({3, 8}))}), d(bz:pw(Up, Q3), r(Vn(Up, f({3, 8})))))] ++
    [begin P = E("I0", N#{"qm" => f(Qm)}), row("S.4", "I^" ++ K ++ " for T = 0", P, I(f(Qm), 0), a(P, Sh(f(Qm)))) end || {K, Qm} <- [{"0", 0}, {"1", {2, 3}}, {"3", {-1, 3}}]] ++
    [erow("S.4", "I^0 for large T, at T = 2^40", E("J0", N), I(f(0), Bt)), erow("S.4", "I^1 for large T, at T = 2^40", E("J12", N), I(f(Q3), Bt)), erow("S.4", "I^3 for large T, at T = 2^40", E("J3", N), I(f({-1, 3}), Bt))].
