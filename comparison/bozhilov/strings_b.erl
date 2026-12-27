%% Strings with a 2-form field in backgrounds with Killing vectors: hep-th/0503026. Reference: the Lagrangian of Polyakov
%% -1/2 [k gamma^mn G_mn - 2 T B_01], k = T sqrt(-gamma), at constant gamma^mn on two tangent vectors, its variations and its Euler-Lagrange equations by differences.
%% The metric is the generic background of m2_branes.erl (isometries 0, 3, 4; coordinates 1, 2), b_MN is bilinear in x^1, x^2.
-module(strings_b).
-export([ids/0, run/2]).
-export([bmn/1, bb/3, bten/1, solve3/2]).                                  % also for strings_d.erl
-export([lag/4, mom/5, dx/4, kk/4, pr0/0, par/1]).                       % and for open_strings.erl
-export([general/1, tau0/1, tau0s/1, tau1/1, tau1s/1, sig0/1, sig0s/1, sig1/1, sig1s/1, stab/1]).    % also for duality.erl
-import(bz, [f/1, a/2, s/2, m/2, m/1, sum/1, d/2, r/1, n/1, sq/1, ev/2, row/4, row/5]).
-import(m2_branes, [gmn/1, tens/1, cramer/2, add/2, sc/2, e/2, df/1, half/1, pt/0, mg/1]).
-import(probe_strings, [gg/3, gammas/1, nm/2, lift/1, ya/1, ix/0, nth/2, fld/1, dv/3]).
ids() -> ["hep-th/0503026"].
run(Id, Dir) ->
    T = bz:load(Dir, [case C of $/ -> $_; _ -> C end || C <- Id]), E = fun(K, N) -> ev(maps:get(K, T), N) end,
    bz:table(Id, "Exact string solutions with a 2-form field", [fun() -> general(E) end, fun() -> tau0(E) end, fun() -> tau0s(E) end, fun() -> tau1(E) end, fun() -> tau1s(E) end, fun() -> sig0(E) end, fun() -> sig0s(E) end, fun() -> sig1(E) end, fun() -> sig1s(E) end]).

%%% the background
bmn([X, Y]) ->
    L = [{{1, 2}, {4, 7}, {-1, 2}, {1, 3}}, {{1, 3}, {3, 7}, {1, 2}, {-1, 3}}, {{1, 4}, {-2, 5}, {1, 3}, {1, 4}}, {{1, 5}, {1, 2}, {1, 5}, {1, 6}}, {{2, 3}, {-1, 3}, {2, 7}, {1, 5}}, {{2, 4}, {2, 9}, {-1, 4}, {1, 2}}, {{2, 5}, {3, 8}, {1, 6}, {-1, 5}}, {{3, 4}, {1, 6}, {-3, 4}, {2, 3}}, {{3, 5}, {5, 8}, {1, 5}, {1, 2}}, {{4, 5}, {-1, 5}, {1, 3}, {2, 5}}],
    V = maps:from_list([{K, sum([P, m(Q, X), m(R, Y), m([P, Q, X, Y])])} || {K, P, Q, R} <- L]),
    [[if I < J -> maps:get({I, J}, V); I > J -> n(maps:get({J, I}, V)); true -> f(0) end || J <- ix()] || I <- ix()].
bb(Y, U, V) -> sum([m([P, Q, W]) || {P, L} <- lists:zip(U, bmn(Y)), {Q, W} <- lists:zip(V, L)]).
c(I) -> nth(I, "03412").
%% b_MN and H_LMN = d_L b_MN + d_M b_NL + d_N b_LM
bten(Y) ->
    B = bmn(Y), D = [case A of 0 -> 0; _ -> [[df(fun(H) -> nth(N, nth(M, bmn(add(Y, sc(H, e(A, 2)))))) end) || N <- ix()] || M <- ix()] end || A <- [0, 0, 0, 1, 2]],
    Db = fun(L, M, N) -> case nth(L, D) of 0 -> f(0); X -> nth(N, nth(M, X)) end end,
    maps:from_list([{[$b, $_, c(M), c(N)], nth(N, nth(M, B))} || M <- ix(), N <- ix()] ++ [{"Hh_" ++ [c(L), c(M), c(N)], sum([Db(L, M, N), Db(M, N, L), Db(N, L, M)])} || L <- ix(), M <- ix(), N <- ix()]).
%% Pr = {gamma^00, gamma^01, gamma^11, T, k}
lag(Y, X0, X1, {A, B, C, T, K}) -> a(m([{-1, 2}, K, sum([m(A, gg(Y, X0, X0)), m([2, B, gg(Y, X0, X1)]), m(C, gg(Y, X1, X1))])]), m(T, bb(Y, X0, X1))).
kk(A, B, C, T) -> {A, B, C, T, d(T, r(s(sq(B), m(A, C))))}.
pr0() -> kk(f({-3, 2}), f({2, 5}), f({7, 6}), f({3, 8})).
env(Y) -> mg([tens(Y), bten(Y), gammas(Y), y0()]).
y0() -> mg([nm("Yd", lists:duplicate(5, f(0))), nm("Zp", lists:duplicate(5, f(0)))]).
%% the parameters; gamma is the determinant of gamma_mn
par({A, B, C, T, _}) -> #{"gam_00" => A, "gam_01" => B, "gam_10" => B, "gam_11" => C, "T" => T, "gamma" => d(1, s(m(A, C), sq(B)))}.
%% lambda^0, lambda^1 and T of the other parametrisation
lpr(Lz, L1, T) -> {f(-1), L1, s(sq(m([2, Lz, T])), sq(L1)), T, d(1, m(2, Lz))}.
lpar(Lz, L1, T) -> #{"lz" => Lz, "la_1" => L1, "T" => T}.
la(L0, L1) -> maps:from_list([{"La_" ++ [C, I], V} || {I, L} <- [{$0, L0}, {$1, L1}], {C, V} <- lists:zip("034", lists:sublist(L, 3))]).
mm(P) -> nm("Pm", P).
l0() -> [f({9, 5}), f({1, 2}), f({-1, 3}), f(0), f(0)].
l1() -> [f({1, 7}), f({7, 4}), f({4, 5}), f(0), f(0)].
v0() -> [f({1, 5}), f({1, 4}), f({-2, 7}), f({3, 5}), f({-4, 7})].
w0() -> [f({1, 4}), f({-2, 3}), f({2, 9}), f({5, 6}), f({1, 8})].
no(V) -> lift(ya(V)).
mom(0, Y, X0, X1, Pr) -> [half(fun(Q) -> lag(Y, add(X0, sc(Q, e(I, 5))), X1, Pr) end) || I <- ix()];
mom(1, Y, X0, X1, Pr) -> [half(fun(Q) -> lag(Y, X0, add(X1, sc(Q, e(I, 5))), Pr) end) || I <- ix()].
dx(Y, X0, X1, Pr) -> [f(0), f(0), f(0) | [df(fun(H) -> lag(add(Y, sc(H, e(I, 2))), X0, X1, Pr) end) || I <- [1, 2]]].
%% -dL/d(gamma)/k: g00 G00 - g11 G11 (vary g00 at fixed g01), g00 G01 + g01 G11 (vary g01 at fixed g00), g01 G00 + g11 G01 (vary g01 at fixed g11), all at the determinant -1
con(Y, X0, X1, {A, B, C, T, K}) ->
    Dt = d(1, r(s(sq(B), m(A, C)))), [A1, B1, C1] = [m(Dt, X) || X <- [A, B, C]], L = fun(P, Q, R) -> lag(Y, X0, X1, {P, Q, R, T, 1}) end, C2 = fun(P, Q) -> d(s(sq(Q), 1), P) end, _ = K,
    [n(d(m([2, A1, df(fun(H) -> L(a(A1, H), B1, C2(a(A1, H), B1)) end)]), Dt)), n(d(m(A1, df(fun(H) -> L(A1, a(B1, H), C2(A1, a(B1, H))) end)), Dt)), n(d(m(C1, df(fun(H) -> L(C2(C1, a(B1, H)), a(B1, H), C1) end)), Dt))].
%% the Euler-Lagrange expression over -k on the ansatz; I = 0: X = L0 tau + L1 sigma + Y(tau), I = 1: Z(sigma); velocities V, accelerations W
el(I, Y, L0, L1, V, W, {_, _, _, _, K} = Pr) ->
    At = fun(H) -> add(Y, add(sc(H, ya(V)), sc(d(sq(H), 2), ya(W)))) end, X = fun(H) -> U = add(V, sc(H, W)), case I of 0 -> {add(L0, U), L1}; 1 -> {L0, add(L1, U)} end end,
    P = fun(H) -> {X0, X1} = X(H), mom(I, At(H), X0, X1, Pr) end, {Xa, Xb} = X(f(0)), [d(R, n(K)) || R <- add([df(fun(H) -> nth(J, P(H)) end) || J <- ix()], sc(-1, dx(Y, Xa, Xb, Pr)))].
ind(Y, X0, X1) -> [gg(Y, X0, X0), gg(Y, X0, X1), gg(Y, X1, X1), bb(Y, X0, X1)].
solve3(A, R) -> cramer(A, R).
g3(Y) -> [lists:sublist(R, 3) || R <- lists:sublist(gmn(Y), 3)].
%% the velocities of the isometric coordinates at fixed momenta P
vel(I, Y, L0, L1, Va, P, {A, _, C, _, K} = Pr) ->
    U = lift(Va), {X0, X1, G} = case I of 0 -> {add(L0, U), L1, A}; 1 -> {L0, add(L1, U), C} end, M = lists:sublist(mom(I, Y, X0, X1, Pr), 3), [d(Q, n(m(K, G))) || Q <- solve3(g3(Y), add(lists:sublist(P, 3), sc(-1, M)))] ++ Va.
%% L0, L1, V changed in the component 3, and one gamma, so that both constraints hold; T from the last if the parameters are lambda^0, lambda^1
shell(0, Z, Y, V, {A, B, _, T, _}) ->
    {L0, L1} = {l0(), l1()}, X0 = add(L0, V), Q = d(n(a(m(A, gg(Y, L1, X0)), m(B, gg(Y, L1, L1)))), m(A, gg(Y, L1, e(2, 5)))), U = sc(Q, e(2, 5)), {L0a, Va} = case Z of 0 -> {add(L0, U), V}; 1 -> {L0, add(V, U)} end,
    Xn = add(X0, U), {L0a, L1, Va, {A, B, m(A, d(gg(Y, Xn, Xn), gg(Y, L1, L1))), T}};
shell(1, Z, Y, V, {_, B, C, T, _}) ->
    {L0, L1} = {l0(), l1()}, X1 = add(L1, V), Q = d(n(a(m(C, gg(Y, L0, X1)), m(B, gg(Y, L0, L0)))), m(C, gg(Y, L0, e(2, 5)))), U = sc(Q, e(2, 5)), {L1a, Va} = case Z of 0 -> {add(L1, U), V}; 1 -> {L1, add(V, U)} end,
    Xn = add(X1, U), {L0, L1a, Va, {m(C, d(gg(Y, Xn, Xn), gg(Y, L0, L0))), B, C, T}}.
shp(I, Z, Y, V) -> {L0, L1, Va, {A, B, C, T}} = shell(I, Z, Y, V, pr0()), {L0, L1, Va, kk(A, B, C, T)}.
%% the same with lambda: {L0, L1, V, lambda^0, lambda^1, T}. For I = 1 all gamma^mn are scaled to gamma^00 = -1
shl(I, Z, Y, V) -> Lz = f({2, 3}), {L0, L1, Va, {A, B, C, _}} = shell(I, Z, Y, V, pr0()), La = n(d(B, A)), {L0, L1, Va, Lz, La, d(r(a(n(d(C, A)), sq(La))), m(2, Lz))}.
%% dU_a, dAe_ab of printed potentials
dpot(U, A) -> Y = pt(), maps:from_list([{"dU_" ++ [$0 + I], df(fun(H) -> U(add(Y, sc(H, e(I, 2)))) end)} || I <- [1, 2]] ++ [{"dAe_" ++ [$0 + I, c(J)], case lists:member(c(J), A(names)) of true -> df(fun(H) -> A({c(J), add(Y, sc(H, e(I, 2)))}) end); false -> f(0) end} || I <- [1, 2], J <- ix()] ++ [{"dAe_" ++ [c(J), $0 + I], f(0)} || J <- [1, 2, 3], I <- [1, 2]]).
%% the parts of the potentials found from the Lagrangian itself: A_a = -dL/dv^a/(k gamma^ii) at v = 0
apot(I, Y, L0, L1, {A, _, C, _, K} = Pr) -> G = case I of 0 -> A; 1 -> C end, [d(X, n(m(K, G))) || X <- ya(mom(I, Y, L0, L1, Pr))].
%% the same after the elimination of the isometric velocities at fixed momenta (Routh)
hpot(I, Y, L0, L1, P, {A, _, C, _, K} = Pr) ->
    G = case I of 0 -> A; 1 -> C end, R = fun(Va) -> V = vel(I, Y, L0, L1, Va, P, Pr), {X0, X1} = case I of 0 -> {add(L0, V), L1}; 1 -> {L0, add(L1, V)} end, s(lag(Y, X0, X1, Pr), sum([m(X, Z) || {X, Z} <- lists:zip(lists:sublist(P, 3), lists:sublist(V, 3))])) end,
    [d(half(fun(Q) -> R(sc(Q, e(J, 2))) end), n(m(K, G))) || J <- [1, 2]].
%% the equations of motion of y^a at fixed momenta, over -k gamma^ii
hel(I, Y, L0, L1, Va, Wa, P, {A, _, C, _, K} = Pr) ->
    G = case I of 0 -> A; 1 -> C end, At = fun(H) -> add(Y, add(sc(H, Va), sc(d(sq(H), 2), Wa))) end, X = fun(H) -> V = vel(I, At(H), L0, L1, add(Va, sc(H, Wa)), P, Pr), case I of 0 -> {add(L0, V), L1}; 1 -> {L0, add(L1, V)} end end,
    {Xa, Xb} = X(f(0)), Pa = fun(J) -> df(fun(H) -> {X0, X1} = X(H), nth(J, mom(I, At(H), X0, X1, Pr)) end) end, [d(s(Pa(J), nth(J, dx(Y, Xa, Xb, Pr))), n(m(K, G))) || J <- [4, 5]].
hs(E, N) -> #{"h_11" => E("h_a1b1", N), "h_12" => E("h_a1b2", N), "h_21" => E("h_a1b2", N), "h_22" => E("h_a2b2", N)}.
%% h_ab and Gamma^h_a,bc
hten(E, Y) ->
    H = hs(E, env(Y)), D = maps:from_list([{{I, K}, df(fun(Q) -> maps:get(K, hs(E, tens(add(Y, sc(Q, e(I - $0, 2)))))) end)} || I <- "12", K <- ["h_11", "h_12", "h_21", "h_22"]]), G = fun(I, J, K) -> maps:get({I, "h_" ++ [J, K]}, D) end,
    maps:merge(H, maps:from_list([{"Gh_" ++ [A, B, C], d(s(a(G(B, C, A), G(C, B, A)), G(A, B, C)), 2)} || A <- "12", B <- "12", C <- "12"])).
dot(P, V) -> sum([m(X, Z) || {X, Z} <- lists:zip(P, V)]).
eom(Tag, What, L, Rr, El) -> [row(Tag, What ++ ", L = " ++ [C], s(L(C), Rr(C)), nth(K, El)) || {C, K} <- [{$0, 1}, {$1, 4}]].

%%% (2.2), (2.3) for arbitrary fields
general(E) ->
    P = [f({1, 2}), f({2, 3})], X = fld(P), Y = ya(X), X0 = dv(fun probe_strings:fld/1, P, 1), X1 = dv(fun probe_strings:fld/1, P, 2), {A, B, C, T, K} = Pr = pr0(), D2 = fun(I, J) -> dv(fun(Q) -> dv(fun probe_strings:fld/1, Q, I) end, P, J) end, Sg = d(K, T),
    N = mg([env(Y), par(Pr), nm("Dd", sc(Sg, add(sc(A, D2(1, 1)), add(sc(m(2, B), D2(1, 2)), sc(C, D2(2, 2)))))), #{"eps_00" => f(0), "eps_11" => f(0), "eps_01" => f(1), "eps_10" => f(-1)}, maps:from_list([{"Xm_" ++ [Q, I], V} || {I, L} <- [{$0, X0}, {$1, X1}], {Q, V} <- lists:zip("03412", L)]), gmat(ind(Y, X0, X1))]),
    M = fun(I, J) -> dv(fun(Q) -> mom(I, ya(fld(Q)), dv(fun probe_strings:fld/1, Q, 1), dv(fun probe_strings:fld/1, Q, 2), Pr) end, P, J) end, El = sc(d(1, T), add(add(M(0, 1), M(1, 2)), sc(-1, dx(Y, X0, X1, Pr)))),
    %% dL/dgamma_kl = -(k/4) (the printed tensor)
    Dn = s(m(A, C), sq(B)), [G0, G1, G2] = [d(C, Dn), n(d(B, Dn)), d(A, Dn)], Lg = fun(Q0, Q2) -> Dl = s(m(Q0, Q2), sq(G1)), lag(Y, X0, X1, kk(d(Q2, Dl), n(d(G1, Dl)), d(Q0, Dl), T)) end,
    [row("(em)", "equation of motion, L = " ++ [Ch], s(E("em_L" ++ [Ch], N), E("er_L" ++ [Ch], N)), nth(I, El)) || {Ch, I} <- [{$0, 1}, {$1, 4}]] ++
    [row("(oc)", "constraint, k = l = 0, by varying gamma_00", E("oc00", N), d(m(-4, df(fun(H) -> Lg(a(G0, H), G2) end)), K)), row("(oc)", "constraint, k = l = 1, by varying gamma_11", E("oc11", N), d(m(-4, df(fun(H) -> Lg(G0, a(G2, H)) end)), K))].
gmat([A, B, C, D]) -> #{"G_00" => A, "G_01" => B, "G_10" => B, "G_11" => C, "Gzz" => A, "Gzo" => B, "Goo" => C, "Bzo" => D}.

%%% the rows common to the two cases of each ansatz. X: prefix of the formulas
fields(E, X, N, Y, X0, X1, Tag, Pr) ->
    [A, B, C, D] = ind(Y, X0, X1), G0 = case X of "z" -> "sG00"; _ -> X ++ "G00" end,
    [row(case X of "" -> "(LRa)"; "s" -> "(La)"; _ -> "S.2" end, "Lagrangian" ++ in(X), E(X ++ "LA", N), lag(Y, X0, X1, Pr)), row(Tag, "G_00" ++ in(X), E(G0, N), A), row(Tag, "G_01" ++ in(X), E(X ++ "G01", N), B), row(Tag, "G_11" ++ in(X), E(X ++ "G11", N), C), row("S.2", "B_01" ++ in(X), E(X ++ "B01", N), D)].
in("") -> ", Y^mu = 0"; in("g") -> ", Y^mu /= 0"; in("s") -> ", Z^mu = 0"; in("z") -> ", Z^mu /= 0".

tau0(E) ->
    Y = pt(), Pr = {A, _, _, _, K} = pr0(), {L0, L1} = {l0(), l1()}, V = no(v0()), W = no(w0()), X0 = add(L0, V), N0 = env(Y), P = mom(0, Y, X0, L1, Pr), N = mg([N0, par(Pr), la(L0, L1), nm("Yd", V), nm("Yq", W), mm(P)]), El = el(0, Y, L0, L1, V, W, Pr), [C0, C1, _] = con(Y, X0, L1, Pr),
    Nf = fun(Q) -> mg([N, tens(Q), bten(Q)]) end, Ef = mg([N, dpot(fun(Q) -> E("U", Nf(Q)) end, fun(names) -> "12"; ({C, Q}) -> E("A_a" ++ [C], Nf(Q)) end)]), Ap = apot(0, Y, L0, L1, Pr), Pq = fun(Q) -> Q end,
    fields(E, "", N, Y, X0, L1, "(imtLA)", Pr) ++
    [row("(a0)", "first constraint", E("a0", N), C0), row("(a1)", "second constraint", E("a1", N), C1)] ++ eom("(aem)", "equation of motion", fun(C) -> E("aeml_L" ++ [C], N) end, fun(C) -> E("aemr_L" ++ [C], N) end, El) ++
    [row("S.2", "momentum P_" ++ [C] ++ " on the ansatz", E("PL_L" ++ [C], N), nth(I, P)) || {C, I} <- [{$0, 1}, {$1, 4}]] ++ [row("(cm)", "conserved momentum, mu = " ++ [C], E("cm_mu" ++ [C], N), d(nth(I, P), n(K))) || {C, I} <- [{$0, 1}, {$3, 2}]] ++
    [row("(gf)", "effective gauge field, a = " ++ [C], E("A_a" ++ [C], N), nth(I, Ap)) || {C, I} <- [{$1, 1}, {$2, 2}]] ++
    [row("(fem)", "reduced equation of motion, a = " ++ [C], s(E("feml_a" ++ [C], Ef), E("femr_a" ++ [C], Ef)), d(nth(I, El), A)) || {C, I} <- [{$1, 4}, {$2, 5}]] ++
    [row("S.2", "reduced Lagrangian, Y^mu = 0", E("Lred", maps:merge(Pq(N), #{"Uu" => E("U", N), "Ae_1" => E("A_a1", N), "Ae_2" => E("A_a2", N)})), lag(Y, X0, L1, Pr))].
%% on the constraints, one coordinate, the diagonal metric, and lambda
tau0s(E) ->
    Y = pt(), {L0, L1, V, Pr} = shp(0, 0, Y, no(v0())), X0 = add(L0, V), P = mom(0, Y, X0, L1, Pr), N0 = env(Y), N = mg([N0, par(Pr), la(L0, L1), nm("Yd", V), mm(P)]),
    {M0, M1, V1, Q1} = shp(0, 0, Y, lift([f({3, 5}), f(0)])), N1 = mg([N0, par(Q1), la(M0, M1), mm(mom(0, Y, add(M0, V1), M1, Q1))]),
    Lz = f({2, 3}), La = f({3, 10}), T = f({3, 8}), Ql = {_, _, Cl, _, Kl} = lpr(Lz, La, T), U = no(v0()), W = no(w0()), {R0, R1} = {l0(), l1()}, Xl = add(R0, U), Nl = mg([N0, lpar(Lz, La, T), la(R0, R1), nm("Yd", U), nm("Yq", W)]), [C0, C1, _] = con(Y, Xl, R1, Ql), El = el(0, Y, R0, R1, U, W, Ql), Pl = mom(0, Y, Xl, R1, Ql), Al = apot(0, Y, R0, R1, Ql), _ = {Cl, Kl},
    {S0, S1, Vs, Sz, Sa, St} = shl(0, 0, Y, no(v0())), Ps = mom(0, Y, add(S0, Vs), S1, lpr(Sz, Sa, St)), Ns = mg([N0, lpar(Sz, Sa, St), la(S0, S1), mm(Ps)]),
    [row("(cc)", "Lambda_1^nu P_nu on the constraint", f(0), dot(L1, P)), row("(sp)", "effective potential: g_ab Y'^a Y'^b", E("U", N), gg(Y, V, V)), row("(ocs)", "dtau/dX^a for one coordinate", E("ocs", N1#{"Uu" => E("U", N1)}), d(1, nth(4, V1))),
     stab(E), row("S.2", "first constraint by lambda, Y^mu = 0", E("lc0", Nl), n(C0)), row("S.2", "second constraint by lambda, Y^mu = 0", E("lc1", Nl), n(C1))] ++
    [begin Lh = E("leml_L" ++ [C], Nl), Rh = E("lemr_L" ++ [C], Nl), R0H = E("lemr_L" ++ [C], maps:merge(Nl, nm("Yd", lists:duplicate(5, f(0))))), row("S.2", "equation of motion by lambda, L = " ++ [C], s(Lh, Rh), n(nth(I, El)), s(Lh, s(m(2, R0H), Rh))) end || {C, I} <- [{$0, 1}, {$1, 4}]] ++
    [row("S.2", "momentum by lambda, mu = " ++ [C], E("lcm_mu" ++ [C], Nl), m([2, Lz, nth(I, Pl)])) || {C, I} <- [{$0, 1}, {$3, 2}]] ++
    [row("S.2", "effective potential by lambda, Y^mu = 0", E("lU", Ns), gg(Y, Vs, Vs))] ++ [row("S.2", "effective gauge field by lambda, a = " ++ [C], E("lA_a" ++ [C], Nl), nth(I, Al)) || {C, I} <- [{$1, 1}, {$2, 2}]].
%% (2.21): any diagonal g_ab, U, A_a of y^1, y^2 with the constraint at the point
stab(E) ->
    Y = pt(), V = [V1, V2] = [f({3, 5}), f({-4, 7})], W = ya(w0()), F = fun([P, Q]) -> [sum([2, m({1, 3}, P), m([{1, 5}, P, Q])]), sum([-3, m({1, 4}, Q), m([{2, 7}, P, P])]), sum([m({1, 2}, P), m({1, 6}, sq(Q))]), a(m({1, 3}, sq(P)), m(P, Q)), s(m(P, sq(Q)), m({2, 5}, Q))] end,
    [H1, H2, U, _, _] = F(Y), U0 = s(a(m(H1, sq(V1)), m(H2, sq(V2))), U), Uy = fun(Z) -> a(nth(3, F(Z)), U0) end, Dy = fun(G, I) -> df(fun(H) -> G(add(Y, sc(H, e(I, 2)))) end) end, At = fun(H) -> add(Y, add(sc(H, V), sc(d(sq(H), 2), W))) end,
    N = #{"dhh" => df(fun(H) -> sq(m(hd(F(At(H))), a(V1, m(H, hd(W))))) end), "dhV" => Dy(fun(Z) -> m(hd(F(Z)), Uy(Z)) end, 1), "dgk" => Dy(fun(Z) -> [P, Q | _] = F(Z), d(P, Q) end, 1), "g_aa" => H1, "g_bb" => H2, "ya" => V1, "yb" => V2, "cu" => s(Dy(fun(Z) -> nth(5, F(Z)) end, 1), Dy(fun(Z) -> nth(4, F(Z)) end, 2))},
    Lg = fun(Z, [P, Q]) -> [A, B, _, C, D] = F(Z), sum([m(A, sq(P)), m(B, sq(Q)), Uy(Z), m([2, C, P]), m([2, D, Q])]) end, Pm = fun(H) -> half(fun(K) -> Lg(At(H), add(add(V, sc(H, W)), sc(K, e(1, 2)))) end) end, El = s(df(Pm), df(fun(H) -> Lg(add(Y, sc(H, e(1, 2))), V) end)),
    row("(st)", "equation of motion for a diagonal metric", E("st", N), m([H1, V1, El])).

tau1(E) ->
    Y = pt(), Pr = {A, _, _, _, K} = pr0(), {L0, L1} = {l0(), l1()}, V = v0(), W = w0(), X0 = add(L0, V), N0 = env(Y), P = mom(0, Y, X0, L1, Pr), N = mg([N0, par(Pr), la(L0, L1), nm("Yd", V), nm("Yq", W), mm(P)]), El = el(0, Y, L0, L1, V, W, Pr), [C0, C1, _] = con(Y, X0, L1, Pr),
    Nf = fun(Q) -> mg([N, tens(Q), bten(Q)]) end, Ef = mg([N, dpot(fun(Q) -> E("U", Nf(Q)) end, fun(names) -> "03412"; ({C, Q}) -> E("gA_N" ++ [C], Nf(Q)) end)]),
    Eh = mg([N, hten(E, Y), dpot(fun(Q) -> E("Uh", Nf(Q)) end, fun(names) -> "12"; ({C, Q}) -> E("Ah_a" ++ [C], Nf(Q)) end)]), Hp = hpot(0, Y, L0, L1, P, Pr), He = hel(0, Y, L0, L1, ya(V), ya(W), P, Pr),
    fields(E, "g", N, Y, X0, L1, "(imga)", Pr) ++
    [row("(mga0)", "first constraint", E("ga0", N), C0), row("(mga1)", "second constraint", E("ga1", N), C1)] ++ eom("(mgaem)", "equation of motion", fun(C) -> E("gaeml_L" ++ [C], N) end, fun(C) -> E("gaemr_L" ++ [C], N) end, El) ++
    [row("(mgcm)", "conserved momentum, mu = " ++ [C], E("gcm_mu" ++ [C], N), d(nth(I, P), n(K))) || {C, I} <- [{$0, 1}, {$3, 2}]] ++
    [row("(mgmem)", "equation of motion with U, a = " ++ [C], s(E("mml_a" ++ [C], Ef), E("mmr_a" ++ [C], Ef)), d(nth(I, El), A)) || {C, I} <- [{$1, 4}, {$2, 5}]] ++
    [row("(muc)", "velocity Y'^" ++ [C] ++ " by the momenta", E("muc_mu" ++ [C], N), nth(I, V)) || {C, I} <- [{$0, 1}, {$3, 2}]] ++
    [row("(mgemf)", "reduced equation of motion, a = " ++ [C], s(E("hel_a" ++ [C], Eh), E("her_a" ++ [C], Eh)), nth(I, He)) || {C, I} <- [{$1, 1}, {$2, 2}]] ++
    [row("S.2", "effective gauge field A^h, a = " ++ [C], E("Ah_a" ++ [C], N), nth(I, Hp)) || {C, I} <- [{$1, 1}, {$2, 2}]].
tau1s(E) ->
    Y = pt(), {L0, L1, V, Pr} = shp(0, 1, Y, v0()), X0 = add(L0, V), P = mom(0, Y, X0, L1, Pr), N0 = env(Y), N1 = mg([N0, par(Pr), la(L0, L1), nm("Yd", V), mm(P)]), N = mg([N1, hs(E, N0), #{"Uu" => E("Uh", N1), "Ae_1" => E("Ah_a1", N1), "Ae_2" => E("Ah_a2", N1)}]),
    {M0, M1, V1, {A, B, _, _, _} = Q1} = shp(0, 1, Y, v1()), Nb = mg([N0, hs(E, N0), par(Q1), la(M0, M1), mm(mom(0, Y, add(M0, V1), M1, Q1))]), N2 = Nb#{"Uu" => E("Uh", Nb)}, Va = nth(4, V1),
    {S0, S1, Vs, Sz, Sa, St} = shl(0, 1, Y, v0()), Ql = lpr(Sz, Sa, St), Ps = mom(0, Y, add(S0, Vs), S1, Ql), Ns = mg([N0, lpar(Sz, Sa, St), la(S0, S1), mm(Ps)]), Hp = hpot(0, Y, S0, S1, Ps, Ql),
    [row("(mgec)", "constraint: g_MN Y'^M Y'^N", E("U", N), gg(Y, V, V)), row("(mgecf)", "constraint: h_ab Y'^a Y'^b", E("Uh", N), hvv(E, N0, V)), row("S.2", "reduced Lagrangian, Y^mu /= 0", E("gLred", N), lag(Y, X0, L1, Pr)), row("(mgocs)", "dtau/dX^a for one coordinate", E("gocs", N2), d(1, Va))] ++
    [row("(X)", "dX^" ++ [C] ++ "/dX^a at fixed sigma", n(a(d(m([B, nth(I, M1)]), m(A, Va)), E("X_mu" ++ [C], N2))), d(a(nth(I, M0), nth(I, V1)), Va)) || {C, I} <- [{$0, 1}, {$3, 2}]] ++
    [row("S.2", "effective potential U^h by lambda", E("lUh", Ns), hvv(E, N0, Vs))] ++ [row("S.2", "effective gauge field A^h by lambda, a = " ++ [C], E("lAh_a" ++ [C], Ns), nth(I, Hp)) || {C, I} <- [{$1, 1}, {$2, 2}]].
v1() -> [f({1, 5}), f({1, 4}), f({-2, 7}), f({3, 5}), f(0)].
hvv(E, N, V) -> H = hs(E, N), [P, Q] = ya(V), sum([m(maps:get("h_11", H), sq(P)), m([2, maps:get("h_12", H), P, Q]), m(maps:get("h_22", H), sq(Q))]).

%%% the ansatz for sigma
sig0(E) ->
    Y = pt(), Pr = {_, _, G, _, K} = pr0(), {L0, L1} = {l0(), l1()}, V = no(v0()), W = no(w0()), X1 = add(L1, V), N0 = env(Y), P = mom(0, Y, L0, X1, Pr), Q = mom(1, Y, L0, X1, Pr), N = mg([N0, par(Pr), la(L0, L1), nm("Zp", V), nm("Zq", W), mm(Q)]), El = el(1, Y, L0, L1, V, W, Pr), [C0, _, C1] = con(Y, L0, X1, Pr),
    Nf = fun(Z) -> mg([N, tens(Z), bten(Z)]) end, Ef = mg([N, dpot(fun(Z) -> E("Us", Nf(Z)) end, fun(names) -> "12"; ({C, Z}) -> E("As_a" ++ [C], Nf(Z)) end)]), Ap = apot(1, Y, L0, L1, Pr),
    fields(E, "s", N, Y, L0, X1, "(imsLA)", Pr) ++
    [row("(a0s)", "first constraint", E("sa0", N), n(C0)), row("(a1s)", "second constraint", E("sa1", N), C1)] ++ eom("(aems)", "equation of motion", fun(C) -> E("saeml_L" ++ [C], N) end, fun(C) -> E("saemr_L" ++ [C], N) end, El) ++
    [row("S.2", "momentum P_1 on the ansatz", E("sPL_L1", N), nth(4, P)), row("(cmla)", "momentum P_0", E("cmla_mu0", N), hd(P)), row("(cmla)", "momentum P_3", E("cmla_mu3", N), nth(2, P)), row("(pM)", "momentum density cP_0 of d_1 X", E("pM_M0", N), hd(Q)), row("(pM)", "momentum density cP_1 of d_1 X", E("pM_M1", N), nth(4, Q))] ++
    [row("(cq)", "constant of the motion, mu = " ++ [C], E("cq_mu" ++ [C], N), d(nth(I, Q), n(K))) || {C, I} <- [{$0, 1}, {$3, 2}]] ++ [row("(gfs)", "effective gauge field, a = " ++ [C], E("As_a" ++ [C], N), nth(I, Ap)) || {C, I} <- [{$1, 1}, {$2, 2}]] ++
    [row("(fems)", "reduced equation of motion, a = " ++ [C], s(E("sfeml_a" ++ [C], Ef), E("sfemr_a" ++ [C], Ef)), d(nth(I, El), G)) || {C, I} <- [{$1, 4}, {$2, 5}]] ++
    [row("S.2", "reduced Lagrangian, Z^mu = 0", E("sLred", maps:merge(N, #{"Uu" => E("Us", N), "Ae_1" => E("As_a1", N), "Ae_2" => E("As_a2", N)})), lag(Y, L0, X1, Pr))].
sig0s(E) ->
    Y = pt(), {L0, L1, V, Pr} = shp(1, 0, Y, no(v0())), X1 = add(L1, V), P = mom(1, Y, L0, X1, Pr), N0 = env(Y), N = mg([N0, par(Pr), la(L0, L1), nm("Zp", V), mm(P)]),
    {M0, M1, V1, Q1} = shp(1, 0, Y, lift([f({3, 5}), f(0)])), N1 = mg([N0, par(Q1), la(M0, M1), mm(mom(1, Y, M0, add(M1, V1), Q1))]),
    Lz = f({2, 3}), La = f({3, 10}), T = f({3, 8}), Ql = {_, _, Cl, _, _} = lpr(Lz, La, T), U = no(v0()), W = no(w0()), {R0, R1} = {l0(), l1()}, Xl = add(R1, U), Q = mom(1, Y, R0, Xl, Ql), Pl = mom(0, Y, R0, Xl, Ql), Nl = mg([N0, lpar(Lz, La, T), la(R0, R1), nm("Zp", U), nm("Zq", W), gmat(ind(Y, R0, Xl))]), [C0, _, C1] = con(Y, R0, Xl, Ql), El = el(1, Y, R0, R1, U, W, Ql), Al = apot(1, Y, R0, R1, Ql),
    {S0, S1, Vs, Sz, Sa, St} = shl(1, 0, Y, no(v0())), Ps = mom(1, Y, S0, add(S1, Vs), lpr(Sz, Sa, St)), Ns = mg([N0, lpar(Sz, Sa, St), la(S0, S1), mm(Ps)]),
    [row("(ccs)", "Lambda_0^nu cP_nu on the constraint", f(0), dot(L0, P)), row("(sps)", "effective potential: g_ab Z'^a Z'^b", E("Us", N), gg(Y, V, V)), row("S.2", "dsigma/dX^a for one coordinate", E("socs", N1#{"Uu" => E("Us", N1)}), d(1, nth(4, V1))),
     row("S.2", "Lagrangian by lambda", E("Sl", Nl), lag(Y, R0, Xl, Ql)), row("S.2", "first constraint by lambda, Z^mu = 0", E("slc0", Nl), d(n(C0), Cl)), row("S.2", "second constraint by lambda, Z^mu = 0", E("slc1", Nl), d(C1, Cl))] ++
    [row("S.2", "equation of motion by lambda, sigma, L = " ++ [C], s(E("sleml_L" ++ [C], Nl), E("slemr_L" ++ [C], Nl)), d(nth(I, El), Cl)) || {C, I} <- [{$0, 1}, {$1, 4}]] ++
    [row("S.2", "momentum P_" ++ [C] ++ " by lambda", E("slP_mu" ++ [C], Nl), nth(I, Pl)) || {C, I} <- [{$0, 1}, {$3, 2}]] ++ [row("S.2", "constant cP_" ++ [C] ++ " by lambda", E("slQ_mu" ++ [C], Nl), nth(I, Q)) || {C, I} <- [{$0, 1}, {$3, 2}]] ++
    [row("S.2", "effective potential by lambda, Z^mu = 0", E("lUs", Ns), gg(Y, Vs, Vs))] ++ [row("S.2", "effective gauge field by lambda, sigma, a = " ++ [C], E("lAs_a" ++ [C], Nl), nth(I, Al)) || {C, I} <- [{$1, 1}, {$2, 2}]].
sig1(E) ->
    Y = pt(), Pr = {_, _, _, _, K} = pr0(), {L0, L1} = {l0(), l1()}, V = v0(), W = w0(), X1 = add(L1, V), N0 = env(Y), P = mom(0, Y, L0, X1, Pr), Q = mom(1, Y, L0, X1, Pr), N = mg([N0, par(Pr), la(L0, L1), nm("Zp", V), nm("Zq", W), mm(Q)]), El = el(1, Y, L0, L1, V, W, Pr), [C0, _, C1] = con(Y, L0, X1, Pr),
    Nf = fun(Z) -> mg([N, tens(Z), bten(Z)]) end, Eh = mg([N, hten(E, Y), dpot(fun(Z) -> E("Ug", Nf(Z)) end, fun(names) -> "12"; ({C, Z}) -> E("Ag_a" ++ [C], Nf(Z)) end)]), Hp = hpot(1, Y, L0, L1, Q, Pr), He = hel(1, Y, L0, L1, ya(V), ya(W), Q, Pr),
    fields(E, "z", N, Y, L0, X1, "(imgas)", Pr) ++
    [row("(mga0s)", "first constraint", E("za0", N), n(C0)), row("(mga1s)", "second constraint", E("za1", N), C1)] ++ eom("(mgaems)", "equation of motion", fun(C) -> E("zaeml_L" ++ [C], N) end, fun(C) -> E("zaemr_L" ++ [C], N) end, El) ++
    [row("(mgcms)", "momentum P_" ++ [C], E("zcm_L" ++ [C], N), d(nth(I, P), n(K))) || {C, I} <- [{$0, 1}, {$1, 4}]] ++ [row("(mgcq)", "momentum cP_" ++ [C], E("zcq_L" ++ [C], N), d(nth(I, Q), n(K))) || {C, I} <- [{$0, 1}, {$1, 4}]] ++
    [row("(mucs)", "derivative Z'^" ++ [C] ++ " by the constants", E("mucs_mu" ++ [C], N), nth(I, V)) || {C, I} <- [{$0, 1}, {$3, 2}]] ++
    [row("(mgemfs)", "reduced equation of motion, a = " ++ [C], s(E("zel_a" ++ [C], Eh), E("zer_a" ++ [C], Eh)), nth(I, He)) || {C, I} <- [{$1, 1}, {$2, 2}]] ++
    [row("S.2", "effective gauge field A^g, a = " ++ [C], E("Ag_a" ++ [C], N), nth(I, Hp)) || {C, I} <- [{$1, 1}, {$2, 2}]] ++
    [row("(cmcq)", "momentum P_" ++ [C] ++ " by the constants", E("cmcq_mu" ++ [C], N), nth(I, P)) || {C, I} <- [{$0, 1}, {$3, 2}]].
sig1s(E) ->
    Y = pt(), {L0, L1, V, Pr} = shp(1, 1, Y, v0()), X1 = add(L1, V), P = mom(1, Y, L0, X1, Pr), N0 = env(Y), N1 = mg([N0, par(Pr), la(L0, L1), nm("Zp", V), mm(P)]), N = mg([N1, hs(E, N0), #{"Uu" => E("Ug", N1), "Ae_1" => E("Ag_a1", N1), "Ae_2" => E("Ag_a2", N1)}]),
    {M0, M1, V1, {_, B, C2, _, _} = Q1} = shp(1, 1, Y, v1()), Nb = mg([N0, hs(E, N0), par(Q1), la(M0, M1), mm(mom(1, Y, M0, add(M1, V1), Q1))]), N2 = Nb#{"Uu" => E("Ug", Nb)}, Va = nth(4, V1),
    {S0, S1, Vs, Sz, Sa, St} = shl(1, 1, Y, v0()), Ql = lpr(Sz, Sa, St), Ps = mom(1, Y, S0, add(S1, Vs), Ql), Ns = mg([N0, lpar(Sz, Sa, St), la(S0, S1), mm(Ps)]), Hp = hpot(1, Y, S0, S1, Ps, Ql),
    [row("(mgecfs)", "constraint: h_ab Z'^a Z'^b", E("Ug", N), hvv(E, N0, V)), row("S.2", "reduced Lagrangian, Z^mu /= 0", E("zLred", N), lag(Y, L0, X1, Pr)), row("(mgocss)", "dsigma/dX^a for one coordinate", E("zocs", N2), d(1, Va))] ++
    [row("(Xs)", "dX^" ++ [C] ++ "/dX^a at fixed tau", n(a(d(m([B, nth(I, M0)]), m(C2, Va)), E("Xs_mu" ++ [C], N2))), d(a(nth(I, M1), nth(I, V1)), Va)) || {C, I} <- [{$0, 1}, {$3, 2}]] ++
    [row("(aX)", "dX^" ++ [C] ++ "/dsigma", n(a(d(m(B, nth(I, M0)), C2), E("aX_mu" ++ [C], N2))), a(nth(I, M1), nth(I, V1))) || {C, I} <- [{$0, 1}, {$3, 2}]] ++
    [row("S.2", "effective potential U^g by lambda", E("lUg", Ns), hvv(E, N0, Vs))] ++ [row("S.2", "effective gauge field A^g by lambda, a = " ++ [C], E("lAg_a" ++ [C], Ns), nth(I, Hp)) || {C, I} <- [{$1, 1}, {$2, 2}]] ++ null(E, Y, N0).
%% the tensionless string: gamma^11 = -(lambda^1)^2; z^0 from the second constraint, lambda^1 from the first
null(E, Y, N0) ->
    {L0, L1} = {[f({1, 5}), f({3, 2}), f({-1, 3}), f(0), f(0)], l1()}, V = v1(), Lz = f({2, 3}), G = fun(U, W) -> gg(Y, U, W) end,
    %% both constraints say that w = L0 - l1 (L1 + V) is null and orthogonal to L0: V^0 and V^3 from w with g(w, L0) = 0 = g(w, w)
    La = f({3, 10}), {A, B, C} = {L0, e(1, 5), e(2, 5)}, Wa = lift(sc(n(La), ya(V))), K = d(n(a(G(Wa, A), 0)), G(B, A)), Kc = d(n(G(C, A)), G(B, A)), U = add(Wa, sc(K, B)), D = add(C, sc(Kc, B)), {P, Q, R} = {G(D, D), G(U, D), G(U, U)}, X = d(a(n(Q), r(s(sq(Q), m(P, R)))), P), Wv = add(U, sc(X, D)),
    X1 = sc(d(1, La), add(L0, sc(-1, Wv))), Vn = add(X1, sc(-1, L1)), Pr = lpr(Lz, La, f(0)), Pn = mom(1, Y, L0, X1, Pr), H = hs(E, N0), N = mg([N0, H, lpar(Lz, La, f(0)), la(L0, L1), mm(Pn)]), Va = nth(4, Vn), Nu = N#{"Uu" => E("lUg", N)},
    [row("S.2", "dX^" ++ [Ch] ++ "/dX^a for T = 0", s(d(nth(I, L0), m(La, Va)), E("X0_mu" ++ [Ch], Nu)), d(a(nth(I, L1), nth(I, Vn)), Va)) || {Ch, I} <- [{$0, 1}, {$3, 2}]].
