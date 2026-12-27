%% The open string on a D-brane in external fields: hep-th/0111103 and hep-th/0312093. Reference: the Lagrangian of strings_b.erl in the generic background with g_MN and b_MN bilinear in
%% x^1, x^2 (0, 3, 4: along the brane), its momenta, boundary terms and Euler-Lagrange equations by differences; for the brackets the constraints as functions of X, P, X' and their derivatives
%% at a point of a path; where a row is "0" for several equations, the reference is the sum of their squares; for the last part of the second paper the Legendre transform of l0 I_0 + l1 I_1 + l^L I_L.
-module(open_strings).
-export([ids/0, run/2]).
-import(bz, [f/1, a/2, s/2, m/2, m/1, sum/1, d/2, r/1, n/1, sq/1, ip/2, sn/1, cs/1, ev/2, row/4, row/5]).
-import(m2_branes, [gmn/1, tens/1, add/2, sc/2, e/2, df/1, half/1, pt/0, mg/1]).
-import(probe_strings, [gg/3, gammas/1, nm/2, lift/1, ya/1, ix/0, nth/2, fld/1, dv/3, cp/0, v0/0]).
-import(strings_b, [bmn/1, bten/1, mom/5, dx/4, kk/4, pr0/0, par/1]).
ids() -> ["hep-th/0111103", "hep-th/0312093"].
run(Id, Dir) ->
    T = bz:load(Dir, [case C of $/ -> $_; _ -> C end || C <- Id]), E = fun(K, N) -> ev(maps:get(K, T), N) end, Two = Id =:= "hep-th/0312093", Cg = kk(f(-1), f(0), f(1), f({3, 8})), Sg = kk(f({-42, 25}), f({2, 5}), f({1, 2}), f({3, 8})),
    Common = [fun() -> eom(E) end, fun() -> waves(E) end, fun() -> nonchiral(E) end, fun() -> first(E) end, fun() -> second(E) end, fun() -> momenta(E) end, fun() -> constraints(E) end, fun() -> brackets(E) end, fun() -> virasoro(E, Two) end],
    Own = case Two of
        false -> [fun() -> particle(E, maps:is_key("sep", T)) end, fun() -> single(E, Cg) end, fun() -> modes(E, Cg) end];
        true -> [fun() -> modes(E, Sg) end, fun() -> expansion(E, Sg) end, fun() -> example(E) end, fun() -> hamilton(E) end, fun() -> lagrange(E) end, fun() -> deformed(E, gen) end, fun() -> deformed(E, const) end]
    end,
    %% the first paper has no numbers for some of the equations
    Tag = fun(J) -> fun() -> [case lists:keyfind(element(1, R), 1, [{T1, X} || {X, L} <- [{"S.2", ["(uu)", "(vv)", "(s01)", "(s02)", "(s03)"]}, {"S.3", ["(c0)", "(c1)", "(cL)", "(va)", "(tes)"]}], T1 <- L]) of {_, X} when not Two -> setelement(1, R, X); _ -> R end || R <- lists:flatten([J()])] end end,
    bz:table(Id, "Open string on a D-brane in external fields", [Tag(J) || J <- Common ++ Own]).

%%% matrices and names
dot(U, V) -> sum([m(P, Q) || {P, Q} <- lists:zip(U, V)]).
mv(A, V) -> [dot(R, V) || R <- A].
tr(A) -> [[nth(J, R) || R <- A] || J <- lists:seq(1, length(hd(A)))].
mm(A, B) -> Bt = tr(B), [[dot(R, C) || C <- Bt] || R <- A].
ma(A, B) -> [add(P, Q) || {P, Q} <- lists:zip(A, B)].
ms(K, A) -> [sc(K, R) || R <- A].
inv(A) -> N = length(A), tr([bz:gauss([R ++ [X] || {R, X} <- lists:zip(A, e(I, N))]) || I <- lists:seq(1, N)]).
one() -> [e(I, 5) || I <- ix()].
c(I) -> nth(I, "03412").
mat(K, A) -> maps:from_list([{K ++ [$_, c(I), c(J)], nth(J, nth(I, A))} || I <- ix(), J <- ix()]).
ten(K, L) -> maps:from_list([{K ++ [$_, c(H), c(I), c(J)], nth(J, nth(I, nth(H, L)))} || H <- ix(), I <- ix(), J <- ix()]).
xm(X0, X1) -> maps:from_list([{"Xm_" ++ [C, I], V} || {I, L} <- [{$0, X0}, {$1, X1}], {C, V} <- lists:zip("03412", L)]).
%% the background: g, B', its inverse and the products
mats(G, B) -> Gi = inv(G), mg([mat("g", G), mat("b", B), mat("gI", Gi), mat("gB", mm(Gi, B)), mat("Bg", mm(B, Gi)), mat("Dt", one())]).
env(Y) -> mg([gammas(Y), bten(Y), mats(gmn(Y), bmn(Y))]).
sg({_, _, _, T, K}) -> d(K, T).
pn(Pr) -> (par(Pr))#{"sg" => sg(Pr), "eps_00" => f(0), "eps_11" => f(0), "eps_01" => f(1), "eps_10" => f(-1)}.
x0() -> [f({7, 5}), f({1, 3}), f({-2, 9}), f({3, 4}), f({-1, 6})].
x1() -> [f({1, 4}), f({-3, 7}), f({2, 5}), f({1, 8}), f({5, 6})].
cr(Tg, Tx, V, Rf, Co) -> row(Tg, Tx, V, Rf, Co(V)).
nz(L) -> sum([sq(X) || X <- L]).

%%% equations of motion, constraints, chiral and non-chiral solutions
eom(E) -> [case R of {"(oc)", Tx, P, Q, C, Ep} -> {"(con1)", Tx, P, Q, C, Ep}; _ -> R end || R <- strings_b:general(fun("oc00", N) -> E("con0", N); ("oc11", N) -> E("con1", N); (K, N) -> E(K, N#{"sg" => r(n(maps:get("gamma", N)))}) end)].
%% (1/T) times the Euler-Lagrange expression of fields F(tau, sigma) at Q
el(F, Q, {_, _, _, T, _} = Pr) ->
    M = fun(I, J) -> dv(fun(Z) -> mom(I, ya(F(Z)), dv(F, Z, 1), dv(F, Z, 2), Pr) end, Q, J) end, sc(d(1, T), add(add(M(0, 1), M(1, 2)), sc(-1, dx(ya(F(Q)), dv(F, Q, 1), dv(F, Q, 2), Pr)))).
pv({A, B, C, _, _} = Pr) -> #{"gaa" => A, "gab" => B, "gbb" => C, "sg" => sg(Pr)}.
grad(E, K, Pr) -> [E(K, (pv(Pr))#{"xz" => f(1), "xo" => f(0)}), E(K, (pv(Pr))#{"xz" => f(0), "xo" => f(1)})].
fp(W) -> [a(P, m(W, a(Q, m(W, R)))) || {P, Q, R} <- lists:zip3([f(0), f({1, 5}), f(0), f({3, 7}), f({1, 4})], [f({2, 3}), f({-1, 4}), f({1, 7}), f({2, 5}), f({1, 3})], [f({1, 6}), f({2, 9}), f({1, 3}), f({-1, 5}), f({1, 8})])].
fm(W) -> [a(m(Q, W), m(R, sq(W))) || {Q, R} <- lists:zip([f({-1, 2}), f({3, 5}), f({2, 7}), f({1, 6}), f({-3, 8})], [f({1, 9}), f({1, 5}), f({-2, 7}), f({1, 4}), f({1, 3})])].
waves(E) ->
    {A, B, C, _, _} = Pr = pr0(), Q = [f({1, 2}), f({2, 3})],
    lists:append([begin
        [P0, P1] = grad(E, K, Pr), F = fun([X, Y]) -> fp(a(m(P0, X), m(P1, Y))) end, El = el(F, Q, Pr), T = case hd(K) of $u -> "(uu)"; $v -> "(vv)" end, Nm = [hd(K), case tl(K) of "p" -> $+; "m" -> $- end],
        [row(T, "gamma^mn a_m a_n for " ++ Nm, f(0), sum([m(A, sq(P0)), m([2, B, P0, P1]), m(C, sq(P1))])), row(T, "equation of motion for F(" ++ Nm ++ ")", f(0), nz(El))]
    end || K <- ["up", "um", "vp", "vm"]]).
nonchiral(E) ->
    {A, B, C, _, _} = Pr = pr0(), Q = [f({1, 2}), f({2, 3})],
    lists:append([begin
        [[P0, P1], [M0, M1]] = [grad(E, [K, S], Pr) || S <- "pm"], Wp = fun([X, Y]) -> a(m(P0, X), m(P1, Y)) end, Wm = fun([X, Y]) -> a(m(M0, X), m(M1, Y)) end, F = fun(Z) -> add(fp(Wp(Z)), fm(Wm(Z))) end,
        El = el(F, Q, Pr), X = m(sg(Pr), sum([m([A, P0, M0]), m(B, a(m(P0, M1), m(P1, M0))), m([C, P1, M1])])), D = fun(G, W) -> dv(fun([V]) -> G(V) end, [W], 1) end,
        N = mg([env(ya(F(Q))), nm("Fp", D(fun fp/1, Wp(Q))), nm("Fm", D(fun fm/1, Wm(Q)))]),
        [row("(ncsc)", "equation of motion for F_+(" ++ [K] ++ "+) + F_-(" ++ [K] ++ "-), L = " ++ [Ch], E("nc_L" ++ [Ch], N), n(d(nth(I, El), X))) || {Ch, I} <- [{$0, 1}, {$1, 4}]]
    end || K <- "uv"]).

%%% the examples with one coordinate r. Dg = d_r g, Db = d_r B, Dp, Dm = the derivatives d_0 X +- d_1 X; the coordinate r has the index R
ncond(R, Dg, Db, Dp, Dm) ->
    J = lists:seq(1, length(Dp)), D = fun(A, X, P, Q) when A =:= R -> nth(Q, nth(P, X)); (_, _, _, _) -> f(0) end,
    [sum([m([a(sum([D(M, Dg, N, L), D(N, Dg, M, L), n(D(L, Dg, M, N))]), sum([D(L, Db, M, N), D(M, Db, N, L), D(N, Db, L, M)])), nth(M, Dp), nth(N, Dm)]) || M <- J, N <- J]) || L <- J].
quad(G, U, V) -> dot(U, mv(G, V)).
five(M, {X0, X1, R0, R1}) ->
    [Dz, Dm, Dr, Dq, Ds, Bq, Gz, Gm, Gr] = [maps:get(K, M) || K <- ["dgz", "dgm", "dgr", "dgq", "dgs", "dBq", "gz", "gm", "gr"]], Z = f(0),
    [C0, Cr, Ca] = ncond(2, [[Dz, Dm, Dq], [Dm, Dr, Ds], [Dq, Ds, f({1, 7})]], [[Z, Z, Bq], [Z, Z, Z], [n(Bq), Z, Z]], [a(X0, X1), a(R0, R1), Z], [s(X0, X1), s(R0, R1), Z]), G = [[Gz, Gm], [Gm, Gr]],
    [n(Cr), d(Ca, 2), d(C0, 2), a(quad(G, [X0, R0], [X0, R0]), quad(G, [X1, R1], [X1, R1])), quad(G, [X0, R0], [X1, R1])].
ve({X0, X1, R0, R1}) -> #{"xa" => X0, "xb" => X1, "ra" => R0, "rb" => R1}.
first(E) ->
    M = #{"dgz" => f({2, 3}), "dgm" => f({1, 5}), "dgr" => f({-3, 7}), "dgq" => f({4, 9}), "dgs" => f({1, 6}), "dBq" => f({5, 8}), "gz" => f({-7, 5}), "gm" => f({1, 4}), "gr" => f({9, 8})}, V = {f({3, 5}), f({1, 7}), f({2, 9}), f({5, 4})}, {_, _, R0, R1} = V,
    Eq = [row("S.2", "first example, equation " ++ integer_to_list(I), E("d" ++ integer_to_list(I), maps:merge(M, ve(V))), X) || {I, X} <- lists:zip([1, 2, 3, 4, 5], five(M, V))],
    %% (s01)
    Kc = E("s1c", M), M1 = M#{"gm" => f(0), "dgm" => f(0), "gr" => m(Kc, maps:get("gz", M)), "dgr" => m(Kc, maps:get("dgz", M))}, Xa = d(E("s1x", mg([M1, ve(V)])), maps:get("dBq", M1)), Vt = {Xa, f(1), R0, R1}, V1 = {Xa, d(E("s1l", ve(Vt)), E("s1r", ve(Vt))), R0, R1},
    %% (s02)
    Nc = maps:merge(M, #{"dgs" => m(maps:get("dgq", M), E("s2a", M)), "dgr" => E("s2b", M), "gr" => E("s2c", M)}), Ya = d(E("s2x", mg([Nc, ve(V)])), maps:get("dgz", Nc)), Vu = {Ya, f(1), R0, R1}, V2 = {Ya, d(E("s2l", ve(Vu)), E("s2r", ve(Vu))), R0, R1},
    %% (s03): the metric of X^0, r is a function times a constant one; the slopes of the null directions
    [Gz, Gm, Gr] = [maps:get(K, M) || K <- ["gz", "gm", "gr"]], Kk = f({2, 7}), Dc = r(s(sq(Gm), m(Gz, Gr))), [Sp, Sm] = [d(X, Gz) || X <- [a(n(Gm), Dc), s(n(Gm), Dc)]], [Rp, Rm] = [a(R0, R1), s(R0, R1)], V3 = {d(a(m(Sp, Rp), m(Sm, Rm)), 2), d(s(m(Sp, Rp), m(Sm, Rm)), 2), R0, R1},
    M3a = maps:merge(M, #{"dgz" => m(Kk, Gz), "dgm" => m(Kk, Gm), "dgr" => m(Kk, Gr)}), N3 = mg([M3a, ve(V3)]), S = E("s3d", N3), M3 = M3a#{"dgs" => d(E("s3a", N3), S)},
    Eq ++ [row("(s01)", "first example, the equations on solution 1", f(0), nz(five(M1, V1))), row("(s02)", "first example, the equations on solution 2", f(0), nz(five(Nc, V2))),
           row("(s03)", "first example, solution 3, second and last expression", d(E("s3b", N3), maps:get("dgm", M3)), S), row("(s03)", "first example, solution 3, third and last expression", d(E("s3c", N3), maps:get("dgr", M3)), S), row("(s03)", "first example, the equations on solution 3", f(0), nz(five(M3, V3)))].
second(E) ->
    [Gz, Go, Gr, Dz, Do, Dr] = [f(-2), f(3), f({11, 10}), f({9, 8}), f({6, 7}), f({-10, 9})], N = #{"gz" => Gz, "go" => Go, "gr" => Gr, "dgz" => Dz, "dgo" => Do, "dgr" => Dr}, F = E("f", N), H = E("h", N), {R0, R1} = {f({2, 9}), f({5, 4})}, Z = f(0),
    Di = fun(A, B, C) -> [[A, Z, Z], [Z, B, Z], [Z, Z, C]] end, G = Di(Gz, Go, Gr), O = Di(Z, Z, Z), Nf = #{"ff" => F, "hh" => H, "ra" => R0, "rb" => R1},
    [begin X0 = [m([P, F, R1]), m([Q, H, R1]), R0], X1 = [m([P, F, R0]), m([Q, H, R0]), R1],
        row("S.2", "second example, the equations on solution " ++ integer_to_list(I), f(0), nz([a(quad(G, X0, X0), quad(G, X1, X1)), quad(G, X0, X1) | ncond(3, Di(Dz, Do, Dr), O, add(X0, X1), add(X0, sc(-1, X1)))])) end || {I, P, Q} <- [{1, 1, 1}, {2, 1, -1}, {3, -1, 1}, {4, -1, -1}]] ++
    [cr("S.2", "(d_0 " ++ Sn ++ " d_1) X^" ++ Ix ++ " for the first of these solutions", E(K, Nf), X, fun(V) -> case Sn of "+" -> none; _ -> n(V) end end) || {K, Sn, Ix, X} <- [{"cfp", "+", "0", m(F, a(R1, R0))}, {"cfm", "-", "0", m(F, s(R1, R0))}, {"chp", "+", "1", m(H, a(R1, R0))}, {"chm", "-", "1", m(H, s(R1, R0))}]].

%%% momenta and boundary conditions
momenta(E) ->
    Y = pt(), {_, _, C, T, _} = Pr = pr0(), {X0, X1} = {x0(), x1()}, N = mg([env(Y), pn(Pr), xm(X0, X1)]), P = mom(0, Y, X0, X1, Pr), Xd = lists:sublist(X0, 3) ++ [f(0), f(0)], Nd = mg([N, xm(Xd, X1)]), Q = sc(d(-1, T), mom(1, Y, Xd, X1, Pr)), G = gmn(Y),
    [row("(gm)", "momentum P_" ++ [c(I)], E("gm_M" ++ [c(I)], N), nth(I, P)) || I <- [1, 4]] ++
    [cr("(mbcs)", "boundary term of the action for X^" ++ [c(I)] ++ ", d_0 X^a = 0", E("bc_M" ++ [c(I)], Nd), nth(I, Q), fun(V) -> a(V, m([sg(Pr), C, dot(ya(nth(I, G)), ya(X1))])) end) || I <- [1, 2]].
single(E, {_, _, _, T, _} = Pr) ->
    Y = pt(), Fp = lists:sublist(x0(), 3) ++ [f(0), f(0)], N = mg([env(Y), nm("Fp", Fp)]),
    [row("(bisbcs)", "boundary term for F_" ++ Sn ++ ", M = " ++ [c(I)], E("sb" ++ K ++ "_M" ++ [c(I)], N), m(d(n(S), T), nth(I, mom(1, Y, Fp, sc(S, Fp), Pr)))) || {K, Sn, S} <- [{"p", "+", 1}, {"m", "-", -1}], I <- [1, 2]].
%% the real part of a formula that is linear in ep = exp(-i th) and in ii = i
re(E, K, N, Th) -> V = fun(P, I) -> E(K, N#{"ep" => P, "ii" => f(I)}) end, {C, S} = {cs(Th), sn(Th)}, a(V(C, 0), s(V(S, 1), V(S, 0))).
az() -> [f({2, 3}), f({-1, 4}), f({3, 7})].
ak() -> [f({4, 5}), f({2, 9}), f({-1, 6})].
bk() -> [f({5, 7}), f({-3, 5})].
modes(E, {A, B, C, _, _} = Pr) ->
    Y = pt(), K = f(2), Sg = d(1, m(C, sg(Pr))), Ph = fun(T, S) -> m(K, s(T, d(m(B, S), C))) end,
    Fn = fun(G, Bp, Gb, Ex) -> N0 = mg([mats(G, Bp), mat("gB", Gb), nm("Az", az()), nm("Ak", ak()), pn(Pr), #{"Si" => Sg, "k" => K}]),
        fun([T, S]) -> N = N0#{"ta" => T, "ss" => S}, Th = Ph(T, S), [sum([E("tz_mu" ++ [c(I)], N), re(E, "tk_mu" ++ [c(I)], N, Th), m([nth(I, Ex), cs(Th), d(sn(m([K, Sg, S])), K)])]) || I <- [1, 2, 3]] ++ [re(E, "ta", N#{"Bs" => X}, Th) || X <- bk()] end end,
    Bc = fun(G, Bp, F, Q) -> X0 = dv(F, Q, 1), X1 = dv(F, Q, 2), add(sc(sg(Pr), mv(G, add(sc(B, X0), sc(C, X1)))), mv(Bp, X0)) end, Tau = f({3, 7}), Pi = bz:pi(), No = [f(0), f(0), f(0)],
    G = gmn(Y), Bp = bmn(Y), Gd = [[case (I < 4) =:= (J < 4) of true -> nth(J, nth(I, G)); false -> f(0) end || J <- ix()] || I <- ix()], Fd = Fn(Gd, Bp, mm(inv(Gd), Bp), No), Fg = Fn(G, Bp, mm(inv(G), Bp), No),
    Bb = fun(M) -> [lists:sublist(R, 3) || R <- lists:sublist(M, 3)] end, Gi = inv(Bb(G)), Gc = [R ++ [f(0), f(0)] || R <- mm(Gi, Bb(Bp))] ++ [lists:duplicate(5, f(0)) || _ <- [1, 2]], Fc = Fn(G, Bp, Gc, sc(-1, mv(Gi, [dot(ya(R), bk()) || R <- lists:sublist(G, 3)]))),
    Q = [f({2, 7}), f({3, 5})], D2 = fun(I, J) -> dv(fun(Z) -> dv(Fg, Z, I) end, Q, J) end,
    [row("(tes)", "boundary condition for g_mu a = 0, M = " ++ [c(I)] ++ ", sigma = " ++ Sn, f(0), nth(I, Bc(Gd, Bp, Fd, [Tau, S]))) || {Sn, S} <- [{"0", f(0)}, {"pi", Pi}], I <- [1, 2]] ++
    [row("(tes)", "boundary condition for g_mu a /= 0, M = " ++ [c(I)], n(nth(I, Bc(G, Bp, Fg, [Tau, Pi]))), f(0), n(nth(I, Bc(G, Bp, Fc, [Tau, Pi])))) || I <- [1, 2]] ++
    [row("(tes)", "X^a - q^a at sigma = pi, a = 1", f(0), nth(4, Fg([Tau, Pi]))), row("(tes)", "wave equation for X^0 and X^1", f(0), nz([nth(I, add(sc(A, D2(1, 1)), add(sc(m(2, B), D2(1, 2)), sc(C, D2(2, 2))))) || I <- [1, 4]]))].
expansion(E, {_, B, C, _, _} = Pr) ->
    K = f(2), {T, S} = {f({2, 7}), f({3, 5})}, Sg = d(1, m(C, sg(Pr))), {Aq, Bq, Ar, Br} = {f({2, 3}), f({1, 5}), f({4, 7}), f({-3, 8})}, N = mg([pn(Pr), #{"ta" => T, "ss" => S, "k" => K, "Si" => Sg}]), [Sp, Sm] = [E(X, pv(Pr)) || X <- ["sgp", "sgm"]],
    Al = fun(U, V, Si) -> {d(case Si of 1 -> a(U, V); _ -> s(U, V) end, 2), f(0)} end, Zm = sum([E("xz", N#{"Si" => X, "Aq" => element(1, Al(Aq, Bq, I))}) || {X, I} <- [{Sp, 1}, {Sm, -1}]]),
    Os = sum([m(sn(m(K, a(T, m(X, S)))), E("xk", N#{"ii" => f(1), "Ar" => element(1, Al(Ar, Br, I))})) || {X, I} <- [{Sp, 1}, {Sm, -1}]]),
    [row("(ncsfr)", "the part linear in tau and sigma", E("fz", N#{"Aq" => Aq, "Bq" => Bq}), Zm), row("(ncsfr)", "the oscillators with number k, real part", re(E, "fk", N#{"Ar" => Ar, "Br" => Br}, m(K, s(T, d(m(B, S), C)))), Os),
     row("(tes)", "the number Sigma by Sigma_+ - Sigma_-", Sg, d(s(Sp, Sm), 2))].
example(E) ->
    Aa = f({3, 2}), Bf = fun(X) -> E("bB", #{"a" => Aa, "b" => f({1, 3}), "gs" => f(X)}) end, Gz = E("ba", #{"a" => Aa}), Db = s(Bf(1), Bf(0)), M0 = #{"dgs" => f(1), "dBq" => Db}, K = f(3), Ar = f({4, 7}), Q = [f({2, 7}), f({3, 5})],
    X = fun(Nm) -> fun([T, S]) -> [re(E, Nm, #{"k" => K, "ta" => T, "ss" => S, "Ar" => Ar, "a" => Aa}, m(K, T))] end end, D = fun(Nm, P, I) -> hd(dv(X(Nm), P, I)) end, [X0, X1, R0, R1] = [D("g0", Q, 1), D("g0", Q, 2), D("g1", Q, 1), D("g1", Q, 2)],
    [G, Dg, Dq, Ds] = [f({7, 5}), f({2, 9}), f({4, 9}), f({1, 6})], M = #{"dgz" => m(Dg, Gz), "dgm" => f(0), "dgr" => Dg, "dgq" => Dq, "dgs" => Ds, "dBq" => m(Db, Ds), "gz" => m(G, Gz), "gm" => f(0), "gr" => G},
    [row("(bs)", "the first condition of the example on the background", d(1, Gz), E("s1c", M0)), row("(ses)", "a d_0 X^0 on the last solution", m(Aa, X0), R1), row("(ses)", "a d_1 X^0 on the last solution", m(Aa, X1), R0),
     row("S.2", "the five equations on the last solution", f(0), nz(five(M, {X0, X1, R0, R1}))), row("S.2", "its boundary conditions at sigma = pi", f(0), nz([D("g0", [hd(Q), bz:pi()], 2) | (X("g1"))([hd(Q), bz:pi()])]))].

%%% the constraints as functions of P and X' at the point Y; const: the field B' without derivatives
tn() -> f({3, 8}).
nums(Y) -> nums(Y, gen).
nums(Y, Md) ->
    T = tn(), G = gmn(Y), Bp = case Md of gen -> bmn(Y); const -> bmn(pt()) end, Gi = inv(G), Gl = gammas(Y), Bt = bten(Y), Tt = fun(K, M, L) -> [[maps:get(K ++ [$_, c(L), c(I), c(J)], M) || J <- ix()] || I <- ix()] end,
    Up = fun(P, Q) -> mv(Gi, add(P, sc(n(T), mv(Bp, Q)))) end,
    fun(i0) -> fun(P, Q) -> U = Up(P, Q), a(quad(G, U, U), m(sq(T), quad(G, Q, Q))) end;
       (i1) -> fun(P, Q) -> dot(P, Q) end;
       (L) -> A = Tt("Gl", Gl, L), H = case Md of gen -> Tt("Hh", Bt, L); const -> ms(0, one()) end, fun(P, Q) -> U = Up(P, Q), sum([quad(A, U, U), n(m(sq(T), quad(A, Q, Q))), n(m(T, quad(H, U, Q)))]) end
    end.
%% I_J = K P P + S P X' + R X' X', from the values on the basis
ksr(F) ->
    O = lists:duplicate(5, f(0)), B = one(), [Kd, Rd] = [[case Z of k -> F(V, O); r -> F(O, V) end || V <- B] || Z <- [k, r]],
    Of = fun(H, Dd) -> [[case I =:= J of true -> nth(I, Dd); false -> d(sum([H(add(nth(I, B), nth(J, B))), n(nth(I, Dd)), n(nth(J, Dd))]), 2) end || J <- ix()] || I <- ix()] end,
    {Of(fun(V) -> F(V, O) end, Kd), [[sum([F(nth(I, B), nth(J, B)), n(nth(I, Kd)), n(nth(J, Rd))]) || J <- ix()] || I <- ix()], Of(fun(V) -> F(O, V) end, Rd)}.
pp() -> [f({2, 5}), f({-3, 4}), f({1, 6}), f({5, 9}), f({2, 7})].
dp({K, S, _}, P, Q) -> add(sc(2, mv(K, P)), mv(S, Q)).
dq({_, S, R}, P, Q) -> add(mv(tr(S), P), sc(2, mv(R, Q))).
constraints(E) ->
    Y = pt(), T = tn(), {X0, X1} = {x0(), x1()}, Cg = kk(f(-1), f(0), f(1), T), N0 = env(Y), {Lz, L1} = {f({2, 3}), f({3, 10})}, Bp = bmn(Y),
    %% the Lagrangian with multipliers, P from it; the equations of motion at vanishing second derivatives in conformal gauge
    La = fun(A, B, X) -> D = add(X, sc(n(B), X1)), sum([d(gg(Y, D, D), m(4, A)), n(m([A, sq(T), gg(Y, X1, X1)])), m(T, quad(Bp, X, X1))]) end, P = [half(fun(H) -> La(Lz, L1, add(X0, sc(H, e(I, 5)))) end) || I <- ix()], N = mg([N0, nm("Pm", P), xm(X0, X1), #{"T" => T}]),
    At = fun(V, H) -> add(Y, sc(H, ya(V))) end, Pc = mom(0, Y, X0, X1, Cg), El = add([df(fun(H) -> a(nth(I, mom(0, At(X0, H), X0, X1, Cg)), nth(I, mom(1, At(X1, H), X0, X1, Cg))) end) || I <- ix()], sc(-1, dx(Y, X0, X1, Cg))),
    I1 = n(df(fun(H) -> La(Lz, a(L1, H), X0) end)), Nc = N#{"Pm_0" => hd(Pc)}, Nd = mg([Nc, nm("Pm", Pc)]),
    [row("(c0)", "I_0 by varying lambda^0", E("I0", N), n(df(fun(H) -> La(a(Lz, H), L1, X0) end))), row("(c1)", "I_1 by varying lambda^1, first form", E("I1", N), I1), row("(c1)", "I_1 by varying lambda^1, second form", E("I1b", N), I1)] ++
    [row("(cL)", "I_L by the equation of motion, L = " ++ [Ch], E("IL_L" ++ [Ch], Nd), m(T, nth(I, El))) || {Ch, I} <- [{$0, 1}, {$1, 4}]].

%%% the brackets: J_1 = L = 1 (the coordinate x^1), J_2 = L = 0. {int e A, int h B}: e h' (A_X'.B_P + A_P.B_X') + e h (A_X.B_P - A_P.B_X + A_X'.(B_P)' + A_P.(B_X')')
%% the path: X(t) with X' = x1(), X'' and P(t)
xs(T) -> add(pt(), add(sc(T, ya(x1())), sc(d(sq(T), 2), ya(v0())))).
qs(T) -> add(x1(), sc(T, v0())).
ps(T) -> add(pp(), sc(T, x0())).
kmaps(K, {A, B, C}) -> mg([mat([$K | K], A), mat([$S | K], B), mat([$R | K], C)]).
dksr(J) -> lists:foldl(fun(I, {A, B, C}) -> Z = ms(0, one()), {P, Q, S} = case I < 4 of true -> {Z, Z, Z}; false -> {U, V, W} = ksr((nums(add(pt(), sc(h(), e(I - 3, 2)))))(J)), {U1, V1, W1} = ksr((nums(add(pt(), sc(n(h()), e(I - 3, 2)))))(J)),
    H = d(1, m(2, h())), {ms(H, ma(U, ms(-1, U1))), ms(H, ma(V, ms(-1, V1))), ms(H, ma(W, ms(-1, W1)))} end, {A ++ [P], B ++ [Q], C ++ [S]} end, {[], [], []}, ix()).
h() -> pq_mp:ldexp({mp, 1, 0}, -100).
%% d/dt of a list along the path
dt(F) -> [d(s(X, Y), m(2, h())) || {X, Y} <- lists:zip(F(h()), F(n(h())))].
brackets(E) ->
    {P, Q} = {pp(), x1()}, [{K1, S1, R1} = A, {K2, S2, R2} = B] = [ksr((nums(pt()))(J)) || J <- [4, 1]], {D1, D2, D3} = dksr(4), {M, Nn} = {dp(A, P, Q), dq(A, P, Q)}, T = tn(), Z = ksr((nums(pt()))(i0)), {Mo, No} = {dp(Z, P, Q), dq(Z, P, Q)},
    N = mg([env(pt()), kmaps("j", A), kmaps("l", B), ten("dKj", D1), ten("dSj", D2), ten("dRj", D3), nm("Pm", P), xm(x0(), Q), nm("Mj", M), nm("Nj", Nn), #{"T" => T}]), F = (nums(pt()))(4), At = fun(G) -> fun(X) -> G(ksr((nums(xs(X)))(4))) end end,
    Nu = fun(G, I) -> half(fun(H) -> G(H, I) end) end, Fp = fun(H, I) -> F(add(P, sc(H, e(I, 5))), Q) end, Fq = fun(H, I) -> F(P, add(Q, sc(H, e(I, 5)))) end, Ds = dt(At(fun({_, S, _}) -> hd(S) end)), Dr = dt(At(fun({_, _, R}) -> hd(R) end)), Dk = dt(At(fun({K, _, _}) -> hd(K) end)), Dt = dt(At(fun({_, S, _}) -> hd(tr(S)) end)),
    Ax = fun(H) -> C = ksr((nums(add(pt(), sc(H, e(1, 2)))))(4)), {hd(dp(C, P, Q)), hd(dq(C, P, Q))} end,
    [row("S.3", "I_J by K_J, S_J, R_J", E("IJ", N), F(P, Q)), row("S.3", "I_J by M_J and N_J", E("IM", N), F(P, Q))] ++
    [row("S.3", "M^" ++ [c(I)] ++ "_J = dI_J/dP", E("MJ_S" ++ [c(I)], N), Nu(Fp, I)) || I <- [1, 4]] ++ [row("S.3", "N_J" ++ [c(I)] ++ " = dI_J/dX'", E("NJ_S" ++ [c(I)], N), Nu(Fq, I)) || I <- [1, 4]] ++
    lists:append([[row("S.3", "bracket of M^" ++ [Ca] ++ "_J1 and M^" ++ [Cb] ++ "_J2: derivative of delta", m(2, E("MM" ++ V, N)), m(2, a(dot(nth(I, S1), nth(J, K2)), dot(nth(J, S2), nth(I, K1))))),
        row("S.3", "bracket of N_J1" ++ [Ca] ++ " and N_J2" ++ [Cb] ++ ": derivative of delta", m(2, E("NN" ++ V, N)), m(2, a(dot(nth(I, R1), nth(J, tr(S2))), dot(nth(J, R2), nth(I, tr(S1)))))),
        row("S.3", "bracket of M^" ++ [Ca] ++ "_J1 and N_J2" ++ [Cb] ++ ": derivative of delta", m(2, E("MN" ++ V, N)), a(dot(nth(I, S1), nth(J, tr(S2))), m(4, dot(nth(I, K1), nth(J, R2)))))] || {V, I, J, Ca, Cb} <- [{"M0K1", 1, 4, $0, $1}, {"M1K2", 4, 5, $1, $2}]]) ++
    [row("S.3", "bracket of M^0_J and P_1, derivative of delta", E("APd", N), nth(4, hd(S1))), row("S.3", "bracket of M^0_J and P_1, delta", E("APc", N), s(df(fun(H) -> element(1, Ax(H)) end), nth(4, Ds))),
     row("S.3", "bracket of N_J0 and P_1, derivative of delta", E("BPd", N), m(2, nth(4, hd(R1)))), row("S.3", "bracket of N_J0 and P_1, delta", E("BPc", N), s(df(fun(H) -> element(2, Ax(H)) end), m(2, nth(4, Dr)))),
     row("S.3", "bracket of M^0_J and X'^1, derivative of delta", E("AXd", N), m(2, nth(4, hd(K1)))), row("S.3", "bracket of M^0_J and X'^1, delta", E("AXc", N), m(-2, nth(4, Dk))),
     row("S.3", "bracket of N_J0 and X'^1, derivative of delta", E("BXd", N), nth(1, nth(4, S1))), row("S.3", "bracket of N_J0 and X'^1, delta", E("BXc", N), n(nth(4, Dt)))] ++
    [row("S.3", "M^" ++ [c(I)] ++ "_0", E("Mz_M" ++ [c(I)], N), nth(I, Mo)) || I <- [1, 4]] ++ [row("S.3", "N_0" ++ [c(I)], E("Nz_M" ++ [c(I)], N), nth(I, No)) || I <- [1, 4]].
%% the coefficient of e h' and that of e h
coef(A, B) ->
    P = pp(), Q = x1(), Km = fun(J, T) -> C = ksr((nums(xs(T)))(J)), {dp(C, ps(T), qs(T)), dq(C, ps(T), qs(T))} end, {Ma, Na} = Km(A, f(0)), {Mb, Nb} = Km(B, f(0)), Dm = dt(fun(T) -> element(1, Km(B, T)) end), Dn = dt(fun(T) -> element(2, Km(B, T)) end),
    X = fun(J) -> [f(0), f(0), f(0) | [df(fun(H) -> ((nums(add(pt(), sc(H, e(I, 2)))))(J))(P, Q) end) || I <- [1, 2]]] end, {a(dot(Na, Mb), dot(Ma, Nb)), sum([dot(X(A), Mb), n(dot(Ma, X(B))), dot(Na, Dm), dot(Ma, Dn)])}.
virasoro(E, Two) ->
    T = tn(), I = fun(J, C) -> fun(Z) -> m(C, ((nums(xs(Z)))(J))(ps(Z), qs(Z))) end end, Fl = m(4, sq(T)), _ = E,
    R = fun(Nm, A, B, F) -> {P, C} = coef(A, B), [row("(va)", Nm ++ ", derivative of delta", m(2, F(f(0))), P), row("(va)", Nm ++ ", delta", df(F), C)] end,
    R("bracket of I_0 and I_0", i0, i0, I(i1, Fl)) ++ R("bracket of I_1 and I_1", i1, i1, I(i1, 1)) ++ R("bracket of I_0 and I_1", i0, i1, I(i0, 1)) ++
    [begin {_, C1} = coef(4, 1), {_, C2} = coef(1, 4), row("(pba)", "the part with delta is antisymmetric in J_1, J_2", s(C1, d(dW(4, 1), 2)), n(s(C2, d(dW(1, 4), 2)))) end] ++
    case Two of true -> [setelement(1, Q, "S.3") || Q <- R("bracket of I_1 and I_L, L = 1", i1, 4, I(4, 1))]; false -> [] end.
%% the derivative along the path of A_X'.B_P + A_P.B_X'
dW(A, B) -> hd(dt(fun(T) -> [Ca, Cb] = [ksr((nums(xs(T)))(J)) || J <- [A, B]], {P, Q} = {ps(T), qs(T)}, [a(dot(dq(Ca, P, Q), dp(Cb, P, Q)), dot(dp(Ca, P, Q), dq(Cb, P, Q)))] end)).

%%% the first paper: strings with the ansatz C w + y(tau), by strings_d.erl
particle(E, true) ->
    Y = pt(), {_, L1, W, _} = Pr = strings_d:sp(), V = v0(), C = cp(), D = add(strings_d:x0(V, Pr), sc(n(L1), C)), N = mg([env(Y), tens(Y), nm("Yd", V), nm("Cp", C), #{"lz" => f({2, 3}), "T" => f({3, 8}), "Apm" => W}]), G2 = gg(Y, D, C),
    [row("(tc1')", "first constraint, minus a multiple of the second", E("t1", N), sum([gg(Y, D, D), m(sq(W), gg(Y, C, C)), m([-2, W, G2])])), row("(tc2)", "second constraint on the ansatz", E("t2", N), G2)] ++
    [R || R <- strings_d:two(fun([$B, X | T] = K, M) when [X | T] =:= "tau"; X =:= $X; [X | T] =:= "em_L0"; [X | T] =:= "em_L1"; [X | T] =:= "er_L0"; [X | T] =:= "er_L1" -> _ = {K, M}, f(1); (K, M) -> E(K, M) end, "B", Pr, {"skip", "S.2", "(cmB)", "(emaB)", "(emaB)", "skip"}, ""), element(1, R) =/= "skip"] ++
    [setelement(1, R, "S.2") || R <- probe_strings:diagonal(fun("emat_a1", M) -> E("sep", M) end)].

%%% the second paper: the action by the Hamiltonian; lambda^0, lambda^1, lambda^L
lp() -> {f({2, 3}), f({3, 10})}.
ll() -> [f({1, 5}), f({-1, 7}), f({1, 9}), f({1, 6}), f({-1, 8})].
lm(T) -> {Lz, L1} = lp(), #{"lz" => Lz, "la_1" => L1, "lo" => L1, "T" => T}.
%% H = l0 I_0 + l^L I_L = P K P + P S X' + X' R X'
hl(Y, Md, Li) -> {Lz, _} = lp(), F = nums(Y, Md), L = [{Lz, ksr(F(i0))} | [{C, ksr(F(I))} || {I, C} <- lists:zip(ix(), Li)]], lists:foldl(fun({C, {A, B, D}}, {P, Q, R}) -> {ma(P, ms(C, A)), ma(Q, ms(C, B)), ma(R, ms(C, D))} end, {ms(0, one()), ms(0, one()), ms(0, one())}, L).
%% L = 1/4 (D - S X') K^-1 (D - S X') - X' R X', D = X0 - l1 X1: {K^-1, S, R}
lq(Y, Md, Li) -> {K, S, R} = hl(Y, Md, Li), {inv(K), S, R}.
lv({Ki, S, R}, X0, X1) -> {_, L1} = lp(), U = add(add(X0, sc(n(L1), X1)), sc(-1, mv(S, X1))), s(d(quad(Ki, U, U), 4), quad(R, X1, X1)).
pl({Ki, S, _}, X0, X1) -> {_, L1} = lp(), U = add(add(X0, sc(n(L1), X1)), sc(-1, mv(S, X1))), sc({1, 2}, mv(Ki, U)).
%% 2 l0 times the Euler-Lagrange expression of fields F at Q
elh(F, Q, Md, Li) ->
    {Lz, L1} = lp(), Pt = fun(Z) -> X0 = dv(F, Z, 1), X1 = dv(F, Z, 2), {Ki, S, R} = C = lq(ya(F(Z)), Md, Li), P = pl(C, X0, X1), _ = Ki, {P, add(sc(n(L1), P), sc(-1, add(mv(tr(S), P), sc(2, mv(R, X1)))))} end,
    X0 = dv(F, Q, 1), X1 = dv(F, Q, 2), Y = ya(F(Q)), Dx = [f(0), f(0), f(0) | [df(fun(H) -> lv(lq(add(Y, sc(H, e(I, 2))), Md, Li), X0, X1) end) || I <- [1, 2]]],
    sc(m(2, Lz), add(add(dv(fun(Z) -> element(1, Pt(Z)) end, Q, 1), dv(fun(Z) -> element(2, Pt(Z)) end, Q, 2)), sc(-1, Dx))).
second_d(F, Q) -> {_, L1} = lp(), D = fun(I, J) -> dv(fun(Z) -> dv(F, Z, I) end, Q, J) end, {D(2, 2), add(D(1, 1), add(sc(m(-2, L1), D(1, 2)), sc(sq(L1), D(2, 2)))), add(D(1, 2), sc(n(L1), D(2, 2)))}.
hamilton(E) ->
    Y = pt(), {Lz, L1} = lp(), T = tn(), {X0, X1} = {x0(), x1()}, D = add(X0, sc(n(L1), X1)), O = lists:duplicate(5, f(0)), C = lq(Y, gen, O), P = pl(C, X0, X1), F = nums(Y), N = mg([env(Y), lm(T), nm("Pm", P), nm("Dx", D), xm(X0, X1)]), {K, S, _} = hl(Y, gen, O), Pg = pp(),
    Hp = add(sc(2, mv(K, Pg)), mv(S, X1)), _ = Lz,
    [row("S.3", "Hamiltonian equation of motion, M = " ++ [c(I)], E("hz_M" ++ [c(I)], mg([N, nm("Pm", Pg)])), nth(I, Hp)) || I <- [1, 4]] ++ [row("(sM)", "momentum P_" ++ [c(I)], E("sM_M" ++ [c(I)], N), nth(I, P)) || I <- [1, 4]] ++
    [row("(c0x)", "I_0 at these momenta", E("c0x", N), (F(i0))(P, X1)), row("(c1x)", "I_1 at these momenta", E("c1x", N), dot(P, X1)), row("(ll)", "Lagrangian", E("ll", N), lv(C, X0, X1))].
lagrange(E) ->
    {Lz, L1} = lp(), T = tn(), Q = [f({1, 2}), f({2, 3})], F = fun probe_strings:fld/1, X0 = dv(F, Q, 1), X1 = dv(F, Q, 2), {Xq, Dq, _} = second_d(F, Q), N = mg([env(ya(F(Q))), lm(T), nm("Dx", add(X0, sc(n(L1), X1))), xm(X0, X1), nm("Xq", Xq), nm("Dq", Dq)]), El = elh(F, Q, gen, lists:duplicate(5, f(0))),
    W = sq(m([2, Lz, T])), G = pv(kk(f(-1), L1, s(W, sq(L1)), T)),
    [row("(emlg)", "Euler-Lagrange equation, L = " ++ [c(I)], E("eg_L" ++ [c(I)], N), nth(I, El)) || I <- [1, 4]] ++ [row("S.3", "the coefficient of sigma in v^lambda_" ++ Sn, E("vl" ++ K, (lm(T))#{"s" => f(1)}), E("sg" ++ K, G)) || {K, Sn} <- [{"p", "+"}, {"m", "-"}]].
%% the fields of the deformed action at Y: M, its inverse, A by the momenta, A - B' and Delta as printed and by the Lagrangian
flds(Y, Md) ->
    {Lz, _} = lp(), T = tn(), {K, S, _} = hl(Y, Md, ll()), G = gmn(Y), Bp = case Md of gen -> bmn(Y); const -> bmn(pt()) end, Mi = ms(d(1, Lz), K), M = inv(Mi), A = ms(n(d(1, m([2, Lz, T]))), mm(M, S)), C = ma(A, ms(-1, Bp)),
    {M, Mi, A, C, ma(ms(2, G), ms(-1, mm(ma(G, C), mm(Mi, ma(G, ms(-1, C)))))), ma(ms(2, G), ms(-1, ma(mm(G, mm(Mi, G)), mm(tr(C), mm(Mi, C)))))}.
der(F) -> Z = ms(0, one()), [Z, Z, Z | [ms(d(1, m(2, h())), ma(F(add([f(0), f(0)], sc(h(), e(I, 2)))), ms(-1, F(sc(n(h()), e(I, 2)))))) || I <- [1, 2]]].
chr(D) -> G = fun(K, M, N) -> nth(N, nth(M, nth(K, D))) end, [[[d(sum([G(M, N, L), G(N, M, L), n(G(L, M, N))]), 2) || N <- ix()] || M <- ix()] || L <- ix()].
cyc(D) -> G = fun(K, M, N) -> nth(N, nth(M, nth(K, D))) end, [[[sum([G(L, M, N), G(M, N, L), G(N, L, M)]) || N <- ix()] || M <- ix()] || L <- ix()].
part(S, A) -> ms({1, 2}, ma(A, ms(S, tr(A)))).
deformed(E, Md) ->
    Y = pt(), {Lz, L1} = lp(), T = tn(), {X0, X1} = {x0(), x1()}, D = add(X0, sc(n(L1), X1)), Cq = lq(Y, Md, ll()), P = pl(Cq, X0, X1), {M, Mi, A, C, Dp, Dc} = flds(Y, Md), F = nums(Y, Md), Bp = bmn(Y), Nm = case Md of gen -> ""; const -> ", constant B" end,
    Ev = fun(Z) -> G = gmn(Z), B0 = env(Z), case Md of gen -> B0; const -> mg([B0, mats(G, bmn(pt())), maps:from_list([{"Hh_" ++ [c(I), c(J), c(K)], f(0)} || I <- ix(), J <- ix(), K <- ix()])]) end end,
    Df = fun({Ma, Mv, Aa, Cc, Dd, _}) -> mg([mat("Mm", Ma), mat("Mi", Mv), mat("Aj", Aa), mat("AB", Cc), mat("Dl", Dd)]) end, N = mg([Ev(Y), Df({M, Mi, A, C, Dp, Dc}), lm(T), nm("Ll", ll()), nm("Pm", P), nm("Dx", D), xm(X0, X1)]), Nx = mg([N, xm(D, X1)]),
    {K, S, _} = hl(Y, Md, ll()), Pg = pp(), Gi = inv(gmn(Y)), G = gmn(Y), Cx = mv(C, X1), Cq1 = fun(V) -> mv(tr(C), V) end, Gl4 = [[maps:get("Gl_1" ++ [c(I), c(J)], N) || J <- ix()] || I <- ix()], Hh4 = [[maps:get("Hh_1" ++ [c(I), c(J)], N) || J <- ix()] || I <- ix()],
    Fix = fun(_, V) when Md =:= const -> _ = V, none; (_, V) -> V() end, Wv = mv(Gi, add(mv(Gl4, mv(Gi, Cx)), sc(-1, mv(Hh4, X1)))), T2 = sq(T),
    Ro = fun(Tg, Tx, V, Rf, Co) -> row(Tg, Tx ++ Nm, V, Rf, Fix(V, Co)) end,
    Gen = case Md of
        gen -> [row("S.3", "Hamiltonian equation with lambda^L, M = " ++ [c(I)], E("hd_M" ++ [c(I)], mg([N, nm("Pm", Pg)])), nth(I, add(sc(2, mv(K, Pg)), mv(S, X1)))) || I <- [1, 4]] ++ [row("(dg)", "inverse of the matrix M, indices " ++ [c(I), $,, $  , c(J)], E("Mi_M" ++ [c(I), $N, c(J)], N), nth(J, nth(I, Mi))) || {I, J} <- [{1, 1}, {1, 4}, {4, 5}]] ++
               [row("(sMN)", "momentum P_" ++ [c(I)], E("PN_M" ++ [c(I)], N), nth(I, P)) || I <- [1, 4]] ++ [row("(db)", "the field A, indices " ++ [c(I), $,, $  , c(J)], E("A_M" ++ [c(I), $N, c(J)], N), nth(J, nth(I, A))) || {I, J} <- [{1, 2}, {2, 1}, {4, 5}]] ++
               [row("(db)", "A_03 + A_30, for an antisymmetric field zero", f(0), a(nth(2, hd(A)), hd(nth(2, A))))];
        const -> [row("(llN)", "Delta, indices 0, 1, by the Lagrangian" ++ Nm, E("Dl", N), nth(4, hd(Dc)))]
    end,
    I0 = Ro("(c0xN)", "I_0 at these momenta", E("c0N", N), (F(i0))(P, X1), fun() -> sum([E("c0N", Nx), n(m(T2, quad(mm(ma(G, C), mm(Gi, ma(G, ms(-1, C)))), X1, X1))), m(T2, a(quad(G, X1, X1), quad(Gi, Cx, Cx)))]) end),
    I1 = Ro("(c1xN)", "I_1 at these momenta", E("c1N", N), dot(P, X1), fun() -> a(E("c1N", N), m(T, quad(A, X1, X1))) end),
    Il = Ro("(cLxN)", "I_L at these momenta, L = 1", E("cLN", N), (F(4))(P, X1), fun() -> sum([E("cLN", Nx), m(T2, dot(Cq1(X1), Wv)), m(T2, dot(Cx, Wv))]) end),
    La = Ro("(llN)", "Lagrangian", E("llN", N), lv(Cq, X0, X1), fun() -> sum([E("llN", Nx), m([Lz, T2, quad(Dp, X1, X1)]), n(m([Lz, T2, quad(Dc, X1, X1)]))]) end), _ = Bp,
    %% the equations of motion on a field, and on X_+ + X_-
    Eq = fun(Fl, Q) ->
        Yf = ya(Fl(Q)), U0 = dv(Fl, Q, 1), U1 = dv(Fl, Q, 2), Du = add(U0, sc(n(L1), U1)), {Xq, Dq, Dm} = second_d(Fl, Q), At = fun(I) -> der(fun(V) -> element(I, flds(add(Yf, V), Md)) end) end, Fs = {_, _, Af, _, _, Dt} = flds(Yf, Md), {Dm1, Da, Dd, Dx} = {At(1), At(3), At(5), At(6)},
        Nf = mg([Ev(Yf), Df(Fs), lm(T), nm("Dx", Du), xm(U0, U1), nm("Xq", Xq), nm("Dq", Dq), ten("GM", chr(Dm1)), ten("GD", chr(Dd)), ten("HA", cyc(Da))]),
        Nc = mg([Nf, mat("Dl", Dt), ten("GD", chr(Dx)), ten("HA", cyc([part(-1, X) || X <- Da]))]), Gs = chr([part(1, X) || X <- Da]), Ex = [m([4, Lz, T, a(dot(nth(L, part(1, Af)), Dm), quad(nth(L, Gs), Du, U1))]) || L <- ix()], {Nf, Nc, Ex, elh(Fl, Q, Md, ll())} end,
    Q0 = [f({1, 2}), f({2, 3})], {Nf, Nc, Ex, El} = Eq(fun probe_strings:fld/1, Q0),
    W = m([2, Lz, T]), {Wp, Wm} = {fun([A1, B1]) -> a(A1, d(B1, a(L1, W))) end, fun([A1, B1]) -> a(A1, d(B1, s(L1, W))) end}, {_, Nh, Ey, Eh} = Eq(fun(Z) -> add(fp(Wp(Z)), fm(Wm(Z))) end, Q0), Fc = d(sq(s(sq(L1), sq(W))), sq(W)),
    Dv = fun(Fn, V) -> dv(fun([Z]) -> Fn(Z) end, [V], 1) end, Dw = fun(Fn, V) -> dv(fun([Z]) -> Dv(Fn, Z) end, [V], 1) end, {Vp, Vm} = {Wp(Q0), Wm(Q0)}, {Np, _, _, _} = Eq(fun(Z) -> add(fp(Wp(Z)), fm(Wm(Z))) end, Q0),
    Nn = mg([Np, nm("Fp", Dv(fun fp/1, Vp)), nm("Fm", Dv(fun fm/1, Vm)), nm("Fq", Dw(fun fp/1, Vp)), nm("Fr", Dw(fun fm/1, Vm))]),
    Gen ++ [I0, I1, Il, La] ++ [Ro("(emlgN)", "Euler-Lagrange equation, L = " ++ [c(I)], E("en_L" ++ [c(I)], Nf), nth(I, El), fun() -> a(E("en_L" ++ [c(I)], Nc), nth(I, Ex)) end) || I <- [1, 4]] ++
    [Ro("(ncscN)", "the same for X_+ + X_-, L = " ++ [c(I)], E("nn_L" ++ [c(I)], Nn), m(Fc, nth(I, Eh)), fun() -> m(Fc, a(E("en_L" ++ [c(I)], Nh), nth(I, Ey))) end) || I <- [1, 4]].
