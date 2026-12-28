%% The review "Null p-branes", hep-th/0011032. Sections 4, 5 and 6 repeat hep-th/9711136, 9904208 and 9901160 (extract.py finds the same formulas): the programs nullquant, null_branes and
%% superbranes run on the formulas of this paper. New here: Sections 2 and 3, the review of the actions, algebras, solutions and critical dimensions of other authors. References: one induced metric of a
%% membrane in a generic background, its Lagrangians and their Legendre transforms by differences; graded Poisson brackets in superalg.erl; mode sums; the Ricci tensor of the universe from its metric.
-module(review_branes).
-export([ids/0, run/2, parts/1]).
-import(bz, [f/1, a/2, s/2, m/2, m/1, sum/1, d/2, r/1, n/1, sq/1, ip/2, pw/2, ex/1, pi/0, row/4, row/5]).
-import(m2_branes, [gmn/1, add/2, sc/2, e/2, df/1, half/1]).
-import(probe_strings, [gg/3, up/2]).
ids() -> ["hep-th/0011032"].
run(Id, Dir) -> bz:table(Id, "Null p-branes", lists:append([J || {_, J} <- parts(Dir)])).
parts(Dir) ->
    T = bz:load(Dir, "hep-th_0011032"), Get = fun(P, K) -> case [maps:get(Q ++ K, T) || Q <- [P, "a.", "b.", "n."], maps:is_key(Q ++ K, T)] of [X | _] -> X; [] -> 0 end end,
    Es = fun(P) -> fun(K, N) -> superalg:ev(Get(P, K), N) end end, En = fun(P) -> fun(K, N) -> bz:ev(Get(P, K), N) end end, En5 = En("n."), Er = En("r."), Eg = Es("r."), Tn = fun(_, "") -> "S.5"; (_, L) -> L end,
    Map = fun(F, Js) -> [fun() -> [setelement(1, R, F(element(1, R))) || R <- bz:rows(J()), F(element(1, R)) =/= skip] end || J <- Js] end, Gr = fun(F) -> fun() -> put(sg, 1), F(Eg) end end,
    [{"review", [fun() -> F(Er) end || F <- [fun tension/1, fun conformal/1, fun split/1, fun lightcone/1, fun multipliers/1, fun central/1, fun universe/1, fun canonical/1, fun field/1]] ++ [Gr(F) || F <- [fun algebra/1, fun gauge/1, fun modes/1, fun spinor/1]]},
     {"quant", Map(fun("S.2") -> "S.4.1"; ("(3)") -> "S.4.1"; ("(5)") -> "(975)"; ("(8)") -> "(978)"; ("(9)") -> "(979)"; ("S.3") -> "S.4.2"; ("App.") -> "App. A"; (_) -> skip end, [fun() -> [R || R <- bz:rows(J()), string:find(element(2, R), "psi_") =:= nomatch] end || J <- nullquant:jobs(Es("q."))])},
     {"curved", Map(fun("(a)") -> "(cba)"; ("(L)") -> "(cbL)"; ("(eqx)") -> "(cbeqx)"; ("(Tx1)") -> "(cbTx1)"; ("S." ++ _) -> "S.5"; (X) -> X end,
        [fun() -> null_branes:general(En5, Tn, "hep-th/9904208") end, fun() -> null_branes:algebra(En5, Tn) end, fun() -> null_branes:axis(En5) end] ++ [fun() -> null_branes:example(En5, K) end || K <- ["m", "d", "s", "t", "k"]])},
     {"super", Map(fun("(diff)") -> "(cbdiff)"; ("S." ++ _) -> "S.6"; ("App" ++ _) -> "App. B"; (X) -> X end, superbranes:jobs("hep-th/9901160", Es("s.")))}].

%%% data: a point Y of the generic background of m2_branes.erl and three tangent vectors X0, X1, X2 of the membrane; T = the tension, La, {R1, R2} = lambda, rho^a
y() -> [f({2, 3}), f({3, 5})].
xs() -> [[f(V) || V <- L] || L <- [[2, {1, 3}, {-1, 2}, {3, 7}, {1, 5}], [{1, 4}, 1, {2, 5}, {-1, 3}, {1, 2}], [{-1, 5}, {1, 6}, 1, {1, 2}, {3, 8}]]].
gram(Xs) -> gram(fun(U, V) -> gg(y(), U, V) end, Xs).
gram(G, Xs) -> [[G(U, V) || V <- Xs] || U <- Xs].
det([[A]]) -> A;
det([[A, B], [C, D]]) -> s(m(A, D), m(B, C));
det([R | L]) -> sum([m([(case I rem 2 of 1 -> 1; _ -> -1 end), X, det([begin {P, [_ | Q]} = lists:split(I - 1, W), P ++ Q end || W <- L])]) || {I, X} <- lists:zip(lists:seq(1, length(R)), R)]).
inv([[A]]) -> [[d(1, A)]];
inv([[A, B], [C, D]] = M) -> W = det(M), [[d(D, W), d(n(B), W)], [d(n(C), W), d(A, W)]].
mm(A, B) -> [[sum([m(X, Y) || {X, Y} <- lists:zip(R, C)]) || C <- tr(B)] || R <- A].
tr([[] | _]) -> [];
tr(L) -> [[hd(X) || X <- L] | tr([tl(X) || X <- L])].
mix(L) -> sum([m({2 * I + 1, 3 + I}, X) || {I, X} <- lists:zip(lists:seq(1, length(L)), L)]).                       % one number from a list
%% flat metrics with signature (-, +, ..)
fl(U, V) -> [A | L] = [m(X, Y) || {X, Y} <- lists:zip(U, V)], s(sum(L), A).

%%% Section 2: the tension of the Dp-branes; Section 3: elimination of E, the potential
tension(E) ->
    Al = f({3, 7}), Gs = f({2, 5}), Td = fun(P) -> E("TD", #{"p" => f(P), "gs" => Gs, "al" => Al}) end, K2 = d(m([ip(m(2, pi()), 7), sq(Gs), ip(Al, 4)]), 2), P = 2, Dt = f({5, 3}), N = #{"p" => f(P), "al" => Al, "dt" => Dt}, E0 = E("E2", N), La = f({3, 4}),
    Ph = E("vev", #{"p" => f(P), "lambda" => La, "al" => Al}), U = fun(X) -> E("pot", #{"p" => f(P), "lambda" => La, "al" => Al, "vh" => X, "Ee" => f(1)}) end,
    [row("S.2.2", "tension of the D3-brane, (2 pi)^-p g^-1 alpha'^-(p+1)/2", Td(3), d(1, m([ip(m(2, pi()), 3), Gs, sq(Al)]))), row("S.2.2", "Dirac rule with n = 1 for the D2- and D4-brane", E("Dr", #{"n" => f(1)}), m([K2, Td(2), Td(4)])),
     row("S.3", "E is stationary: derivative of the action (2)", df(fun(H) -> E("L2", N#{"Ee" => a(E0, H)}) end), f(0)), row("(3)", "tensile Lagrangian: the value of (2) at this E", E("L3", N), d(E("L2", N#{"Ee" => E0}), 2), n(E("L3", N))),
     row("(9b)", "VEV: derivative of the potential of (8)", df(fun(H) -> U(a(Ph, H)) end), f(0))].

%%% the conformal transformations of the action (1): the first order change of det / E, D = 4
conformal(E) ->
    X = [f(V) || V <- [{1, 2}, {2, 3}, {-1, 4}, {3, 5}]], Xs = [lists:sublist(V, 4) || V <- xs()], Cv = [f(V) || V <- [{1, 3}, {-1, 2}, {2, 7}, {1, 5}]], Ee = f({7, 4}), P = f(2), La = f({3, 8}),
    Go = fun(Dx, De) -> Dj = [sc({1, 2}, add(Dx(add(X, V)), sc(-1, Dx(add(X, sc(-1, V)))))) || V <- Xs], df(fun(H) -> d(det(gram(fun fl/2, [add(U, sc(H, W)) || {U, W} <- lists:zip(Xs, Dj)])), a(Ee, m(H, De))) end) end,       % exact for a quadratic map
    De = E("dcE", #{"p" => P, "Ee" => Ee, "cx" => fl(Cv, X)}), Dc = fun(S) -> fun(Z) -> [E("dcx", #{"cu" => m(S, C), "xx" => fl(Z, Z), "cx" => fl(Cv, Z), "xu" => U}) || {C, U} <- lists:zip(Cv, Z)] end end,
    [row("S.3", "dilatation: change of the action (1)", Go(fun(Z) -> [E("dDx", #{"lambda" => La, "xu" => U}) || U <- Z] end, E("dDE", #{"p" => P, "lambda" => La, "Ee" => Ee})), f(0)), row("S.3", "conformal boost: change of the action (1)", Go(Dc(1), De), f(0), Go(Dc(-1), De))].

%%% the determinant of the induced metric, typed in by hand: (32), (33) and the block matrix; the momenta of (1)
spat([_, X1, X2]) -> gram([X1, X2]).
pro(V, [_, X1, X2] = Xs) -> G = inv(spat(Xs)), W = [gg(y(), V, X1), gg(y(), V, X2)], [[A], [B]] = mm(G, [[W1] || W1 <- W]), add(V, sc(-1, add(sc(A, X1), sc(B, X2)))).
split(_) ->
    Xs = [X0, X1, X2] = xs(), G = spat(Xs), Gt = det(gram(Xs)), Ee = f({7, 4}), V = [f(W) || W <- [1, {1, 2}, {2, 7}, {-1, 3}, {3, 4}]], [A, B, C, D] = [[[f(Q) || Q <- R] || R <- M] || M <- [[[2, {1, 3}], [{1, 5}, 1]], [[1, {2, 3}], [{-1, 2}, {1, 4}]], [[{1, 2}, 3], [{2, 5}, 1]], [[3, 1], [{1, 2}, 2]]]],
    Bl = det([Ra ++ Rc || {Ra, Rc} <- lists:zip(A, C)] ++ [Rb ++ Rd || {Rb, Rd} <- lists:zip(B, D)]), Sch = fun(P, Q) -> m(det([[s(X, Y) || {X, Y} <- lists:zip(R1, R2)] || {R1, R2} <- lists:zip(A, mm(mm(P, inv(D)), Q))]), det(D)) end,
    L = fun([Y0, _, _] = Ys) -> _ = Y0, d(det(gram(Ys)), m(2, Ee)) end, Dl = fun(I) -> [df(fun(H) -> {P, [Q | R]} = lists:split(I, Xs), L(P ++ [add(Q, sc(H, e(K, 5))) | R]) end) || K <- [1, 2, 3, 4, 5]] end, Lo = fun(U) -> [gg(y(), U, e(K, 5)) || K <- [1, 2, 3, 4, 5]] end,
    %% p^l of the paper for l = 1
    Vj = [gg(y(), X0, X1), gg(y(), X0, X2)], Gi = inv(G), Dg = fun(F) -> [df(fun(H) -> F(gram([add(X1, sc(H, e(K, 5))), X2])) end) || K <- [1, 2, 3, 4, 5]] end, Vg = fun(M) -> [[Q]] = mm(mm([Vj], M), [[W] || W <- Vj]), Q end, [[Gv]] = mm([hd(Gi)], [[W] || W <- Vj]),
    Pl = add(sc(d(gg(y(), X0, X0), m(2, Ee)), Dg(fun det/1)), sc(d(-1, m(2, Ee)), add(sc(Vg(Gi), Dg(fun det/1)), add(sc(m([2, Gv, det(G)]), Lo(X0)), sc(det(G), Dg(fun(M) -> Vg(inv(M)) end)))))),
    [row("(32)", "determinant of the induced metric", m(det(G), gg(y(), X0, pro(X0, Xs))), Gt), row("(33)", "Pi is a projector: Pi Pi V", mix(pro(pro(V, Xs), Xs)), mix(pro(V, Xs))), row("S.3", "determinant of a block matrix, all blocks 2 x 2", Sch(B, C), Bl, Sch(C, B)),
     row("(34a)", "momentum p^tau", mix(sc(d(det(G), Ee), Lo(pro(X0, Xs)))), mix(Dl(0))), row("(34a)", "momentum p^l, l = 1", mix(Pl), mix(Dl(1)))].

%%% the light-cone gauge: p_0m(sigma), m = 1, 2, linear on 0 < sigma < N_p; 2 dx^+ dx^- = dx_m^2
lightcone(E) ->
    Np = f({5, 4}), Ga = f({3, 7}), Pp = f({9, 5}), C = [{f({1, 2}), f({2, 3})}, {f({-1, 3}), f({3, 4})}], Sg = f({1, 3}), At = fun(S) -> [a(A, m(B, S)) || {A, B} <- C] end, Pq = sum([sq(X) || X <- At(Sg)]), Tau = f({4, 3}), Xz = f({2, 9}),
    Iq = sum([sum([m(sq(A), Np), m([A, B, sq(Np)]), d(m(sq(B), ip(Np, 3)), 3)]) || {A, B} <- C]), Iv = sum([sq(a(m(A, Np), d(m(B, sq(Np)), 2))) || {A, B} <- C]), P0 = d(Pp, Np), N = #{"Np" => Np, "ga" => Ga, "Pp" => Pp, "pq" => Pq, "xz" => Xz, "Iq" => Iq, "Iv" => Iv},
    Pmi = d(Iq, m(2, P0)), M2 = s(m([2, Pp, Pmi]), Iv), Xd = d(d(Pq, sq(Ga)), m(2, E("lcc", N))), Pr = E("xm", N),
    [row("(330)", "c = p_0^+ / gamma", E("lcc", N), d(P0, Ga)), row("S.3", "x^- at tau = 4/3, from dx^2 = 0", Pr, a(Xz, m(Tau, Xd)), a(Xz, m(Tau, s(Pr, Xz)))), row("S.3", "p_0^-", E("pm", N), m(Ga, Xd)), row("S.3", "mass operator of the null p-brane", E("M2", N), M2),
     row("(350)", "Hamiltonian by p_0^-", E("H1", N#{"Im" => Pmi}), d(Iq, m(2, Ga))), row("(350)", "Hamiltonian by M^2, p_0m(sigma) at a point", E("H3", N#{"Mq" => M2}), d(Iq, m(2, Ga)), E("H3", N#{"Mq" => M2, "pq" => Iv}))].

%%% the actions with multipliers for the tensile brane, T = the tension
multipliers(E) ->
    [X0, X1, X2] = Xs = xs(), T = f({3, 5}), La = f({4, 7}), [R1, R2] = [f({2, 5}), f({-1, 3})], G = spat(Xs), Gz = det(G), D = add(X0, sc(-1, add(sc(R1, X1), sc(R2, X2)))), Dq = gg(y(), D, D), Y = y(),
    Xe = [f(3) | tl(X0)], Ng = fun(U) -> m(T, r(n(det(gram([U, X1, X2]))))) end, Pn = [df(fun(H) -> Ng(add(Xe, sc(H, e(K, 5)))) end) || K <- [1, 2, 3, 4, 5]], N = #{"T" => T, "la" => La, "p" => f(2), "gzz" => Gz}, Dot = fun(U, V) -> sum([m(P, Q) || {P, Q} <- lists:zip(U, V)]) end,
    %% the phase space action at the stationary momentum
    Lp = fun(Gzz, V) -> s(d(gg(Y, V, V), m(4, La)), m([La, sq(T), Gzz])) end, Rh = add(sc(R1, X1), sc(R2, X2)), Ga = [[f(2), f({1, 3})], [f({1, 3}), f({5, 4})]], Tr = fun(M) -> [[A, B], [C, F]] = mm(inv(M), G), _ = {B, C}, a(A, F) end,
    Act = fun(M, S) -> A = E("Gact", N#{"hg" => Dq, "Gd" => det(M), "Gg" => Tr(M)}), K = d(Dq, m(4, La)), a(K, m(S, s(A, K))) end,
    %% (gact) with the world-volume metric (gdef), p = 2, and (ggact) with (poneg), p = 1
    Gd = det(Ga), [[I1, I2], [_, I4]] = inv(Ga), W = m([4, sq(La), sq(T), Gd]), Gi = [[d(X, W) || X <- R] || R <- [[f(-1), R1, R2], [R1, s(m(W, I1), sq(R1)), s(m(W, I2), m(R1, R2))], [R2, s(m(W, I2), m(R1, R2)), s(m(W, I4), sq(R2))]]],
    Sg = r(n(d(1, det(Gi)))), Cn = fun(M, Us) -> sum([m(X, Z) || {Ra, Rb} <- lists:zip(M, gram(Us)), {X, Z} <- lists:zip(Ra, Rb)]) end, Gac = n(m([{1, 2}, T, Sg, s(Cn(Gi, Xs), 1)])),
    H1 = [[f(-1), R1], [R1, s(m([4, sq(La), sq(T)]), sq(R1))]], Gg = n(m([{1, 2}, T, r(n(d(1, det(H1)))), Cn(H1, [X0, X1])])), D1 = add(X0, sc(m(-1, R1), X1)), Vj = E("VJ", N), Vl = fun(V, S) -> U = add(X0, sc(S, Rh)), m(sq(V), gg(Y, U, U)) end,
    Fx = [lists:sublist(V, 4) || V <- Xs], Ix = [0, 1, 2, 3], Dl = fun(I) -> det([[lists:nth(K + 1, V) || K <- I] || V <- Fx]) end,
    [row("(cons)", "constraint on the momenta of the Nambu-Goto action", E("cons", N#{"Pq" => Dot(Pn, up(Y, Pn))}), f(0)), row("(cons)", "P d_1 X", Dot(Pn, X1), f(0)),
     row("(cact)", "action without the momenta", E("cact", N#{"xa" => gg(Y, X0, X0), "xb" => gg(Y, X0, Rh), "xc" => gg(Y, Rh, Rh)}), Lp(Gz, D)), row("(ggact)", "string action with the metric (poneg), p = 1", Gg, Lp(gg(Y, X1, X1), D1)),
     row("(Gact)", "auxiliary metric G_ab = gamma_ab, p = 2, gives (cact)", Act(G, 1), Lp(Gz, D), Act(G, -1)), row("(gact)", "(gact) with the metric (gdef) is (Gact), any G_ab", Act(Ga, 1), Gac, Act(Ga, -1)),
     row("S.3", "T = 0: Lagrangian by V^J V^K", Vl(Vj, 1), d(Dq, m(4, La)), Vl(d(1, m(2, r(La))), -1)),
     row("S.3", "Delta^2 = determinant of the induced metric", d(sum([m((case lists:member(0, I) of true -> -1; _ -> 1 end), sq(Dl(I))) || I <- [[A, B, C] || A <- Ix, B <- Ix, C <- Ix], length(lists:usort(I)) =:= 3]), 6), m(1, det(gram(fun fl/2, Fx))))].

%%% central terms with the vacuum annihilated by positive modes, in units of 1/6: matter, ghosts of weight 2, the other components of L^alpha; critical dimensions from the sum of the central charges
central(E) ->
    C = fun(K, X) -> nullquant:cent(K, vb, X, 0) end, Dd = 31, P = 3, Mo = 4, Su = fun(X) -> Dd * C(x, X) + 2 * C(gh, X) + (P - 1) * C(other, X) end, Cr = fun(X, D) -> d(E("crst", #{"DD" => f(D), "p" => f(P), "ma" => f(X)}), 6) end,
    Cb = fun(H) -> n(m(2, a(sum([m([6, H, H]), n(m(6, H))]), 1))) end, Nn = 3, Cp = 2, M = [f(X) || X <- [2, 5, 3, {7, 2}, {-4, 3}]], [Ma, Na, Mb, Da, Db] = M,
    Bs = #{"ka" => f(3), "lb" => f(5), "kb" => f(-2)},
    [row("(fcon1)", "sum of the central terms, D = 31, p = 3, m = 4", Cr(Mo, Dd), f(Su(Mo))), row("(crst)", "critical dimension, p = 3", E("D25", #{"p" => f(3)}), d(n(sum([m(2, Cb(f(2))), m(P - 1, Cb(f(1)))])), 2)),
     row("(crd)", "null spinning brane, p = 2, N = 3", E("crd", #{"p" => f(Cp), "N" => f(Nn)}), d(n(sum([m(2, Cb(f(2))), m(Cp - 1, Cb(f(1))), m(Nn, n(Cb(f({3, 2}))))])), a(2, f({Nn, 2})))), row("S.3", "conformal spinning brane, N = 3: anomaly of phi^0", E("D2", #{"N" => f(3)}), s(m(4, s(1, m(3, {1, 2}))), 2)),
     row("S.3", "central extension by a shift of L_0", E("A", #{"mb" => Mb, "ma" => Ma, "da" => Da, "db" => Db}), a(m(Mb, d(Da, 2)), m(Ma, d(Db, 2)))), row("S.3", "the same in the conformal algebra, n = -m", E("cc", #{"mb" => Mb, "na" => n(Ma), "da" => Da, "db" => Db}), a(m(Mb, d(Da, 2)), m(Ma, d(Db, 2)))),
     row("(Q)", "coefficient of c^-1 c^L b^-1 from the algebra", n(E("q1", Bs)), n(s(3, 5))), row("(Q)", "coefficient of c^La c^Lb b^La from the algebra", E("q2", Bs), d(-(-2), 2)), row("(Q)", "coefficient of c^La c^Lb b^Lb from the algebra", E("q3", Bs), d(5, 2)),
     row("(Q1)", "coefficient of c^1 c^L b^1 from (excont5)", n(E("w1", Bs)), n(a(3, 5)), n(a(maps:get("ka", Bs), maps:get("lb", Bs)))), row("(Q1)", "coefficient of c^-1 c^L b^-1 from (excont3)", n(E("w2", Bs)), n(s(3, 5))), row("(Q1)", "coefficient of c^0 c^L b^0 from (excont6)", n(E("w3", Bs)), f(-3))].

%%% null branes in the universe ds^2 = dt^2 - R(t)^2 dx^2, D = 4; R by its values at t0 = 0
rt(H) -> sum([{3, 2}, m({2, 5}, H), m({1, 3}, sq(H)), m({1, 7}, ip(H, 3))]).
rd(H) -> sum([{2, 5}, m({2, 3}, H), m({3, 7}, sq(H))]).
gam(T) -> R = rt(T), R1 = rd(T), fun(0, I, I) when I > 0 -> m(R, R1); (I, I, 0) when I > 0 -> d(R1, R); (I, 0, I) when I > 0 -> d(R1, R); (_, _, _) -> f(0) end.
ricci(M, N) ->
    Ix = [0, 1, 2, 3], G = gam(f(0)), Dt = fun(K, I, J) -> df(fun(H) -> (gam(H))(K, I, J) end) end,
    sum([Dt(0, M, N)] ++ [n(Dt(K, K, M)) || N =:= 0, K <- Ix] ++ [s(m(G(K, K, L), G(L, M, N)), m(G(K, N, L), G(L, M, K))) || K <- Ix, L <- Ix]).
universe(E) ->
    [R, R1] = [rt(f(0)), rd(f(0))], R2 = df(fun rd/1), Dm = f(4), Gn = f({2, 7}), Hs = f({5, 3}), Pz = f({3, 2}), Nu = [f({2, 7}), f({3, 7}), f({6, 7})], Psi = [m(Pz, X) || X <- Nu], Gs = f({4, 9}), Pi8 = m([8, pi(), Gn]),
    N = #{"D" => Dm, "R" => R, "Rd" => R1, "Rdd" => R2, "Gn" => Gn, "Hs" => Hs, "psz" => Pz, "gst" => Gs}, R00 = ricci(0, 0), Rii = n(d(ricci(1, 1), sq(R))), Rs = a(R00, m(3, Rii)), Rho = fun(R0, Sc) -> d(s(R0, d(Sc, 2)), Pi8) end, Rh = Rho(R00, Rs), A = m(Rh, ip(R, 4)),
    %% rho R^D as a function of t, rho = 3 (R'/R)^2 / (8 pi G)
    Ra = fun(H) -> m(d(m(3, sq(d(rd(H), rt(H)))), Pi8), ip(rt(H), 4)) end,
    %% conformal time: x'^M = psi^M / (H* C^2) as functions of the conformal time, C = R
    V = [d(P, m([Hs, R, R])) || P <- [Pz | Psi]], [V0 | Vi] = V, Cd = m(R1, R), Tp = m(R, V0),                                    % V = d x~ / d tau, Tp = dt / d tau, Cd = dC / d x~^0
    Et = fun(0, 0) -> 1; (I, I) -> -1; (_, _) -> 0 end, Dc = fun(0) -> Cd; (_) -> f(0) end, Gm = fun(M, P, Q) -> d(sum([m(Et(M, P) * Et(M, P), Dc(Q)), m(Et(M, Q) * Et(M, Q), Dc(P)), n(m(Et(P, Q), m(Et(M, M), Dc(M))))]), R) end, Ix = [0, 1, 2, 3], Vn = fun(I) -> lists:nth(I + 1, V) end,
    Geo = fun(M) -> a(n(m([2, d(Cd, R), V0, Vn(M)])), sum([m([Gm(M, P, Q), Vn(P), Vn(Q)]) || P <- Ix, Q <- Ix])) end,
    Sq = d(1, m([pi(), Gs, ip(R, 3)])), Tz = d(Tp, Pz), Tk = d(m(hd(Vi), lists:nth(2, Vi)), m([Tp, Pz, hd(Nu), lists:nth(2, Nu)])),
    Nq = N#{"A" => f({5, 2})}, Qv = E("q", Nq), Sol = fun(Q) -> fun(H) -> E("RI", Nq#{"q" => Q, "t" => a({7, 3}, H), "tc" => f({1, 3})}) end end, Hub = fun(F) -> sq(d(df(F), F(f(0)))) end, Fri = E("fri", Nq#{"R" => (Sol(Qv))(f(0))}), Qc = m(Dm, Qv),
    %% the corrected q changes R as well: compare H^2 R^D
    Hr = fun(Q) -> m(Hub(Sol(Q)), ip((Sol(Q))(f(0)), 4)) end,
    [row("(rz11)", "conformal factor of the metric, from (rz9) and (rz10)", E("C11", #{"Co" => R}), sq(R), sq(E("C11", #{"Co" => R}))), row("(rz12)", "Christoffel symbol G^0_00 of C^2 eta", Gm(0, 0, 0), d(Cd, R)), row("(rz12)", "Christoffel symbol G^1_01 of C^2 eta", Gm(1, 0, 1), d(Cd, R)),
     row("(rz15)", "the first integrals solve the geodesic equation", mix([Geo(M) || M <- Ix]), f(0)), row("(rz16)", "tau as an integral over t", E("taus", N#{"IR" => R}), d(1, Tp)), row("(rz16)", "x^i as an integral over tau", E("xs", N#{"psi" => hd(Psi), "Ir" => d(1, sq(R))}), hd(Vi)),
     row("S.3", "energy-momentum tensor T^00", E("Tzz", N), m(Sq, Tz)), row("S.3", "energy-momentum tensor T^ik", E("Tik", N), m(Sq, Tk)), row("S.3", "trace of the energy-momentum tensor", s(E("Tzz", N), m([sq(R), E("Tik", N), sum([sq(X) || X <- Nu])])), f(0)),
     row("(rz28)", "Ricci tensor R_0^0", E("Rz", N), R00), row("(rz28)", "Ricci tensor R_i^k", n(E("Ri", N)), Rii), row("S.3", "derivative of rho R^D for any R(t)", E("dr", N#{"Rs" => Rs}), df(Ra)), row("(rz30)", "Friedmann equation from the 00 component", E("fri", N#{"A" => A}), sq(d(R1, R))),
     row("S.3", "scale factor R(t) = (q (t - t_c))^(2/D): H^2 R^D", Hr(Qv), m(Fri, ip((Sol(Qv))(f(0)), 4)), Hr(Qc))].

%%% the Hamiltonian of the action (rz1), det / E without the factor 1/2
canonical(E) ->
    [X0, X1, X2] = Xs = xs(), Ee = f({7, 4}), L = fun(U) -> d(det(gram([U, X1, X2])), Ee) end, P = [half(fun(H) -> L(add(X0, sc(H, e(K, 5)))) end) || K <- [1, 2, 3, 4, 5]], Gh = det(spat(Xs)), Px = [gg(y(), pro(X0, Xs), e(K, 5)) || K <- [1, 2, 3, 4, 5]], Dot = fun(U, V) -> sum([m(A, B) || {A, B} <- lists:zip(U, V)]) end,
    [row("S.3", "momentum of the action (rz1)", mix([E("PM", #{"Ee" => Ee, "gh" => Gh, "Px" => X}) || X <- Px]), mix(P)), row("S.3", "Hamiltonian density of the action (rz1)", E("Hz", #{"Ee" => Ee, "gh" => Gh, "Pq" => Dot(P, up(y(), P))}), s(Dot(P, X0), L(X0)))].

%%% the membrane in the field T_{lmn} = T^k eps_{klmn}, D = 4; the equation for R
field(E) ->
    Xs = [lists:sublist(V, 4) || V <- xs()], X = [f(V) || V <- [{1, 2}, {2, 3}, {-1, 4}, {3, 5}]], Tk = fun([A, B, C, D]) -> [sum([m(A, B), m({1, 3}, sq(D))]), sum([m(B, C), m(2, B)]), sum([m({3, 2}, C), m(A, D)]), sum([m(D, D), m({1, 5}, B)])] end,
    Tf = fun(Z, [U, V, W]) -> det([Tk(Z), U, V, W]) end, Dz = fun(V, Us) -> df(fun(H) -> Tf(add(X, sc(H, V)), Us) end) end, Rp = fun(I, V) -> {P, [_ | Q]} = lists:split(I, Xs), P ++ [V | Q] end, Div = sum([df(fun(H) -> lists:nth(K, Tk(add(X, sc(H, e(K, 4))))) end) || K <- [1, 2, 3, 4]]),
    El = [m(6, sum([Dz(e(K, 4), Xs) | [n(Dz(lists:nth(I + 1, Xs), Rp(I, e(K, 4)))) || I <- [0, 1, 2]]])) || K <- [1, 2, 3, 4]], Pr = [m([6, Div, det([e(K, 4) | Xs])]) || K <- [1, 2, 3, 4]],
    [A, B, D, La, R, Dt] = [f(V) || V <- [{2, 3}, {5, 4}, {-1, 6}, {3, 7}, {8, 5}, {9, 4}]], N = #{"A" => A, "B" => B, "D" => D, "la" => La, "Cq" => f({2, 11})}, Po = sum([m(A, sq(R)), m(B, R), D]), F = E("fR", N#{"Ii" => m(Po, Dt)}),
    T7 = df(fun(H) -> d(m(La, E("t27", N#{"R" => a(R, H)})), E("t27f", N)) end), T7c = df(fun(H) -> Z = a(R, H), n(m([4, La, sum([m(A, ip(Z, 3)), m([{3, 2}, B, sq(Z)]), m([3, D, Z]), {2, 11}])])) end),
    U = fun(H) -> d(s(ex(m(H, {4, 5})), 1), {4, 5}) end, Aa = f({7, 3}),
    [row("(t17b)", "force of the field T on the membrane", mix(Pr), mix(El)), row("S.3", "f(R): derivative against the equation of R", F, n(m([3, La, Po, Dt])), m(3, F)), row("(t27)", "the special case: derivative against the equation of R", T7, n(m([12, La, Po])), T7c),
     row("(t21a)", "dx/dtau for exp(r + r^*) = exp(4 tau / 5), tau = 1/2", E("RR", #{"Ro" => U(f({1, 2})), "aa" => Aa}), m(ex({2, 5}), Aa), E("RR", #{"Ro" => df(fun(H) -> U(a({1, 2}, H)) end), "aa" => Aa}))].

%%% exact brackets. The convention of this section: {p, x} = 1 (W = -1 in superalg:flow reverses all brackets)
rw(Tag, What, P, R) -> row(Tag, What, bz:f(superalg:num(P)), bz:f(superalg:num(R))).
rw(Tag, What, P, R, C) -> row(Tag, What, bz:f(superalg:num(P)), bz:f(superalg:num(R)), bz:f(superalg:num(C))).
-define(A, superalg).
algebra(E) ->
    Ms = [0, 1, 2], G4 = [3, 4, 5, 6], Z = maps:from_list([{{K, M}, ?A:even({K, M})} || K <- [x, p], M <- Ms] ++ [{{ga, J, M}, ?A:odd({ga, J, M}, G4)} || J <- Ms, M <- Ms]), Ep = ?A:even(eps), G = fun maps:get/2, Eta = fun(M, X) -> ?A:sc(?A:eta(M), X) end,
    Pr = fun(W) -> [{{x, M}, {p, M}, -1, W} || M <- Ms] ++ [{{ga, J, M}, {ga, J, M}, ?A:c(0, ?A:eta(M))} || J <- Ms, M <- Ms] end, B = fun(W, F, Par, H) -> ?A:brk(F, Par, Ep, H, Z, Pr(W)) end,
    T0 = fun(X) -> ?A:sum([Eta(M, ?A:mul(G({p, M}, X), G({p, M}, X))) || M <- Ms]) end, Px = fun(J, X) -> ?A:sum([?A:mul(G({p, M}, X), ?A:d(J, G({x, M}, X))) || M <- Ms]) end, Bj = fun(J) -> fun(X) -> Px(J, X) end end,
    Tj = fun(J) -> fun(X) -> E("sTj", #{"px" => Px(J, X), "GG" => ?A:sum([Eta(M, ?A:mul(G({ga, K, M}, X), ?A:d(J, G({ga, K, M}, X)))) || K <- Ms, M <- Ms])}) end end, Sk = fun(K) -> fun(X) -> ?A:sum([?A:mul(G({ga, K, M}, X), G({p, M}, X)) || M <- Ms]) end end,
    %% int eps(1) X(1) d_J delta(1 - 2) and int eps(1) Y(2) d_J delta(1 - 2)
    O = fun(X, J) -> ?A:neg(?A:d(J, ?A:mul(Ep, X))) end, Tw = fun(Y, J) -> ?A:neg(?A:mul(?A:d(J, Ep), Y)) end, T0z = T0(Z), S1 = (Sk(1))(Z), Ab = fun(X, J) -> #{"ta" => O(X, J), "tb" => Tw(X, J)} end, Mi = fun(F) -> #{"ta" => O(F(2), 1), "tb" => Tw(F(1), 2)} end,
    Sj = fun(W) -> B(W, Tj(1), even, Tj(2)) end, Pjk = E("sjk", Mi(fun(J) -> (Tj(J))(Z) end)), P0 = E("s0j", Ab(T0z, 1)), PS = E("sSk", Ab(S1, 1)), PSS = ?A:mul(Ep, E("sSS", #{"Tz" => T0z})),
    [rw("S.3", "bosonic brane: bracket of T_0 and T_1", E("bj0", Ab(T0z, 1)), B(-1, T0, even, Bj(1))), rw("S.3", "bosonic brane: bracket of T_1 and T_2", E("bjk", #{"ta" => ?A:neg(Tw(Px(1, Z), 2)), "tb" => O(Px(2, Z), 1)}), B(-1, Bj(1), even, Bj(2))),
     rw("S.3", "spinning brane: bracket of T_0 and T_1", P0, B(-1, T0, even, Tj(1))), rw("S.3", "spinning brane: bracket of T_1 and T_2", Pjk, Sj(-1), ?A:neg(Pjk)), rw("S.3", "spinning brane: bracket of S_1 and T_1", PS, B(-1, Sk(1), odd, Tj(1)), ?A:neg(PS)),
     rw("S.3", "spinning brane: bracket of S_1 and S_1", PSS, B(-1, Sk(1), odd, Sk(1)), ?A:sc({1, 2}, PSS)), rw("S.3", "spinning brane: bracket of S_1 and S_2", ?A:z(), B(-1, Sk(1), odd, Sk(2)))].

%%% Omega^min (311), the gauge fermion Psi_0 = (1 / 2 gamma) int P_0 and the equations of motion of the ghosts
gauge(E) ->
    Z = nullquant:ghosts(), Prs = [{A, B, S, -1} || {A, B, S} <- nullquant:gpairs()], N = nullquant:env(Z), Q = fun(X) -> E("Om", nullquant:env(X)) end, S1 = ?A:flow(Q, ?A:c(1), Z, Prs), Gp = ?A:c({5, 3}), Go = fun(K, M) -> maps:get(K, M) end,
    Q2 = ?A:flow(Q, ?A:c(1), maps:map(fun(K, X) -> ?A:add(Go(K, Z), ?A:mul(?A:gen(2), X)) end, S1), Prs), Nil = ?A:sum([?A:sc(?A:rn({w, K}), pq_grass:coeff(X, [2], left)) || {K, X} <- maps:to_list(Q2)]),
    H = fun(X) -> M = nullquant:env(X), E("HPsi", #{"gp" => Gp, "Tz" => maps:get("Tz", M), "Pz" => maps:get("Pz", M), "dv" => maps:get("dv", M)}) end, F = ?A:flow(H, ?A:c(1), Z, Prs), Neg = fun(K) -> ?A:neg(Go(K, F)) end, Em = fun(K, M) -> E(K, M#{"gp" => Gp}) end,
    [rw("(312)", "{Omega, {Omega, z}} = 0 for all variables z", Nil, ?A:z()), rw("S.3", "dx/dtau = {x, H}", Em("fx", #{"pu" => ?A:sc(-1, Go({p, 0}, Z))}), Neg({x, 0})), rw("S.3", "d eta^0/dtau", Em("fe", #{"dv" => maps:get("dv", N)}), Neg({gl, 0})),
     rw("S.3", "d P_1/dtau", Em("fP", #{"dPz" => maps:get("dPz_1", N)}), Neg({pl, 1})), rw("S.3", "eta^1 and P_0 are constant", ?A:z(), ?A:add(Neg({gl, 1}), Neg({pl, 0})))].

%%% the modes of (ccon1), (ccon2), (ccon3), (ccon4) for p = 2: phi^-1 = sum p p / 2, phi^1 = sum x x / 2, phi^0 = sum p x / 2, L^a = -i sum k_a p_{m-k} x_k; [A, B] = i {A, B}, {x_m, p_n} = delta_{m+n}
modes(E) ->
    Bx = [{A, B} || A <- lists:seq(-2, 2), B <- lists:seq(-2, 2)], Su = [{0, 0}, {1, 0}, {0, 1}, {-1, 0}, {1, -1}], Mi = fun({A, B}, {C, D}) -> {A - C, B - D} end, Ng = fun({A, B}) -> {-A, -B} end, Pl = fun({A, B}, {C, D}) -> {A + C, B + D} end,
    Z = maps:from_list([{{F, I, K}, case lists:member(K, Su) of true -> ?A:at0(?A:even({F, I, K})); _ -> ?A:z() end} || F <- [xm, pm], I <- [0, 1], K <- Bx]), Prs = [{{xm, I, Ng(K)}, {pm, I, K}, -1} || I <- [0, 1], K <- Bx], G = fun(F, I, K, X) -> maps:get({F, I, K}, X, ?A:z()) end,
    S = fun(F1, F2, W) -> fun(M, X) -> ?A:sum([?A:mul(W(K), ?A:sc(?A:eta(I), ?A:mul(G(F1, I, Mi(M, K), X), G(F2, I, K, X)))) || K <- Bx, I <- [0, 1]]) end end, Ha = fun(_) -> ?A:c({1, 2}) end, Pm = S(pm, pm, Ha), P1 = S(xm, xm, Ha), P0 = S(pm, xm, Ha), L = fun(A) -> S(pm, xm, fun(K) -> ?A:c(0, -element(A, K)) end) end,
    %% indices of both fields are upper: the pairs with eta
    Prt = [{A, B, Sg, ?A:eta(I)} || {{xm, I, _} = A, B, Sg} <- Prs], Cm = fun(F, M, H, N) -> put(glob, true), Fl = ?A:flow(fun(X) -> F(M, X) end, ?A:c(1), Z, Prt), erase(glob), ?A:mul(?A:i(), ?A:var(fun(X) -> H(N, X) end, even, Fl, Z)) end,
    M = {1, 0}, N = {-1, 1}, MN = Pl(M, N), C = fun(X) -> ?A:c(X) end, El = fun(A, K) -> element(A, K) end, La = fun(A) -> (L(A))(MN, Z) end,
    [rw("(excont)", "commutator of phi^-1_m and L^1_n", ?A:mul(E("p1", #{"ma" => C(El(1, M)), "na" => C(El(1, N))}), Pm(MN, Z)), Cm(Pm, M, L(1), N)), rw("(d12)", "commutator of L^1_m and L^2_n", ?A:sub(?A:sc(El(2, M), La(1)), ?A:sc(El(1, N), La(2))), Cm(L(1), M, L(2), N)),
     rw("(excont1)", "commutator of phi^-1_m and phi^1_n", ?A:mul(?A:c(0, -2), P0(MN, Z)), Cm(Pm, M, P1, N)), rw("(excont2)", "commutator of phi^-1_m and phi^0_n", ?A:mul(?A:c(0, -1), Pm(MN, Z)), Cm(Pm, M, P0, N)), rw("(excont4)", "commutator of phi^1_m and phi^0_n", ?A:mul(?A:i(), P1(MN, Z)), Cm(P1, M, P0, N)),
     rw("(excont5)", "commutator of phi^1_m and L^1_n", ?A:sc(El(1, M) + El(1, N), P1(MN, Z)), Cm(P1, M, L(1), N)), rw("(excont5)", "commutator of phi^1_m and L^2_n", ?A:sc(El(2, M) + El(2, N), P1(MN, Z)), Cm(P1, M, L(2), N)), rw("(excont6)", "commutator of phi^0_m and L^1_n", ?A:sc(El(1, M), P0(MN, Z)), Cm(P0, M, L(1), N))].

%%% Omega^lambda of (t22) with the tangent vectors (t21a), as the matrix that multiplies sigma^lambda; a^lambda = - alpha sigma alpha^* / 2
spinor(E) ->
    V = fun(K) -> [?A:c(?A:rn({K, I}), ?A:rn({K, I, im})) || I <- [1, 2]] end, Cj = fun([{A, B}, {C, D}]) -> [?A:c(A, neg2(B)), ?A:c(C, neg2(D))] end, W = fun(K) -> [{?A:rn({K, I}), ?A:rn({K, I, im})} || I <- [1, 2]] end, [Al, Be, Ga, A1, A2] = [V(K) || K <- [al, be, ga, a1, a2]], [Bl, Bb, Bg, B1, B2] = [Cj(W(K)) || K <- [al, be, ga, a1, a2]],
    Ou = fun(X, Y) -> [[?A:mul(P, Q) || Q <- Y] || P <- X] end, Ad = fun(L) -> [[?A:sum([lists:nth(J, lists:nth(I, M)) || M <- L]) || J <- [1, 2]] || I <- [1, 2]] end, Sc = fun(C, M) -> [[?A:sc(C, X) || X <- R] || R <- M] end, R = {3, 4}, Rd = {5, 7},
    X0 = Sc(Rd, Ou(Al, Bl)), Tn = fun(B, Bq, D, Dq, C) -> Ad([Ou(Al, Bq), Ou(B, Bl), Sc(R, Ou(D, Bl)), Sc(R, Ou(Al, Dq)), Sc(C, Ou(Al, Bl))]) end, X1 = Tn(Be, Bb, A1, B1, {2, 9}), X2 = Tn(Ga, Bg, A2, B2, {-3, 5}),
    G = fun(M, I, J) -> lists:nth(J, lists:nth(I, M)) end, Ep = fun(1, 2) -> 1; (2, 1) -> -1; (_, _) -> 0 end, Ix = [1, 2],
    %% the coefficient of sigma^{lambda, dot K, L}
    Om = fun(L, K) -> ?A:mul(?A:c(0, {1, 4}), ?A:sum([?A:sc(Ep(A, B) * Ep(Ad1, C), ?A:prod([G(X0, A, Ad1), G(X1, B, K), G(X2, L, C)])) || A <- Ix, B <- Ix, Ad1 <- Ix, C <- Ix, Ep(A, B) * Ep(Ad1, C) =/= 0] ++ [?A:sc(-Ep(A, C) * Ep(Ad1, B), ?A:prod([G(X0, A, Ad1), G(X1, L, B), G(X2, C, K)])) || A <- Ix, C <- Ix, Ad1 <- Ix, B <- Ix, Ep(A, C) * Ep(Ad1, B) =/= 0])) end,
    Dt = fun([P1, P2], [Q1, Q2]) -> ?A:sub(?A:mul(P2, Q1), ?A:mul(P1, Q2)) end, En = #{"sab" => Dt(Al, Be), "tag" => Dt(Bl, Bg), "sad" => Dt(Al, A1), "tad" => Dt(Bl, B2)}, Cn = #{"sab" => Dt(Bl, Bb), "tag" => Dt(Al, Ga), "sad" => Dt(Bl, B1), "tad" => Dt(Al, A2)}, ImP = fun(K) -> ?A:mul(?A:i(), ?A:sub(E(K, En), E(K, Cn))) end,
    B3 = fun(M) -> ?A:add(?A:mul(maps:get("sad", M), maps:get("tag", M)), ?A:mul(maps:get("tad", M), maps:get("sab", M))) end, [A, B, D, Bc] = [ImP("A3"), ImP("B3"), ImP("D3"), ?A:mul(?A:i(), ?A:sub(B3(En), B3(Cn)))],
    Pr = fun(Aq, Bq, Dq) -> [[?A:prod([E("t23", #{"Rd" => ?A:c(Rd), "R" => ?A:c(R), "A" => Aq, "B" => Bq, "D" => Dq}), ?A:c({-1, 2}), lists:nth(L, Al), lists:nth(K, Bl)]) || K <- Ix] || L <- Ix] end, Mx = fun(M) -> ?A:sum([?A:sc({2 * I + J, 3}, G(M, I, J)) || I <- Ix, J <- Ix]) end, O = [[Om(L, K) || K <- Ix] || L <- Ix],
    [rw("(t23)", "Omega with A, B, D as printed", Mx(Pr(A, B, D)), Mx(O), Mx(Pr(D, Bc, A)))].
neg2({A, B}) -> {-A, B};
neg2(A) -> -A.
