%% Membranes on AdS4 x S7 and strings on AdS5 x S5 that reduce to the continuous limit of spin chains and to the Neumann-Rosochatius system:
%% arXiv:0706.1443, 0711.1524. Reference: the gauge-fixed actions (1/(4 lambda^0)) [G_00 - (2 lambda^0 T)^2 G_11] and
%% (1/(4 lambda^0)) [G_00 - (2 lambda^0 T_2)^2 det G_ij] on the embedding, with all derivatives given as numbers. The limit kappa -> infinity
%% with kappa d_0 finite is taken at kappa = 2^60 with d_0 X = y/kappa; its error is of relative order 1/kappa^2 = 2^-120.
-module(chains).
-export([ids/0, run/2]).
-import(bz, [f/1, a/2, s/2, m/2, m/1, sum/1, d/2, r/1, n/1, sq/1, sn/1, cs/1, row/4, row/5]).
-import(membranes, [membrane/3, names/2, fs/1, z/1, osc34/1, circle/2, mp/0]).

ids() -> ["0706.1443", "0711.1524"].
g(K, M) -> f(maps:get(K, M)).
big() -> f(1 bsl 60).
sc(C, L) -> [m(C, X) || X <- L].
ad(X, Y) -> [a(A, B) || {A, B} <- lists:zip(X, Y)].
env(M, L) -> lists:foldl(fun maps:merge/2, M, [names(P, X) || {P, X} <- L]).
sp(L) -> maps:from_list(L).
%% sum over a of (d_m r d_n r + r^2 d_m w d_n w)
gm(R, X, Y, P, Q) -> sum([m(A, B) || {A, B} <- lists:zip(X, Y)] ++ [m([C, C, A, B]) || {C, A, B} <- lists:zip3(R, P, Q)]).

%%% strings in R x S^5
st() -> #{"R" => f({5, 4}), "lz" => f({2, 3}), "T" => f({3, 7}), "kappa" => f({11, 5}), "alpha" => f({4, 5}), "beta" => f({3, 10})}.
%% {L, G_00/R^2, G_11/R^2, G_01/R^2}; R0, R1 = derivatives of r_i, F0, F1 = of the phases
string(M, Kap, {R, R0, R1, F0, F1}) ->
    G0 = s(gm(R, R0, R0, F0, F0), sq(Kap)), G1 = gm(R, R1, R1, F1, F1),
    {m(d(sq(g("R", M)), m(4, g("lz", M))), s(G0, m(sq(m([2, g("lz", M), g("T", M)])), G1))), G0, G1, gm(R, R0, R1, F0, F1)}.
%% the phases (alpha + varphi, alpha - varphi, alpha + phi)
w3([A, V, P]) -> [a(A, V), s(A, V), a(A, P)].
%% r_i on the sphere and their derivatives by sigma: r = (cos psi cos theta, sin psi cos theta, sin theta)
sphere(Ps, Th, Dp, Dt) ->
    {C, S, Ct, St} = {cs(Ps), sn(Ps), cs(Th), sn(Th)},
    {[m(C, Ct), m(S, Ct), St], [n(a(m([S, Ct, Dp]), m([C, St, Dt]))), s(m([C, Ct, Dp]), m([S, St, Dt])), m(Ct, Dt)]}.
%% d_1 alpha from G_01 = 0 in the limit
elim(R, V, P) -> [R1, R2, R3] = lists:sublist(R, 3), n(a(m(s(sq(R1), sq(R2)), V), m(sq(R3), P))).

rows("0706.1443", E) -> string_metric(E) ++ string_chain(E) ++ string_su2(E) ++ string_nr(E) ++ string_nr_chain(E) ++ metric(E) ++ limit(E) ++ su2(E, "(rml)", "(rfc)", "a") ++ nr(E) ++ nr_chain(E);
rows("0711.1524", E) -> embedding(E) ++ constraints(E) ++ charges(E) ++ limit_row(E, "S.3") ++ su2(E, "S.3", "S.3", "epsilon").

string_metric(E) ->
    M = st(), R2 = sq(g("R", M)), K = big(), {R, Rx} = sphere({11, 10}, {3, 5}, {2, 9}, {-3, 8}), Rz = fs([{1, 6}, {2, 7}, {-4, 9}]), Y = fs([{3, 4}, {-6, 5}, {2, 3}]), X = fs([{1, 9}, {5, 4}, {-7, 6}]),
    Q = env(M, [{"r", R}, {"drz", Rz}, {"drx", Rx}, {"dwz", Y}, {"dwx", X}]), {_, G0, G1, Gx} = string(M, g("kappa", M), {R, Rz, Rx, Y, X}),
    F0 = ad([K, K, K], w3(sc(d(1, K), Y))), {_, L0, L1, Lx} = string(M, K, {R, sc(d(1, K), Rz), Rx, F0, w3(X)}), [Ya, Yv, Yp] = sc(d(1, K), Y), [Xa, Xv, Xp] = X,
    P = maps:merge(env(M, [{"r", R}, {"drx", Rx}]), sp([{"kappa", K}, {"dalz", Ya}, {"dvpz", Yv}, {"dphz", Yp}, {"dalx", Xa}, {"dvpx", Xv}, {"dphx", Xp}])),
    [row("S.2", "string: G_00", E("sG00", Q), m(R2, G0)), row("S.2", "string: G_01", E("sG01", Q), m(R2, Gx)), row("S.2", "string: G_11", E("sG11", Q), m(R2, G1)),
     row("S.2", "string, limit: G_00", E("s00", P), m(R2, L0)), row("S.2", "string, limit: G_11", E("s11", P), m(R2, L1)), row("S.2", "string, limit: G_01/kappa", d(E("s01", P), K), d(m(R2, Lx), K))].
string_chain(E) ->
    M = st(), K = big(), {Ps, Th, Dp, Dt} = {f({11, 10}), f({3, 5}), f({2, 9}), f({-3, 8})}, {R, Rx} = sphere(Ps, Th, Dp, Dt), Rz = fs([{1, 6}, {2, 7}, {-4, 9}]), Y = fs([{3, 4}, {-6, 5}, {2, 3}]), {Xv, Xp} = {f({5, 4}), f({-7, 6})},
    L = fun(Yy, Rr, W) -> element(1, string(M, K, {R, sc(d(1, K), Rz), Rr, ad([K, K, K], w3(sc(d(1, K), Yy))), W})) end, Wx = w3([elim(R, Xv, Xp), Xv, Xp]), Ref = L(Y, Rx, Wx),
    [Y1 | Yr] = Y, J = m([2, bz:pi(), K, s(L([a(Y1, 1) | Yr], Rx, Wx), Ref)]), Lam = sq(m([2, bz:pi(), g("T", M), sq(g("R", M))])),
    T = sp(lists:zip(["dalt", "dvpt", "dpht"], sc(d(1, m(K, K)), Y))), Z = sp(lists:zip(["dalz", "dvpz", "dphz"], sc(d(1, K), Y))), Zt = sp(lists:zip(["dalz", "dvpz", "dphz"], sc(d(1, m(K, K)), Y))),
    P = maps:merge(maps:merge(env(M, [{"r", R}, {"drx", Rx}]), T), sp([{"kappa", K}, {"dvpx", Xv}, {"dphx", Xp}, {"psi", Ps}, {"theta", Th}, {"dpsx", Dp}, {"dthx", Dt}, {"J", J}, {"lambda", Lam}])), Ks = fun(X) -> m(K, X) end,
    V = s(L(Y, z(3), z(3)), L(Y, fs([0, 0, 1]), z(3))),
    [row("S.2", "string, limit: action, first form, times kappa", Ks(E("sS1", P)), Ref),
     row("(nstra)", "string, limit: action, second form, times kappa", Ks(E("sS2", maps:merge(P, Z))), Ref, Ks(E("sS2", maps:merge(P, Zt)))),
     row("S.2", "string: P_alpha/kappa", d(E("sJ", P), K), d(J, K)), row("S.2", "string: first coefficient over kappa", d(E("c1", P), K), d(J, m([2, bz:pi(), K]))),
     row("S.2", "string: second coefficient times kappa", Ks(E("c2", P)), V), row("(su3sc)", "string: SU(3) spin chain, times kappa", Ks(E("sS3", P)), Ref)].
%% r_3 = eps -> 0, eps = 2^-60
string_su2(E) ->
    M = st(), K = big(), Ep = d(1, K), Q = r(s(1, sq(Ep))), Ps = f({11, 10}), Dp = f({2, 9}), R = [m(Q, cs(Ps)), m(Q, sn(Ps)), Ep], Rx = [n(m([Q, sn(Ps), Dp])), m([Q, cs(Ps), Dp]), f(0)], [Ya, Yv] = fs([{3, 4}, {-6, 5}]), Xv = f({5, 4}),
    {Ref, _, _, _} = string(M, K, {R, z(3), Rx, ad([K, K, K], w3([d(Ya, K), d(Yv, K), f(0)])), w3([elim(R, Xv, 0), Xv, f(0)])}),
    P = maps:merge(env(M, [{"r", R}, {"drx", Rx}]), sp([{"kappa", K}, {"dalz", d(Ya, K)}, {"dvpz", d(Yv, K)}, {"dvpx", Xv}, {"psi", Ps}, {"dpsx", Dp}, {"dvpt", d(Yv, m(K, K))}, {"dtat", d(Ya, m([K, K, Q, Q]))}])),
    [row("(rsa)", "string: SU(2), r_3 = eps", E("sS4", P), Ref), row("(saeps)", "string: SU(2) spin chain, times kappa", m(K, E("sS5", P)), d(Ref, sq(Q)))].
string_nr(E) ->
    M = st(), K = g("kappa", M), {Al, Be} = {g("alpha", M), g("beta", M)}, Rr = g("R", M), R = fs([{1, 2}, {2, 5}, {3, 7}]), Rx = fs([{2, 9}, {-3, 8}, {5, 7}]), W = fs([{3, 4}, {-6, 5}, {2, 3}]), X = fs([{1, 9}, {5, 4}, {-7, 6}]),
    {L, G0, G1, Gx} = string(M, K, {R, sc(Be, Rx), sc(Al, Rx), ad(W, sc(Be, X)), sc(Al, X)}), A2 = sq(m([2, g("lz", M), g("T", M), Al])), D = s(A2, sq(Be)), C = [m(sq(A), s(m(D, B), m(Be, O))) || {A, B, O} <- lists:zip3(R, X, W)],
    Q = (env(M, [{"r", R}, {"drx", Rx}, {"dwx", X}, {"omega", W}, {"C", C}]))#{"A" => r(A2)}, Pf = d(sq(Rr), m(4, g("lz", M))), Cc = sum([d(sq(B), m(sq(A), D)) || {A, B} <- lists:zip(R, C)]),
    [row("S.4.1", "string: G_00", E("n00", Q), m(sq(Rr), G0)), row("S.4.1", "string: G_11", E("n11", Q), m(sq(Rr), G1)), row("S.4.1", "string: G_01", E("n01", Q), m(sq(Rr), Gx)),
     row("(NRsl)", "string: Lagrangian", E("nL", Q), L), row("S.4.1", "string: A^2", E("nA", M), A2), row("S.4.1", "string: Lagrangian by C_i", E("nLc", Q), L),
     row("S.4.1", "string: Neumann-Rosochatius Lagrangian", E("nLn", Q), n(a(L, m(Pf, a(sq(K), m(2, Cc))))))].
string_nr_chain(E) ->
    M = st(), K = g("kappa", M), B = big(), {Al, Be} = {g("alpha", M), g("beta", M)}, {R, Rx} = sphere({11, 10}, {3, 5}, {2, 9}, {-3, 8}), X = [Xa, Xv, Xp] = fs([{1, 9}, {5, 4}, {-7, 6}]),
    A2 = sq(m([2, g("lz", M), g("T", M), Al])), F = fun(Kk, Bb, Xx) -> string(M, Kk, {R, sc(Bb, Rx), sc(Al, Rx), ad([Kk, Kk, Kk], sc(Bb, w3(Xx))), sc(Al, w3(Xx))}) end, {L, _, _, Gx} = F(K, Be, X), Bl = d(Be, B), Xe = elim(R, Xv, Xp),
    {Ll, _, _, _} = F(B, Bl, [Xe, Xv, Xp]), Q = maps:merge((env(M, [{"r", R}, {"drx", Rx}]))#{"A" => r(A2)}, sp([{"dalx", Xa}, {"dvpx", Xv}, {"dphx", Xp}])), Ql = Q#{"kappa" => B, "beta" => Bl, "dalx" => Xe},
    Sc = maps:merge(env(M, [{"r", R}, {"drx", sc(Al, Rx)}]), sp([{"kappa", B}, {"dvpx", m(Al, Xv)}, {"dphx", m(Al, Xp)}, {"dalt", d(m(Bl, Xe), B)}, {"dvpt", d(m(Bl, Xv), B)}, {"dpht", d(m(Bl, Xp), B)}])),
    [row("S.4.1", "string, equal frequencies: Lagrangian", E("nLk", Q), L), row("S.4.1", "string, equal frequencies: G_01", E("nGk", Q), d(Gx, Al)),
     row("(NRlim)", "string, equal frequencies, limit: Lagrangian", E("nLl", Ql), Ll), row("S.4.1", "string: L_SC on functions of xi, and L_lim", m(B, E("sS1", Sc)), E("nLl", Ql))].

%%% membranes. The phases: (alpha + varphi, alpha - varphi, alpha + phi, alpha - phi-tilde)
w4([A, V, P, T]) -> [a(A, V), s(A, V), a(A, P), s(A, T)].
l2(M) -> sq(m([4, g("l_p", M), g("R", M)])).
kh(K) -> lists:duplicate(4, d(K, 2)).
unit(M) -> {R12, D12} = circle(M, f({2, 9})), {R34, D34} = osc34(M), {R12 ++ R34, D12, D34}.
metric(E) ->
    M = mp(), K = g("kappa", M), L2 = l2(M), {R, _, _} = unit(M), D0 = fs([{1, 6}, {2, 7}, {-4, 9}, {3, 8}]), D1 = fs([{2, 9}, {-3, 8}, {5, 7}, {1, 6}]), D2 = fs([{4, 9}, {1, 8}, {-2, 7}, {5, 6}]),
    X0 = fs([{3, 4}, {-6, 5}, {2, 3}, {9, 8}]), X1 = fs([{1, 9}, {5, 4}, {-7, 6}, {3, 5}]), X2 = fs([{7, 9}, {1, 5}, {8, 7}, {-4, 3}]), Q = env(M, [{"r", R}, {"drz", D0}, {"drx", D1}, {"dre", D2}, {"dwz", X0}, {"dwx", X1}, {"dwe", X2}]),
    Nm = fun(S, L) -> sp(lists:zip(["dal" ++ S, "dvp" ++ S, "dph" ++ S, "dpt" ++ S], L)) end, P = lists:foldl(fun maps:merge/2, Q, [Nm("z", X0), Nm("x", X1), Nm("e", X2)]), F0 = ad(kh(K), w4(X0)), Kq = sq(d(K, 2)),
    [row("(mimpc)", "membrane: G_00", E("mG00", Q), m(L2, s(gm(R, D0, D0, X0, X0), Kq))), row("(mimpc)", "membrane: G_02", E("mG02", Q), m(L2, gm(R, D0, D2, X0, X2))), row("(mimpc)", "membrane: G_12", E("mG12", Q), m(L2, gm(R, D1, D2, X1, X2))),
     row("S.3", "membrane, new coordinates: G_00", E("mN00", P), m(L2, s(gm(R, D0, D0, F0, F0), Kq))), row("S.3", "membrane, new coordinates: G_01", E("mN01", P), m(L2, gm(R, D0, D1, F0, w4(X1)))),
     row("S.3", "membrane, new coordinates: G_12", E("mN12", P), m(L2, gm(R, D1, D2, w4(X1), w4(X2))))].
%% the limit, with d_1 alpha and d_2 alpha from G_01 = G_02 = 0; Y = kappa d_0 of the coordinates
nu([A, B, C, D]) -> [s(sq(A), sq(B)), sq(C), n(sq(D))].
el4(R, L) -> n(sum([m(A, B) || {A, B} <- lists:zip(nu(R), L)])).
limit(E) ->
    M = mp(), K = big(), L2 = l2(M), {R, _, _} = unit(M), D0 = sc(d(1, K), fs([{1, 6}, {2, 7}, {-4, 9}, {3, 8}])), D1 = fs([{2, 9}, {-3, 8}, {5, 7}, {1, 6}]), Y = [Ya, Yv, Yp, Yt] = sc(d(1, K), fs([{3, 4}, {-6, 5}, {2, 3}, {9, 8}])), X = [Xa, Xv, Xp, Xt] = fs([{1, 9}, {5, 4}, {-7, 6}, {3, 5}]),
    F0 = ad(kh(K), w4(Y)), G01 = fun(A) -> gm(R, D0, D1, F0, w4([A, Xv, Xp, Xt])) end, Q = maps:merge(env(M, [{"r", R}]), sp([{"kappa", K}, {"dalz", Ya}, {"dvpz", Yv}, {"dphz", Yp}, {"dptz", Yt}, {"dali", Xa}, {"dvpi", Xv}, {"dphi", Xp}, {"dpti", Xt}])),
    [row("S.3", "membrane, limit: G_00", E("m00", Q), m(L2, s(gm(R, D0, D0, F0, F0), sq(d(K, 2))))), row("S.3", "membrane, limit: G_01/kappa", d(E("m0i", Q), K), d(m(L2, gm(R, D0, D1, F0, w4(X))), K)),
     row("S.3", "membrane, limit: -d_1 alpha from G_01 = 0", E("dai", Q), d(G01(f(0)), s(G01(f(1)), G01(f(0)))))] ++ limit_row(E, "(limml)").
limit_row(E, Lb) ->
    M = mp(), K = big(), {R = [R1, R2, R3, R4], _, _} = unit(M), D0 = sc(d(1, K), fs([{1, 6}, {2, 7}, {-4, 9}, {3, 8}])), D1 = fs([{2, 9}, {-3, 8}, {5, 7}, {1, 6}]), D2 = fs([{4, 9}, {1, 8}, {-2, 7}, {5, 6}]),
    [Ya | Yr] = sc(d(1, K), fs([{3, 4}, {-6, 5}, {2, 3}, {9, 8}])), X1 = fs([{5, 4}, {-7, 6}, {3, 5}]), X2 = fs([{1, 5}, {8, 7}, {-4, 3}]),
    {Ref, _} = membrane(M, K, {R, D0, D1, D2, ad(kh(K), w4([Ya | Yr])), w4([el4(R, X1) | X1]), w4([el4(R, X2) | X2])}),
    Q = env(M, [{"r", R}, {"drx", D1}, {"dre", D2}, {"droz", Yr}, {"drox", X1}, {"droe", X2}, {"mk", [a(sq(R1), sq(R2)), sq(R3), sq(R4)]}, {"nk", nu(R)}]),
    [row(Lb, "membrane, limit: Lagrangian", E("Lk", Q#{"kappa" => K, "dalz" => Ya}), Ref)].
%% r_3, r_4 = a (sin, cos)(b sigma_2 + c(tau)); Nm = the name of a in the paper. The last step at a = 2^-60 with a b as before
su2(E, L1, L2, Nm) ->
    K = big(), M1 = mp(), Ab = m(g("a", M1), g("b", M1)), Small = M1#{"a" => d(1, K), "b" => m(Ab, K)}, [Ya, Yv] = sc(d(1, K), fs([{3, 4}, {-6, 5}])), Xv = f({5, 4}), Cd = d({4, 5}, K),
    F = fun(M, Ay, Yy, Xx, Dp) ->
        {R12, D12} = circle(M, Dp), {R34, D34} = osc34(M), R = R12 ++ R34, B = g("b", M),
        {L, _} = membrane(M, K, {R, z(2) ++ sc(d(Cd, B), D34), D12 ++ z(2), z(2) ++ D34, ad(kh(K), w4([Ay, Yy, f(0), f(0)])), w4([el4(R, [Xx, 0, 0]), Xx, f(0), f(0)]), z(4)}),
        {L, (env(M, [{"r", R}, {"drx", D12}]))#{Nm => g("a", M), "kappa" => K, "dalz" => Ay, "dvpz" => Yy, "dvpx" => Xx, "psi" => {11, 10}, "dpsx" => Dp}, s(1, sq(g("a", M)))} end,
    {La, Qa = #{"r_1" := R1, "r_2" := R2}, _} = F(M1, Ya, Yv, Xv, f({2, 9})), {Ls, Qs, Es} = F(Small, Ya, Yv, Xv, f({2, 9})),
    %% J = 2 pi 2 pi dL/d(d_t alpha-tilde), lambda-tilde = 4 pi J (2 pi V/kappa), V = the coefficient of psi'^2 in -L
    Lt = fun(M) -> {L0, _, Ea} = F(M, f(0), f(0), f(0), f(0)), {Lk, _, _} = F(M, d(Ea, K), f(0), f(0), f(0)), {Lp, _, _} = F(M, f(0), f(0), f(0), f(1)), P2 = m(2, bz:pi()), J = m([P2, P2, K, s(Lk, L0)]), d(m([2, P2, J, P2, s(L0, Lp)]), K) end,
    Mt = case Nm of "a" -> M1; _ -> Small end,
    case Nm of "a" -> [row(L1, "membrane, r_3 and r_4 fixed: Lagrangian, first form", E("Lc1", Qa#{"droz_1" => Yv, "drox_1" => Xv, "mk_1" => a(sq(R1), sq(R2)), "nk_1" => s(sq(R1), sq(R2))}), La)]; _ -> [] end ++
    [row(L1, "membrane, r_3 and r_4 fixed: Lagrangian", E(case Nm of "a" -> "Lc2"; _ -> "Lc" end, Qa), La), row(L2, "membrane: SU(2) spin chain", E("Ls", Qs#{"dtaz" => d(Ya, Es)}), d(Ls, Es)), row("S.3", "lambda-tilde", E("lt", Mt#{Nm => g("a", Mt)}), Lt(Mt))].

%%% the Neumann-Rosochatius system: xi = alpha sigma_1 + beta tau, eta = gamma sigma_2 + delta tau; P = mu_1', mu_2'
ans(M, K, W12, Om, P, De) ->
    {R12, D12} = circle(M, f({5, 9})), {R34, D34} = osc34(M), {Al, Be, Ga} = {g("alpha", M), g("beta", M), g("gamma", M)}, R = R12 ++ R34,
    {L, C} = membrane(M, K, {R, sc(Be, D12) ++ sc(De, D34), sc(Al, D12) ++ z(2), z(2) ++ sc(Ga, D34), ad(W12 ++ [Om, Om], sc(Be, P) ++ z(2)), sc(Al, P) ++ z(2), z(4)}),
    A2 = sq(m([8, g("lz", M), g("T_2", M), g("l_p", M), g("R", M), g("a", M), g("b", M), Al, Ga])), Cs = [m(sq(A), s(m(s(A2, sq(Be)), X), m(Be, O))) || {A, X, O} <- lists:zip3(R12, P, W12)],
    {L, C, A2, Cs, (env(M, [{"r", R}, {"drx", D12}, {"dwx", P}, {"omega", W12}, {"C", Cs}]))#{"A" => r(A2), "epsilon" => g("a", M), "omega" => Om, "delta" => De, "kappa" => K}}.
w12() -> fs([{3, 4}, {-6, 5}]).
p12() -> fs([{1, 9}, {5, 4}]).
pf(M) -> d(l2(M), m(4, g("lz", M))).
%% C^2/(r^2 (A^2 - beta^2))
c2(M, A2, Cs) -> {R12, _} = circle(M, f(0)), sum([d(sq(C), m(sq(X), s(A2, sq(g("beta", M))))) || {C, X} <- lists:zip(Cs, R12)]).
kw(M) -> s(sq(d(g("kappa", M), 2)), sq(m(g("a", M), g("omega", M)))).
embedding(E) ->
    M = mp(), K = g("kappa", M), De = f({2, 9}), R = fs([{1, 2}, {2, 5}, {3, 7}, {5, 8}]), Dx = fs([{2, 9}, {-3, 8}, {5, 7}, {1, 6}]), Dy = fs([{4, 9}, {1, 8}, {-2, 7}, {5, 6}]), W = fs([{3, 4}, {-6, 5}, {2, 3}, {9, 8}]), Px = fs([{1, 9}, {5, 4}, {-7, 6}, {3, 5}]), Py = fs([{7, 9}, {1, 5}, {8, 7}, {-4, 3}]),
    {Al, Be, Ga} = {g("alpha", M), g("beta", M), g("gamma", M)}, {L, _} = membrane(M, K, {R, ad(sc(Be, Dx), sc(De, Dy)), sc(Al, Dx), sc(Ga, Dy), ad(W, ad(sc(Be, Px), sc(De, Py))), sc(Al, Px), sc(Ga, Py)}),
    Q = (env(M, [{"r", R}, {"drx", Dx}, {"dre", Dy}, {"dwx", Px}, {"dwe", Py}, {"omega", W}]))#{"delta" => De}, {Lr, _, A2, _, Qr} = ans(M, K, w12(), g("omega", M), p12(), De), {L0, _, _, Cs, Q0} = ans(M, K, w12(), g("omega", M), p12(), f(0)),
    {R12, _} = circle(M, f(0)),
    [row("S.2.1", "membrane: Lagrangian, general r_a, mu_a", E("L", Q), L), row("S.2.1", "membrane: Lagrangian, r_1(xi), r_3(eta)", E("Lr", Qr), Lr), row("S.2.1", "membrane: A^2", E("A2", M#{"epsilon" => g("a", M)}), A2),
     row("S.2.1", "membrane: dmu_a/dxi, from the conserved momentum", E("mu", Q0#{"C_a" => hd(Cs), "r_a" => hd(R12), "omega_a" => hd(w12())}), hd(p12())),
     row("S.2.1", "membrane: Neumann-Rosochatius Lagrangian", E("Ln", Q0), n(a(L0, m(pf(M), a(kw(M), m(2, c2(M, A2, Cs)))))))].
%% H from G_00 + .. = 0 and G_01 = 0, which need not hold at the numbers chosen: their multiples are added to the right side
constraints(E) ->
    M = mp(), Be = g("beta", M), {_, [C0, C1, _], A2, _, Q} = ans(M, g("kappa", M), w12(), g("omega", M), p12(), f(0)), G = d(C1, g("alpha", M)), B2 = sq(Be),
    [row("S.2.1", "membrane: Hamiltonian, from the constraints", E("H", Q), a(E("Hr", Q), d(s(m(a(A2, B2), C0), m([4, Be, A2, G])), s(A2, B2)))),
     row("(effcs)", "membrane: sum of omega_a C_a, from G_01", E("G1", Q), s(m(a(A2, B2), G), m(Be, C0)))].
%% omega = 0; the momenta are derivatives of the Lagrangian by the velocities
charges(E) ->
    M = mp(), K = g("kappa", M), Al = g("alpha", M), W = w12(), F = fun(Kk, Ww) -> element(1, ans(M, Kk, Ww, f(0), p12(), f(0))) end, {_, _, _, Cs, Q} = ans(M, K, W, f(0), p12(), f(0)), {R12, _} = circle(M, f(0)), P2 = m(2, bz:pi()),
    %% L is quadratic in the velocities
    Dv = fun(G) -> d(s(G(f(1)), G(f(-1))), 2) end, Pe = n(Dv(fun(X) -> F(a(K, X), W) end)), [W1, W2] = W, J1 = Dv(fun(X) -> F(K, [a(W1, X), W2]) end), J2 = Dv(fun(X) -> F(K, [W1, a(W2, X)]) end),
    St = st(), Rs = fs([{1, 2}, {2, 5}]) ++ [r(s(1, sum([sq(X) || X <- fs([{1, 2}, {2, 5}])])))], Ws = fs([{3, 4}, {-6, 5}, {2, 3}]), Xs = fs([{1, 9}, {5, 4}, {-7, 6}]), {As, Bs} = {g("alpha", St), g("beta", St)}, Dd = s(sq(As), sq(Bs)),
    Ci = [m(sq(A), s(m(Dd, X), m(Bs, O))) || {A, X, O} <- lists:zip3(Rs, Xs, Ws)],
    [row("S.2.2", "membrane: E, density over xi", E("E", Q), d(m(P2, Pe), Al)), row("S.2.2", "membrane: J_1, density over xi", E("J", Q#{"C_a" => hd(Cs), "r_a" => hd(R12), "omega_a" => W1}), d(m(P2, J1), Al)),
     row("S.2.2", "membrane: sum of J_a/omega_a over E/kappa", E("EJ", Q), d(m(K, a(d(J1, W1), d(J2, W2))), Pe)),
     row("S.2.2", "string: sum of J_a/omega_a over E/kappa", E("sEJ", env(St, [{"omega", Ws}, {"C", Ci}])), sum([d(m(sq(A), a(O, m(Bs, X))), O) || {A, X, O} <- lists:zip3(Rs, Xs, Ws)]))].
nr(E) ->
    M = mp(), {L, _, A2, Cs, Q} = ans(M, g("kappa", M), w12(), g("omega", M), p12(), f(0)),
    [row("(NRml)", "membrane: Lagrangian", E("ML", Q), L), row("S.4.2", "membrane: A-tilde^2", E("MA", M), A2), row("S.4.2", "membrane: Neumann-Rosochatius Lagrangian", E("MLn", Q), n(a(L, m(pf(M), a(kw(M), m(2, c2(M, A2, Cs)))))))].
nr_chain(E) ->
    M = mp(), K = g("kappa", M), B = big(), Be = g("beta", M), Bl = d(Be, B), {Xa, Xv} = {f({1, 9}), f({5, 4})}, H = fun(Mm, Kk, A) -> ans(Mm, Kk, fs([d(Kk, 2), d(Kk, 2)]), d(Kk, 2), [a(A, Xv), s(A, Xv)], f(0)) end,
    Nq = fun(Q, A) -> Q#{"dtax" => A, "dvpx" => Xv, "psi" => {11, 10}, "dpsx" => {5, 9}} end, {L, [_, G1, _], _, _, Q} = H(M, K, Xa), Lm = M#{"beta" => Bl}, {[R1, R2], _} = circle(M, f(0)), E1 = s(1, sq(g("a", M))),
    Ae = n(d(m(s(sq(R1), sq(R2)), Xv), E1)), {Ll, _, _, _, Ql} = H(Lm, B, Ae), Ga1 = (Nq(Ql, Ae))#{"gamma" => f(1)}, Al = g("alpha", M),
    [row("S.4.2", "membrane, equal frequencies: Lagrangian", E("MLk", Nq(Q, Xa)), L), row("S.4.2", "membrane, equal frequencies: G_01", E("MGk", Nq(Q, Xa)), d(G1, Al)),
     row("(MNRlim)", "membrane, equal frequencies, limit: Lagrangian", E("MLl", Nq(Ql, Ae)), Ll), row("(MNRlimp)", "membrane, equal frequencies, limit: by psi", E("MLp", Nq(Ql, Ae)), d(Ll, E1)),
     row("S.4.2", "membrane: (rfc) on functions of xi, and (MNRlimp)", E("Ls", M#{"kappa" => B, "psi" => {11, 10}, "dtaz" => m(Bl, Ae), "dvpz" => m(Bl, Xv), "dvpx" => m(Al, Xv), "dpsx" => m(Al, {5, 9})}), E("MLp", Ga1))].

run(Id, Dir) ->
    F = bz:load(Dir, Id), E = fun(N, M) -> bz:ev(maps:get(N, F), M) end,
    bz:table(Id, title(Id), [fun() -> rows(Id, E) end]).
title("0706.1443") -> "Spin chain from membrane and the Neumann-Rosochatius integrable system";
title("0711.1524") -> "Integrable systems from membranes on AdS4 x S7".
