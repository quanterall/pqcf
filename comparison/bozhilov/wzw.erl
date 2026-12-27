%% arXiv:1204.1322, the semiclassical three-point function in Euclidean AdS3. References: the 2 x 2 matrix equation of the currents, whose residues follow
%% from the Ward identities (resid/1); the action by numerical variation; Upsilon_b by its integral (ups/2); F by quadrature of log gamma (ff/1).
%% The equations hold for independent z and z-bar, so all variables are real: z-bar and w-bar are other real numbers.
-module(wzw).
-export([ids/0, run/2]).
-import(bz, [f/1, a/2, s/2, m/1, m/2, sum/1, d/2, r/1, n/1, lg/1, ex/1, g/1, sq/1, ip/2, ev/2, q/6, grad/3, row/4, row/5, erow/4, erow/5, fl/1, pi/0]).
ids() -> ["1204.1322"].
run(Id, Dir) ->
    T = bz:load(Dir, Id), E = fun(K, N) -> ev(maps:get(K, T), N) end,
    bz:table(Id, "Semiclassical 3-point function in Euclidean AdS3", [fun() -> model(E) end, fun() -> dims(E) end, fun() -> quantum(E) end, fun() -> kz(E) end, fun() -> blocks(T, E) end, fun() -> group(E) end, fun() -> sources(E) end, fun() -> action(E) end]).

%%% parameters: eta_i, the points z_1 > z_2 > z_3 and x_1 > x_2 > x_3, z and x
eta() -> [f({3, 10}), f({1, 4}), f({1, 3})].
zs() -> [f({7, 3}), f({6, 5}), f({1, 4})].
xs() -> [f({9, 4}), f({7, 5}), f({1, 3})].
z0() -> f({16, 5}).
x0() -> f({14, 5}).
combos([E1, E2, E3]) -> #{"eta_1" => E1, "eta_2" => E2, "eta_3" => E3, "hs" => sum([E1, E2, E3]), "hcc" => s(a(E1, E2), E3), "hbb" => s(a(E1, E3), E2), "haa" => s(a(E2, E3), E1)}.
pts(L, [P1, P2, P3]) -> #{L ++ "_1" => P1, L ++ "_2" => P2, L ++ "_3" => P3, L ++ "_12" => s(P1, P2), L ++ "_23" => s(P2, P3), L ++ "_13" => s(P1, P3)}.
env(Z, X) -> mg([combos(eta()), pts("z", zs()), pts("x", xs()), #{"z" => Z, "x" => X}]).
mg(L) -> lists:foldl(fun(A, B) -> maps:merge(B, A) end, #{}, L).

%%% the matrix of the chiral equation, d_z g = sum_i A_i g/(z - z_i). A source at x = 0 has A = (eta, 0; p, -eta): weight under dilations; the shift x_i conjugates it.
%% p_i = -d/dx_i log of the 3-point function's x-dependence is fixed by sum_i A_i = 0; the sign by phi = -2 eta log|z - z_i|, from the source term of the action.
resid({[E1, E2, E3], [X1, X2, X3]}) ->
    {H12, H13, H23} = {s(a(E1, E2), E3), s(a(E1, E3), E2), s(a(E2, E3), E1)}, [A, B, C] = [d(H12, s(X1, X2)), d(H13, s(X1, X3)), d(H23, s(X2, X3))],
    [{E, X, P} || {E, X, P} <- [{E1, X1, n(a(A, B))}, {E2, X2, s(A, C)}, {E3, X3, a(B, C)}]].
amat(Z) ->
    L = lists:zip(resid({eta(), xs()}), zs()),
    S = fun(F) -> sum([d(F(R), s(Z, Zi)) || {R, Zi} <- L]) end,
    D = S(fun({E, X, P}) -> a(E, m(X, P)) end), {D, S(fun({E, X, P}) -> n(a(m([2, X, E]), m([X, X, P]))) end), S(fun({_, _, P}) -> P end), n(D)}.
wz(E, Z) -> E("w", env(Z, x0())).
%% d_w G at x for G = G0 + (y - w) G2 at z: V = (1, -x) v = (x - x_2) G up to a constant
dw(E, Z, G0, G2, X) ->
    N = env(Z, X), W = E("w", N), X2 = maps:get("x_2", N), V = fun(Xx) -> m(s(Xx, X2), a(G0, m(s(yy(E, Z, Xx), W), G2))) end,
    V1 = V(f(0)), V2 = s(V1, V(f(1))), {A, B, C, D} = amat(Z), Dv = s(a(m(A, V1), m(B, V2)), m(X, a(m(C, V1), m(D, V2)))),
    d(Dv, m(s(X, X2), grad(fun([Q]) -> wz(E, Q) end, [Z], 1))).
yy(E, Z, X) -> E("y", env(Z, X)).
xw(E, Z) -> W = wz(E, Z), [X1, X2, X3] = xs(), K = d(m(W, s(X1, X3)), s(X2, X3)), d(s(X1, m(K, X2)), s(1, K)).            % y(x) = w

%%% Section 2: the metric, action and currents for the group element (2.2), at arbitrary fields and derivatives
gmat(P, C, B) -> mm(mm({f(1), C, f(0), f(1)}, {ex(n(P)), f(0), f(0), ex(P)}), {f(1), f(0), B, f(1)}).
mm({A, B, C, D}, {P, Q, R, S}) -> {a(m(A, P), m(B, R)), a(m(A, Q), m(B, S)), a(m(C, P), m(D, R)), a(m(C, Q), m(D, S))}.
inv({A, B, C, D}) -> {D, n(B), n(C), A}.
dm(F) -> H = pq_mp:ldexp({mp, 1, 0}, -110), {P, Q} = {F(H), F(n(H))}, list_to_tuple([d(s(X, Y), m(2, H)) || {X, Y} <- lists:zip(tuple_to_list(P), tuple_to_list(Q))]).
fields([Z, B]) -> P = fun(L) -> sum([m([C, ip(Z, I), ip(B, J)]) || {C, I, J} <- L]) end,
    {P([{{1, 3}, 0, 0}, {{2, 5}, 1, 0}, {{-1, 7}, 0, 1}, {{3, 4}, 1, 1}, {{1, 6}, 2, 1}]), P([{{4, 7}, 0, 0}, {{1, 5}, 1, 0}, {{5, 9}, 0, 1}, {{-2, 3}, 1, 1}, {{1, 4}, 1, 2}]), P([{{2, 9}, 0, 0}, {{-3, 5}, 1, 0}, {{1, 8}, 0, 1}, {{3, 7}, 1, 1}, {{1, 5}, 2, 1}])}.
model(E) ->
    Pt = [f({2, 7}), f({3, 5})], {P, C, B} = fields(Pt), D = fun(I, K) -> grad(fun(Y) -> element(K, fields(Y)) end, Pt, I) end, [Pz, Cz, Bz , Pb, Cb, _] = [D(I, K) || I <- [1, 2], K <- [1, 2, 3]],
    N = #{"phi" => P, "Ym" => C, "Yb" => B, "phz" => Pz, "phb" => Pb, "Ymz" => Cz, "Ybz" => Bz, "Ymb" => Cb, "x" => f({5, 7}), "xb" => f({3, 8}), "dph" => Pz, "dYm" => Cz, "dYb" => Bz},
    G = {G11, G12, _, _} = gmat(P, C, B), Dg = dm(fun(H) -> gmat(a(P, m(H, Pz)), a(C, m(H, Cz)), a(B, m(H, Bz))) end), {M1, M2, M3, M4} = mm(inv(G), Dg), {J1, J2, J3, J4} = mm(Dg, inv(G)),
    {A1, A2, A3, A4} = G, {X, Xb} = {f({5, 7}), f({3, 8})},
    L = fun([Q, Qc, Qb, Z1, Z2, Z3, Y1, Y2, _]) -> E("S", #{"phi" => Q, "Ym" => Qc, "Yb" => Qb, "phz" => Z1, "Ymz" => Z2, "Ybz" => Z3, "phb" => Y1, "Ymb" => Y2}) end,
    Jet = fun(Y) -> tuple_to_list(fields(Y)) ++ [grad(fun(U) -> element(K, fields(U)) end, Y, I) || I <- [1, 2], K <- [1, 2, 3]] end,
    El = fun(K) -> sum([grad(fun(Y) -> grad(L, Jet(Y), 3 * I + K) end, Pt, I) || I <- [1, 2]] ++ [n(grad(L, Jet(Pt), K))]) end,
    Dd = fun(K) -> grad(fun(Y) -> grad(fun(U) -> element(K, fields(U)) end, Y, 1) end, Pt, 2) end,
    [row("(param)", "group element, component 11", E("g11", N), G11), row("(param)", "group element, component 12", E("g12", N), G12), row("S.2", "metric ds^2", E("ds2", N), d(sum([sq(M1), m([2, M2, M3]), sq(M4)]), 2)),
     row("(eqm)", "variation of phi in the action (2.3), over 2", s(Dd(1), E("e1", N)), d(El(1), 2)),
     row("(eqm)", "variation of gamma-bar in the action (2.3)", grad(fun(Y) -> {Q, _, _} = fields(Y), m(grad(fun(U) -> element(2, fields(U)) end, Y, 2), ex(m(2, Q))) end, Pt, 1), El(3)),
     row("(chcur)", "current J/k, component 11", E("J11", N), J1), row("(chcur)", "current J/k, component 12", E("J12", N), J2), row("(chcur)", "current J/k, component 21", E("J21", N), J3), row("(chcur)", "current J/k, component 22", E("J22", N), J4),
     row("(vert)", "V by phi and gamma", E("V", N), sum([A1, n(m(Xb, A2)), n(m(X, A3)), m([X, Xb, A4])]))].

%%% scaling dimensions
dims(E) ->
    B = f({3, 5}), J = f({-7, 4}), N = #{"b" => B, "j" => J, "alpha" => n(m(J, B))}, Su = fun(J1, B1) -> n(m([sq(B1), J1, a(J1, 1)])) end, Et = f({3, 10}), B2 = sm(-120), Jh = n(d(Et, B2)), Sq = fun(X) -> n(m([B2, X, a(X, 1)])) end,
    Fu = fun(S) -> s(a(Sq(Jh), Sq(f({1, 2}))), Sq(a(Jh, {S, 2}))) end,
    [row("(sudim)", "Sugawara dimension by alpha", E("su2", N), Su(J, B)), row("(sudim)", "Sugawara dimension by the Liouville dimension", E("su3", N), Su(J, B)), erow("(heav)", "b^2 times the dimension for heavy charges", E("hv", #{"eta" => Et}), m(B2, Sq(Jh))),
     erow("S.3", "dimensions in the fusion to j + 1/2", n(Et), Fu(1)), erow("S.3", "dimensions in the fusion to j - 1/2", Et, Fu(-1)),
     erow("(formdim)", "h, the limit of b^2 alpha (Q - alpha)", E("h", #{"eta" => Et}), m(Et, sum([B2, 1, n(Et)])))].
sm(N) -> pq_mp:ldexp({mp, 1, 0}, N).

%%% Upsilon_b(eta/b): b^2 log = ups - A^2 log b, A = 1/2 - eta + b^2/2, from its integral over t = 2 b e^s
ups(Eta, B2) ->
    A = sum([f({1, 2}), n(Eta), d(B2, 2)]), U = {v, u}, Sh = fun(X) -> {'/', {'-', {f, exp, [X]}, {f, exp, [{'-', 0, X}]}}, 2} end, X = Sh({'*', {v, a}, U}),
    Rt = s(a(1, B2), m(2, case fl(A) < 0.0 of true -> n(A); false -> A end)), Top = lg(d(120, Rt)), Mid = f({17, 4}), Env = #{a => A, b2 => B2, rt => Rt},
    I = fun(Tr, Lo, Hi) -> {P, Q} = {trunc(fl(f(Lo))), trunc(fl(f(Hi)))}, pq_mpk:integrate({'let', u, {f, exp, [{v, s}]}, Tr}, s, Env, f(Lo), f(Hi), [f(K) || K <- lists:usort([-40, -20, -10, -5, -2, 0, 1, 2, 3] ++ lists:seq(6, 60, 2)), K > P, K < Q], 240, #{kernel => rust}) end,
    T = {'-', {'*', {'*', {v, a}, {v, a}}, {f, exp, [{'*', -2, U}]}}, {'/', {'*', {v, b2}, {'*', X, X}}, {'*', Sh({'*', {v, b2}, U}), Sh(U)}}},
    Far = {'-', 0, {'/', {'*', {v, b2}, {f, exp, [{'-', 0, {'*', {v, rt}, U}}]}}, {'-', 1, {f, exp, [{'*', -2, {'*', {v, b2}, U}}]}}}},      % u > 70, where exp(-u) and exp(-|A| u) are negligible
    {case fl(Top) < 5.5 of true -> I(T, -60, Top); false -> a(I(T, -60, Mid), I(Far, Mid, Top)) end, sq(A)}.
lup(X, B) -> {I, A2} = ups(m(X, B), sq(B)), d(s(I, m(A2, lg(B))), sq(B)).
%% F(eta) = int_{1/2}^eta (log Gamma(x) - log Gamma(1 - x)) dx in Rust: over the distance y from the singular end 0 or 1, with Stirling's series at y + 40, 1 - y + 40
ff(Eta0) ->
    Eta = f(Eta0), Y = {v, y}, Up = fl(Eta) > 0.5, End = case Up of true -> s(1, Eta); false -> Eta end, Lg = {'-', lgam(Y), lgam({'-', 1, Y})},
    I = pq_mpk:integrate(Lg, y, #{}, End, f({1, 2}), [], 240, #{kernel => rust}), n(I).
lgam(X) ->
    Z = {v, z}, W = {v, w}, Pr = lists:foldl(fun(K, A) -> {'*', A, {'+', X, K}} end, X, lists:seq(1, 39)), [C1 | Cs] = lists:reverse([d(bern(2 * K), 2 * K * (2 * K - 1)) || K <- lists:seq(1, 32)]),
    {'let', z, {'+', X, 40}, {'let', w, {'/', 1, {'*', Z, Z}}, {'-', {'+', {'-', {'*', {'-', Z, {1, 2}}, {f, log, [Z]}}, Z}, {'+', d(lg(m(2, pi())), 2), {'/', lists:foldl(fun(C, A) -> {'+', C, {'*', W, A}} end, C1, Cs), Z}}}, {f, log, [Pr]}}}}.
bern(N) -> lists:nth(N + 1, bernl(64)).
bernl(N) -> case get({bern, N}) of undefined -> L = lists:foldl(fun(M, B) -> B ++ [case M of 0 -> f(1); _ -> n(d(sum([m(bz:binom(M + 1, K), lists:nth(K + 1, B)) || K <- lists:seq(0, M - 1)]), M + 1)) end] end, [], lists:seq(0, N)), put({bern, N}, L), L; L -> L end.
fargs(L) ->
    #{"eta_1" := E1, "eta_2" := E2, "eta_3" := E3, "hs" := Hs, "haa" := A, "hbb" := B, "hcc" := C} = combos(L), [{"Fs", Hs}, {"Fa", A}, {"Fb", B}, {"Fc", C}, {"Fx", m(2, E1)}, {"Fy", m(2, E2)}, {"Fz", m(2, E3)}].
fenv(L) -> maps:from_list(pm(fun({K, X}) -> {K, ff(X)} end, [{"Fo", f(0)} | fargs(L)])).
pm(F, L) -> S = self(), [receive {R, X} -> X end || R <- [begin R = make_ref(), spawn_link(fun() -> S ! {R, F(X)} end), R end || X <- L]].
quantum(E) ->
    B2 = sm(-60), Lb = m(-30, lg(2)), Et = f({3, 10}), {I, A2} = ups(Et, B2), F3 = ff(Et), Nu = f({7, 5}), N = combos(eta()), #{"hs" := Hs} = N,
    U = fun(X) -> {P, Q} = ups(X, B2), s(P, m(Q, Lb)) end, #{"haa" := Ha, "hbb" := Hb, "hcc" := Hc} = N,
    LogC = sum([n(m([B2, a(1, d(n(Hs), B2)), lg(Nu)])) | pm(fun({C, X}) -> m(C, U(X)) end, [{1, s(Hs, B2)}, {1, Ha}, {1, Hb}, {1, Hc}, {-1, B2} | [{-1, m(2, X)} || X <- eta()]])]),
    B = f({4, 5}), Q = a(B, d(1, B)), R = fun(Al) -> s(lup(s(Al, Q), B), lup(s(Al, B), B)) end, P = fun(Al) -> lg(E("ad2", #{"Al" => Al, "Q" => Q, "b" => B})) end, W = fun(Fu) -> sum(pm(fun({C, X}) -> m(C, Fu(a(Q, X))) end, [{1, {1, 10}}, {1, {3, 10}}, {-2, {1, 5}}])) end,
    Bl = sm(-15), Sg = f({7, 3}),
    [erow("(Fint)", "b^2 log Upsilon(eta/b) at b = 2^-30", F3, s(I, m(A2, Lb)), s(F3, m(sq(s(Et, {1, 2})), Lb))), row("S.3", "F(0) = F(1)", ff(0), ff(1)),
     erow("(quasit)", "-b^2 log C at b = 2^-30", E("qs", mg([N, fenv(eta()), #{"nu" => Nu}])), LogC),
     row("(adst)", "C/C_L: second difference of its log in alpha_123", W(P), W(R), n(W(P))),
     erow("(light)", "Upsilon(b sigma)/Upsilon(b) at b = 2^-15", E("li", #{"b" => Bl, "sigma" => Sg}), ex(s(lup(m(Bl, Sg), Bl), lup(Bl, Bl))))].

%%% the KZ equation and the matrix equations
tl(E, W) -> [H1, H2, H3] = [E("h", #{"eta" => X}) || X <- eta()], a(d(H1, sq(W)), a(d(H3, sq(s(1, W))), d(sum([H1, H3, n(H2)]), m(W, s(1, W))))).
kz(E) ->
    Z = z0(), X = x0(), N0 = env(Z, X), W = E("w", N0), Y = E("y", N0), {G0, G2} = {f({5, 7}), f({-3, 4})}, N = N0#{"w" => W, "y" => Y, "Gy" => G2, "Gv" => a(G0, m(s(Y, W), G2)), "Tw" => tl(E, W)}, [H1, H2, H3] = [E("h", #{"eta" => Q}) || Q <- eta()],
    [Z1, Z2, Z3] = zs(), Lz = fun([P1, P2, P3]) -> n(sum([m(sum([H1, H2, n(H3)]), lg(s(P1, P2))), m(sum([H2, H3, n(H1)]), lg(s(P2, P3))), m(sum([H1, H3, n(H2)]), lg(s(P1, P3)))])) end,
    Tr = sum([a(d(H, sq(s(Z, P))), d(grad(Lz, zs(), I), s(Z, P))) || {H, P, I} <- [{H1, Z1, 1}, {H2, Z2, 2}, {H3, Z3, 3}]]),
    Xw = xw(E, Z), G0p = a(dw(E, Z, G0, G2, Xw), G2), G2p = d(s(dw(E, Z, G0, G2, X), s(G0p, G2)), s(Y, W)), M = fun(K) -> E(K, N) end, Hs = maps:get("hs", N),
    A = fun(Q) -> E("m11", N#{"w" => Q}) end, Gg = a(d(m(A(W), G0), s(1, Hs)), G2), Ggp = sum([d(m(grad(fun([Q]) -> A(Q) end, [W], 1), G0), s(1, Hs)), d(m(A(W), G0p), s(1, Hs)), G2p]),
    [row("(tem)", "energy-momentum tensor by w", E("T2", N#{"h_1" => H1, "h_3" => H3, "hd" => sum([H1, H3, n(H2)])}), Tr), row("(kz)", "KZ equation: dG/dw", M("kz"), dw(E, Z, G0, G2, X)),
     row("(maf)", "matrix equation: dG_0/dw", a(m(M("m11"), G0), m(M("m12"), G2)), G0p), row("(maf)", "matrix equation: dG_2/dw", a(m(M("m21"), G0), m(M("m22"), G2)), G2p),
     row("(maf2)", "after the gauge transformation: dG_0/dw", m(M("b12"), Gg), G0p), row("(maf2)", "after the gauge transformation: dG_2/dw", m(M("b21"), G0), Ggp)].

%%% the solutions. The contour integrals run over p, with the distance t = p^8 from the singular end
gp(E, W, S) -> N = maps:put("w", W, combos(eta())), {P, A, B} = case S of p -> {"Pp", "Gp0", "Gp2"}; m -> {"Pm", "Gm0", "Gm2"} end, C = E(P, N), {m(C, E(A, N)), m(C, E(B, N))}.
nw(E) -> r(E("N2", combos(eta()))).
blocks(T, E) ->
    Z = z0(), X = x0(), N = env(Z, X), W = E("w", N), Y = E("y", N), Nw = N#{"w" => W, "y" => Y},
    D = fun(S) -> grad(fun([Q]) -> {A, B} = gp(E, Q, S), a(A, m(s(Y, Q), B)) end, [W], 1) end, Rf = fun(S) -> {A, B} = gp(E, W, S), dw(E, Z, A, B, X) end,
    Dl = fun(S) -> F = fun([Q]) -> element(1, gp(E, Q, S)) end, grad(fun([Q]) -> grad(F, [Q], 1) end, [W], 1) end, V = fun(S) -> {A, B} = gp(E, W, S), a(A, m(s(Y, W), B)) end,
    L = fun(K, U, Extra, Jac) -> lists:foldr(fun({Nm, Q}, B) -> {'let', Nm, Q, B} end, {'*', Jac, num(maps:get(K, T))}, [{"u", U} | Extra]) end, Tv = {v, t}, I = fun(Tr, Hi) -> q({'let', t, {'^', {v, p}, 8}, {'*', {'*', 8, {'^', {v, p}, 7}}, Tr}}, p, Nw, 0, r(r(r(Hi))), []) end, Wv = {v, "w"}, Rc = {'/', 1, Tv},
    Ip = a(I(L("ip", {'+', 1, Tv}, [{"um", Tv}, {"uw", {'+', Tv, {'-', 1, Wv}}}], 1), 1), I(L("ip", Rc, [{"um", {'-', Rc, 1}}, {"uw", {'-', Rc, Wv}}], {'*', Rc, Rc}), {1, 2})),
    Im = a(I(L("im", Tv, [{"wu", {'-', Wv, Tv}}], 1), d(W, 2)), I(L("im", {'-', Wv, Tv}, [{"wu", Tv}], 1), d(W, 2))),
    #{"eta_1" := E1, "hs" := Hs, "haa" := Ha, "hbb" := Hb, "hcc" := Hc} = N, K = d(s(1, Hs), s(1, m(2, E1))),
    Cn = fun(A, B, C) -> Q = s(s(C, A), B), {d(m(g(C), g(Q)), m(g(s(C, A)), g(s(C, B)))), d(m(g(C), g(n(Q))), m(g(A), g(B)))} end, {A1, B1} = Cn(Hb, s(Hs, 1), m(2, E1)), {A2, B2} = Cn(s(1, Hc), Ha, s(2, m(2, E1))),
    [row("(solwz)", "G+ in the KZ equation: dG/dw", D(p), Rf(p)), row("(solwz)", "G- in the KZ equation: dG/dw", D(m), Rf(m)), row("(blockL)", "the first component of G+: second derivative", n(m(tl(E, W), element(1, gp(E, W, p)))), Dl(p)), row("(blockL)", "the first component of G-: second derivative", n(m(tl(E, W), element(1, gp(E, W, m)))), Dl(m)),
     row("(solwz)", "G+ as a contour integral", m(E("Ip", Nw), Ip), V(p)), row("(solwz)", "G- as a contour integral", m(E("Im", Nw), Im), V(m)), row("(Nwzw)", "N^2, from the monodromy at w = 1", E("N2", N), n(d(m(A1, B1), m([K, K, A2, B2]))))].
num(X) -> bz:prep(X, #{}).

%%% the group element of the solution
%% {u_1+, u_1-, u_2+, u_2-} at w, x
us(E, W, X) ->
    N = (env(z0(), X))#{"w" => W}, Sn = r(nw(E)), [{Ap, Bp}, {Am, Bm}] = [gp(E, W, S) || S <- [p, m]], U = fun({A, B}, Np) -> Q = N#{"Np" => Np, "Go" => A, "Gt" => B}, {m(E("u1", Q), E("g1", Q)), m(E("u2", Q), B)} end,
    {P1, P2} = U({Ap, Bp}, Sn), {M1, M2} = U({Am, Bm}, d(1, Sn)), {P1, M1, P2, M2}.
fie(E, W, Wb) -> X1 = hd(xs()), {A, B, C, D} = us(E, W, X1), {Ab, Bb, Cb, Db} = us(E, Wb, X1), Ep = a(m(C, Cb), m(D, Db)), {lg(Ep), n(d(a(m(A, Cb), m(B, Db)), Ep)), n(d(a(m(Ab, C), m(Bb, D)), Ep)), a(m(A, Ab), m(B, Bb))}.
group(E) ->
    Z = z0(), X = x0(), N = env(Z, X), W = E("w", N), Y = E("y", N), Wb = f({2, 5}), P0 = [W, Wb], F = fun(K) -> fun([A, B]) -> element(K, fie(E, A, B)) end end, {Ph, C, B, U11} = fie(E, W, Wb),
    D = fun(K, I) -> grad(F(K), P0, I) end, D2 = fun(K) -> grad(fun(Q) -> grad(F(K), Q, 1) end, P0, 2) end, X1 = hd(xs()), {U1, V1, U2, V2} = us(E, W, X1), {Ub, Vb, Uc, Vc} = us(E, Wb, X1), {P1, M1, P2, M2} = us(E, W, X),
    G = fun(S) -> {A0, A2} = gp(E, W, S), a(A0, m(s(Y, W), A2)) end, Pf = E("p2", N), Ps = [a(P1, m(Pf, P2)), a(M1, m(Pf, M2))],
    [row("(xexp)", "V by psi_1 and psi_2", sum([sq(Q) || Q <- Ps]), E("Vf", N#{"Nn" => nw(E), "Gp" => G(p), "Gq" => G(p), "Gm" => G(m), "Gn" => G(m)})), row("(solsb)", "determinant of h", f(1), s(m(U1, V2), m(V1, U2))),
     row("(sols)", "e^(-phi) + |gamma|^2 e^phi", U11, a(ex(n(Ph)), m([C, B, ex(Ph)]))), row("(solsa)", "component 12 of g = h h^+", a(m(U1, Uc), m(V1, Vc)), m(C, ex(Ph)), n(a(m(U1, Uc), m(V1, Vc)))),
     row("(eqm)", "the solution: d dbar phi", E("e1", #{"phi" => Ph, "Ybz" => D(3, 1), "Ymb" => D(2, 2)}), D2(1)), row("(eqm)", "the solution: d dbar gamma", m([-2, D(1, 1), D(2, 2)]), D2(2)), row("(eqm)", "the solution: d dbar gamma-bar", m([-2, D(1, 2), D(3, 1)]), D2(3)),
     row("(solsa)", "component 21 of g = h h^+", a(m(U2, Ub), m(V2, Vb)), m(B, ex(Ph)), n(a(m(U2, Ub), m(V2, Vb))))].

%%% near the first source
sources(E) ->
    H = sm(-100), Z1 = hd(zs()), X1 = hd(xs()), Z = a(Z1, H), X = a(X1, H), N = (env(Z, X))#{"Nn" => nw(E)}, {U1, V1, U2, V2} = us(E, E("w", N), X1), P2 = lg(sq(V2)),
    [erow("(ftpl)", "u_1+ near z_1", E("a1", N), U1), erow("(stpl)", "(x - x_1) u_2+ near z_1", E("a2", N), m(H, U2)), erow("(lead)", "(x - x_1) u_2- near z_1", E("a3", N), m(H, V2)), erow("(ftmn)", "u_1- near z_1", E("a4", N), V1),
     erow("(leadrep)", "log |psi_1+|^2 near z_1", n(P2), lg(sq(U1))), erow("(Xone)", "2 phi near z_1", a(E("ph", N), E("X1", N)), m(2, lg(a(sq(U2), sq(V2)))))].

%%% the action with sources
pairs(L, Zs, Xs) -> [E1, E2, E3] = L, [Z1, Z2, Z3] = Zs, [X1, X2, X3] = Xs, [{E1, E2, E3, s(Z1, Z2), s(X1, X2)}, {E1, E3, E2, s(Z1, Z3), s(X1, X3)}, {E2, E3, E1, s(Z2, Z3), s(X2, X3)}].
%% b^2 times (3.31), the part without the F's
act(E, L) ->
    B = f({2, 3}), Dl = fun(K, X) -> E(K, #{"eta" => X, "b" => B}) end, C = fun(K, P, Q, R) -> sum([Dl(K, P), Dl(K, Q), n(Dl(K, R))]) end,
    m(sq(B), sum([a(E("Sz", #{"dl" => C("dl", P, Q, R), "lz" => lg(sq(Zp))}), E("Sx", #{"jl" => C("jl", P, Q, R), "lx" => lg(sq(Xp))})) || {P, Q, R, Zp, Xp} <- pairs(L, zs(), xs())])).
%% the derivative by eta_i: numerical, also F'; the part with the F's is linear in them
action(E) ->
    L = eta(), H = sm(-60), Fe = fenv(L), N = env(z0(), x0()), Fp = pm(fun({K, X}) -> {K, d(s(ff(a(X, H)), ff(s(X, H))), m(2, H))} end, fargs(L)),
    Un = fun(I) -> [f(case J of I -> 1; _ -> 0 end) || J <- [1, 2, 3]] end,
    Dr = fun(I) -> n(a(grad(fun(Y) -> act(E, Y) end, L, I), E("SF", maps:from_list([{"Fo", f(0)} | [{K, m(X, C)} || {{K, X}, {K, C}} <- lists:zip(Fp, fargs(Un(I)))]])))) end,
    Rot = fun([P, Q, R], 1) -> [P, Q, R]; ([P, Q, R], 2) -> [Q, R, P]; ([P, Q, R], 3) -> [R, P, Q] end, Xi = fun(I) -> E("X1", mg([N, combos(Rot(L, I)), pts("z", Rot(zs(), I)), pts("x", Rot(xs(), I))])) end,
    B = f({2, 3}), Pw = maps:from_list(lists:append([[{K ++ T, sum([Q(P1), Q(P2), n(Q(P3))])} || {K, Q} <- [{"dd", fun(X) -> n(d(sq(X), sq(B))) end}, {"jj", fun(X) -> n(d(X, sq(B))) end}]] || {T, {P1, P2, P3, _, _}} <- lists:zip(["c", "b", "a"], pairs(L, zs(), xs()))])),
    One = [f({1, 5}), f({9, 20}), f({7, 20})], Qs = fun(Fv) -> E("qs", mg([N, Fv, #{"nu" => f(1)}])) end,
    [row("(syst)", "X_" ++ [$0 + I] ++ ", minus the derivative of the action", Xi(I), Dr(I)) || I <- [1, 2, 3]] ++
    [row("(fin)", "log of the 3-point function, times -b^2", s(Qs(Fe), m(sq(B), lg(E("cc", maps:merge(N, Pw))))), a(act(E, L), E("SF", Fe))), row("S.3", "log of the constant for eta_123 = 1", f(0), Qs(fenv(One)))].
