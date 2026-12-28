%% Finite-size giant magnons on the eta-deformed AdS5 x S5 and their structure constants: arXiv:1406.0628, 1412.6668,
%% 1502.00610, 1601.00127. Printed formulas from formulas.config in the folder of the paper; reference: the metric, the first integrals and the
%% worldsheet integrals. h = 2 eta/(1 - eta^2) (the papers' eta with a tilde), S = 1 - chi, chi_eta = 1 + 1/h^2.
%% Units: alpha = omega_1 = 1, beta = -v, kappa^2 = W, omega_2 = u, C_2 = K; T = g sqrt(1 + h^2), g = 1; c_Delta = 1.
-module(eta_magnons).
-export([ids/0, run/2, solve/3, vx/4]).
-import(bz, [f/1, a/2, s/2, m/2, m/1, sum/1, d/2, r/1, n/1, sq/1, ip/2, pw/2, g/1, sn/1, cs/1, lg/1, ev/2, row/4, row/5, erow/4, erow/5, fl/1]).

ids() -> ["1406.0628", "1412.6668", "1502.00610", "1601.00127"].
h() -> {3, 4}.                                                                     % eta = 1/3
one() -> {{3, 10}, {81, 100}}.                                                     % v, W; u = K = 0
dyo() -> {{3, 10}, {2, 5}, {19, 20}, {1, 50}}.                                     % v, u, W, K
eps() -> pq_mp:ldexp({mp, 1, 0}, -60).
points() -> [{{13, 10}, {3, 4}}, {{11, 5}, {2, 5}}].                               % p, h
dq() -> f({43, 10}).
at(P, L) -> io_lib:format("~ts, p=~p", [L, element(1, P) / element(2, P)]).

%%% the solution
%% polynomials in chi, lowest power first
pm(A, B) -> lists:foldl(fun({I, C}, R) -> pa(R, lists:duplicate(I, f(0)) ++ [m(C, D) || D <- B]) end, [], lists:enumerate(0, A)).
pa([X | A], [Y | B]) -> [a(X, Y) | pa(A, B)];
pa([], B) -> B;
pa(A, []) -> A.
pe(A, X) -> lists:foldr(fun(C, R) -> a(C, m(R, X)) end, f(0), A).
%% chi'^2 (1 - v^2)^2/4 = chi S G [(1 + v^2) W - C1^2/S - K^2 G/chi - S - u^2 chi/G], G = 1 + h^2 S, C1 = v W - u K: energy constraint
quartic({V, U, W, K}, H) ->
    H2 = sq(H), S = [1, -1], G = [a(1, H2), n(H2)], C = [0, 1], C1 = s(m(V, W), m(U, K)), SG = pm(S, G),
    lists:foldl(fun pa/2, [], [pm([m(a(1, sq(V)), W)], pm(C, SG)), pm([n(sq(C1))], pm(C, G)), pm([n(sq(K))], pm(S, pm(G, G))),
                               pm([-1], pm(C, pm(S, SG))), pm([n(sq(U))], pm(C, pm(C, S)))]).
%% real roots, largest first: Newton from above, then division
proots([_]) -> [];
proots(Q) ->
    Dq = [m(I, C) || {I, C} <- tl(lists:enumerate(0, Q))],
    X = newton(Q, Dq, f(20), 400), {Rem, Quo} = lists:foldl(fun(C, {Y, L}) -> Z = a(C, m(Y, X)), {Z, [Z | L]} end, {f(0), []}, lists:reverse(Q)), _ = Rem,
    [X | proots(tl(Quo))].
newton(_, _, X, 0) -> X;
newton(Q, Dq, X, N) -> D = pe(Dq, X), case bz:zero(D) of true -> X; false -> Y = d(pe(Q, X), D), case abs(fl(Y)) < 1.0e-100 of true -> s(X, Y); false -> newton(Q, Dq, s(X, Y), N - 1) end end.
sroots({V, W}, H) -> {a(1, d(1, sq(H))), s(1, m(sq(V), W)), s(1, W), f(0)}.

%% int dsigma F(chi) over the magnon; F a tree in {v, c}
int(F, Env, V, H, {Ce, Cp, Cm, Cn}) ->
    m(d(s(1, sq(V)), H), bz:chi_int({'/', F, {f, sqrt, [{'-', {v, ce}, {v, c}}]}}, Env#{ce => Ce}, {Cp, Cm, Cn})).
%% E, J1, J2 over T, and the angle, from the momentum densities and phi_1'
dens({V, U, W, K} = X, H) ->
    [Ce, Cp, Cm, Cn] = proots(quartic(X, H)), D = s(1, sq(V)), C1 = s(m(V, W), m(U, K)), C = {v, c}, S = {'-', 1, C}, I = fun(F) -> int(F, #{h2 => sq(H), c1 => C1, k => f(K), v => f(V), u => f(U), d => D}, V, H, {Ce, Cp, Cm, Cn}) end,
    G = {'+', 1, {'*', {v, h2}, S}}, F1 = {'/', {'-', {'/', {v, c1}, S}, {v, v}}, {v, d}}, F2 = {'/', {'-', {'/', {'*', {v, k}, G}, C}, {'*', {v, v}, {v, u}}}, {v, d}},
    {m(r(W), I(1)), I({'*', S, {'-', 1, {'*', {v, v}, F1}}}), I({'*', {'/', C, G}, {'-', {v, u}, {'*', {v, v}, F2}}}), I(F1)}.
env({V, U, W, K}, H, {Ce, Cp, Cm, Cn}) ->
    #{"v" => V, "u" => U, "W" => W, "K_2" => K, "etaT" => H, "kappa" => r(W), "alpha" => 1, "beta" => n(V), "omega_1" => 1, "omega_2" => U, "C_2" => K, "C_1" => s(m(V, W), m(U, K)),
      "chi_eta" => Ce, "chi_p" => Cp, "chi_m" => Cm, "chi_n" => Cn, "T" => 1, "epsilon" => d(m(s(Ce, Cp), s(Cm, Cn)), m(s(Ce, Cm), s(Cp, Cn)))}.
env1({V, W} = X, H) -> env({V, 0, W, 0}, H, sroots(X, H)).

%% charges with one spin, from the elliptic forms, which run/2 compares with the integrals: {E, J1 (over T), p, eps}
ch({V, W} = X, H) ->
    {Ce, Cp, Cm, _} = sroots(X, H), Ep = d(m(Cm, s(Ce, Cp)), m(Cp, s(Ce, Cm))), Q = d(2, m(H, r(m(Cp, s(Ce, Cm))))), K = bz:el_kc(Ep),
    {m([Q, r(W), s(1, sq(V)), K]), m(Q, s(m(Cp, K), m(Cm, bz:el_pic(s(1, d(Cm, Cp)), Ep)))),
     mom(X, H), Ep}.
solve(Ep, P, H) ->
    F = fun([V, Q]) -> X = {V, a(1, m(Q, Ep))}, [s(mom(X, H), P), d(s(element(4, ch(X, H)), Ep), Ep)] end,
    S2 = sq(sn(d(P, 2))), V0 = d(cs(d(P, 2)), r(a(1, m(sq(H), S2)))), W1 = n(d(m(a(1, sq(H)), s(1, sq(V0))), a(1, m(sq(H), sq(V0))))),
    [V, Q] = bz:newton(F, [V0, W1], 12), {V, a(1, m(Q, Ep))}.
%% the momentum: 1412.6668's form with the sign that makes it the angle for v > 0, which run/2 compares with the integral
mom(X, H) ->
    {Ce, Cp, Cm, _} = sroots(X, H), Ep = d(m(Cm, s(Ce, Cp)), m(Cp, s(Ce, Cm))),
    m([d(m(2, Cm), H), r(d(s(1, Cp), m([Cp, s(1, Cm), s(Ce, Cm)]))), s(bz:el_pic(d(s(Cp, Cm), m(Cp, s(1, Cm))), Ep), bz:el_kc(Ep))]).

%%% structure constants: kinds as bz:vertex, for one spin; L = -(2 - (1 + v^2) W - 2 chi)/(1 - v^2)
vx(Kind, J, {V, W} = X, H) ->
    D = s(1, sq(V)), A = s(2, m(a(1, sq(V)), W)), C = {v, c}, R = sroots(X, H), Env = #{a => A, w => f(W), d => D},
    I = fun(F) -> int(F, Env, V, H, R) end, P = {'^', C, {J, 2}}, L = {'/', {'-', {'*', 2, C}, {v, a}}, {v, d}},
    case Kind of
        dilaton -> m(bz:sech(4 + J, W), I({'*', P, {'+', {v, w}, L}}));
        primary -> S = bz:sech(J, W), s(m([s(m(2, bz:sech(J + 2, W)), S), W, I(P)]), m(S, I({'*', P, L})));
        level -> m(bz:sech(dq(), W), I({'^', L, J}))
    end.
%% g d(E - J1)/dg at fixed J1 and p, over T
lam({V, W} = X, H) ->
    J = fun([V1, W1]) -> element(2, ch({V1, W1}, H)) end, Pp = fun([V1, W1]) -> mom({V1, W1}, H) end, De = fun([V1, W1]) -> {E, J1, _, _} = ch({V1, W1}, H), s(E, J1) end,
    L = [f(V), f(W)], [Dv, Dw] = bz:gauss([[bz:grad(J, L, 1), bz:grad(J, L, 2), n(J(L))], [bz:grad(Pp, L, 1), bz:grad(Pp, L, 2), f(0)]]), _ = X,
    sum([De(L), m(bz:grad(De, L, 1), Dv), m(bz:grad(De, L, 2), Dw)]).

%% parameters of the expansions at the point {P, H}
epar(E, {P, H}, Names) ->
    X = solve(eps(), P, H), {En, J1, _, _} = ch(X, H), T = r(a(1, sq(H))), V0 = d(cs(d(P, 2)), r(a(1, m(sq(H), sq(sn(d(P, 2))))))),
    E0 = #{"p" => P, "etaT" => H, "g" => 1, "J_1" => m(T, J1), "v_0" => V0, "epsilon" => eps(), "Delta" => 1, "phi_1" => P},
    {X, m(T, En), m(T, J1), lists:foldl(fun(N, M) -> M#{N => E(N, M)} end, E0, Names)}.
%% j next to an integer: the expansions have removable poles of Gamma at even j
jj(K) -> a(K, pq_mp:ldexp({mp, 1, 0}, -100)).
co(Z, L) -> d(s(Z, L), eps()).
%% leading term and coefficient of eps of a formula in Var, linear in it, against the exact Z
pair(Eq, T, F, Var, Env, Scale, Z) ->
    A = F(Env#{Var => f(0)}), B = d(s(F(Env#{Var => Scale}), A), eps()),
    [erow(Eq, [T, ", leading term"], A, Z), erow(Eq, [T, ", coefficient of eps"], B, co(Z, A))].
%% the same with a corrected form G of the coefficient of eps
pair(Eq, T, F, G, Var, Env, Scale, Z) ->
    [L, R] = pair(Eq, T, F, Var, Env, Scale, Z), A = G(Env#{Var => f(0)}), [L, setelement(5, R, d(s(G(Env#{Var => Scale}), A), eps()))].

run("1406.0628" = Id, Dir) ->
    F = bz:load(Dir, Id), E = fun(N, X) -> ev(maps:get(N, F), X) end, X = dyo(), H = h(), Q = quartic(X, H), R = proots(Q),
    [Ce, Cp, Cm, Cn] = R, En = env(X, H, {Ce, Cp, Cm, Cn}), C = f({2, 5}), {V, _, W, _} = X, X1 = {V, W}, E1 = env1(X1, H), Ld = lists:last(Q),
    J = [fun() -> [row("(V1)", "chi'^2 from the energy constraint, chi=2/5", E("V1", En#{"chi" => C}), d(m(4, pe(Q, C)), sq(s(1, sq(V))))),
                   row("(cpf)", "leading coefficient of the quartic: eta^2", sq(H), Ld)] ++
                  [row("(roots" ++ [$0 + K] ++ ")", ["symmetric function ", integer_to_list(K), " of the four roots"], E("roots" ++ [$0 + K], En),
                       d(m(case K rem 2 of 0 -> 1; 1 -> -1 end, lists:nth(5 - K, Q)), Ld)) || K <- [1, 2, 3, 4]] end,
         fun() -> {E0, J1, J2, P1} = dens(X, H), [row("(Esf)", "E, dyonic", E("Esf", En), E0), row("(J1f)", "J1, dyonic", E("J1f", En), J1), row("(J2f)", "J2, dyonic", E("J2f", En), J2),
                                                  row("(adf)", "angle, dyonic", E("adf", En), P1)] end,
         fun() -> [row("p.8", "chi_m by eps, one spin", E("chi_m", E1), maps:get("chi_m", E1))] ++ [row("(" ++ N ++ ")", "relation between the roots, one spin (= 0)", E(N, E1), f(0)) || N <- ["roots1r", "roots2r", "roots3r"]] end] ++
        [fun() -> {{V1, W1}, En1, J1, M} = epar(E, Pt, ["v_1", "v_2"]), M1 = M#{"v" => V1}, T = fun(L) -> at(P, L) end, Le = lg(eps()), T2 = m(2, r(a(1, sq(Hp)))),
                  L0 = E("fr", M1#{"epsilon" => 0}), _ = T2,
                  [erow("(v0sol)", T("v_0"), E("v_0", M1), V1), erow("(v1v2)", T("v, coefficient of eps"), a(maps:get("v_1", M), m(maps:get("v_2", M), Le)), co(V1, E("v_0", M1))),
                   erow("(chisol)", T("W_1"), E("W_1", M1), co(W1, 1)), erow("(chisol)", T("chi_p, coefficient of eps"), s(E("chi_p1", M1), m([2, maps:get("v_0", M), maps:get("v_2", M), Le])), co(s(1, m(sq(V1), W1)), s(1, sq(maps:get("v_0", M))))),
                   erow("(eps)", T("eps/eps(J1,p)"), d(E("eps", M1), eps()), f(1)), erow("(fr)", T("E - J1, leading term"), L0, s(En1, J1)),
                   erow("(fr)", T("E - J1, coefficient of eps"), co(E("fr", M1), L0), co(s(En1, J1), L0))] end || {P, Hp} = Pt <- points()],
    bz:table(Id, "Finite-size giant magnons on eta-deformed AdS5 x S5", J);

run("1412.6668" = Id, Dir) ->
    F = bz:load(Dir, Id), E = fun(N, X) -> ev(maps:get(N, F), X) end, X = {V, W} = one(), H = h(), En = env1(X, H), C = f({2, 5}),
    %% -L/2 with T = 1 from the metric: g_theta (1 - v^2) theta'^2 + S ((phi')^2 - (phi_t)^2), F1' = v (W/S - 1)/(1 - v^2)
    D = s(1, sq(V)), S = s(1, C), Gt = d(1, a(1, m(sq(H), S))), F1 = d(m(V, s(d(W, S), 1)), D), Th = d(pe(quartic({V, 0, W, 0}, H), C), m([sq(D), C, S])),
    L = m({-1, 2}, sum([m([D, Gt, Th]), m(S, s(sq(F1), sq(s(1, m(V, F1)))))])),
    J = [fun() -> [row("(Le3)", "Lagrangian on the solution, chi=2/5", E("Le3", En#{"chi" => C}), L)] end,
         fun() -> [row("(C1)", "C3 of the dilaton", E("C1", En), vx(dilaton, 0, X, H)), row("(epsil)", "eps", E("epsil", En), maps:get("epsilon", En)),
                   row("(C10)", "C3 without deformation", E("C10", (bz1(X))), bz:vertex(dilaton, 0, {V, 0, W, 0, 0}))] end,
         fun() -> {E0, J1, _, P1} = dens({V, 0, W, 0}, H), [row("(J1)", "J1", E("J1", En), J1), row("(2.17)", "p", E("p", En), P1, n(E("p", En))), row("(E1)", "E", E("E", En), E0),
                   row("own", "E, J1, p used below: largest difference + 1", a(1, mx([s(element(1, ch(X, H)), E0), s(element(2, ch(X, H)), J1), s(mom(X, H), P1)])), f(1))] end,
         fun() -> [row("(check)", "C3 = 8/(3 sqrt(1+eta^2)) dDelta/dg, any eps", vx(dilaton, 0, X, H), m({8, 3}, lam(X, H)))] end] ++
        [fun() -> {X1, En1, J1, M} = epar(E, Pt, []), V0 = maps:get("v_0", M), Le = lg(eps()), H2 = sq(Hp), Q = a(1, m(H2, sq(V0))), Y = s(1, sq(V0)),
                  V2 = d(m(V0, Y), 4), V11 = d(m([V0, Y, s(a(1, m(H2, s(2, sq(V0)))), m(lg(16), Q))]), m(4, Q)), W1 = n(d(m(a(1, H2), Y), Q)),
                  M1 = M#{"v_1" => V11, "v_2" => V2, "chi_p0" => Y, "chi_p1" => sum([Y, n(m([2, V0, V11])), n(d(sq(Y), Q))]), "chi_p2" => n(m([2, V0, V2])), "W_1" => W1},
                  Z = vx(dilaton, 0, X1, Hp), T = fun(N) -> at(P, N) end, Lin = fun(N) -> fun(Mm) -> eplog(maps:get(N, F), Mm, Le) end end,
                  pair("(CLO1)", T("C3 by chi_p, W"), Lin("CLO1"), "epsilon", M1, eps(), Z) ++ pair("(CLO2)", T("C3 by v"), Lin("CLO2"), "epsilon", M1, eps(), Z) ++
                  pair("(C3)", T("C3 by p, eps"), Lin("C3"), "epsilon", M1, eps(), Z) ++
                  [erow("(C3f)", T("C3 by p, J1: coefficient of eps"), co(E("C3f", M1), E("C3f", M1#{"J_1" => f(4000)})), co(Z, E("C3f", M1#{"J_1" => f(4000)}))),
                   erow("(fr)", T("E - J1 by p, J1: coefficient of eps"), co(E("fr", M1), E("fr", M1#{"J_1" => f(4000)})), co(s(En1, J1), E("fr", M1#{"J_1" => f(4000)})))]
         end || {P, Hp} = Pt <- points()],
    bz:table(Id, "A HHL 3-point correlation function in the eta-deformed AdS5 x S5", J);

run("1502.00610" = Id, Dir) ->
    F = bz:load(Dir, Id), E = fun(N, X) -> ev(maps:get(N, F), X) end, X = {V, W} = one(), H = h(), En = (env1(X, H))#{"D" => dq()}, U = {V, 0, W, 0, 0}, C = f({2, 5}),
    J = [fun() -> [row("(ecs)", "dX dX, chi=2/5", E("ecs", En#{"chi" => C}), n(d(sum([2, n(m(a(1, sq(V)), W)), n(m(2, C))]), s(1, sq(V))))),
                   row("p.8", "primary scalar, j=1", E("pr1", En), vx(primary, 1, X, H)), row("p.10", "dilaton, j=1", E("d1", En), vx(dilaton, 1, X, H)),
                   row("p.10", "dilaton, j=1, no deformation", E("d1lim", En), bz:vertex(dilaton, 1, U))] end] ++
        [fun() -> Ej = En#{"j" => K}, T = fun(L) -> io_lib:format("~ts, j=~b", [L, K]) end,
                  Pl = m([2, pw(bz:pi(), {3, 2}), d(g({K, 2}), g({1 + K, 2})), pw(s(1, m(sq(V), W)), {K - 1, 2}), d(1, r(W)), hyb(K, X)]),
                  [row("(c3prsf)", T("primary scalar"), E("c3prsf", Ej), vx(primary, K, X, H)), row("p.8", T("primary scalar, no deformation"), E("prlim", Ej), bz:vertex(primary, K, U), Pl),
                   row("(etadj)", T("dilaton, second form"), m([2, pw(bz:pi(), {3, 2}), E("d_b", Ej)]), vx(dilaton, K, X, H)),
                   row("(etadj)", T("dilaton, third form"), E("d_c", Ej), vx(dilaton, K, X, H)), row("(dud)", T("dilaton, no deformation"), E("dud", Ej), bz:vertex(dilaton, K, U))] end || K <- [1, 2, 3]] ++
        [fun() -> [row("(qf)", io_lib:format("general formula, second form, q=~b", [K]), qf(2, K, X, H), vx(level, K, X, H)), row("(qf)", io_lib:format("general formula, third form, q=~b", [K]), qf(3, K, X, H), vx(level, K, X, H))] end || K <- [1, 2, 3, 4]] ++
        [fun() -> [row("p.12", "q=1", E("q1", En), vx(level, 1, X, H)), row("p.12", "q=2", E("q2", En), vx(level, 2, X, H)),
                   row("p.12", "q=1, no deformation", E("q1lim", En), bz:vertex(level, 1, U, dq())), row("p.13", "q=2, no deformation", E("q2lim", En), bz:vertex(level, 2, U, dq()))] end],
    bz:table(Id, "Some three-point correlation functions in the eta-deformed AdS5 x S5", J);

run("1601.00127" = Id, Dir) ->
    F = bz:load(Dir, Id), E = fun(N, X) -> ev(maps:get(N, F), X) end, X = one(), H = h(), En = env1(X, H),
    J = [fun() -> Ej = En#{"j" => K}, T = fun(L) -> io_lib:format("~ts, j=~b", [L, K]) end, [row("(etadjW)", T("dilaton"), E("etadjW", Ej), vx(dilaton, K, X, H)), row("(c3prf)", T("primary scalar"), E("c3prf", Ej), vx(primary, K, X, H))] end || K <- [1, 2, 3]] ++
        [fun() -> [row("(epsW)", "eps by v, W", E("epsW", En), maps:get("epsilon", En))] end] ++
        [fun() -> {{V1, W1}, _, _, M} = epar(E, Pt, ["v_1", "v_2", "W_1", "f"]), Le = lg(eps()), T = fun(L) -> at(P, L) end,
                  [erow("(W1)", T("W_1"), maps:get("W_1", M), co(W1, 1)), erow("(v1)", T("v, coefficient of eps"), a(maps:get("v_1", M), m(maps:get("v_2", M), Le)), co(V1, maps:get("v_0", M))),
                   erow("(f)", T("16 exp(-f)/eps"), d(m(16, bz:ex(n(maps:get("f", M)))), eps()), f(1))] end || {P, _} = Pt <- points()] ++
        [fun() -> {X1, _, _, M} = epar(E, Pt, ["f"]), Z = vx(Kd, K, X1, Hp), T = fun(L) -> at(P, io_lib:format("~p j=~b~s", [Kd, K, L])) end,
                  Fn = fun(N) -> fun(Mm) -> E(N, Mm#{"j" => jj(K)}) end end,
                  Cf = fun(Eq, N) -> pair(Eq, T(""), Fn(N), Fn(N ++ "c"), "X", M, d(eps(), 16), Z) end, Pl = fun(Eq, N) -> pair(Eq, T(""), Fn(N), "X", M, d(eps(), 16), Z) end,
                  case {Kd, K} of {dilaton, 1} -> Pl("(fcd)", "fcd") ++ Cf("(fcd1)", "fcd1"); {dilaton, 2} -> Pl("(fcd)", "fcd") ++ Pl("(fcd2)", "fcd2"); {dilaton, _} -> Pl("(fcd)", "fcd");
                                  {primary, 1} -> Cf("(appj)", "appj") ++ Cf("(app1)", "app1"); {primary, _} -> Cf("(appj)", "appj") end end
          || {P, Hp} = Pt <- points(), {Kd, K} <- [{dilaton, 1}, {dilaton, 2}, {dilaton, 3}, {primary, 1}, {primary, 3}, {primary, 4}]] ++
        [fun() -> {P, _} = hd(points()), Y = bz:solve(eps(), P, f(0)), M = #{"p" => P, "J_1" => element(2, bz:charges(Y)), "g" => 1, "j" => jj(K)}, M1 = M#{"f" => E("fud", M)}, T = fun(L) -> at(P, io_lib:format("~s j=~b, no deformation", [L, K])) end,
                  pair("(dun)", T("dilaton"), fun(Mm) -> E("dun", Mm) end, "X", M1, d(eps(), 16), bz:vertex(dilaton, K, Y)) ++
                  case K of                                                          % a pole of Gamma at j = 2: there eps log eps appears
                      2 -> [erow("new", at(P, "primary j=2, 64/3 sin(p/2)^2 J1/g exp(-f)"), m([{64, 3}, sq(sn(d(P, 2))), maps:get("J_1", M), d(eps(), 16)]), bz:vertex(primary, 2, Y))];
                      _ -> [erow("(upr)", T("primary"), E("upr", M1#{"X" => d(eps(), 16)}), bz:vertex(primary, K, Y))] end end || K <- [1, 2, 3, 4]],
    bz:table(Id, "Semiclassical structure constants in the eta-deformed AdS5 x S5: leading finite-size corrections", J).

bz1({V, W}) -> Cp = s(1, m(sq(V), W)), Cm = s(1, W), #{"chi_p" => Cp, "chi_m" => Cm, "epsilon" => d(Cm, Cp)}.
mx(L) -> lists:foldl(fun(X, A) -> case fl(s(abs_(X), A)) > 0 of true -> abs_(X); false -> A end end, f(0), L).
abs_({mp, M, E}) -> {mp, abs(M), E}.
%% eps log eps inside a formula that is to be linear in eps: log eps is kept at its value
eplog(T, Env, Le) -> ev(sublog(T), Env#{"Le" => Le}).
sublog({f, log, [{v, "epsilon"}]}) -> {v, "Le"};
sublog({f, F, L}) -> {f, F, [sublog(X) || X <- L]};
sublog({O, A, B}) when O =/= v, O =/= mp -> {O, sublog(A), sublog(B)};
sublog(X) -> X.
%% the bracket of the primary scalar without deformation, from (c3prsf) at eta = 0
hyb(J, {V, W}) ->
    Z = d(m(s(1, sq(V)), W), s(1, m(sq(V), W))), F = fun(B) -> pq_mpk:eval({f, hyp2f1, [{1, 2}, B, 1, Z]}, #{}, 400) end,
    s(m(s(1, d(m(a(1, m(J, sq(V))), W), 1 + J)), F({1 - J, 2})), m(s(1, m(sq(V), W)), F({-1 - J, 2}))).
%% (qf), typed in from the paper: the sums over Appell functions
qf(Form, Q, {V, W} = X, H) ->
    {Ce, Cp, Cm, _} = sroots(X, H), A = s(2, m(a(1, sq(V)), W)), H2 = sq(H), G = d(g(d(dq(), 2)), g(d(a(dq(), 1), 2))), B = d(-2, A), N = m([pw(bz:pi(), {3, 2}), G, case Q rem 2 of 0 -> 1; 1 -> -1 end, ip(A, Q), d(1, ip(s(1, sq(V)), Q - 1))]),
    case Form of
        2 -> m([N, d(1, m([r(W), H, r(s(Ce, Cm))])), sum([m([bz:binom(Q, K), ip(B, K), pw(Cm, {2 * K - 1, 2}), bz:appell({1, 2}, {1, 2}, {1 - 2 * K, 2}, 1, d(s(Cp, Cm), s(Ce, Cm)), n(d(s(Cp, Cm), Cm)))]) || K <- lists:seq(0, Q)])]);
        3 -> Y = a(1, m(H2, W)), Vw = m(s(1, sq(V)), W),
             m([N, d(1, r(m([W, Y, Cp]))), sum([m([bz:binom(Q, K), ip(m(B, Cp), K), bz:appell({1, 2}, K, {1 - 2 * K, 2}, 1, d(m(H2, Vw), Y), d(m(a(1, H2), Vw), m(Y, Cp)))]) || K <- lists:seq(0, Q)])])
    end.
