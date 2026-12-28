%% Finite-size giant magnons and their dispersion relations: arXiv:1005.2508 (S3 with twisted boundary conditions; its constant Lambda is 1/2), 1106.3686
%% (gamma-deformed RP3 in CP3), 0810.2079 (CP3, with the Luescher term), 1711.09252 (Schroedinger space). Printed formulas from
%% formulas.config in the folder of the paper; reference: Virasoro constraints, momentum densities from the metric, and their integrals.
%% Units: alpha = 1, beta = -v, the frequency of the large angular momentum is 1 (0810.2079: kappa = 2 w; 1711.09252: omega = 1).
-module(magnons_fs).
-export([ids/0, run/2, solve/4]).
-import(bz, [f/1, a/2, s/2, m/2, m/1, sum/1, d/2, r/1, n/1, sq/1, ip/2, pw/2, sn/1, cs/1, lg/1, ex/1, ev/2, row/4, row/5, erow/4, erow/5]).

ids() -> ["1005.2508", "1106.3686", "0810.2079", "1711.09252"].
x0() -> {{3, 10}, {2, 5}, {19, 20}, {1, 50}}.                                       % v, u, W, K
g0() -> {1, 5}.                                                                    % gamma-tilde
eps() -> pq_mp:ldexp({mp, 1, 0}, -60).
points() -> [{{13, 10}, {7, 10}, {3, 5}}, {{21, 10}, {8, 5}, {11, 10}}].            % p, J (units of 1005.2508), Phi
at(P, L) -> io_lib:format("~ts, p=~p", [L, element(1, P) / element(2, P)]).
co(Z, L) -> d(s(Z, L), eps()).

%% integral over the magnon of F(chi) dxi, chi'^2 = 4 (1 - u^2)/(1 - v^2)^2 (chi_p - chi)(chi - chi_m)(chi - chi_n) / N^2
int(F, {V, U, W, K}, N, Env) -> m([N, d(s(1, sq(V)), r(s(1, sq(U)))), bz:chi_int(F, Env, bz:roots({V, U, W, K, 0}))]).
%% the solution with K = eps K1: p, J2 (1005.2508) and eps given
kone(P, J, Ph) -> {V, U} = lead(P, J), X = s(s(1, sq(V)), sq(U)), d(m([X, r(X), sn(Ph)]), m(2, s(1, sq(U)))).
lead(P, J) -> R = r(a(sq(J), m(4, sq(sn(d(P, 2)))))), {d(sn(P), R), d(J, R)}.
solve(Ep, P, J, Ph) ->
    K = m(Ep, kone(P, J, Ph)), {V0, U0} = lead(P, J), S = sq(sn(d(P, 2))), T = r(a(sq(J), m(4, S))),
    W1 = n(d(m([4, S, S, a(m(S, cs(Ph)), d(m([J, sn(P), sn(Ph)]), T))]), a(sq(J), m([4, S, S])))),
    X = fun([V, U, Q]) -> {V, U, a(1, m(Q, Ep)), K, f(0)} end,
    L = bz:newton(fun(L) -> C = bz:charges(X(L)), [s(element(3, C), J), s(element(4, C), P), d(s(element(6, C), Ep), Ep)] end, [V0, U0, W1], 14),
    {V, U, W, _, _} = X(L), {V, U, W, K}.
%% coefficients, lowest first, of the cubic N (chi_p - chi)(chi - chi_m)(chi - chi_n), N = 1 - u^2, by interpolation of the constraint
cubic(F) ->
    Ps = [{1, 5}, {2, 5}, {3, 5}, {4, 5}], bz:gauss([[ip(f(X), I) || I <- [0, 1, 2, 3]] ++ [F(f(X))] || X <- Ps]).

run("1005.2508" = Id, Dir) ->
    F = bz:load(Dir, Id), E = fun(N, X) -> ev(maps:get(N, F), X) end, X = {V, U, W, K} = x0(), N1 = s(1, sq(U)),
    Ce = #{v => f(V), u => f(U), w => f(W), k => f(K), c1 => s(m(V, W), m(U, K))},
    %% energy constraint: S = 1 - chi = r_1^2, C_1 = -(v W - u K) .. squares only, C_2 = K, chi'^2 = 4 chi S theta'^2
    Pol = cubic(fun(C) -> S = s(1, C), m([C, S, sum([m(a(1, sq(V)), W), n(d(sq(maps:get(c1, Ce)), S)), n(d(sq(K), C)), n(S), n(m(sq(U), C))])]) end),
    Env = env5(X), I = fun(G) -> int(G, X, 1, Ce) end, D = s(1, sq(V)), C = {v, c}, S1 = {'-', 1, C},
    J = [fun() -> [row("p.6", "cubic: coefficient of chi^2", E("c2", Env), d(lists:nth(3, Pol), N1)), row("p.6", "cubic: coefficient of chi", n(E("c1", Env)), d(lists:nth(2, Pol), N1), n(cub1(X))),
                   row("p.6", "cubic: constant term", n(E("c0", Env)), d(hd(Pol), N1))] end,
         fun() -> [row("(fexpr)", "E", E("E", Env), m(r(W), I(1))), row("(fexpr)", "J1", E("J1", Env), d(I({'-', S1, {'*', {v, v}, {v, c1}}}), D)) ,
                   row("(fexpr)", "J2", E("J2", Env), d(I({'-', {'*', {v, u}, C}, {'*', {v, v}, {v, k}}}), D)),
                   row("(fexpr)", "p", E("p", Env), d(I({'-', {'/', {v, c1}, S1}, {v, v}}), D)),
                   row("(fexpr)", "delta", E("delta", Env), d(I({'-', {'/', {v, k}, C}, {'*', {v, u}, {v, v}}}), D), m(2, E("delta", Env)))] end] ++
        [fun() -> {V1, U1, W1, K1} = solve(eps(), P, Jj, Ph), {En, J1, _, _, P2, _, _} = bz:charges({V1, U1, W1, K1, f(0)}), {Rp, _, Rn} = bz:roots({V1, U1, W1, K1, f(0)}),
                  M = (epar(P, Jj, J1, Ph))#{"Lambda" => {1, 2}}, T = fun(L) -> at(P, L) end, Le = lg(eps()), Nu = d(U1, r(W1)), Vt = r(d(s(1, Rp), s(1, Rn))),
                  Co = fun(A, B) -> fun(Q) -> a(E(A, Q), m(E(B, Q), Le)) end end, L0 = E("disp", M#{"calJ_1" => f(4000)}),
                  [erow("(zms)", T("v_0"), E("v_0", M), V1), erow("(zms)", T("nu_0"), E("nu_0", M), Nu), erow("(ctpj2)", T("sin p"), E("p0", M), sn(P)), erow("(ctpj2)", T("J2"), E("J20", M), f(Jj)),
                   erow("App.A", T("v: coefficient of eps"), (Co("v_1", "v_2"))(M), co(V1, E("v_0", M))), erow("App.A", T("v-tilde: coefficient of eps"), (Co("vt_1", "vt_2"))(M), co(Vt, cs(d(P, 2))), (Co("vt_1c", "vt_2"))(M)),
                   erow("App.A", T("omega_1"), E("omega_1", M), co(d(1, r(W1)), 1)), erow("App.A", T("nu: coefficient of eps"), (Co("nu_1", "nu_2"))(M), co(Nu, E("nu_0", M))),
                   erow("App.A", T("A_21"), E("A_21", M), n(d(m([K1, d(1, r(W1))]), m(V1, eps())))), erow("App.A", T("chi_n1"), E("chi_n1", M), d(Rn, eps())),
                   erow("p.9", T("eps/eps(J1,J2,p)"), d(E("eps", M), eps()), f(1)),
                   erow("(fd)", T("delta by Phi, J1, J2"), s(case F of #{"fdr" := Z} -> ev(Z, M); _ -> d(Ph, 2) end, E("fd", M)), P2, case F of #{"fdr" := _} -> none; _ -> s(Ph, m(2, E("fd", M))) end),      % fdr, A21: only in the thesis, which takes Lambda = 1
                   erow("(IEJ1)", T("E - J1, leading term"), L0, s(En, J1)), erow("(IEJ1)", T("E - J1, coefficient of eps"), co(E("disp", M), L0), co(s(En, J1), L0))] ++
                  [begin A21 = ev(Y, M#{"Lambda" => 1, "v_0" => E("v_0", M), "nu_0" => E("nu_0", M)}), erow("(fd)", T("A_21 for Lambda = 1"), A21, n(d(m([K1, d(1, r(W1))]), m(V1, eps()))), d(A21, 2)) end || #{"A21" := Y} <- [F]] end || {P, Jj, Ph} <- points()],
    bz:table(Id, "Finite-size dyonic giant magnons in TsT-transformed AdS5 x S5", J);

run("1106.3686" = Id, Dir) ->
    F = bz:load(Dir, Id), E = fun(N, X) -> ev(maps:get(N, F), X) end, X = {V, U, W, K} = x0(), G = g0(), En = env6(X, G), D = s(1, sq(V)), C2 = s(m(V, W), m(U, K)),
    O1 = a(U, m(G, C2)), O2 = s(1, m(G, K)),
    Pt = fun(C) -> Ps = psi(C), Q = En#{"psi" => Ps}, F1 = E("f1p", Q), F2 = E("f2p", Q), Gg = d(1, a(1, m([sq(G), C, s(1, C)]))), {F1, F2, E("psi2", Q), d(Gg, 4), n(d(m([Gg, G, C, s(1, C)]), 4)), s(O1, m(V, F1)), s(O2, m(V, F2))} end,
    Cur = fun(C) -> {F1, F2, _, Q, B, D1, D2} = Pt(C), S = s(1, C),       % beta P^tau + alpha P^sigma for phi_1, phi_2
                    {s(n(a(m([Q, C, F1]), m(B, D2))), m(V, a(m([Q, C, D1]), m(B, F2)))), s(a(n(m([Q, S, F2])), m(B, D1)), m(V, s(m([Q, S, D2]), m(B, F1))))} end,
    Ce = #{v => f(V), u => f(U), k => f(K), c2 => C2, g => f(G), o1 => O1, o2 => O2}, I = fun(T) -> int(T, X, 2, Ce) end,
    C = {v, c}, S1 = {'-', 1, C}, Pol = cubic(fun(Y) -> m([4, Y, s(1, Y), sq(D), element(3, Pt(Y))]) end), N1 = s(1, sq(U)),
    F1t = {'-', {'+', {'/', {v, k}, C}, {'*', {v, g}, S1}}, {'*', {v, v}, {v, o1}}}, F2t = {'-', {'-', {'/', {v, c2}, S1}, {'*', {v, v}, {v, o2}}}, {'*', {'*', {v, g}, {v, u}}, C}},
    J = [fun() -> {F1, F2, P2, Q, _, D1, D2} = Pt(f({3, 10})), Cc = {3, 10}, Ss = {7, 10},
                  [row("(00r)", "Virasoro constraint G00 + G11, chi=3/10, from the metric (= 0)", sum([m(a(1, sq(V)), P2), m([Q, Cc, a(sq(D1), sq(F1))]), m([Q, Ss, a(sq(D2), sq(F2))]), n(d(W, 4))]), f(0)),
                   row("(01r)", "Virasoro constraint G01, chi=3/10, from the metric (= 0)", sum([n(m(V, P2)), m([Q, Cc, D1, F1]), m([Q, Ss, D2, F2])]), f(0)),
                   row("(fjs)", "current of phi_1 at chi=3/10 and 3/5", element(1, Cur(f({3, 10}))), element(1, Cur(f({3, 5})))), row("(fjs)", "current of phi_2 at chi=3/10 and 3/5", element(2, Cur(f({3, 10}))), element(2, Cur(f({3, 5}))))] end,
         fun() -> [row("(3eqs)", "chi_p + chi_m + chi_n", E("s1", En), d(lists:nth(3, Pol), N1)), row("(3eqs)", "sum of the products of two roots", E("s2", En), n(d(lists:nth(2, Pol), N1))), row("(3eqs)", "chi_p chi_m chi_n", n(E("s3", En)), d(hd(Pol), N1))] end,
         fun() -> [row("(E)", "E", E("E", En), m([{1, 4}, r(W), I(1)])), row("(J1)", "J1", E("J1", En), d(I({'-', {'*', {v, u}, C}, {'*', {v, v}, {v, k}}}), m(4, D))), row("(J2)", "J2", E("J2", En), d(I({'-', S1, {'*', {v, v}, {v, c2}}}), m(4, D))),
                   row("(p1)", "p1", E("p1", En), d(I(F1t), D)), row("(p2)", "p2", E("p2", En), d(I(F2t), D))] end] ++
        [fun() -> Y = {V1, U1, W1, K1} = solve(eps(), P, Jj, Ph), {E0, J1, _, _, _, _, _} = bz:charges({V1, U1, W1, K1, f(0)}), {Rp, Rm, Rn} = bz:roots({V1, U1, W1, K1, f(0)}), T = fun(L) -> at(P, L) end,
                  Q0 = env6(Y, G), {V0, U0} = lead(P, Jj), Kk = d(K1, eps()), M = #{"v_0" => V0, "u_0" => U0, "K_1" => Kk, "calJ_1" => d(Jj, 2), "calJ_2" => d(J1, 2), "Psi" => P, "Phi" => Ph, "gammaT" => G, "epsilon" => eps(),
                      "v_1" => co(V1, V0), "u_1" => co(U1, U0), "p_1" => E("p1", Q0)}, Ed = d(s(E0, J1), 2), Z = M#{"v_1" => f(0), "u_1" => f(0)}, Two = M#{"v_2" => f({3, 7}), "u_2" => f({2, 9}), "v_1" => f({3, 7}), "u_1" => f({2, 9})},
                  L0 = E("IEJ1f", M#{"calJ_2" => f(4000)}), Le = E("echr1", M#{"epsilon" => f(0)}),
                  [erow("(zms)", T("v_0"), E("v_0", M), V1), erow("(zms)", T("u_0"), E("u_0", M), U1), erow("(zms)", T("p2 = 2(Psi - 2 gamma J1)"), m(2, s(P, m(G, Jj))), E("p2", Q0)), erow("(chi)", T("chi_p0"), E("chi_p0", M), Rp),
                   erow("(chi)", T("chi_p1, with the whole coefficients of v and u"), E("chi_p1", M), co(Rp, E("chi_p0", M)), d(E("chi_p1", M), s(1, sq(U0)))), erow("(chi)", T("chi_p2, against chi_p1 by v_1, u_1"), E("chi_p2", Two), d(s(E("chi_p1", Two), E("chi_p1", Z)), s(1, sq(U0)))),
                   erow("(chi)", T("chi_m1"), E("chi_m1", M), d(Rm, eps())), erow("(chi)", T("chi_n1"), E("chi_n1", M), d(Rn, eps())), erow("(chi)", T("W_1"), E("W_1", M), co(W1, 1)),
                   erow("(kn1f)", T("K_1 by v_0, u_0 and by J1, Psi"), E("K_1", M), E("K_1b", M)), erow("(j2ex)", T("J1"), E("J10", M), d(Jj, 2)), erow("(eps)", T("eps/eps(J2, v_0, u_0)"), d(E("eps", M), eps()), f(1)),
                   erow("(echr1)", T("E - J2, leading term"), Le, Ed), erow("(echr1)", T("E - J2, coefficient of eps"), co(E("echr1", M), Le), co(Ed, Le)),
                   erow("(IEJ1)", T("E - J2 by K_1, coefficient of eps"), co(E("IEJ1", M), L0), co(Ed, L0)), erow("(IEJ1f)", T("E - J2 by Phi, coefficient of eps"), co(E("IEJ1f", M), L0), co(Ed, L0)),
                   erow("(Phi)", T("Phi by p1, J1, J2"), E("Phi", M), f(Ph))] end || {P, Jj, Ph} <- points()] ++
        [fun() -> {P, _, Ph} = hd(points()), {V1, U1, W1, K1, _} = bz:solve(eps(), P, Ph, f(0)), Y = {V1, U1, W1, K1}, {E0, J1, _, _, _, _, _} = bz:charges({V1, U1, W1, K1, f(0)}), P1 = E("p1", env6(Y, G)),
                  M = #{"p" => P, "calJ_2" => d(J1, 2), "gammaT" => G, "n_1" => d(P1, m(2, bz:pi()))}, L0 = E("IEJ10", M#{"calJ_2" => f(4000)}),
                  [erow("(IEJ10)", at(P, "one spin: E - J2, coefficient of eps"), co(E("IEJ10", M), L0), co(d(s(E0, J1), 2), L0))] end],
    bz:table(Id, "Finite-size giant magnons on AdS4 x CP3_gamma", J);

run("0810.2079" = Id, Dir) ->
    F = bz:load(Dir, Id), E = fun(N, X) -> ev(maps:get(N, F), X) end, {V, U, W, _} = x0(), K = f(0), X = {V, U, W, K}, {Cp, Cm, _} = bz:roots({V, U, W, K, 0}), D = s(1, sq(V)), C = {v, c}, S1 = {'-', 1, C},
    En = #{"alpha" => 1, "beta" => n(V), "omega_1" => 1, "omega_2" => U, "kappa" => m(2, r(W)), "y_1" => s(1, W), "y_2" => s(1, m(sq(V), W)), "zpp" => Cp, "zmm" => Cm, "zp" => r(Cp)},
    I = fun(T) -> int(T, X, 1, #{v => f(V), u => f(U), w => f(W)}) end,           % C_1 = -beta kappa^2/8 = v W/2, r_1^2 = (1 - chi)/2
    J = [fun() -> [row("p.4", "z_+^2", E("zp", En), Cp), row("p.4", "z_-^2", E("zm", En), Cm)] end,
         fun() -> [row("(cqsGM)", "E", E("E", En), m(r(W), I(1)), d(E("E", En), 2)), row("(cqsGM)", "J1", E("J1", En), d(I({'-', S1, {'*', {'*', {v, v}, {v, v}}, {v, w}}}), D)),
                   row("(cqsGM)", "J2", E("J2", En), d(I({'*', {v, u}, C}), D)), row("(pws)", "p", n(E("p", En)), d(I({'*', {v, v}, {'-', {'/', {v, w}, S1}, 1}}), D))] end] ++
        [fun() -> {V1, U1, W1, K1, _} = bz:solve(eps(), P, Jj), {E0, J1, _, _, _, _, _} = bz:charges({V1, U1, W1, K1, f(0)}), M = #{"p" => P, "Jb" => Jj, "Ja" => J1, "lambda" => {1, 2}}, L0 = E("disp", M#{"Ja" => f(4000)}),
                  [erow("(stringDGM)", at(P, "E - J1, leading term"), L0, s(E0, J1)), erow("(stringDGM)", at(P, "E - J1, coefficient of eps"), co(E("disp", M), L0), co(s(E0, J1), L0))] end || {P, Jj, _} <- points()] ++
        [fun() -> {P, _, _} = hd(points()), {V1, U1, W1, K1, _} = bz:solve(eps(), P, f(0)), {E0, J1, _, _, _, _, _} = bz:charges({V1, U1, W1, K1, f(0)}), M = #{"p" => P, "Ja" => J1, "lambda" => {1, 2}}, L0 = E("disp1", M#{"Ja" => f(4000)}),
                  [erow("p.7", at(P, "E - J1, one spin, coefficient of eps"), co(E("disp1", M), L0), co(s(E0, J1), L0))] end,
         fun() -> luescher() end],
    bz:table(Id, "Finite-size effect of the dyonic giant magnons in N=6 super Chern-Simons theory", J);

run("1711.09252" = Id, Dir) ->
    F = bz:load(Dir, Id), E = fun(N, X) -> ev(maps:get(N, F), X) end, V = {3, 10}, W = {81, 100}, Be2 = {2941, 10000}, B2 = f(Be2),
    X = {V, 0, W, 0}, En = env11(V, W, B2), Q = f(W), Ct = f({3, 10}), Sn = s(1, Ct), Th = En#{"theta" => ac(Ct)}, D = s(1, sq(V)), C = {v, c}, I = fun(T) -> int(T, X, 1, #{v => f(V), w => f(W)}) end,
    J = [fun() -> Fp = E("fif", Th), T2 = E("r00", Th), W0 = s(1, m(V, Fp)), Lag = m({-1, 2}, sum([m(D, T2), m(Sn, s(sq(Fp), sq(W0))), Q])),
                  [row("(00r)", "Virasoro constraint G00 + G11, chi=3/10 (= 0)", sum([m(a(1, sq(V)), T2), m(Sn, a(sq(Fp), sq(W0))), n(Q)]), f(0)), row("(01r)", "Virasoro constraint G01, chi=3/10 (= 0)", s(m([Sn, Fp, W0]), m(V, T2)), f(0)),
                   row("(00rr)", "theta'^2, chi=3/10", E("rr", Th), T2), row("(ecp)", "chi'^2, chi=3/10", E("chi2", Th#{"chi" => Ct}), m([4, Ct, Sn, T2])),
                   row("(Lr)", "Lagrangian, chi=3/10", E("Lr", Th#{"fp" => Fp, "thp" => r(T2)}), Lag)] end,
         fun() -> [row("(Es)", "E", E("Es", En), m(maps:get("kappa", En), I(1))), row("(S)", "M", E("M", En), m(maps:get("m", En), I(1))), row("(Jp)", "J1", E("J1", En), m(maps:get("omega_1", En), I(1))),
                   row("(Jf)", "J", E("J", En), d(I({'-', {'-', 1, C}, {'*', {'*', {v, v}, {v, v}}, {v, w}}}), D)), row("(df)", "angle", E("df", En), d(I({'*', {v, v}, {'-', {'/', {v, w}, {'-', 1, C}}, 1}}), D)),
                   row("(4.11)", "E - sqrt(mu^2 M^2 + J1^2 + J^2)", E("ecr1", En), exact(V, W, B2))] end] ++
        [fun() -> {V1, _, W1, _, _} = bz:solve(eps(), P, f(0)), T = fun(L) -> at(P, L) end, S = sn(d(P, 2)), Le = lg(eps()), J1 = element(2, bz:charges({V1, f(0), W1, f(0), f(0)})), Z = exact(V1, W1, B2), Z0 = exact(V1, W1, f(0)),
                  M = (env11(V1, W1, B2))#{"p" => P, "J" => J1, "epsilon" => eps()}, M0 = (env11(V1, W1, f(0)))#{"p" => P, "J" => J1, "epsilon" => eps()}, L0 = m(2, S), Sb = r(a(1, B2)), Lw = a(J1, m(2, S)),
                  [erow("(ad)", T("angle at infinite size"), acos_(V1), f(P), m(2, acos_(V1))), erow("(v)", T("v: coefficient of eps"), a(E("v_1", M), m(E("v_2", M), Le)), co(V1, cs(d(P, 2)))), erow("(v)", T("W_1"), E("W_1", M), co(W1, 1)),
                   erow("(e)", T("eps/eps(J,p)"), d(E("e", M), eps()), f(1)),
                   erow("(finiteE)", T("beta = 0: coefficient of eps"), co(E("finiteE", M0), L0), co(Z0, L0)), erow("(finiteEf)", T("beta = 0: coefficient of eps"), co(E("finiteEf", M0), L0), co(Z0, L0)),
                   erow("(finiteE)", T("beta^2 = 0.2941: coefficient of eps from (4.12)"), co(E("finiteE", M), d(L0, Sb)), co(E("ecr2", M), d(L0, Sb))),
                   erow("(finiteEf)", T("beta^2 = 0.2941: E - sqrt(..) at eps = 2^-60"), E("finiteEf", M), Z, s(m(Sb, Lw), r(a(m(B2, sq(Lw)), sq(J1)))))] end || {P, _, _} <- points()],
    bz:table(Id, "Giant magnon-like solution in Sch5 x S5", J).

%% 1005.2508: kappa = alpha = 1, omega = 1/sqrt(W), nu = u omega, C_2 = -v A_2, j = K/(u v); w = sqrt(W)
env5({V, U, W, K}) ->
    {Cp, Cm, Cn} = bz:roots({V, U, W, K, 0}), Om = d(1, r(W)),
    #{"v" => V, "u" => U, "w" => r(W), "j" => d(K, m(U, V)), "omega" => Om, "nu" => m(U, Om), "A_2" => n(d(m(K, Om), V)), "chi_n" => Cn, "vt" => r(d(s(1, Cp), s(1, Cn))), "epsilon" => d(s(Cm, Cn), s(Cp, Cn)),
      "kt" => d(s(1, sq(V)), m(2, m(Om, r(s(1, sq(U))))))}.
%% (1 - (1 + v^2) w^2 + v^2 [(w^2 - u^2 j)^2 - u^2 j^2])/(1 - u^2)
cub1({V, U, W, K}) -> d(sum([1, n(m(a(1, sq(V)), W)), sq(s(m(V, W), m(U, K))), n(sq(K))]), s(1, sq(U))).
epar(P, J, J1, Ph) -> {V0, N0} = lead(P, J), #{"p" => P, "calJ_2" => J, "calJ_1" => J1, "Phi" => Ph, "v_0" => V0, "nu_0" => N0}.
%% 1106.3686: Omega_2 = 1, Omega_1 = u, C_1 = K, C_2 = v W - u K
env6({V, U, W, K}, G) ->
    {Cp, Cm, Cn} = bz:roots({V, U, W, K, 0}), C2 = s(m(V, W), m(U, K)),
    #{"alpha" => 1, "beta" => n(V), "v" => V, "u" => U, "W" => W, "K" => K, "kappa" => r(W), "gammaT" => G, "C_1" => K, "C_2" => C2, "omega_1" => a(U, m(G, C2)), "omega_2" => s(1, m(G, K)),
      "chi_p" => Cp, "chi_m" => Cm, "chi_n" => Cn, "epsilon" => d(s(Cm, Cn), s(Cp, Cn))}.
%% 1711.09252: omega = T = 1; beta^2 = omega_1^2 + mu^2 m^2 with omega_1 = 1/2 or 0, mu m = 0.21 or 0
env11(V, W, B2) ->
    {O1, Mu, Mm} = case fl(B2) == 0.0 of true -> {f(0), f(0), f(1)}; false -> {f({1, 2}), f({3, 10}), f({7, 10})} end, Cp = s(1, m(sq(V), W)), Cm = s(1, W),
    #{"v" => V, "W" => W, "beta" => r(B2), "omega" => 1, "omega_1" => O1, "mu" => Mu, "m" => Mm, "kappa" => r(a(W, B2)), "T" => 1, "C" => m(V, W), "chi_p" => Cp, "chi_m" => Cm, "epsilon" => d(Cm, Cp)}.
exact(V, W, B2) -> {E, J, _, _, _, _, _} = bz:charges({V, f(0), W, f(0), f(0)}), L = d(E, r(W)), s(m(r(a(W, B2)), L), r(a(m(B2, sq(L)), sq(J)))).
%% angles with a given cos^2: psi, theta
psi(C) -> ac(C).
ac(C) -> acos_(r(C)).
acos_(X) -> N = m(2, bz:q({'/', 1, {'+', 1, {'*', {v, t}, {v, t}}}}, t, #{}, 0, r(d(s(1, X), a(1, X))), [])), N.
fl(X) -> bz:fl(X).

%% 0810.2079, Section 3: the modulus of the Luescher term in the four forms the paper gives, one pole, from the factors; Q, L, g, p
luescher() ->
    {Q, L, G, P} = {f(3), f(7), f({6, 5}), f({13, 10})}, S = sn(d(P, 2)), Sh = d(Q, m([4, G, S])), Ch = r(a(1, sq(Sh))), Em = s(Ch, Sh), D = a(sq(S), sq(Sh)), R = r(a(sq(Q), m([16, sq(G), sq(S)]))),
    Re = d(m(S, Ch), D),                                                            % real part of 1/sin((p - i theta)/2)
    X1 = n(a(m([2, Em, S, Re]), d(m(L, Re), m(2, G)))), X2 = n(m([2, d(m(sq(S), sq(Ch)), D), a(d(s(L, Q), m([2, G, S, Ch])), 1)])), X2c = n(m([2, d(m(sq(S), sq(Ch)), D), a(d(s(L, Q), m([4, G, S, Ch])), 1)])),
    X3 = fun(Y) -> n(d(m([2, sq(S), a(Y, R), R]), a(sq(Q), m([16, sq(G), ip(S, 4)])))) end,
    A1 = d(m([8, G, ip(S, 3)]), Ch), A2 = d(m([32, G, ip(S, 3)]), Ch), A3 = d(m([32, sq(G), ip(S, 4)]), R),
    [row("p.11", "Luescher term: exponent of the second form", X2, X1, X2c), row("p.11", "Luescher term: exponent of the third form", X3(L), X1, X3(s(L, Q))),
     row("p.11", "Luescher term: factor of the second form", A2, A1, d(A2, 4)), row("p.11", "Luescher term: factor of the third form", A3, A1),
     row("p.11", "Luescher term: product of the three factors", m([4, d(S, Ch), 8, G, sq(S)]), A1, m([4, d(S, Ch), 2, G, sq(S)]))].
