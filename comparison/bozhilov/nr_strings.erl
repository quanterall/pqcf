%% Strings on R x S^3 with up to two angular momenta: arXiv:1010.5465 (finite-size corrections to the second order),
%% and on AdS3 x S3 x T4 with a B-field, 1404.7644, and on AdS3 x S3 x S3 x S1, 1611.00041.
%% Printed formulas from formulas.config in the folder of the paper; reference: integrals of the densities, and the exact solution of the conditions
%% on (v, u, W, K) at six small eps, from which the coefficients of eps, eps log eps, .., eps^2 log(eps)^3 are taken.
-module(nr_strings).
-export([ids/0, run/2, series/2, par/2, roots3/1, int3/3, solve4/5, ch4/1]).
-import(bz, [f/1, a/2, s/2, m/2, m/1, sum/1, d/2, r/1, n/1, sq/1, ip/2, sn/1, cs/1, lg/1, ex/1, ev/2, fl/1, row/4, row/5, erow/4, erow/5]).

ids() -> ["1010.5465", "1404.7644", "1611.00041"].
x0() -> {{3, 10}, {2, 5}, {19, 20}, {1, 50}}.                                      % v, u, W, K
eps(N) -> f({1, 1 bsl N}).
at(P, L) -> io_lib:format("~ts, p=~p", [L, element(1, P) / element(2, P)]).
%% [c1, c1l, c2, c2l, c2ll, c2lll] of Y(eps) = Y0 + eps (c1 + c1l L) + eps^2 (c2 + c2l L + c2ll L^2 + c2lll L^3), L = log eps; Y: [{eps, value}], six
series(Y0, Y) ->
    bz:gauss([begin L = lg(E), [f(1), L, E, m(E, L), m([E, L, L]), m([E, L, L, L]), d(s(V, Y0), E)] end || {E, V} <- Y]).
par(F, L) -> S = self(), R = [begin K = make_ref(), spawn_link(fun() -> S ! {K, F(X)} end), K end || X <- L], [receive {K, X} -> X end || K <- R].

run("1010.5465" = Id, Dir) ->
    F = bz:load(Dir, Id), E = fun(N, X) -> ev(maps:get(N, F), X) end, {V, U, W, K} = x0(), N1 = s(1, sq(U)), Z = s(m(V, W), m(U, K)), D = s(1, sq(V)),
    Ce = #{v => f(V), u => f(U), k => f(K), z => Z}, Rt = {Cp, Cm, Cn} = bz:roots({V, U, W, K, 0}), Ep = d(s(Cm, Cn), s(Cp, Cn)),
    Env = #{"v" => f(V), "u" => f(U), "W" => f(W), "K" => f(K), "chi_p" => Cp, "chi_m" => Cm, "chi_n" => Cn, "epsilon" => Ep},
    Pol = bz:gauss([[ip(f(C), I) || I <- [0, 1, 2, 3]] ++ [begin S = s(1, C), m([C, S, sum([m(a(1, sq(V)), W), n(d(sq(Z), S)), n(d(sq(K), C)), n(S), n(m(sq(U), C))])]) end] || C <- [{1, 5}, {2, 5}, {3, 5}, {4, 5}]]),
    I = fun(G) -> d(bz:chi_int(G, Ce, Rt), r(N1)) end, C = {v, c}, S1 = {'-', 1, C},
    Nu1 = {-3, 5}, Mm = {4, 5}, Nu = d(s(Nu1, Mm), s(Nu1, 1)), Qf = fun(Y) -> r(m(s(1, Y), s(1, d(Mm, Y)))) end, Eq = eps(40), Ee = #{"epsilon" => Eq, "n" => f({7, 3})},
    J = [fun() -> [row("(eqchi)", "cubic: coefficient of chi^2", E("c2", Env), d(lists:nth(3, Pol), N1)), row("(eqchi)", "cubic: coefficient of chi", n(E("c1", Env)), d(lists:nth(2, Pol), N1)), row("(eqchi)", "cubic: constant term", n(E("c0", Env)), d(hd(Pol), N1)),
                   row("(3eqs)", "sum of the products of two roots", E("s2", Env), sum([m(Cp, Cm), m(Cp, Cn), m(Cm, Cn)])), row("(3eqs)", "chi_p chi_m chi_n", n(E("s3", Env)), m([Cp, Cm, Cn]))] end,
         fun() -> [row("(CQSf)", "E", E("E", Env), m([D, r(W), I(1)])), row("(CQSf)", "J1", E("J1", Env), I({'-', S1, {'*', {v, v}, {v, z}}})), row("(CQSf)", "J2", E("J2", Env), I({'-', {'*', {v, u}, C}, {'*', {v, v}, {v, k}}})),
                   row("(CQSf)", "p", E("p", Env), I({'-', {'/', {v, z}, S1}, {v, v}})), row("(CQSf)", "p-tilde", E("pt", Env), I({'-', {'/', {v, k}, C}, {'*', {v, u}, {v, v}}}))] end,
         fun() -> [erow("App.A", "K: (printed - exact)/eps^2 at eps = 2^-40", d(s(E("ellKe", Ee), bz:el_kc(Eq)), sq(Eq)), f(0)), erow("App.A", "E: (printed - exact)/eps^2 at eps = 2^-40", d(s(E("ellEe", Ee), bz:el_ec(Eq)), sq(Eq)), f(0)),
                   erow("App.A", "Pi: (printed - exact)/eps^2 at eps = 2^-40, n=7/3", d(s(E("Pie", Ee), bz:el_pic({-7, 3}, Eq)), sq(Eq)), f(0)),
                   row("App.A", "Pi(nu|m) by Pi(nu_1|m), nu_1=-3/5, m=4/5", E("Piid", #{"nu" => Nu, "nu_1" => f(Nu1), "m" => f(Mm), "q" => Qf(Nu), "q_1" => Qf(Nu1)}), bz:k1('Pi', [Nu, Mm]))] end] ++
        [fun() -> lead(E, P, Jj, Ph) end || {P, Jj, Ph} <- [{{13, 10}, {7, 10}, {3, 5}}, {{21, 10}, {8, 5}, {11, 10}}]] ++
        [fun() -> sub(F, E, P, Ph) end || {P, Ph} <- [{{13, 10}, {3, 5}}, {{21, 10}, {11, 10}}]] ++ [fun() -> afz(E, P) end || P <- [{13, 10}, {21, 10}]],
    bz:table(Id, "Close to the giant magnons", J);

%% alpha = 1, beta = -v. The first integrals and densities follow from the conserved currents of the action in the metric and
%% b(phi1, phi2) = -q chi, b(t, phi) = q y; chi = cos(theta)^2, y = r^2
run("1404.7644" = Id, Dir) ->
    F = bz:load(Dir, Id), E = fun(N, X) -> ev(maps:get(N, F), X) end, {V, U, W, K} = x0(), Q = {1, 5}, D = s(1, sq(V)), C1 = s(m(V, W), m(U, K)),
    Ce = #{v => f(V), u => f(U), k => f(K), c1 => C1, q => f(Q), o1 => f(1)}, Pol = pol(fun(C) -> dchi2(C, {V, f(1), f(U), C1, K, Q}, m(a(1, sq(V)), W)) end), Rt = {Cp, Cm, Cn} = roots3(Pol),
    Env = #{"v" => f(V), "u" => f(U), "W" => f(W), "K" => f(K), "q" => f(Q), "T" => f(1), "chi_p" => Cp, "chi_m" => Cm, "chi_n" => Cn, "epsilon" => d(s(Cm, Cn), s(Cp, Cn)), "alpha" => f(1), "beta" => n(V), "omega_1" => f(1), "omega_2" => f(U), "kappa" => r(W), "C_phi_1" => C1, "C_phi_2" => f(K)},
    I = fun(G) -> d(int3(G, Ce, Rt), r(lead3(Pol))) end, {F1, F2} = angles(), {G1, G2} = densities(), Cx = {3, 10},
    J = [fun() -> [row("(cp2R)", "chi'^2, chi=3/10", E("dchi2", Env#{"chi" => f(Cx)}), dchi2(Cx, {V, f(1), f(U), C1, K, Q}, m(a(1, sq(V)), W))),
                   row("(hes)", "chi_p + chi_m + chi_n", E("s1", Env), sum([Cp, Cm, Cn])), row("(hes)", "sum of the products of two roots", E("s2", Env), sum([m(Cp, Cm), m(Cp, Cn), m(Cm, Cn)])), row("(hes)", "chi_p chi_m chi_n", E("s3", Env), m([Cp, Cm, Cn]))] end,
         fun() -> [row("(1one)", "phi_1 from chi_p to chi_m", E("phi1h", Env), d(I(F1), 2), d(E("phi1h", Env), 2)), row("(Isols)", "phi_2 from chi_p to chi_m", E("phi2h", Env), d(I(F2), 2), d(E("phi2h", Env), 2)),
                   row("(GMsEs)", "E", E("E", Env), m([D, r(W), I({'/', 1, {'-', 1, {'*', {v, v}, {v, v}}}})])), row("(Jtf)", "J1", E("J1", Env), I(G1)), row("(Jf)", "J2", E("J2", Env), I(G2)), row("(dtt)", "Delta phi_1", E("dphi", Env), I(F1))] end,
         fun() -> sphere(E) end, fun() -> ads(E, 1) end, fun() -> torus(E) end] ++
        [fun() -> small(E, P, Jj, Qq) end || {P, Jj, Qq} <- [{{13, 10}, {7, 10}, {1, 5}}, {{21, 10}, {8, 5}, {2, 5}}]] ++ [fun() -> one(E, P, {1, 5}) end || P <- [{13, 10}, {21, 10}]],
    bz:table(Id, "String solutions in AdS3 x S3 x T4 with NS-NS B-field", J);

%% the sphere S3-, gamma = cos(theta/2)^2, sin(varphi) = 3/5; S3+ only in U2 and the densities, with sin -> cos
run("1611.00041" = Id, Dir) ->
    F = bz:load(Dir, Id), E = fun(N, X) -> ev(maps:get(N, F), X) end, Z = z(), X = #{"varphi" => bz:as({3, 5}), "alpha" => f(1), "beta" => n({3, 10}), "q" => f({1, 5}), "La" => f({9, 10}), "Lb" => f({3, 10}), "Ca" => f({2, 5}), "Cb" => f({1, 10}), "Ct" => d(ct(), dd())},
    Sf = {3, 5}, Cf = {4, 5}, G0 = {4, 5}, At = X#{"theta" => m(2, bz:fn(arccos, [r(G0)]))},
    Tg = fun(G) -> m(2, bz:fn(arccos, [r(G)])) end, Hv = fun(N, S, G) -> d(m(grad(fun(T) -> E(N, X#{"theta" => T}) end, Tg(G)), ip(f(S), 3)), m(sn(Tg(G)), cs(Tg(G)))) end,       % db/dtheta over sqrt(det g)
    Hc = fun(S) -> d(m(grad(fun(T) -> d(m({1, 5}, sq(sn(T))), sq(S)) end, Tg(G0)), ip(f(S), 3)), m(sn(Tg(G0)), cs(Tg(G0)))) end,       % with cos(varphi)^2, sin(varphi)^2 in (Bf)
    Pol = poly(Sf), {Gm, Gn} = turning(Pol), R1 = quot(Pol, Gm), R2 = quot(R1, Gn),
    J = [fun() -> [row("(Bour)", "H/volume on S3+, gamma = 4/5; required: 2 q cos(varphi)", Hv("bp", Cf, G0), m(2, m({1, 5}, Cf)), Hc(Cf)), row("(Bour)", "H/volume on S3-, gamma = 4/5; required: 2 q sin(varphi)", Hv("bm", Sf, G0), m(2, m({1, 5}, Sf)), Hc(Sf))] end,
         fun() -> [row("(U2)", "U_2 on S3+, gamma = 4/5", E("U2", At), u3(G0, Cf)), row("(U3)", "U_3 on S3-, gamma = 4/5", E("U3", At), u3(G0, Sf)), row("(U4)", "U_4", E("U4", X#{"C_w" => f({1, 5}), "Lw" => f({2, 5})}), wpot(), d(E("U4", X#{"C_w" => f({1, 5}), "Lw" => f({2, 5})}), m(2, dd()))),
                   row("(Xt1m)", "phi_1-', gamma = 4/5", E("f1", At), element(1, ang(G0, Sf))), row("(Xt2m)", "phi_2-', gamma = 4/5", E("f2", At), element(2, ang(G0, Sf)))] ++
                  [row(Eq, W ++ " density, gamma = 4/5", d(E(N, At), dd()), dens(I, G0, Sx)) || {Eq, W, N, I, Sx} <- [{"(J1p)", "J1+", "J1pd", 1, Cf}, {"(J2p)", "J2+", "J2pd", 2, Cf}, {"(J1m)", "J1-", "J1d", 1, Sf}, {"(J2m)", "J2-", "J2d", 2, Sf}]] end,
         fun() -> ads(E, -1) end, fun() -> adsd(E) end,
         fun() -> [{"App.", N, E(N, X), lists:nth(I + 1, Pol), case maps:is_key(N ++ "c", F) of true -> E(N ++ "c", X); false -> none end, 1.0e-30} || I <- lists:seq(0, 10), N <- ["a_" ++ integer_to_list(I)]] end,
         fun() -> laur(Z, Sf, Gm, Gn, R1, R2) end],
    bz:table(Id, "String solutions in AdS3 x S3 x S3 x S1 with B-field", J).

exact(X, Ep) -> {En, J1, _, _, P2, _, {Cp, Cm, Cn}} = bz:charges(X), {V, U, W, K, _} = X, {Ep, #{v => V, u => U, w => W, k => K, cp => Cp, cm => Cm, cn => Cn, ej => s(En, J1), j1 => J1, pt => P2}}.
col(K, L) -> [{Ep, maps:get(K, M)} || {Ep, M} <- L].
%% two angular momenta, K = eps K1
lead(E, P, Jj, Ph) ->
    T = fun(L) -> at(P, L) end,
    L = par(fun(N) -> {V, U, W, K} = magnons_fs:solve(eps(N), P, Jj, Ph), exact({V, U, W, K, f(0)}, eps(N)) end, [50, 58, 66, 74, 82, 90]),
    {Ep, X} = lists:nth(2, L), J1 = maps:get(j1, X), M0 = #{"p" => f(P), "calJ_2" => f(Jj), "Phi" => f(Ph), "calJ_1" => J1, "epsilon" => Ep, "pt" => maps:get(pt, X)},
    V0 = E("v_0", M0), U0 = E("u_0", M0), Q = M0#{"v_0" => V0, "u_0" => U0}, S = sq(sn(d(P, 2))), Se = fun(Y0, K) -> lists:sublist(series(Y0, col(K, L)), 2) end,
    [V1, V2] = Se(V0, v), [U1, U2] = Se(U0, u), [W1, _] = Se(f(1), w), [K1, _] = Se(f(0), k), [P1, P2] = Se(S, cp), [Mm, _] = Se(f(0), cm), [Nn, _] = Se(f(0), cn),
    Y = Q#{"v_1" => V1, "v_2" => V2, "u_1" => U1, "u_2" => U2, "W_1" => W1, "K_1" => K1, "chi_n1" => Nn}, Ej = maps:get(ej, X), Co = fun(A, B) -> d(s(A, B), Ep) end,
    Big = #{"calJ_1" => f(4000)}, Z0 = E("echr1", Y#{"epsilon" => f(0)}),
    [erow("(zms)", T("v_0"), V0, maps:get(v, X)), erow("(zms)", T("u_0"), U0, maps:get(u, X)), erow("(chi)", T("chi_p0"), E("chi_p0", Y), S), erow("(chi)", T("chi_p1"), E("chi_p1", Y), P1), erow("(chi)", T("chi_p2"), E("chi_p2", Y), P2), erow("(chi)", T("chi_m1"), E("chi_m1", Y), Mm),
     erow("(pex)", T("sin p"), E("p0", Y), sn(P)), erow("(j2ex)", T("J2"), E("J20", Y), f(Jj)),
     erow("(echr1)", T("E - J1, leading term"), Z0, Ej), erow("(echr1)", T("E - J1, coefficient of eps"), Co(E("echr1", Y), Z0), Co(Ej, Z0)), erow("(eps)", T("eps by J1"), d(E("eps", Y), Ep), f(1)),
     erow("(IEJ1)", T("E - J1, coefficient of eps"), Co(E("IEJ1", Y), E("IEJ1", maps:merge(Y, Big))), Co(Ej, Z0)), erow("(IEJ2)", T("E - J1 by Phi, coefficient of eps"), Co(E("IEJ2", Y), Z0), Co(Ej, Z0)),
     erow("(pt1)", T("p-tilde by K_1, chi_n1"), E("pt1", Y), maps:get(pt, X)), erow("(kn1f)", T("chi_n1 by Phi"), E("kn1", Y), Nn), erow("(K12s)", T("K_1 by Phi, Lambda = 1"), E("K12s", Y), K1), erow("(fd)", T("Phi"), a(maps:get(pt, X), E("fd", Y)), f(Ph)),
     erow("App.A", T("chi_p1"), E("chi_p1a", Q), P1), erow("App.A", T("chi_p2"), E("chi_p2a", Q), P2), erow("App.A", T("chi_m1"), E("chi_m1a", Q), Mm), erow("App.A", T("chi_n1"), E("chi_n1a", Q), Nn), erow("App.A", T("v_1"), E("v_1a", Q), V1), erow("App.A", T("v_2"), E("v_2a", Q), V2),
     erow("App.A", T("u_1"), E("u_1a", Q), U1), erow("App.A", T("u_2"), E("u_2a", Q), U2), erow("App.A", T("W_1"), E("W_1a", Q), W1), erow("App.A", T("K_1"), E("K_1a", Q), K1), erow("App.A", T("Phi"), E("Phia", Q), f(Ph))].

%% one angular momentum, J2 = 0, p-tilde given
sub(F, E, P, Ph) ->
    T = fun(L) -> at(P, L) end, L = par(fun(N) -> exact(bz:solve(eps(N), P, Ph, 0), eps(N)) end, [50, 58, 66, 74, 82, 90]),
    {Ep, X} = lists:nth(2, L), J1 = maps:get(j1, X), Q = #{"p" => f(P), "pt" => f(Ph), "calJ_1" => J1, "epsilon" => Ep}, S = sn(d(P, 2)), V0 = cs(d(P, 2)),
    Ks = [{cp, "chi_p", sq(S)}, {cm, "chi_m", 0}, {cn, "chi_n", 0}, {v, "v_", V0}, {u, "u_", 0}, {w, "W_", 1}, {k, "K_", 0}],
    C = maps:from_list([{K, series(f(Y0), col(K, L))} || {K, _, Y0} <- Ks]), Y = Q#{"v_0" => V0, "chi_n1" => hd(maps:get(cn, C))},
    Y1 = Y#{"K_1" => E("K_1n", Y)},
    [erow("p.9", T("v_1 by chi_n1"), E("v_1n", Y), hd(maps:get(v, C))), erow("p.9", T("v_2 by chi_n1"), E("v_2n", Y), lists:nth(2, maps:get(v, C))), erow("p.9", T("W_1 by chi_n1"), E("W_1n", Y), hd(maps:get(w, C))),
     erow("p.9", T("K_1 by chi_n1"), E("K_1n", Y), hd(maps:get(k, C))), erow("p.9", T("u_1"), E("u_1n", Y1), hd(maps:get(u, C))), erow("p.9", T("u_2"), E("u_2n", Y1), lists:nth(2, maps:get(u, C)))] ++
        [erow("App.A", T("J2=0: " ++ N ++ No), E(Nf, Q), lists:nth(I, maps:get(K, C))) || {K, N, _} <- Ks, {I, No, Suf} <- [{1, "1", "1b"}, {2, "2", "2b"}, {3, "20", "20"}, {4, "21", "21"}, {5, "22", "22"}], Nf <- [N ++ Suf], maps:is_key(Nf, F), I =/= 5] ++
        [Rw || {K, N} <- [{cp, "chi_p"}, {v, "v_"}, {u, "u_"}], {C22, C23} <- [c2(K, P, Ph)],
               Rw <- [erow("App.A", T("J2=0: " ++ N ++ "22"), E(N ++ "22", Q), lists:nth(5, maps:get(K, C)), C22), erow("App.A", T("J2=0: " ++ N ++ ", eps^2 log(eps)^3 (not in the paper)"), f(0), lists:nth(6, maps:get(K, C)), C23)]] ++
        [begin Le = E("SL1", Q), Xx = ex(n(m(2, a(2, d(J1, S))))), Rf = d(s(maps:get(ej, X), Le), Xx),
               [erow("(IEJ10SL)", T("E - J1, leading correction, over eps"), d(s(Le, m(2, S)), Ep), d(s(maps:get(ej, X), m(2, S)), Ep)),
                erow("(IEJ10SL)", T("E - J1, subleading term over exp(..)"), d(E("SL2", Q), Xx), Rf, sl(P, Ph, J1))] end].
%% the subleading term of E - J1, over exp(-4 - 2 J1/s), s = sin(p/2)
sl(P, Ph, J) ->
    S = sn(d(P, 2)), C = cs(P), C2 = cs(m(2, Ph)), L = fun(A, B, Cc, D) -> sum([A, m(B, C), m(a(Cc, m(D, C)), C2)]) end,
    n(sum([m(ip(S, 3), L(20, 4, 36, 44)), m([J, S, S, L(8, 8, 24, 40)]), m([8, J, J, S, a(1, C), C2])])).
%% the coefficients of eps^2 log(eps)^2 and eps^2 log(eps)^3, from the closed forms c2(K, 0..3) in powers of log(eps/16)
c2(K, P, Ph) -> A3 = c2(K, 3, P, Ph), {s(c2(K, 2, P, Ph), m([3, lg(16), A3])), A3}.
c2(K, I, P, Ph) ->
    C = cs(P), F = cs(Ph), G = cs(m(2, Ph)), S = sn(d(P, 2)),
    {N, L} = case K of
        v -> {d(m([cs(d(P, 2)), S, S]), 128), {[-14, m(-10, C), m(12, G)], [m([-2, a(1, C), s(1, G)])]}};
        u -> {d(m(sn(P), sn(Ph)), 64), {[m([s(m(2, C), 4), F])], [n(m(a(1, C), F))]}};
        cp -> {d(sq(sn(P)), 128), {[4, m(3, C), m(-4, G), m([3, C, G])], [m(a(1, C), s(1, G))]}} end,
    m(N, sum(element(I - 1, L))).
%% the ordinary magnon, K = u = 0
afz(E, P) ->
    Ep = eps(60), {_, X} = exact(bz:solve(Ep, P, 0), Ep), J1 = maps:get(j1, X), S = sn(d(P, 2)), Q = #{"p" => f(P), "calJ_1" => J1, "chi_n1" => f(0)}, Le = E("IEJ10", Q), Xx = ex(n(m(2, a(2, d(J1, S))))),
    Rf = d(s(maps:get(ej, X), Le), Xx), T = fun(L) -> at(P, L) end,
    [erow("(IEJ10)", T("p-tilde=0: leading correction, over eps"), d(s(Le, m(2, S)), Ep), d(s(maps:get(ej, X), m(2, S)), Ep)), erow("(AFZr)", T("p-tilde=0: Arutyunov et al., subleading term"), d(E("AFZr", Q), Xx), Rf),
     erow("(OURr)", T("p-tilde=0: subleading term over exp(..)"), d(E("OURr", Q), Xx), Rf, sl(P, 0, J1)),
     %% what (OURr) is: the terms of order eps^2, E - J1 - 2 s + s^3 eps/2, without the next order of eps(J1) in the term before
     erow("(OURr)", T("p-tilde=0: explicit eps^2 terms alone"), d(E("OURr", Q), Xx), d(sum([maps:get(ej, X), n(m(2, S)), d(m(ip(S, 3), Ep), 2)]), Xx))].

%%% 1404.7644
%% chi'^2 = 4 chi (1 - chi) theta'^2 from G00 + G11 = 0, with C_theta (alpha^2 - beta^2) = En
dchi2(C, {V, O1, O2, C1, C2, Q}, En) ->
    S = s(1, C), m(d(m([4, C, S]), sq(s(1, sq(V)))), sum([En, n(d(sq(a(C1, m([Q, O2, C]))), S)), n(d(sq(s(C2, m([Q, O1, C]))), C)), n(m(sq(O1), S)), n(m(sq(O2), C))])).
%% a cubic by interpolation, lowest coefficient first; its roots; the square root's factor
pol(G) -> bz:gauss([[ip(f(X), I) || I <- [0, 1, 2, 3]] ++ [G(f(X))] || X <- [{1, 5}, {2, 5}, {3, 5}, {4, 5}]]).
lead3([_, _, _, C]) -> n(C).
roots3([A0, A1, A2, A3]) ->
    [B0, B1, B2] = [d(X, A3) || X <- [A0, A1, A2]], X0 = sum([1 | [bz:f(abs3(X)) || X <- [B0, B1, B2]]]),
    X = bz:newton1(fun(Y) -> a(m(a(m(a(Y, B2), Y), B1), Y), B0) end, fun(Y) -> a(m(a(m(3, Y), m(2, B2)), Y), B1) end, X0, 300),
    S = n(a(B2, X)), P = n(d(B0, X)), Y = d(a(S, r(s(sq(S), m(4, P)))), 2), {X, Y, d(P, Y)}.
abs3({mp, M, E}) -> {mp, abs(M), E}.
%% 2 int_{chi_m}^{chi_p} F dchi/(chi'/N) with chi = chi_p - (chi_p - chi_m) sin(t)^2, F/(1 - v^2) for F dxi; lead3 = 4 N^2/(1 - v^2)^2
int3(F, Env, {P, M, Nn}) ->
    S = {f, sin, [{v, t}]}, m(4, bz:q({'let', x, {'*', S, S}, {'let', c, {'-', {v, p3}, {'*', {v, pm3}, {v, x}}}, {'/', F, {f, sqrt, [{'-', {v, pn3}, {'*', {v, pm3}, {v, x}}}]}}}}, t, Env#{p3 => P, pm3 => s(P, M), pn3 => s(P, Nn)}, 0, d(bz:pi(), 2), [])).
%% phi_1', phi_2' and the densities of J1, J2 (dxi), with o1, u the frequencies, c1, k the constants
angles() ->
    C = {v, c}, S = {'-', 1, C}, Dd = {'-', 1, {'*', {v, v}, {v, v}}},
    {{'/', {'-', {'/', {'+', {v, c1}, {'*', {'*', {v, q}, {v, u}}, C}}, S}, {'*', {v, v}, {v, o1}}}, Dd}, {'/', {'-', {'/', {'-', {v, k}, {'*', {'*', {v, q}, {v, o1}}, C}}, C}, {'*', {v, v}, {v, u}}}, Dd}}.
%% P^tau_mu = g (omega + beta phi') + b phi'_other
densities() ->
    {F1, F2} = angles(), C = {v, c}, S = {'-', 1, C}, B = {'*', {v, q}, C},
    {{'-', {'*', S, {'-', {v, o1}, {'*', {v, v}, F1}}}, {'*', B, F2}}, {'+', {'*', C, {'-', {v, u}, {'*', {v, v}, F2}}}, {'*', B, F1}}}.

%% the general solution on S3 (Appendix A), C_theta free
sphere(E) ->
    V = {3, 10}, O1 = {9, 10}, O2 = {3, 10}, C1 = {1, 5}, C2 = {-1, 10}, Q = {1, 5}, Ct = {9, 10}, D = s(1, sq(V)), Pol = pol(fun(C) -> dchi2(C, {V, O1, O2, C1, C2, Q}, m(Ct, D)) end), Rt = {P, M, Nn} = roots3(Pol),
    Ce = #{v => f(V), u => f(O2), o1 => f(O1), c1 => f(C1), k => f(C2), q => f(Q)}, I = fun(G) -> d(int3(G, Ce, Rt), r(lead3(Pol))) end, {F1, F2} = angles(), {G1, G2} = densities(),
    X = #{"alpha" => f(1), "beta" => n(V), "La" => f(O1), "Lb" => f(O2), "C_phi_1" => f(C1), "C_phi_2" => f(C2), "C_theta" => f(Ct), "q" => f(Q), "T" => f(1), "chi_p" => P, "chi_m" => M, "chi_n" => Nn},
    [row("(xiS3)", "S3: chi_p + chi_m + chi_n", E("xs1", X), sum([P, M, Nn])), row("(xiS3)", "S3: sum of the products of two roots", E("xs2", X), sum([m(P, M), m(P, Nn), m(M, Nn)])), row("(xiS3)", "S3: chi_p chi_m chi_n", E("xs3", X), m([P, M, Nn])),
     row("(thetatsol)", "phi_1 from chi_p to chi_m", E("phi1", X), d(I(F1), 2)), row("(thetasol)", "phi_2 from chi_p to chi_m", E("phi2", X), d(I(F2), 2), E("phi2c", X)), row("(Jtsol)", "J1", E("J1g", X), I(G1)), row("(Jsol)", "J2", E("J2g", X), I(G2))].
%% the general solution in AdS3, y = r^2: y'^2 = 4 y (1 + y) (C_r - 2 U_r)/(alpha^2 - beta^2)
%% Sg = 1: b(t, phi) = q y; Sg = -1: -q y
ads(E, Sg) ->
    V = {3, 10}, Lt = {1, 2}, Lp = {9, 10}, Ct = {1, 5}, Cp = {3, 20}, Q = {Sg, 5}, Cr = {17, 10}, D = s(1, sq(V)),
    Pol = pol(fun(Y) -> G = a(1, Y), m(d(m([4, Y, G]), sq(D)), sum([m(Cr, D), d(sq(s(Ct, m([Q, Lp, Y]))), G), n(d(sq(a(Cp, m([Q, Lt, Y]))), Y)), m([Lt, Lt, G]), n(m([Lp, Lp, Y]))])) end), Rt = {P, M, Nn} = roots3(Pol),
    Ce = #{v => f(V), lt => f(Lt), lp => f(Lp), ct => f(Ct), cp => f(Cp), q => f(Q)}, I = fun(G) -> d(int3(G, Ce, Rt), r(lead3(Pol))) end, Y = {v, c}, G = {'+', 1, Y}, Dd = {'-', 1, {'*', {v, v}, {v, v}}}, B = {'*', {v, q}, Y},
    Tp = {'/', {'-', {'-', 0, {'/', {'-', {v, ct}, {'*', B, {v, lp}}}, G}}, {'*', {v, v}, {v, lt}}}, Dd}, Pp = {'/', {'-', {'/', {'+', {v, cp}, {'*', B, {v, lt}}}, Y}, {'*', {v, v}, {v, lp}}}, Dd},
    X = #{"alpha" => f(1), "beta" => n(V), "Lt" => f(Lt), "Lp" => f(Lp), "C_t" => f(Ct), "C_phi" => f(Cp), "C_r" => f(Cr), "q" => f({1, 5}), "T" => f(1), "y_p" => P, "y_m" => M, "y_n" => Nn},
    [row("(ypm)", "AdS3: y_p + y_m + y_n", E("ys1", X), sum([P, M, Nn]), case Sg of 1 -> d(sum([m(Cr, D), n(sq(Lp)), m([2, Lt, Lt]), n(m([2, Q, a(m(Cp, Lt), m(Ct, Lp))])), n(m([Q, Q, Lt, Lt]))]), m(s(1, sq(Q)), s(sq(Lp), sq(Lt)))); _ -> none end), row("(ypm)", "AdS3: sum of the products of two roots", E("ys2", X), sum([m(P, M), m(P, Nn), m(M, Nn)])), row("(ypm)", "AdS3: y_p y_m y_n", E("ys3", X), m([P, M, Nn])),
     row("(tsol)", "t from y_p to y_m", E("t", X), d(I(Tp), 2)), row("(Ff)", "phi from y_p to y_m", E("phi", X), d(I(Pp), 2)),
     row("(Ess)", "E", E("Es", X), I({'-', {'*', G, {'-', {v, lt}, {'*', {v, v}, Tp}}}, {'*', B, Pp}})), row("(Ss)", "S", E("S", X), I({'-', {'*', Y, {'-', {v, lp}, {'*', {v, v}, Pp}}}, {'*', B, Tp}}))].
%% with one coordinate of T4: G01 and G00 + G11 from the metric at r^2 = 1/2, cos(theta)^2 = 3/10; C_theta for the given C_r
torus(E) ->
    V = {3, 10}, Lt = {1, 2}, Lp = {9, 10}, Ct = {1, 5}, Cp = {3, 20}, Q = {1, 5}, Cr = {17, 10}, La = {4, 5}, Lb = {3, 10}, C2 = {-1, 10}, Li = {2, 5}, L = {7, 5}, D = s(1, sq(V)), Y = {1, 2}, G = {3, 2}, C = {3, 10}, S = {7, 10},
    X0 = #{"alpha" => f(1), "beta" => n(V), "Lt" => f(Lt), "Lp" => f(Lp), "La" => f(La), "Lb" => f(Lb), "Li" => f(Li), "C_t" => f(Ct), "C_phi" => f(Cp), "C_phi_1" => f(0), "C_phi_2" => f(C2), "n_i" => f(1), "L" => f(L), "T" => f(1)},
    C1 = n(d(E("Vc2", X0), La)), Ci = E("Ci", X0), Pr = fun(Gi, Bc, Lam) -> d(s(m(Gi, Bc), m(V, Lam)), D) end,
    Fs = [{n(G), Pr(n(d(1, G)), s(Ct, m([Q, Lp, Y])), Lt), Lt}, {f(Y), Pr(d(1, Y), a(Cp, m([Q, Lt, Y])), Lp), Lp}, {f(S), Pr(d(1, S), a(C1, m([Q, Lb, C])), La), La}, {f(C), Pr(d(1, C), s(C2, m([Q, La, C])), Lb), Lb}, {f(1), Pr(1, Ci, Li), Li}],
    Sq = sum([m(Gm, sq(P)) || {Gm, P, _} <- Fs]), Li1 = sum([m([Gm, P, Lam]) || {Gm, P, Lam} <- Fs]), Ll = sum([m([Gm, Lam, Lam]) || {Gm, _, Lam} <- Fs]),
    %% g_aa X^a'^2 = (C_a - 2 U_a)/(1 - v^2)
    Ur = d(sum([n(m([Lt, Lt, G])), m([Lp, Lp, Y]), d(sq(a(Cp, m([Q, Lt, Y]))), Y), n(d(sq(s(Ct, m([Q, Lp, Y]))), G))]), D), Ut = d(sum([m([La, La, S]), m([Lb, Lb, C]), d(sq(a(C1, m([Q, Lb, C]))), S), d(sq(s(C2, m([Q, La, C]))), C)]), D),
    Na = fun(Cth) -> d(sum([Cr, Cth, n(Ur), n(Ut)]), D) end, Vir = fun(Cth) -> sum([m(a(1, sq(V)), a(Sq, Na(Cth))), n(m([2, V, Li1])), Ll]) end, Cth = n(d(Vir(0), s(Vir(1), Vir(0)))),
    [row("(Vc)", "T4: C_theta for given C_r (first Virasoro constraint)", n(Cr), Cth, n(a(Cr, d(a(sq(Ci), sq(Li)), D)))), row("(Vc)", "T4: Virasoro constraint G01, from the metric (= 0)", s(Li1, m(V, a(Sq, Na(Cth)))), f(0)),
     row("(T4solJi)", "T4: angular momentum, L = pi", E("JiT", X0#{"L" => bz:pi()}), m([2, bz:pi(), s(Li, m(V, Pr(1, E("Ci", X0#{"L" => bz:pi()}), Li)))]))].

ch4({V, U, W, Q}) ->                                                               % K = 0: {E, J1, J2, dphi, eps, chi_p}
    N = m(s(1, sq(Q)), s(1, sq(U))), Sm = d(sum([2, n(m(a(1, sq(V)), W)), n(sq(U)), n(m([2, Q, U, V, W])), n(sq(Q))]), N), Pr = d(m(s(1, W), s(1, m([V, V, W]))), N),
    P = d(a(Sm, r(s(sq(Sm), m(4, Pr)))), 2), M = d(Pr, P), Ep = d(M, P), T = d(2, r(m(N, P))), Kk = bz:el_kc(Ep), Ee = m(P, bz:el_ec(Ep)), Pi = m(d(a(m(V, W), m(Q, U)), s(1, P)), bz:el_pic(n(d(s(P, M), s(1, P))), Ep)), Qq = s(1, sq(Q)),
    {m([T, s(1, sq(V)), r(W), Kk]), m(T, s(m(s(1, m([V, V, W])), Kk), m(Qq, Ee))), m(T, sum([m([Qq, U, Ee]), n(m(a(m([Q, V, W]), m([Q, Q, U])), Kk)), m(Q, Pi)])), m(T, s(Pi, m(a(V, m(Q, U)), Kk))), Ep, P}.
solve4(E, Ep, P, Jj, Q) ->
    M = #{"dph" => f(P), "J_2" => f(Jj), "q" => f(Q), "T" => f(1)}, V0 = E("v_0", M), U0 = E("u_0", M), W1 = E("W_1", #{"v_0" => V0, "u_0" => U0, "q" => f(Q)}), X = fun([V, U, Y]) -> {V, U, a(1, m(Y, Ep)), f(Q)} end,
    X(bz:newton(fun(L) -> C = ch4(X(L)), [s(element(3, C), Jj), s(element(4, C), P), d(s(element(5, C), Ep), Ep)] end, [V0, U0, W1], 14)).
small(E, P, Jj, Q) ->
    T = fun(L) -> at(P, L) end, L = par(fun(N) -> Ep = eps(N), X = {V, U, W, _} = solve4(E, Ep, P, Jj, Q), C = ch4(X), {Ep, #{v => V, u => U, w => W, cp => element(6, C), j1 => element(2, C), ej => s(element(1, C), element(2, C))}} end, [50, 58, 66, 74, 82, 90]),
    {Ep, X} = lists:nth(2, L), M = #{"dph" => f(P), "J_2" => f(Jj), "q" => f(Q), "T" => f(1), "J_1" => maps:get(j1, X), "epsilon" => Ep}, V0 = E("v_0", M), U0 = E("u_0", M), Y = M#{"v_0" => V0, "u_0" => U0},
    P0 = E("chi_p0", Y), Se = fun(Y0, K) -> lists:sublist(series(Y0, col(K, L)), 2) end, [V1, V2] = Se(V0, v), [U1, U2] = Se(U0, u), [W1, _] = Se(f(1), w), [P1, P2] = Se(P0, cp), Z = Y#{"v_1" => V1, "v_2" => V2, "u_1" => U1, "u_2" => U2},
    Ej = maps:get(ej, X), Td = E("Tdr", Y), Co = fun(A) -> d(s(A, Td), Ep) end,
    [erow("(u0)", T("u_0"), U0, maps:get(u, X)), erow("(v0)", T("v_0"), V0, maps:get(v, X)), erow("(J)", T("J2"), E("J20", Y), f(Jj)), erow("(Dtt)", T("Delta phi_1"), E("dphi0", Y), f(P)),
     erow("(4sol)", T("chi_p0"), P0, maps:get(cp, X)), erow("(4sol)", T("chi_p1"), E("chi_p1", Z), P1), erow("(4sol)", T("chi_p2"), E("chi_p2", Z), P2), erow("(4sol)", T("W_1"), E("W_1", Z), W1),
     erow("(u1)", T("u_1"), E("u_1", Y), U1, m(E("u_1", Y), d(s(1, sq(U0)), s(1, sq(V0))))), erow("(v1)", T("v_1"), E("v_1", Y), V1), erow("(u2)", T("u_2"), E("u_2", Y), U2), erow("(v2)", T("v_2"), E("v_2", Y), V2),
     erow("(Tdr)", T("E - J1, infinite size"), Td, Ej), erow("(EsJtp)", T("E - J1, coefficient of eps"), Co(E("EsJtp", Y)), Co(Ej)), erow("(seps)", T("eps by J1, u_0, v_0"), d(E("seps", Y), Ep), f(1)),
     erow("(EsJtpf)", T("E - J1 by J2, Delta phi_1: coefficient of eps"), Co(E("EsJtpf", Y)), Co(Ej)), erow("(sepsf)", T("eps by J1, J2, Delta phi_1"), d(E("sepsf", Y), Ep), f(1))].
one(E, P, Q) ->
    T = fun(L) -> at(P, L) end, Ep = eps(60), C = ch4(solve4(E, Ep, P, 0, Q)), Ej = s(element(1, C), element(2, C)), Y = #{"p" => f(P), "q" => f(Q), "T" => f(1), "J_1" => element(2, C)}, Td = E("spin1", Y#{"epsilon" => f(0)}),
    [erow("(1spin)", T("J2=0: E - J1, leading term"), Td, Ej), erow("(1spin)", T("J2=0: coefficient of eps"), d(s(E("spin1", Y#{"epsilon" => Ep}), Td), Ep), d(s(Ej, Td), Ep)), erow("(1spin)", T("J2=0: eps by J1"), d(E("spin1eps", Y), Ep), f(1))].

%% the part of w in (G00 + G11 - 2 beta G01)/2, C_w = 1/5, Lambda^w = 2/5, w' = (C_w + beta Lambda)/(1 - v^2). The terms C_mu Lambda^mu, which
%% cancel in the sum over the coordinates, are left out, as in (SP)
wpot() -> V = {3, 10}, C = {1, 5}, L = f({2, 5}), Wp = d(s(C, m(V, L)), dd()), Pt = s(L, m(V, Wp)), d(sum([sq(Pt), sq(Wp), m([2, V, Wp, Pt]), d(m([2, V, C, L]), dd())]), 2).
%%% 1611.00041: V = 3/10, La, Lb, C1, C2, q, C_theta (alpha^2 - beta^2)
z() -> {{9, 10}, {3, 10}, {2, 5}, {1, 10}, {1, 5}}.
ct() -> {2, 1}.
dd() -> s(1, sq({3, 10})).
grad(G, X) -> H = pq_mp:ldexp({mp, 1, 0}, -110), d(s(G(a(X, H)), G(s(X, H))), m(2, H)).
%% [sin(theta)^2, cos(theta)^2, b(phi1, phi2)] with the printed B-field, S = 1/radius
bp(G, S) -> Si = m([4, G, s(1, G)]), [Si, s(1, Si), d(m({1, 5}, Si), sq(m(S, a(G, d(s(1, G), S)))))].
%% 2 U (alpha^2 - beta^2)
u3n(G, S) -> {La, Lb, C1, C2, _} = z(), [Si, Co, B] = bp(G, S), S2 = sq(S), sum([d(m(S2, sq(s(C1, m(Lb, B)))), Si), d(m(S2, sq(a(C2, m(La, B)))), Co), d(a(m([La, La, Si]), m([Lb, Lb, Co])), S2)]).
u3(G, S) -> d(u3n(G, S), m(2, dd())).
%% phi_1', phi_2' and P^tau_1, P^tau_2 from the metric
ang(G, S) -> {La, Lb, C1, C2, _} = z(), [Si, Co, B] = bp(G, S), S2 = sq(S), V = {3, 10}, {d(s(d(m(S2, s(C1, m(Lb, B))), Si), m(V, La)), dd()), d(s(d(m(S2, a(C2, m(La, B))), Co), m(V, Lb)), dd())}.
dens(I, G, S) -> {La, Lb, _, _, _} = z(), [Si, Co, B] = bp(G, S), S2 = sq(S), V = {3, 10}, {F1, F2} = ang(G, S),
    case I of 1 -> a(d(m(Si, s(La, m(V, F1))), S2), m(B, F2)); 2 -> s(d(m(Co, s(Lb, m(V, F2))), S2), m(B, F1)) end.
%% sum a_i gamma^i = gamma (1 - gamma) D^4 (2 gamma - 1)^2 (C - 2 U), D = 1 - (1 - S) gamma, by interpolation
pd(G, S) -> s(1, m(s(1, S), G)).
poly(S) -> bz:gauss([begin G = f({2 * K + 1, 25}), [ip(G, I) || I <- lists:seq(0, 10)] ++ [m([G, s(1, G), ip(pd(G, S), 4), sq(s(m(2, G), 1)), s(ct(), u3n(G, S))])] end || K <- lists:seq(0, 10)]).
hor(L, X) -> lists:foldr(fun(C, A) -> a(C, m(A, X)) end, f(0), L).
%% the largest root below 1 and the next one, 1/2 < gamma < 1
turning(Pol) ->
    G = [{f({K, 400}), hor(Pol, f({K, 400}))} || K <- lists:seq(201, 399)], Sg = fun(X) -> fl(X) > 0 end,
    [A, B | _] = [bis(Pol, X, Y, 420) || {{X, Fx}, {Y, Fy}} <- lists:reverse(lists:zip(lists:droplast(G), tl(G))), Sg(Fx) =/= Sg(Fy)], {A, B}.
bis(_, X, Y, 0) -> d(a(X, Y), 2);
bis(P, X, Y, N) -> M = d(a(X, Y), 2), case (fl(hor(P, M)) > 0) =:= (fl(hor(P, X)) > 0) of true -> bis(P, M, Y, N - 1); false -> bis(P, X, M, N - 1) end.
%% P/(root - gamma), then R/(gamma - root) with the sign absorbed: quotient of the division by |gamma - root|
quot(P, X) -> [H | T] = lists:reverse(P), {Q, _} = lists:mapfoldl(fun(C, A) -> B = a(C, m(A, X)), {A, B} end, H, T), lists:reverse(Q).
%% Lauricella's F_D by Euler's integral, a = 1/2, over u = gm - (gm - g) delta. Bs: the exponents b of the factors 1 - (1 - S) u,
%% 2 u - 1, 1 - u, u; those of the roots gamma_i are 1/2. fd3: c = 3/2; fd1: c = 1, g = gn, without the factor of gn
fenv(S, Gm, G, R) -> maps:merge(#{gm => Gm, dl => s(Gm, G), w1 => s(1, S), sv => f(S), rm => n(hor(R, Gm)), pi => bz:pi()}, maps:from_list([{{r, I}, lists:nth(I + 1, R)} || I <- lists:seq(0, length(R) - 1)])).
rt(R) -> {'-', 0, lists:foldr(fun(I, A) -> {'+', {v, {r, I}}, {'*', A, {v, u}}} end, 0, lists:seq(0, length(R) - 1))}.
fac() -> U = {v, u}, Gm = {v, gm}, [{{'-', 1, {'*', {v, w1}, U}}, {'-', 1, {'*', {v, w1}, Gm}}}, {{'-', {'*', 2, U}, 1}, {'-', {'*', 2, Gm}, 1}}, {{'-', 1, U}, {'-', 1, Gm}}, {U, Gm}].
fbody(Bs, R) -> lists:foldl(fun({B, {X, Y}}, A) -> {'*', A, {'^', {'/', Y, X}, B}} end, {f, sqrt, [{'/', {v, rm}, rt(R)}]}, [{B, F} || {B, F} <- lists:zip(Bs, fac()), B =/= 0]).
over(T, De) -> {'let', u, {'-', {v, gm}, {'*', {v, dl}, De}}, T}.
fd3(Bs, S, Gm, G, R) -> bz:q(over(fbody(Bs, R), {'*', {v, t}, {v, t}}), t, fenv(S, Gm, G, R), 0, 1, []).
sin2() -> X = {f, sin, [{v, t}]}, {'*', X, X}.
fd1(Bs, S, Gm, Gn, R) -> m(d(2, bz:pi()), bz:q(over(fbody(Bs, R), sin2()), t, fenv(S, Gm, Gn, R), 0, d(bz:pi(), 2), [])).
%% phi_1', phi_2', P^tau_1, P^tau_2 (times 1 - v^2) as trees in u, from the metric
dtree() ->
    U = {v, u}, Si = {'*', {'*', 4, U}, {'-', 1, U}}, Co = {'^', {'-', {'*', 2, U}, 1}, 2}, S2 = {'*', {v, sv}, {v, sv}}, B = {'/', {'*', {v, q}, Si}, {'^', {'-', 1, {'*', {v, w1}, U}}, 2}}, V = {v, bt}, Dd = {'-', 1, {'*', V, V}},
    F1 = {'+', {'/', {'*', S2, {'-', {v, c1}, {'*', {v, lb}, B}}}, Si}, {'*', V, {v, la}}}, F2 = {'+', {'/', {'*', S2, {'+', {v, c2}, {'*', {v, la}, B}}}, Co}, {'*', V, {v, lb}}},
    {F1, F2, {'+', {'/', {'*', Si, {'+', {'*', Dd, {v, la}}, {'*', V, F1}}}, S2}, {'*', B, F2}}, {'-', {'/', {'*', Co, {'+', {'*', Dd, {v, lb}}, {'*', V, F2}}}, S2}, {'*', B, F1}}}.
laur({La, Lb, C1, C2, Q}, S, Gm, Gn, R1, R2) ->
    G = d(a(Gm, Gn), 2), De = s(Gm, G), Be = {-3, 10}, S2 = sq(S), Dm = pd(Gm, S), Tm = s(m(2, Gm), 1), Gg = m(Gm, s(1, Gm)), F3 = fun(B) -> fd3(B, S, Gm, G, R1) end, F1 = fun(B) -> fd1(B, S, Gm, Gn, R2) end,
    Pr = m([2, Dm, Dm, Tm, r(d(De, n(hor(R1, Gm))))]), Pj = d(m([2, bz:pi(), Dm, Dm, Tm]), m(S, r(n(hor(R2, Gm))))), A = F3([-2, -1, 0, 0]), A1 = F1([-2, -1, 0, 0]),
    Ce = #{la => f(La), lb => f(Lb), c1 => f(C1), c2 => f(C2), q => f(Q), bt => f(Be)}, {T1, T2, D1, D2} = dtree(), Me = {'*', {'^', {'-', 1, {'*', {v, w1}, {v, u}}}, 2}, {'-', {'*', 2, {v, u}}, 1}},
    I3 = fun(T) -> d(m([2, r(De), bz:q(over({'/', {'*', T, Me}, {f, sqrt, [rt(R1)]}}, {'*', {v, t}, {v, t}}), t, maps:merge(Ce, fenv(S, Gm, G, R1)), 0, 1, [])]), S) end,
    I1 = fun(T) -> d(m(4, bz:q(over({'/', {'*', T, Me}, {f, sqrt, [rt(R2)]}}, sin2()), t, maps:merge(Ce, fenv(S, Gm, Gn, R2)), 0, d(bz:pi(), 2), [])), S) end,
    J1 = fun(X, Y) -> m(Pj, sum([m([Be, C1, A1]), m([4, La, d(Gg, S2), F1(X)]), m([4, Q, S2, Gg, a(m(d(C2, sq(m(Tm, Dm))), F1(Y)), m(d(m([4, Q, La, Gg]), m(sq(Tm), ip(Dm, 4))), F1([2, 1, -2, -2])))])])) end,
    J2 = fun(N) -> m(Pj, sum([m([Be, C2, A1]), m([Lb, d(sq(Tm), S2), F1([-2, -3, 0, 0])]), n(m([Q, S2, C1, ip(Dm, N), F1([0, -1, 0, 0])])), m([4, Q, Q, Lb, S2, Gg, ip(Dm, -4), F1([2, -1, -1, -1])])])) end,
    [row("(xisols)", "xi at gamma = (gamma_max + gamma_min)/2", m([dd(), d(Pr, S), A]), m(dd(), I3(1))),
     row("(phit1m)", "phi_1- at the same gamma", m([S, Pr, sum([m([Be, d(La, S2), A]), m(d(C1, m(4, Gg)), F3([-2, -1, 1, 1])), n(m([Q, Lb, ip(Dm, -2), F3([0, -1, 0, 0])]))])]), I3(T1)),
     row("(phit2m)", "phi_2- at the same gamma", m([S, Pr, sum([m([Be, d(Lb, S2), A]), m(d(C2, sq(Tm)), F3([-2, 1, 0, 0])), m(d(m([4, Q, La, Gg]), sq(m(Tm, Dm))), F3([0, 1, -1, -1]))])]), I3(T2)),
     row("(J1mf)", "J1- by Lauricella functions", J1([-2, -1, 1, 1], [0, -1, 1, 1]), I1(D1), J1([-2, -1, -1, -1], [0, 1, -1, -1])), row("(J2mf)", "J2- by Lauricella functions", J2(1), I1(D2), J2(-2))].
%% the densities in AdS3 at r^2 = 1/2, b(phi, t) = q r^2
adsd(E) ->
    V = {3, 10}, Lt = {1, 2}, Lp = {9, 10}, Ct = {1, 5}, Cp = {3, 20}, Q = {1, 5}, Y = {1, 2}, G = {3, 2}, D = dd(), B = m(Q, Y), T1 = d(s(n(d(a(Ct, m(Lp, B)), G)), m(V, Lt)), D), P1 = d(s(d(s(Cp, m(Lt, B)), Y), m(V, Lp)), D),
    X = #{"alpha" => f(1), "beta" => n(V), "Lt" => f(Lt), "Lp" => f(Lp), "C_t" => f(Ct), "C_phi" => f(Cp), "q" => f(Q), "r" => r(Y)}, Sd = d(E("Sd", X), D),
    [row("(Es)", "density of -E at r^2 = 1/2", d(E("Ed", X), D), s(n(m(G, s(Lt, m(V, T1)))), m(B, P1))), row("(S)", "density of S at r^2 = 1/2", Sd, a(m(Y, s(Lp, m(V, P1))), m(B, T1)), a(Sd, d(m([2, Lp, Y]), D)))].
