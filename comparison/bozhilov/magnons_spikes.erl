%% Finite-size giant magnons and single spikes with up to two angular momenta: strings on R x S^3, arXiv:0806.1085, and on R x CP3, 0807.3134;
%% membranes on R x S^7/Z_k, 0810.2171, and on R x S^7, 0807.0566. The four papers reduce to one system, C_2 = 0 in the solutions.
%% chi = cos(theta)^2, X = {v, u, w} = {beta/alpha, omega_2/omega_1, (kappa/omega_1)^2}; magnon |v| < 1, spike |v| > 1. Reference: integrals
%% of the densities over chi, and the exact solution of the conditions on (v, u, w) at six small eps.
-module(magnons_spikes).
-export([ids/0, run/2]).
-import(bz, [f/1, a/2, s/2, m/2, m/1, sum/1, d/2, r/1, n/1, sq/1, ip/2, sn/1, cs/1, lg/1, ex/1, ev/2, row/4, row/5, erow/4, erow/5]).

ids() -> ["0806.1085", "0807.3134", "0810.2171", "0807.0566"].
fl(X) -> bz:fl(f(X)).
eps(N) -> f({1, 1 bsl N}).
at(P, L) -> io_lib:format("~ts, p=~p", [L, element(1, P) / element(2, P)]).
points() -> [{{13, 10}, {7, 10}}, {{4, 5}, {2, 5}}].                                   % p, J2
magnon() -> {{-3, 10}, {2, 5}, {19, 20}}.
spike() -> {{8, 5}, {2, 5}, {37, 100}}.
o1() -> {6, 5}.                                                                        % omega_1; alpha = 7/10
al() -> {7, 10}.

%%% the system
roots({V, U, W}) ->
    D = s(1, sq(U)), S = d(sum([2, n(m(a(1, sq(V)), W)), n(sq(U))]), D), P = d(m(s(1, W), s(1, m(sq(V), W))), D), Zp = d(a(S, r(s(sq(S), m(4, P)))), 2), {Zp, d(P, Zp)}.
%% int dxi G |alpha^2 - beta^2|^-1 .., over one period
per(G, {V, U, W} = X) -> {Zp, Zm} = roots(X), d(bz:chi_int(G, #{v => f(V), u => f(U), w => f(W)}, {Zp, Zm, f(0)}), r(s(1, sq(U)))).
%% {E, J1, J2, int f1' dxi, eps} from the densities
charges({V, _, W} = X) ->
    C = {v, c}, S1 = {'-', 1, C}, {Zp, Zm} = roots(X), Sg = case fl(V) > -1 andalso fl(V) < 1 of true -> 1; false -> -1 end,
    {m([r(W), Sg, s(1, sq(V)), per({'/', 1, 1}, X)]), m(Sg, per({'-', S1, {'*', {'*', {v, v}, {v, v}}, {v, w}}}, X)), m(Sg, per({'*', {v, u}, C}, X)), m(Sg, per({'*', {v, v}, {'-', 1, {'/', {v, w}, S1}}}, X)), d(Zm, Zp)}.
%% the same by elliptic integrals: fast, for the solution of the conditions; checked against charges/1 below
ell({V, U, W} = X) ->
    {Zp, Zm} = roots(X), Ep = d(Zm, Zp), Q = r(s(1, sq(U))), S = r(Zp), Sg = case fl(V) > -1 andalso fl(V) < 1 of true -> 1; false -> -1 end,
    I = d(m(2, bz:el_kc(Ep)), m(S, Q)), Ic = d(m([2, S, bz:el_ec(Ep)]), Q), Ip = d(m(2, bz:el_pic(n(d(s(Zp, Zm), s(1, Zp))), Ep)), m([s(1, Zp), S, Q])),
    {m([r(W), Sg, s(1, sq(V)), I]), m(Sg, sum([I, n(Ic), n(m([sq(V), W, I]))])), m([Sg, U, Ic]), m([Sg, V, s(I, m(W, Ip))]), Ep}.
env({V, U, W} = X) ->
    {Zp, Zm} = roots(X), Al = f(al()), O1 = f(o1()), W2 = m(sq(V), W),
    #{"alpha" => Al, "beta" => m(V, Al), "omega_1" => O1, "omega_2" => m(U, O1), "kappa" => m(r(W), O1), "zpp" => Zp, "zmm" => Zm, "zp" => r(Zp), "y_1" => s(1, W), "y_2" => s(1, W2), "q_1" => s(1, W), "q_2" => s(1, W2),
      "sn" => f(sn()), "cn" => s(1, sn()), "C" => f(1), "xi" => f(1), "M" => f(mass())}.
sn() -> {3, 10}.                                                                       % sn^2(C xi|m)
mass() -> {17, 10}.
%% df_1/dxi = beta omega_1/(alpha^2 - beta^2) (1 - w/(1 - chi))
df1({V, _, W}, Chi) -> m(d(m(V, o1()), m(al(), s(1, sq(V)))), s(1, d(W, s(1, Chi)))).
df2({V, U, _}) -> d(m([V, U, o1()]), m(al(), s(1, sq(V)))).
cc({V, U, _} = X) -> {Zp, _} = roots(X), d(m([o1(), r(s(1, sq(U))), r(Zp)]), m(al(), s(1, sq(V)))).           % C
chi_sn(X) -> {Zp, Zm} = roots(X), s(Zp, m(s(Zp, Zm), sn())).
par(F, L) -> nr_strings:par(F, L).
%% [c1, c1l]: Y = Y0 + eps (c1 + c1l log(eps)) + ..
fit(Y0, L) -> lists:sublist(nr_strings:series(Y0, L), 2).
col(K, L) -> [{Ep, maps:get(K, M)} || {Ep, M} <- L].

%%% rows common to the four papers. T: labels of the equations; N: names of the momentum differences
solution(E, L, Names) ->
    lists:append([begin
        En = env(X), {Zp, Zm} = roots(X), C = cc(X), Chi = chi_sn(X), Co = fun(Nm) -> maps:get(Nm, L, "p.") end, W2 = fun(Y) -> Y ++ " (" ++ Tx ++ ")" end,
        F1 = d(df1(X, Chi), C), F2 = d(df2(X), C),
        [row(Co(z), W2("z_+^2"), E("zp2", En), Zp), row(Co(z), W2("z_-^2"), E("zm2", En), Zm), row(Co(c), W2("C"), E("C3", En), C)] ++
        [row5(Co(f), W2(Nm ++ "', derivative with respect to C xi"), case Sty of xi -> d(E(Fn, En), m(1, C)); _ -> E(Fn, En) end, Rf, case Fc of none -> none; _ -> E(Fc, En) end) || {Nm, Fn, Fc, Rf, Sty} <- [{hd(Names), "f1", "f1c", F1, c}, {lists:last(Names), "f2", case maps:get(f2, L, c) of xi -> none; _ -> "f2c" end, F2, maps:get(f2, L, c)}]]
      end || {Tx, X} <- [{"magnon", magnon()}, {"spike", spike()}]]).
row5(A, B, P, R, none) -> row(A, B, P, R);
row5(A, B, P, R, C) -> row(A, B, P, R, C).
%% charges of the spike
spk(E, L, Kf) ->
    X = spike(), En0 = env(X), En = En0#{"kappa" => m(Kf, maps:get("kappa", En0))}, {E0, J1, J2, Dp, _} = charges(X), Lb = maps:get(s, L, "p."),
    [row(Lb, "spike: E", E("E", En), E0), row(Lb, "spike: J1", E("J1", En), J1), row(Lb, "spike: J2", E("J2", En), J2), row(Lb, "spike: angle, = - int f_1' dxi", E("dphi", En), n(Dp))].
mag(E, L, Kf, Half) ->
    X = magnon(), En0 = env(X), En = En0#{"kappa" => m(Kf, maps:get("kappa", En0))}, {E0, J1, J2, P, _} = charges(X), Lb = maps:get(g, L, "p."),
    [case Half of true -> row(Lb, "magnon: E", E("gE", En), E0, d(E("gE", En), 2)); false -> row(Lb, "magnon: E", E("gE", En), E0) end,
     row(Lb, "magnon: J1", E("gJ1", En), J1), row(Lb, "magnon: J2", E("gJ2", En), J2), row("(pws)", "magnon: p", E("gp", En), P)].

%%% the conditions at a given eps
%% spike: J1 = sqrt(J2^2 + 4 sin(p/2)^2) and J2 fixed. w = k/v^2, 1 - k ~ eps
spsol(Ep, P, J2) ->
    J1 = r(a(sq(J2), m(4, sq(sn(d(P, 2)))))), {V0, U0} = splead(J1, J2), Zp = s(1, d(1, m(sq(V0), s(1, sq(U0))))), K0 = d(m([sq(Zp), s(1, sq(U0))]), s(1, d(1, sq(V0)))),
    X = fun([V, U, K]) -> {V, U, d(s(1, m(K, Ep)), sq(V))} end,
    X(bz:newton(fun(L) -> {_, A, B, _, Q} = ell(X(L)), [s(A, J1), a(B, J2), d(s(Q, Ep), Ep)] end, [V0, U0, K0], 14)).
splead(J1, J2) -> D = s(sq(J1), sq(J2)), {d(m(2, J1), r(m(D, s(4, D)))), d(J2, J1)}.
magsol(Ep, P, J2) -> {V, U, W, _, _} = bz:solve(Ep, P, J2), {n(V), U, W}.
small_spike(E, {P, J2}, One) ->
    {La, Lbb, Lc} = case One of f -> {"(j1j2)", "(uvs)", "(es)"}; o -> {"S.5.2", "S.5.2", "S.5.2"} end,
    T = fun(Y) -> at(P, Y) end, S = sn(d(P, 2)), J1 = r(a(sq(J2), m(4, sq(S)))), {V0, U0} = splead(J1, J2),
    L = par(fun(N) -> Ep = eps(N), X = {V, U, _} = spsol(Ep, P, J2), {E0, _, _, D, _} = ell(X), {Ep, #{v => V, u => sq(U), e => E0, dp => n(D), ed => a(E0, D)}} end, [50, 58, 66, 74, 82, 90]),
    {Ep, Y} = lists:nth(3, L), Dp = maps:get(dp, Y), M0 = #{"p" => f(P), "calJ_1" => J1, "calJ_2" => f(J2), "calJ" => J1, "Dphi" => Dp, "v_0" => V0, "u_0" => sq(U0), "epsilon" => Ep},
    [C1, _] = fit(P, col(ed, L)), Ex = d(s(E("disp", M0), E("disp", M0#{"Dphi" => f(4000)})), Ep), [V1, V2] = fit(V0, col(v, L)), [U1, U2] = fit(sq(U0), col(u, L)),
    Nf = fun(M) -> M#{"Nf" => E("sN", M)} end, Fac = maps:get(One, #{f => 2, o => 1}),
    [erow("(ssS3c)", T("spike: E - angle, leading term"), m(Fac, E("disp", M0#{"Dphi" => f(4000)})), f(P)), erow("(ssS3c)", T("spike: E - angle, coefficient of eps"), m(Fac, Ex), C1)] ++
    case {catch E("v_0", M0), One} of {{'EXIT', _}, _} -> []; {Vp, _} ->
        [erow(La, T("spike: v_0"), Vp, V0), erow(La, T("spike: u_0"), E("u_0", M0), sq(U0)), erow(Lbb, T("spike: v_1"), E("v_1", M0), V1), erow(Lbb, T("spike: v_2"), E("v_2", M0), V2), erow(Lbb, T("spike: u_1"), E("u_1", M0), U1), erow(Lbb, T("spike: u_2"), E("u_2", M0), U2),
         erow(Lc, T("spike: eps/eps(angle)"), d(E("eps", M0), Ep), f(1))] end ++
    case catch E("sN", M0) of {'EXIT', _} -> []; _ -> D0 = Nf(M0#{"Dphi" => f(4000)}), [erow("(DiffJ12)", T("spike: E - angle by J1, J2: leading"), E("sdiff", D0), f(P)), erow("(DiffJ12)", T("spike: E - angle by J1, J2: eps term"), d(s(E("sdiff", Nf(M0)), E("sdiff", D0)), Ep), C1)] end.
small_mag(E, {P, J2}, Names) ->
    T = fun(Y) -> at(P, Y) end, R = r(a(sq(J2), m(4, sq(sn(d(P, 2)))))),
    L = par(fun(N) -> Ep = eps(N), X = {V, U, _} = magsol(Ep, P, J2), {E0, J1, _, _, _} = ell(X), {Ep, #{v => n(V), u => sq(U), j1 => J1, ej => s(E0, J1)}} end, [50, 58, 66, 74, 82, 90]),
    {Ep, Y} = lists:nth(3, L), M0 = #{"p" => f(P), "calJ_2" => f(J2), "calJ_1" => maps:get(j1, Y), "epsilon" => Ep}, [C1, _] = fit(R, col(ej, L)),
    lists:append([[erow(Lb, T("magnon: E - J1, leading term"), E(N, M0#{"calJ_1" => f(4000)}), R), erow(Lb, T("magnon: E - J1, coefficient of eps"), d(s(E(N, M0), E(N, M0#{"calJ_1" => f(4000)})), Ep), C1)] || {Lb, N} <- Names]) ++
    case catch E("gv_0", M0) of {'EXIT', _} -> []; V0 -> U0 = E("gu_0", M0), M = M0#{"v_0" => V0, "u_0" => U0}, [V1, V2] = fit(V0, col(v, L)), [U1, U2] = fit(U0, col(u, L)),
        [erow("S.5.1", T("magnon: v_0"), V0, d(sn(P), R)), erow("S.5.1", T("magnon: u_0"), U0, d(sq(J2), sq(R)))] ++ [erow("S.5.1", T("magnon: " ++ [C, $_, I]), E([$g, C, $_, I], M), Rf, Cr) || {C, I, Rf, Cr} <- lists:zipwith(fun({C, I, Rf}, Cr) -> {C, I, Rf, Cr} end, [{$v, $1, V1}, {$v, $2, V2}, {$u, $1, U1}, {$u, $2, U2}], magc(V0, U0))] ++
        [erow("S.5.1", T("magnon: eps/eps(J1)"), d(E("geps", M), Ep), f(1))] end.

%% [v_1, v_2, u_1, u_2] of the magnon at fixed J2, p: the integers were found by linear systems from the exact solution at 12 points and
%% tested at 2 others to 30 digits
magc(V, U) ->
    Q = sq(V), A = s(1, Q), B = s(1, U), Fv = d(V, m([4, B, A])), L = lg(16), T = s(B, Q),
    V2 = m(Fv, sum([sq(A), n(m([U, A, a(4, Q)])), m(sq(U), a(3, Q))])), U2 = d(m([U, a(1, Q), T]), m(2, A)),
    [s(m(Fv, sum([sq(A), n(m([U, A, s(6, Q)])), m(sq(U), s(5, Q))])), m(L, V2)), V2, s(d(m(U, T), 2), m(L, U2)), U2].

%%% the coefficients in the charges as series in eps, at given v and u = u2; {name, sign, function of X}
kexp(E, Pre, Lb, V, U2) ->
    U = r(U2), Q = r(s(1, U2)), Vs = case Pre of "g" -> n(V); _ -> f(V) end, Ab = fun(Z) -> case fl(Z) < 0 of true -> n(Z); false -> Z end end,
    X = fun(Ep) -> [K] = bz:newton(fun([K]) -> {Zp, Zm} = roots({Vs, U, kw(Pre, Vs, K, Ep)}), [d(s(Zm, m(Ep, Zp)), Ep)] end, [f({1, 3})], 40), {Vs, U, kw(Pre, Vs, K, Ep)} end,
    Fs = fun({Vv, _, W} = Y) -> {Zp, Zm} = roots(Y), Rt = r(Zp), Sg = case Pre of "g" -> 1; _ -> -1 end,
            [d(m(r(W), Ab(s(1, sq(Vv)))), m(Q, Rt)), d(Rt, Q), d(s(1, m(sq(Vv), W)), Zp), d(m([Sg, Rt, U]), Q), n(d(Vv, m(Q, Rt))), d(W, s(1, Zp)), n(d(s(Zp, Zm), s(1, Zp)))] end,
    Ep = eps(100), Y1 = Fs(X(Ep)), M = #{"v" => f(V), "u" => f(U2)}, W = case Pre of "g" -> "magnon: "; _ -> "spike: " end,
    lists:append([begin K0 = E(Pre ++ N, M#{"epsilon" => f(0)}), K1 = s(E(Pre ++ N, M#{"epsilon" => f(1)}), K0), Flip = Pre =:= "g" andalso N =:= "K_11", 
                        case Flip of true -> [erow(Lb, W ++ N ++ " at eps = 0", K0, R, n(K0)), erow(Lb, W ++ N ++ ", coefficient of eps", K1, d(a(R, K0), Ep), n(K1))];
                                     false -> [erow(Lb, W ++ N ++ " at eps = 0", K0, case fl(K0) == 0.0 of true -> f(0); false -> R end), erow(Lb, W ++ N ++ ", coefficient of eps", K1, d(s(R, K0), Ep))] end end
                  || {N, R} <- lists:zip(["K_e", "K_11", "K_12", "K_2", "K_f1", "K_f2", "K_f3"], Y1)]).
kw("g", _, K, Ep) -> s(1, m(K, Ep));
kw(_, V, K, Ep) -> d(s(1, m(K, Ep)), sq(V)).
elliptic(E, Lb) ->
    Ep = eps(60), M = #{"epsilon" => Ep, "n" => f({3, 10})},
    [erow(Lb, "K(1 - eps)", E("ellK", M), bz:el_kc(Ep)), erow(Lb, "E(1 - eps), terms of order eps", d(s(E("ellE", M), 1), Ep), d(s(bz:el_ec(Ep), 1), Ep)), erow(Lb, "Pi(n, 1 - eps), n=3/10", E("ellPi", M), bz:el_pic({3, 10}, Ep))].

%%% the map to the complex sine-Gordon system. X = sin(phi/2)^2 = sqrt(-G)/K^2; phi'^2 = c0 + 4M^2 X/(alpha^2-beta^2) - (A/beta)^2/(1 - X) - C_chi^2/X
xchi({V, U, W}, Chi) -> d(m(sq(o1()), a(s(W, 1), m(s(1, sq(U)), Chi))), m(sq(mass()), s(1, sq(V)))).
%% {C_phi, A^2/beta^2, C_chi^2} from the solution; Cz = C_2/alpha
csg({V, U, W} = X, Cz) ->
    Al = f(al()), O = f(o1()), D = m(sq(Al), s(1, sq(V))), C1 = n(a(m([V, W, O]), m(Cz, U))), X1 = d(m(sq(O), s(1, sq(U))), m(sq(mass()), s(1, sq(V)))),
    Th = fun(C) -> d(sum([m([a(1, sq(V)), W, sq(O)]), n(d(sq(C1), s(1, C))), n(d(sq(Cz), C)), n(m(sq(O), a(s(1, C), m(sq(U), C))))]), m(sq(Al), sq(s(1, sq(V))))) end,
    [C0, K, A2, Cx] = bz:gauss([begin Y = xchi(X, C), [f(1), Y, n(d(1, s(1, Y))), n(d(1, Y)), d(m([4, sq(X1), C, s(1, C), Th(C)]), m(Y, s(1, Y)))] end || C <- [{1, 7}, {2, 7}, {3, 7}, {4, 7}]]),
    M2 = d(m(2, sq(mass())), D), {a(C0, M2), A2, Cx, s(d(K, m(2, M2)), 1)}.
maps_csg(E, Dn, Fix) ->
    La = case Dn of six -> "(equiv2)"; _ -> "(prels)" end,
    Rg = [{"magnon side", {{-3, 10}, {2, 5}, {17, 20}}}, {"spike side", {{8, 5}, {2, 5}, {17, 50}}}], Cz = {1, 10}, M4 = m({1, 4}, ip(f(mass()), 4)),
    lists:append([begin En = Fix((env(X))#{"Cz" => f(Cz)}), {V, _, _} = X, {Cp, A2, Cx, Z} = csg(X, Cz), F = m([M4, sq(al()), s(1, sq(V))]), W = fun(Y) -> Y ++ ", C_2 = alpha/10 (" ++ T ++ ")" end,
        [row(La, W("4M^2/(alpha^2 - beta^2) check"), Z, f(0)), row(La, W("C_phi"), E("Cphi", En), Cp), row(La, W("A^2/beta^2"), d(E("Aq", En), F), A2), row(La, W("C_chi^2"), d(E("Cxq", En), F), Cx)] end || {T, X} <- Rg]) ++
    infmap(E, Dn) ++
    lists:append([begin En = env(X), {Zp, _} = roots(X), D = xchi(X, Zp), W = fun(Y) -> Y ++ " (" ++ T ++ ")" end,
        [row("(fisS3)", W("sin(phi/2)^2, sn^2=3/10"), E("X3", En), xchi(X, chi_sn(X))), row(case Dn of six -> "S.4.2"; _ -> "S.5" end, W("D"), E("D3", En), D), row(case Dn of six -> "S.4.2"; _ -> "S.5" end, W("n"), E("n3", En), d(s(1, d(xchi(X, chi_sn(X)), D)), sn()), n(E("n3", En)))] end || {T, X} <- [{"magnon", magnon()}, {"spike", spike()}]]).

infmap(E, Dn) ->
    {Lg, Ls} = case Dn of six -> {"(GMp)", "(SSp)"}; _ -> {"(MGMf)", "(MSSf)"} end,
    {V, U, _} = magnon(), X = {V, U, f(1)}, En = env(X), {Cp, A2, _, _} = csg(X, 0), {Vs, Us, _} = spike(), Y = {Vs, Us, d(1, sq(Vs))}, Es = env(Y), {Cs, As, Cx, _} = csg(Y, 0),
    [row(Lg, "infinite magnon: C_phi", E("GCphi", En), Cp), row(Lg, "infinite magnon: A^2", E("GA2", En), m(A2, sq(m(V, al())))), row(Ls, "infinite spike: C_phi", E("SCphi", Es), Cs),
     row(Ls, "infinite spike: A^2", E("SA2", Es), m(As, sq(m(Vs, al())))), row(Ls, "infinite spike: C_chi^2", sq(E("SCx", Es)), Cx)].

%%% infinite size: f_1 = l xi +- arctan(k tanh(C xi)); its derivative at tanh = 3/5
dat(K, C) -> T = {3, 5}, d(m([K, C, s(1, sq(T))]), a(1, sq(m(K, T)))).
sech2() -> s(1, sq({3, 5})).
infinite(E, L) ->
    {V, U, _} = magnon(), X = {V, U, f(1)}, En = env(X), {Zp, _} = roots(X), {Vs, Us, _} = spike(), Y = {Vs, Us, d(1, sq(Vs))}, Es = env(Y), {Zs, _} = roots(Y),
    [row(L, "infinite magnon: sin(theta_0)^2", E("i_t0", En), s(1, Zp)), row(L, "infinite magnon: D_0", E("i_D0", En#{"tz" => bz:as(r(s(1, Zp)))}), cc(X)),
     row(L, "infinite spike: sin(theta_1)^2", E("i_t1", Es), s(1, Zs)), row(L, "infinite spike: D_1", E("i_D1", Es#{"to" => bz:as(r(s(1, Zs)))}), cc(Y))].

run("0806.1085" = Id, Dir) ->
    F = bz:load(Dir, Id), E = fun(N, X) -> ev(maps:get(N, F), X) end, L = #{z => "S.4.2", c => "(tS3sol)", f => "S.4.2", s => "S.4.2"},
    J = [fun() -> [row("(equiv1)", "sqrt(-G)/R^2, theta: cos^2 = 3/10", E("detG", (env(X))#{"theta" => bz:fn(arccos, [r({3, 10})])}), m(sq(mass()), xchi(X, {3, 10}))) || X <- [magnon()]] end,
         fun() -> maps_csg(E, six, fun(X) -> X end) end, fun() -> one_magnon(E) end, fun() -> one_spike(E) end, fun() -> inf6(E) end,
         fun() -> solution(E, L, ["f_1", "f_2"]) end, fun() -> spk(E, L, 1) end, fun() -> kexp(E, "", "App.B", {19, 10}, {3, 10}) end, fun() -> elliptic(E, "App.B") end] ++
        [fun() -> small_spike(E, Pt, f) end || Pt <- points()] ++ [fun() -> one_small(E, P) end || {P, _} <- points()] ++
        [fun() -> small_mag(fun(N, M) -> Ch = E("HSch", M), E(N, M#{"ch" => Ch}) end, Pt, [{"S.4.2", "HS"}]) end || Pt <- points()],
    bz:table(Id, "Finite-size effects for single spike", J);

%% kappa of the paper is twice that of the system: r_1^2 = r_3^2 = sin(theta)^2/2
run("0807.3134" = Id, Dir) ->
    F = bz:load(Dir, Id), E = fun(N, X) -> ev(maps:get(N, F), X) end, L = #{z => "S.3.1", c => "(tS3sol)", f => "S.3.1", f2 => xi, g => "(cqsGM)", s => "S.3.3.2"}, E2 = fun(N, X) -> E(N, X#{"kappa" => m(2, maps:get("kappa", X))}) end,
    J = [fun() -> lists:append([begin En = env(X), {V, U, W} = X, C1 = d(n(m([V, al(), W, o1()])), 2), Th = En#{"theta" => bz:fn(arccos, [r({3, 10})]), "C_1" => C1, "C_3" => n(C1), "C_2" => f(0), "C_4" => f(0)}, {Zp, Zm} = roots(X), Ch = {3, 10},
                      Ref = d(m([sq(o1()), s(1, sq(U)), s(Zp, Ch), s(Ch, Zm)]), m([sq(al()), sq(s(1, sq(V))), s(1, Ch)])),
                      [row("S.3.1", "theta'^2 (" ++ T ++ ")", E2("thp2", Th), Ref), row("S.3.1", "C_1 (" ++ T ++ ")", E2("C_1", En), C1)] end || {T, X} <- [{"magnon", magnon()}, {"spike", spike()}]]) end,
         fun() -> solution(E2, L, ["f_1", "f_2"]) end, fun() -> mag(E, L, 2, true) end, fun() -> spk(E, L, 2) end,
         fun() -> {V, U, _} = magnon(), {Vs, Us, _} = spike(), X = {V, U, f(1)}, Y = {Vs, Us, d(1, sq(Vs))}, [row("S.3.2", "z_+^2 at infinite size (magnon)", E("zg", env(X)), element(1, roots(X))), row("S.3.2", "z_+^2 at infinite size (spike)", E("zs", env(Y)), element(1, roots(Y)))] end,
         fun() -> spiky() end] ++
        [fun() -> small_spike(E, Pt, o) end || Pt <- points()] ++ [fun() -> small_mag(E, Pt, [{"(IEJ1)", "gdisp"}]) end || Pt <- points()],
    bz:table(Id, "Neumann-Rosochatius integrable system for strings on AdS4 x CP3", J);

run("0810.2171" = Id, Dir) ->
    F = bz:load(Dir, Id), E = fun(N, X) -> ev(maps:get(N, F), X) end, L = #{z => "App.A.1", c => "(tS3sol)", f => "App.A.1", g => "(cqsGM)", s => "App.A.1.2"},
    J = [fun() -> solution(E, L, ["mu_1", "mu_2"]) end, fun() -> mag(E, L, 1, false) end, fun() -> spk(E, L, 1) end, fun() -> infinite(E, "App.A") end, fun() -> tension(Id) end] ++
        [fun() -> small_spike(E, Pt, o) end || Pt <- points()] ++ [fun() -> small_mag(E, Pt, [{"(IEJ1)", "gdisp"}, {"S.4", "kdisp"}]) end || Pt <- points()],
    bz:table(Id, "M2-brane perspective on N=6 super Chern-Simons theory at level k", J);

run("0807.0566" = Id, Dir) ->
    F = bz:load(Dir, Id), E = fun(N, X) -> ev(maps:get(N, F), X) end, L = #{z => "S.5", c => "(tS3sol)", f => "S.5", g => "(cqsGM)", s => "S.5.2"},
    J = [fun() -> maps_csg(E, seven, fun(X) -> X#{"Y" => E("Y", X), "Omega" => E("Omega", X)} end) end, fun() -> solution(E, L, ["mu_1", "mu_2"]) end, fun() -> mag(E, L, 1, false) end, fun() -> spk(E, L, 1) end, fun() -> infinite(E, "S.4.1") end, fun() -> tension(Id) end,
         fun() -> elliptic(E, "App.A") end, fun() -> kexp(E, "g", "App.A", {3, 10}, {3, 10}) end, fun() -> kexp(E, "", "App.A", {19, 10}, {3, 10}) end] ++
        [fun() -> small_spike(E, Pt, o) end || Pt <- points()] ++ [fun() -> small_mag(E, Pt, [{"(IEJ1)", "gdisp"}]) end || Pt <- points()],
    bz:table(Id, "Finite-size effects of membranes on AdS4 x S7", J).

%%% 0806.1085, one angular momentum
one_magnon(E) ->
    X = {V, _, _} = {{-3, 10}, f(0), {19, 20}}, En0 = env(X), {Zp, Zm} = roots(X), M1 = s(1, d(Zm, Zp)), C = cc(X), Sk = {2, 5}, Dn = s(1, m(M1, Sk)), Chi = d(Zm, Dn), Ep = d(Zm, Zp),
    En = En0#{"m" => M1, "snk" => f(Sk), "dnk" => Dn, "Cc" => C, "theta" => bz:fn(arccos, [r({3, 10})])}, {E0, J1, _, P, _} = charges(X), Pv = #{"v" => n(V), "epsilon" => Ep}, Lb = "S.4.1.1",
    [row("(tps2)", "theta'^2, cos^2 = 3/10", sq(E("tps2", En)), d(m([sq(o1()), s(Zp, {3, 10}), s({3, 10}, Zm)]), m([sq(al()), sq(s(1, sq(V))), {7, 10}]))),
     row("(FSgms)", "cos(theta_min)^2", sq(E("g_cmin", En)), Zm), row("(FSgms)", "C", E("g_C", En), C), row("(FSgms)", "m", E("g_m", En), M1), row("(AFZ)", "cos(theta_max)^2", sq(E("g_cmax", En)), Zp),
     row(Lb, "magnon: df_1/dxi, sn^2=2/5", E("g_f1", En), df1(X, Chi), E("g_f1c", En)), row("(sin1)", "magnon: sin(phi/2)^2, sn^2=2/5", E("g_X", En), xchi(X, Chi)),
     row("S.4.1.1", "magnon: E", E("g_E", En), E0), row("S.4.1.1", "magnon: J", E("g_J", En), J1), row("S.4.1.1", "magnon: E - J", E("g_EJ", En), s(E0, J1), E("g_EJc", En)), row("S.4.1.1", "magnon: p", E("g_p", En), P),
     row("S.4.1.1", "magnon: E by v, eps", E("g_Ev", Pv), E0), row("S.4.1.1", "magnon: J by v, eps", E("g_Jv", Pv), J1), row("S.4.1.1", "magnon: E - J by v, eps", E("g_EJv", Pv), s(E0, J1)), row("S.4.1.1", "magnon: p by v, eps", E("g_pv", Pv), P)].
one_spike(E) ->
    X = {V, _, _} = {{8, 5}, f(0), {37, 100}}, En0 = env(X), {Zp, Zm} = roots(X), Ep = d(Zm, Zp), C = n(cc(X)), Chi = chi_sn(X), En = En0#{"m" => s(1, Ep), "Cc" => C}, {E0, J1, _, D, _} = charges(X), Pv = #{"v" => f(V), "epsilon" => Ep},
    [row("(FSsss)", "spike: cos(theta_max)^2", sq(E("s_cmax", En)), Zp), row("(FSsss)", "spike: C", E("s_C", En), C), row("(FSsss)", "spike: m", E("s_m", En), s(1, Ep)),
     row("S.4.1.2", "spike: df_1/dxi over C, sn^2=3/10", E("s_f1", En), d(df1(X, Chi), C), E("s_f1c", En)),
     row("S.4.1.2", "spike: E, one spin", E("s_E", En), E0), row("S.4.1.2", "spike: J, one spin", E("s_J", En), J1), row("S.4.1.2", "spike: angle, one spin, = - int f_1' dxi", E("s_dphi", En), n(D)),
     row("S.4.1.2", "spike: E by v, eps", E("s_Ev", Pv), E0), row("S.4.1.2", "spike: J by v, eps", E("s_Jv", Pv), J1), row("S.4.1.2", "spike: angle by v, eps", E("s_dv", Pv), n(D)), row("S.4.1.2", "spike: E - angle by v, eps", E("s_Edv", Pv), a(E0, D))].
one_small(E, P) ->
    T = fun(Y) -> at(P, Y) end, Sp = sn(d(P, 2)), Tw = fun(X) -> m(2, X) end,
    G = par(fun(N) -> Ep = eps(N), {V, _, _, _, _} = X5 = bz:solve(Ep, P, f(0)), {_, _, W, _, _} = X5, {E0, J, _, _, _} = ell({n(V), f(0), W}), {Ep, #{v => V, j => J, ej => s(E0, J)}} end, [50, 58, 66, 74, 82, 90]),
    {Eg, Yg} = lists:nth(3, G), Mg = #{"p" => f(P), "calJ" => maps:get(j, Yg)}, [V1, V2] = fit(cs(d(P, 2)), col(v, G)), [Eg1, _] = fit(Tw(Sp), col(ej, G)), G0 = E("g_disp", Mg#{"calJ" => f(4000)}),
    Js = Tw(Sp), Vs0 = d(1, cs(d(P, 2))),
    S = par(fun(N) -> Ep = eps(N), Xs = fun(V) -> {V, f(0), d(s(1, Ep), s(sq(V), Ep))} end, [V] = bz:newton(fun([V]) -> [s(element(2, ell(Xs(V))), Js)] end, [Vs0], 20), {E0, _, _, D, _} = ell(Xs(V)), {Ep, #{v => V, dp => n(D), ed => a(E0, D)}} end, [50, 58, 66, 74, 82, 90]),
    {Es, Ys} = lists:nth(3, S), Ms = #{"calJ" => Js, "p" => f(P), "Dphi" => maps:get(dp, Ys), "v_0" => Vs0, "epsilon" => Es}, [W1, W2] = fit(Vs0, col(v, S)), [Es1, _] = fit(P, col(ed, S)), Z = Ms#{"Dphi" => f(4000)},
    [erow("S.4.1.1", T("one spin, magnon: v_0"), E("g_v0", Mg), cs(d(P, 2))), erow("S.4.1.1", T("one spin, magnon: v_1"), E("g_v1", Mg), V1), erow("S.4.1.1", T("one spin, magnon: v_2"), E("g_v2", Mg), V2), erow("S.4.1.1", T("one spin, magnon: eps/eps(J)"), d(E("g_eps", Mg), Eg), f(1)),
     erow("S.4.1.1", T("one spin, magnon: E - J, coefficient of eps"), d(s(E("g_disp", Mg), G0), Eg), Eg1),
     erow("S.4.1.2", T("one spin, spike: J(v_0)"), E("s_J0", Ms), Js), erow("S.4.1.2", T("one spin, spike: v_1"), E("s_v1", Ms), W1), erow("S.4.1.2", T("one spin, spike: v_2"), E("s_v2", Ms), W2), erow("S.4.1.2", T("one spin, spike: eps/eps(angle)"), d(E("s_eps", Ms), Es), f(1)),
     erow("(ssS2c)", T("one spin, spike: E - angle by J, leading"), Tw(E("s_Ed", Ms#{"epsilon" => f(0)})), f(P)), erow("(ssS2c)", T("one spin, spike: E - angle by J, eps term"), Tw(d(s(E("s_Ed", Ms), E("s_Ed", Ms#{"epsilon" => f(0)})), Es)), Es1),
     erow("(ssS2c)", T("one spin, spike: E - angle by p, eps term"), Tw(d(s(E("s_Ed2", Ms), E("s_Ed2", Z)), Es)), Es1)].
%% appendix A: solutions at infinite size
inf6(E) ->
    {V, U, _} = magnon(), X = {V, f(0), f(1)}, {Zp, _} = roots(X), Y = {V, U, f(1)}, {Zy, _} = roots(Y), Gt = env(Y), {Vs, Us, _} = spike(), S = {Vs, f(0), d(1, sq(Vs))}, {Zs, _} = roots(S), Q = {Vs, Us, d(1, sq(Vs))}, {Zq, _} = roots(Q), Lin = d(o1(), m(Vs, al())),
    K1 = E("i_f1", env(X)), Ks = E("i_f1s", env(S)), Kq = E("i_phi1", env(Q)), Cs = n(cc(S)), Cq = n(cc(Q)), Ch = m(sech2(), Zq), Xi = xchi(Q, Ch), M2 = d(m(sq(o1()), d(1, sq(Vs))), sq(mass())),
    H = pq_mp:ldexp({mp, 1, 0}, -110), Sc = fun(D) -> T = a(bz:lg(2), D), E("Schi", (env(Q))#{"Cx" => T}) end, At3 = bz:lg(2),        % tanh(log 2) = 3/5
    [row("App.A.2", "infinite magnon, one spin: df_1/dxi, tanh=3/5", dat(K1, cc(X)), df1(X, m(sech2(), Zp)), n(dat(K1, cc(X)))),
     row("App.A.3", "infinite magnon: sin(theta_0)^2", E("i_t0", Gt), s(1, Zy)), row("App.A.3", "infinite magnon: C", E("i_C3", Gt#{"tz" => bz:as(r(s(1, Zy)))}), cc(Y)),
     row("App.A.2", "infinite spike, one spin: C", E("i_Cs", env(S)), Cs), row("App.A.2", "infinite spike, one spin: df_1/dxi, tanh=3/5", s(dat(Ks, Cs), Lin), df1(S, m(sech2(), Zs))),
     row("App.A.3", "infinite spike: df_1/dxi, tanh=3/5", s(dat(Kq, Cq), Lin), df1(Q, Ch)),
     row("(phis)", "infinite spike: C", E("SCc", env(Q)), Cq), row("(phis)", "infinite spike, M = kappa: sin(phi/2)^2, tanh=3/5", E("Sphi2", (env(Q))#{"Cx" => At3}), d(Xi, M2)),
     row("(phis)", "infinite spike, M = kappa: dchi/dxi, squared", sq(m(Cq, d(s(Sc(H), Sc(n(H))), m(2, H)))), sq(csgchi(Q, d(Xi, M2))))].
%% chi' = C_chi/tan(phi/2)^2 at M^2 = kappa^2; C_chi^2 scales as M^-4
csgchi({_, _, W} = Q, Y) -> {_, _, Cx, _} = csg(Q, 0), Mk = m(W, sq(o1())), m([r(Cx), d(sq(mass()), Mk), d(s(1, Y), Y)]).
%% 0807.3134, appendix: 2 C omega + beta (kappa/2)^2 = 0 and (1 + beta^2)(kappa/2)^2 = omega^2 + 4 C^2 with omega = 6/5, C = 1/5. kappa/2 = C as printed for the spike; 2C
spiky() ->
    O = f({6, 5}), C = {1, 5}, H = fun(K, B) -> d(m(a(1, sq(B)), sq(K)), a(sq(O), m(4, sq(C)))) end, G = fun(K, B) -> n(d(m(B, sq(K)), m([2, C, O]))) end, Bm = n(d(m(2, C), O)), Bs = n(d(O, m(2, C))),
    [row("App.A", "magnon, kappa/2 = omega: first constraint, left/right", H(O, Bm), f(1)), row("App.A", "magnon, kappa/2 = omega: second constraint", G(O, Bm), f(1)),
     row("App.A", "spike, kappa = 2C: first constraint, left/right", H(C, Bs), f(1), H(m(2, C), Bs)), row("App.A", "spike, kappa = 2C: second constraint", G(C, Bs), f(1), G(m(2, C), Bs)),
     row("App.A", "spike: beta = -2 omega C/kappa^2", d(n(m([2, O, C])), sq(m(2, C))), Bs, d(n(m([2, O, C])), sq(m(2, C))))].
%% the effective tension: 2 pi/sqrt(lt) (factor of J) int = 1/A int, A the membranes' alpha; r_0 = 3/5, gamma = 2, T_2 R^3 from N, k
tension(Id) ->
    R0 = {3, 5}, G = 2, L0 = {7, 5}, Al = {7, 10}, T2 = {1, 3}, R = {11, 10}, Q = s(1, sq(R0)), Pi = bz:pi(),
    {A, Sq, Ej, Jj} = case Id of
        "0810.2171" -> {m([2, L0, T2, R, Al, G, R0]), m([2, sq(Pi), T2, ip(f(R), 3), R0, Q, G]), d(m([Pi, sq(R)]), m([4, L0, Al])), d(m([Pi, sq(R), Q]), m(L0, Al))};
        _ -> {m([4, L0, T2, R, Al, G, R0]), m([16, sq(Pi), T2, ip(f(R), 3), R0, Q, G]), d(m([Pi, sq(R)]), m(L0, Al)), d(m([Pi, 4, sq(R), Q]), m(L0, Al))} end,
    Lb = "(tl)",
    [row(Lb, "energy: 2 pi sqrt((1-r_0^2)/lt) E/kt against 1/A", m([d(m(2, Pi), Sq), r(Q), Ej, 2, r(Q)]), d(1, A)), row(Lb, "momenta: 2 pi/sqrt(lt) J/2 against 1/A", m([d(m(2, Pi), Sq), Jj, {1, 2}]), d(1, A))] ++
    case Id of
        "0810.2171" -> {Nn, Kk} = {7, 3}, Tr = d(r(m([32, sq(Pi), Kk, Nn])), m(4, sq(Pi))), Lt = sq(m([2, sq(Pi), Tr, R0, Q, G])), [row("(gm0)", "lt/pi^2 = 8 lambda k^2 [r_0 (1-r_0^2) gamma]^2, N=7, k=3", m([8, {Nn, Kk}, sq(Kk), sq(m([R0, Q, G]))]), d(Lt, sq(Pi)))];
        _ -> [] end.
