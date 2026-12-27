%% Membranes with the charges of giant magnons and single spikes: hep-th/0612175, hep-th/0607116; membranes that reduce to the Neumann and
%% Neumann-Rosochatius systems: arXiv:0704.3082, 0708.0325. Reference: the gauge-fixed action (1/(4 lambda^0)) [G_00 - (2 lambda^0 T_2)^2 det G_ij]
%% and its constraints, evaluated on the embedding in the metric of the background; integrals over the worldvolume; the limits themselves.
-module(membranes).
-export([ids/0, run/2, membrane/3, names/2, fs/1, z/1, osc34/1, circle/2, mp/0]).
-import(bz, [f/1, a/2, s/2, m/2, m/1, sum/1, d/2, r/1, n/1, sq/1, ip/2, sn/1, cs/1, lg/1, ex/1, ev/2, row/4, row/5, erow/4, erow/5]).

ids() -> ["0704.3082", "0708.0325", "hep-th/0607116", "hep-th/0612175"].
fl(X) -> bz:fl(f(X)).
half() -> d(bz:pi(), 2).
%% 1/sqrt(1 - M2 sin^2) G over a quarter period; S = sin(theta) = M sin(phi)
quarter(G, M2) -> S = {'*', {v, m}, {f, sin, [{v, p}]}}, bz:q({'let', x, S, {'/', G, {f, sqrt, [{'-', 1, {'*', {v, x}, {v, x}}}]}}}, p, #{m => r(M2)}, 0, half(), []).
x() -> {v, x}.
x2() -> {'*', x(), x()}.

%%% a rotating brane in c^2 [-dt^2 + c1^2 dtheta^2 + c2^2 cos^2 dphi_1^2 + c3^2 sin^2 dphi_2^2 + c4^2 f dphi_3^2]
bg() -> #{"c" => f({7, 5}), "c_1" => f({6, 5}), "c_2" => f({9, 10}), "c_3" => f({11, 10}), "c_4" => f({4, 5}), "T_2" => f({3, 10}), "lz" => f({2, 3}), "Lw" => f(2), "Lb" => f({3, 5}), "Lc" => f({8, 5})}.
g(K, M) -> f(maps:get(K, M)).
gap(M) -> s(sq(m(g("Lc", M), g("c_3", M))), sq(m(g("Lb", M), g("c_2", M)))).
%% Lambda_0^0 from the turning point M2 = M^2
with(M, M2) -> M#{"Lz" => r(a(sq(m(g("Lb", M), g("c_2", M))), m(M2, gap(M)))), "M" => r(M2)}.
%% -G_00 and det G_ij / theta'^2 at sin(theta) = X
g00(M, X) -> m(sq(g("c", M)), sum([sq(g("Lz", M)), n(m(sq(m(g("Lb", M), g("c_2", M))), s(1, sq(X)))), n(m(sq(m(g("Lc", M), g("c_3", M))), sq(X)))])).
dg(M, X, Fk) -> m([sq(m([2, g("lz", M), g("T_2", M)])), ip(g("c", M), 4), sq(m([g("c_1", M), g("c_4", M), g("Lw", M)])), case Fk of one -> 1; sin2 -> sq(X); string -> 1 end]).
%% {E, J1, J2}/Lambda: Q = (1/(2 lambda^0)) int dxi^1 dxi^2 g Lambda, two quarters of the period and 2 pi of xi^1; A = the common factor
charges(M, Fk, M2) ->
    A = d(m([2, bz:pi(), 2, g("T_2", M), ip(g("c", M), 3), g("c_1", M), g("c_4", M), g("Lw", M)]), r(gap(M))), C2 = sq(g("c_2", M)), C3 = sq(g("c_3", M)),
    {I0, I2} = case {Fk, fl(s(1, M2)) < 0.01} of
        {one, true} -> K = bz:el_kc(s(1, M2)), {K, s(K, bz:el_ec(s(1, M2)))};
        {one, _} -> {quarter({'/', 1, 1}, M2), quarter(x2(), M2)};
        {sin2, true} -> L = lg(d(sq(a(1, r(M2))), s(1, M2))), {d(L, 2), d(s(m(d(a(1, M2), 2), L), r(M2)), 2)};
        {sin2, _} -> {quarter(x(), M2), quarter({'*', x(), x2()}, M2)} end,
    {m(A, I0), m([A, C2, s(I0, I2)]), m([A, C3, I2])}.
near() -> s(1, {1, 1 bsl 200}).
%% {E - J2/c3, J1} next to M = 1
finite(M0, Fk) -> M = with(M0, near()), {E, J1, J2} = charges(M, Fk, near()), {s(m(g("Lz", M), E), d(m(g("Lc", M), J2), g("c_3", M))), m(g("Lb", M), J1)}.
rel(E, Lb, What, Nm, M0, Fk, J, Ex) -> {Df, J1} = finite(M0, Fk), row(Lb, What, E(Nm, maps:merge(M0, Ex#{J => J1})), Df).
%% xi^2(theta) at sin(theta) = 2/5 by integration of the first integral
xiref(M, Fk) ->
    X = f({2, 5}), Lm = bz:as(d(X, g("M", M))), S = {'*', {v, m}, {f, sin, [{v, p}]}}, G = case Fk of one -> {'/', 1, 1}; sin2 -> x() end,
    I = bz:q({'let', x, S, {'/', G, {f, sqrt, [{'-', 1, x2()}]}}}, p, #{m => g("M", M)}, 0, Lm, []),
    m(d(r(dg(M, X, one)), m(g("c", M), r(gap(M)))), I).

%% strings: the factor of the charges is 4 T c^2 c1 for four quarters
string(M) -> M#{"T_2" => d(m(2, g("T", M)), m([2, bz:pi(), g("c", M), g("c_4", M), g("Lw", M)]))}.

rows("hep-th/0612175", E) ->
    M2 = f({16, 25}), M = with(bg(), M2), X = f({2, 5}), Q = M#{"theta" => bz:as(X)}, B0 = bg(), Tt = f({7, 10}),
    G0 = g00(M, X), {E1, J1, J2} = charges(M, one, M2), {E2, J3, J4} = charges(M, sin2, M2), St = B0#{"T" => f({5, 4})},
    Lr = d(f({4, 3}), 2), S7 = fun(C1, C2, C3, C4) -> B0#{"c" => m(2, Lr), "c_1" => C1, "c_2" => C2, "c_3" => C3, "c_4" => C4, "l_p" => Lr, "R" => f(1), "theta_0" => Tt, "pa" => f({9, 10}), "pb" => f({4, 5})} end,
    Pa = f({9, 10}), Pb = f({4, 5}), S = fun(Y) -> m(2, sn(Y)) end, Cc = fun(Y) -> m(2, cs(Y)) end,
    [row("(ecp)", "K, f = 1, from det G_ij", E("K1", Q), n(dg(M, X, one))), row("(ecp)", "V, from G_00", E("V1", Q), G0),
     row("(M^2)", "M^2: zero of G_00", E("M2", Q), M2), row("(s1)", "f = 1: xi^2(theta)", E("xi1", Q), xiref(M, one)),
     row("(1E)", "f = 1: E", E("E1", Q), E1), row("(1J1)", "f = 1: J1", E("J11", Q), J1), row("(1J2)", "f = 1: J2", E("J12", Q), J2),
     rel(E, "(2sgm)", "f = 1: E - J2/c3 at M = 1", "d1", B0, one, "J_1", #{}),
     row("(ecp1)", "K, f = sin^2, from det G_ij", E("K2", Q), n(dg(M, X, sin2))), row("(s2)", "f = sin^2: xi^2(theta)", E("xi2", Q), xiref(M, sin2)),
     row("(2E)", "f = sin^2: E", E("E2", Q), E2), row("(2J1)", "f = sin^2: J1", E("J21", Q), J3), row("(2J2)", "f = sin^2: J2", E("J22", Q), J4),
     rel(E, "(2sgm')", "f = sin^2: E - J2/c3 at M = 1", "d2", B0, sin2, "J_1", #{}),
     rel(E, "(sml)", "string: E - J2/c3 at M = 1", "ds", string(St), one, "J_1", #{"T" => g("T", St)}),
     rel(E, "S.3", "S^7, theta fixed: E - J2/(2 cos)", "x0", S7(f(2), f(2), Cc(Tt), S(Tt)), sin2, "J_1", #{}),
     rel(E, "S.3", "S^7, phi_4 = 0, psi_1 and theta fixed", "x1", S7(S(Pa), S(Pa), m(S(Pa), cs(Tt)), Cc(Pa)), one, "J_varphi_2", #{}),
     rel(E, "S.3", "S^7, phi_4 = 0, wound on phi_3", "x2", S7(f(2), f(2), Cc(Pb), m(S(Pb), cs(Tt))), sin2, "J_varphi_1", #{}),
     rel(E, "S.3", "S^7, phi_4 = 0, wound on phi_2", "x3", S7(f(2), f(2), m(S(Pb), cs(Tt)), Cc(Pb)), sin2, "J_varphi_1", #{})];
rows("hep-th/0607116", E) ->
    Lr = d(f({4, 3}), 2), Tt = f({7, 10}), P0 = f({9, 10}), B = (bg())#{"c" => m(2, Lr), "c_1" => f(2), "c_2" => f(2), "c_3" => m(2, cs(Tt)), "c_4" => m(2, sn(Tt)), "l_p" => Lr, "R" => f(1), "theta_0" => Tt},
    M2 = f({16, 25}), M = with(B, M2), X = f({2, 5}), Q = M#{"psi" => bz:as(X)}, {E2, J1, J2} = charges(M, sin2, M2), C2 = sq(cs(Tt)),
    T = f({5, 4}), R1 = f({7, 5}), St = fun(C1, C2_, C3) -> (bg())#{"c" => R1, "c_1" => C1, "c_2" => C2_, "c_3" => C3, "T" => T, "R" => R1, "psi_0" => P0} end,
    Str = fun(Nm, What, B1) -> rel(E, "S.3", What, Nm, string(B1), one, "J_1", #{"T" => T, "lambda" => sq(m([2, bz:pi(), T, sq(R1)]))}) end,
    [row("(ecp)", "K, from det G_ij", E("K1", Q), n(dg(M, X, sin2))), row("(ecp)", "V, from G_00", E("V1", Q), g00(M, X)), row("(M^2)", "M^2: zero of G_00", E("M2", Q), M2),
     row("(CE)", "E", E("E2", Q), E2), row("(CJ1)", "J1", E("J21", Q), J1), row("(CJ2)", "J2/cos(theta_0)^2", E("J22", Q), d(J2, C2)),
     rel(E, "(2sgm)", "E - J2/(2 cos(theta_0)) at M = 1", "d2", B, sin2, "J_1", #{}),
     Str("s1", "string, varphi_3 = 0", St(f(1), f(1), cs(Tt))), Str("s2", "string, varphi_2 = 0", St(f(1), f(1), sn(Tt))),
     Str("s3", "string, psi fixed", St(sn(P0), sn(P0), sn(P0))), Str("s4", "string, all angles pi/2: with lambda", St(f(1), f(1), f(1)))] ++ orbit(E) ++ flat(E);
rows("0704.3082", E) -> neumann(E);
rows("0708.0325", E) -> spikes(E).

%%% hep-th/0607116, appendix A.1: the membrane with rho(xi^2), alpha(xi^2) in AdS7 x S4
ads() -> #{"l_p" => f({2, 3}), "R" => f(1), "lz" => f({2, 3}), "T_2" => f({3, 10}), "Lw" => f(2), "Lz" => f(1), "Lb" => f({3, 5}), "Lc" => f({8, 5}), "Le" => f({1, 2}), "alpha" => f({1, 3})}.
sinh(X) -> d(s(ex(X), ex(n(X))), 2).
cosh(X) -> d(a(ex(X), ex(n(X))), 2).
%% int over x of G dx/sqrt((x_+ - x)(x - x_-)), x = x_- + (x_+ - x_-) sin^2
osc(G, Env, Xm, Xp, Up) -> S = {f, sin, [{v, p}]}, bz:q({'let', x, {'+', {v, xm}, {'*', {v, dx}, {'*', S, S}}}, {'*', 2, G}}, p, Env#{xm => Xm, dx => s(Xp, Xm)}, 0, Up, []).
orbit(E) ->
    M0 = ads(), Rh = f({4, 5}), Sh = sq(sinh(Rh)), Ch = sq(cosh(Rh)), Lp2 = sq(m(2, g("l_p", M0))), W = a(1, sq(d(g("Lb", M0), g("Lc", M0)))), Tq = sq(m([2, g("lz", M0), g("T_2", M0)])),
    M = M0#{"rho" => Rh, "Lw2" => f(0)},
    %% G_ij for unit rho' or alpha': G_11 = g_psi (Lb1^2 + (Lb/Lc)^2 Lb1^2), G_22 = 4 l^2 rho'^2 + l^2 alpha'^2; G_12 = G_21 part drops out
    G11 = m([d(Lp2, 2), Sh, W, sq(g("Lw", M))]), Kq = m([Tq, G11, d(Lp2, 4)]),
    Vq = m(Lp2, sum([m(sq(g("Lz", M)), Ch), n(m([{1, 2}, Sh, a(sq(g("Lb", M)), sq(g("Lc", M)))])), n(m([{1, 4}, sq(g("Le", M)), sq(cs(g("alpha", M)))]))])),
    Mz = M#{"Le" => f(0)}, A2 = m(Lp2, sq(g("Lz", M))), B2 = m([{1, 2}, Lp2, a(sq(g("Lb", M)), sq(g("Lc", M)))]), C2 = d(Kq, Sh), Ca = r(C2),
    %% (d rho/d xi)^2 from the constraint with alpha' = A/K^2
    Av = f({1, 5}), Vz = E("Vr", Mz), Rq = d(s(Vz, d(sq(Av), Kq)), m(4, Kq)),
    Qe = #{"a" => r(A2), "b" => r(B2), "c" => Ca, "A" => Av, "alpha" => f(1), "l_p" => g("l_p", M), "R" => f(1), "lz" => g("lz", M)}, Db = s(B2, A2),
    %% K^2 V - A^2 = c^2 (y a^2 (1 + y) - b^2 y^2) - A^2, y = sinh^2 = (x - 1)/2
    Dr = r(s(ip(r(A2), 4), d(m([4, Db, sq(Av)]), C2))), Yp = d(a(A2, Dr), m(2, Db)), Ym = d(s(A2, Dr), m(2, Db)), Xp = a(1, m(2, Yp)), Xm = a(1, m(2, Ym)),
    Qx = Qe#{"x_+" => Xp, "x_-" => Xm, "sn" => f({3, 10})}, X = E("orb", Qx), Up = bz:as(r(d(s(X, Xm), s(Xp, Xm)))),
    Et = #{cc => Ca, db => Db, av => Av}, One = {'-', x(), 1}, Pl = {'+', x(), 1}, Rt = fun(T) -> {f, sqrt, [T]} end,
    %% d xi = c sqrt(x - 1) dx/(2 sqrt(b^2 - a^2) sqrt(x + 1) sqrt((x_+ - x)(x - x_-))) ; d alpha = A d xi/K^2
    Pf = d(Ca, r(Db)), Dx = Rt({'/', One, Pl}), Xi = m(Pf, osc(Dx, Et, Xm, Xp, Up)), Al = m([Pf, d(m(2, Av), C2), osc({'/', 1, Rt({'*', One, Pl})}, Et, Xm, Xp, Up)]),
    Ph = bz:as(r(E("sph", Qx#{"x" => X}))), K2 = sq(E("kk", Qx)), Nu = E("nu", Qx),
    Pin = fun(N) -> S = {f, sin, [{v, p}]}, bz:q({'let', x, {'*', S, S}, {'/', 1, {'*', {'-', 1, {'*', {v, nu}, x()}}, Rt({'-', 1, {'*', {v, k}, x()}})}}}, p, #{nu => N, k => K2}, 0, Ph, []) end,
    F = Pin(f(0)), Full = fun(G) -> m(Pf, osc(G, Et, Xm, Xp, half())) end,
    N0 = d(Full(Dx), bz:pi()), Lz2 = d(m(Lp2, bz:pi()), g("lz", M)),
    %% int over xi^1, xi^2 = 2 pi times twice the way from x_- to x_+
    E0 = m([Lz2, 2, Full({'*', Dx, {'/', Pl, 2}})]), S0 = m([Lz2, 1, Full({'*', Dx, {'/', One, 2}})]),
    %% the limit A = 0, b -> a, with x + 1 = (x_+ + 1) sin^2; T_2 such that c^2 = b^2 - a^2
    Yb = f({1, 1 bsl 100}), Lbl = f({3, 5}), Lcl = f({4, 5}), Ll = r(d(m({1, 2}, a(sq(Lbl), sq(Lcl))), a(1, Yb))), Al2 = m(Lp2, sq(Ll)), Bl2 = m(Al2, a(1, Yb)), Dbl = s(Bl2, Al2), Xpl = a(1, d(m(2, Al2), Dbl)),
    T2 = d(r(Dbl), m([g("lz", M), sq(g("l_p", M)), g("Lw", M), r(m(8, a(1, sq(d(Lbl, Lcl)))))])),
    P1 = bz:as(r(d(2, a(Xpl, 1)))), Iq = s(half(), P1), Is = a(d(Iq, 2), d(sn(m(2, P1)), 4)),
    %% int dx/sqrt((x_+ - x)(x + 1)) = 2 (pi/2 - P1); with (x + 1)/2: (x_+ + 1) int sin^2
    Nl = d(m(2, Iq), bz:pi()), El = m([Lz2, 2, a(Xpl, 1), Is]), Sl = m([Lz2, 1, s(m(a(Xpl, 1), Is), m(2, Iq))]),
    Ml = #{"a" => r(Al2), "b" => r(Bl2), "l_p" => g("l_p", M), "R" => f(1), "lz" => g("lz", M), "T_2" => T2, "Lw" => g("Lw", M), "E" => m(El, Ll), "S_1" => m(Sl, Lbl), "S_2" => m(Sl, Lcl)}, Lft = s(m(2, a(sq(g("S_1", Ml)), sq(g("S_2", Ml)))), sq(g("E", Ml))),
    [row("(a1)", "K^2(rho), from det G_ij", E("Kr", M), Kq), row("(a1)", "V(rho, alpha), from G_00", E("Vr", M), Vq), row("(ras)", "rho'^2, theta = 0", sq(E("rhop", #{"Kq" => Kq, "Vq" => Vz, "A" => Av})), Rq),
     row("(abc)", "a^2", E("qa", Mz), A2), row("(abc)", "b^2", E("qb", Mz), B2), row("(abc)", "c^2", E("qc", Mz), C2), row("S.A.1", "x_+", E("xp", Qe), Xp), row("S.A.1", "x_-", E("xm", Qe), Xm),
     row("S.A.1", "orbit: argument of sn over alpha", E("orbc", Qe#{"x_+" => Xp, "x_-" => Xm, "alpha" => f(1)}), d(F, Al)),
     row("S.A.1", "xi^2(x)", m(E("xip", Qx), Pin(Nu)), Xi), row("S.A.1", "xi^2(alpha), with -nu", m(E("xia", Qx), Pin(n(Nu))), Xi, m(E("xia", Qx), Pin(Nu))),
     row("(cct)", "normalization, first form", E("nA", Qx), N0), row("(cct)", "normalization, second form", E("nB", Qx), N0),
     row("(cE)", "E, first form", E("eA", Qx), E0, m(2, E("eA", Qx))), row("(cE)", "E, second form", E("eB", Qx), E0, m(2, E("eB", Qx))), row("(cS)", "S, first form", E("sA", Qx), S0, m(2, E("sA", Qx))), row("(cS)", "S, second form", E("sB", Qx), S0, m(2, E("sB", Qx))),
     erow("S.A.1", "large charges: c^2/(b^2 - a^2)", f(1), sq(d(1, Nl))), erow("S.A.1", "large charges: E", d(E("le", Ml), El), f(1), m(2, d(E("le", Ml), El))), erow("S.A.1", "large charges: S", d(E("ls", Ml), Sl), f(1), m(2, d(E("ls", Ml), Sl))),
     erow("(ecr1)", "energy-charge relation: ratio of the terms", d(E("ec", Ml), ip(Lft, 3)), f(1), m(-108, d(E("ec", Ml), ip(Lft, 3)))),
     erow("S.A.1", "no winding: E/sqrt(2(S1^2 + S2^2))", d(g("E", Ml), E("es", Ml)), f(1))].

%%% hep-th/0607116, appendix A.2, with the Lagrange multiplier constant
flat(E) ->
    M0 = (ads())#{"c" => f({6, 5})}, Lm = f({1, 5}), Ab = {3, 2}, Bb = {9, 5}, Cc = {6, 5}, M = M0#{"a" => f(Ab), "b" => f(Bb), "c" => f(Cc), "Lambda" => Lm},
    A2 = sq(Ab), B2 = sq(Bb), C2 = sq(Cc), Lt = m([4, g("lz", M), Lm]), Ap = d(sum([m(2, B2), n(A2), Lt]), m(4, C2)), Bq = d(A2, m(4, C2)),
    %% (r2^2 r2')^2 = P(y) = -|A| y^2/2 + B^2 y + C, from the equations of motion and the constraint
    Pol = fun(Cv) -> fun(Y) -> sum([n(m([{1, 2}, Ap, sq(Y)])), m(Bq, Y), Cv]) end end, Rts = fun(Cv) -> D = r(a(sq(Bq), m([2, Ap, Cv]))), {d(s(Bq, D), Ap), d(a(Bq, D), Ap)} end,
    C1 = f({1, 3}), {Y1, Y2} = Rts(C1), Cn = f({-1, 40}), {Z1, Z2} = Rts(Cn), Ys = f({3, 10}),
    Q1 = M#{"Ab" => Ap, "Cb" => C1, "B" => r(Bq), "ya" => n(Y1), "y_max" => Y2, "y" => Ys, "Crr" => m([8, C2, C1])}, Q2 = M#{"Ab" => Ap, "Cb" => n(Cn), "B" => r(Bq), "y_min" => Z1, "Dm" => s(Z2, Z1), "Dy" => {3, 10}, "Crr" => m([8, C2, Cn])},
    %% xi = int sqrt(y) dy/(2 sqrt(P)); G: power of y in front
    Int = fun(Pw, Lo, Hi, Top, Bot) -> m(d(1, r(m(2, Ap))), osc_y(Pw, Lo, Hi, Top, Bot)) end,
    Xi1 = Int(0, f(0), Ys, Y2, Y1), X1 = d(m(2, Int(0, f(0), Y2, Y2, Y1)), m(2, bz:pi())), I1 = m(2, Int(1, f(0), Y2, Y2, Y1)),
    Yt = a(Z1, {3, 10}), Xi2 = Int(0, Z1, Yt, Z2, Z1), X2 = d(m(2, Int(0, Z1, Z2, Z2, Z1)), m(2, bz:pi())), J2 = m(2, Int(1, Z1, Z2, Z2, Z1)),
    Ry = f({1, 2}), Cal = f({1, 7}), Cra = f({1, 10}),
    %% the constraint (00fr) at r2^2 = y: r1'^2 - r2'^2 - C_a^2/y^2 + (a^2 (1 + y)/y - b^2)/(4 c^2) = 0 fixes C_r2 for given C_a, C_r1
    Need = fun(Y) -> R1p = sq(E("r1p", M#{"Cra" => Cra, "r_1" => r(a(1, Y))})), P = sum([R1p, n(d(sq(Cal), sq(Y))), d(s(d(m(A2, a(1, Y)), Y), B2), m(4, C2))]), m([8, C2, s(m(sq(Y), P), sum([n(m([{1, 2}, Ap, sq(Y)])), m(Bq, Y)]))]) end,
    Crr = Need(Ry), Mc = M#{"Cal" => Cal, "Cra" => Cra, "Crr" => Crr},
    %% r1^2 - r2^2 = 1 demands (r1 r1')^2 = (r2 r2')^2; the ratio at r2^2 = 9/10 if C_r2 is chosen so that it is 1 at 1/2
    Dif = fun(Y, Cv) -> {m(a(1, Y), sq(E("r1p", M#{"Cra" => Cra, "r_1" => r(a(1, Y))}))), m(Y, sq(E("r2p", M#{"Crr" => Cv, "r_2" => r(Y)})))} end,
    {La, Lb0} = Dif(Ry, f(0)), Cfit = m([8, C2, Ry, s(La, Lb0)]), {Lc1, Ld1} = Dif(f({9, 10}), Cfit),
    Lp2 = sq(m(2, g("l_p", M))), Pl = d(bz:pi(), g("lz", M)), Ii = f({7, 3}),
    [row("(r12)", "solutions: (r_1 r_1')^2/(r_2 r_2')^2, r_2^2 = 9/10", d(Lc1, Ld1), f(1)), row("(r2')", "(r_2^2 r_2')^2, r_2^2 = 1/2", sq(m(Ry, E("r2p", Q1#{"r_2" => r(Ry)}))), (Pol(C1))(Ry)), row("(r1')", "relation of the constants: C_r2, by the constraint", s(E("Cr", Mc), s(E("Cl", Mc), Crr)), Need(f({9, 10})), s(E("Cr", Mc), s(E("Clc", Mc), Crr))),
     row("S.A.2", "first case: y_1", E("y1a", Q1), Y1), row("S.A.2", "first case: y_max", E("y2a", Q1), Y2), row("S.A.2", "second case: y_min", E("y1b", Q2), Z1), row("S.A.2", "second case: y_max", E("y2b", Q2), Z2),
     row("S.A.2", "A", E("nA_", M), n(Ap)), row("S.A.2", "B^2", E("nB2", M), Bq),
     row("S.A.2", "first case: xi^2(y)", E("xy1", Q1), Xi1), row("(ncc1)", "first case: normalization", E("n1", Q1), X1), row("(ccc1)", "first case: I", E("I1", Q1), I1),
     row("S.A.2", "E/Lambda, over I + 2 pi", d(E("cE1", Q1#{"I_i" => Ii}), a(Ii, m(2, bz:pi()))), m(Lp2, Pl), m(Lp2, Pl)), row("S.A.2", "S/Lambda, over I", d(E("cS1", Q1#{"I_i" => Ii}), Ii), m([{1, 2}, Lp2, Pl]), m([{1, 2}, Lp2, Pl])),
     row("S.A.2", "second case: xi^2(y)", E("xy2", Q2), Xi2), row("(ncc2)", "second case: normalization", E("n2", Q2), X2), row("(ccc2)", "second case: J", E("J2", Q2), J2)] ++ limits(E, M).
as1(X) -> case fl(s(1, X)) =< 0.0 of true -> half(); false -> bz:as(X) end.
%% int y^Pw sqrt(y) dy/sqrt((Top - y)(y - Bot)) from Lo to Hi; y = Lo + (Top - Lo) sin^2, Bot <= Lo
osc_y(Pw, Lo, Hi, Top, Bot) ->
    S = {f, sin, [{v, p}]}, U = as1(r(d(s(Hi, Lo), s(Top, Lo)))), Y = {v, y}, Num = case Pw of 0 -> {f, sqrt, [Y]}; 1 -> {'*', Y, {f, sqrt, [Y]}} end,
    G = case bz:zero(s(Lo, Bot)) of
        true -> {'*', 2, Num};
        false -> {'/', {'*', {'*', 2, Num}, {'*', {v, sd}, S}}, {f, sqrt, [{'-', Y, {v, bot}}]}} end,
    bz:q({'let', y, {'+', {v, lo}, {'*', {v, dy}, {'*', S, S}}}, G}, p, #{lo => Lo, dy => s(Top, Lo), sd => r(s(Top, Lo)), bot => Bot}, 0, U, []).

%% the relations between E and S for large charges, from the limits of the integrals
limits(E, M0) ->
    G4 = ip(bz:g({1, 4}), 8), Pi = bz:pi(), Lr = g("l_p", M0), Lz = g("lz", M0), Lb = f({3, 5}), Lc = f({4, 5}), Lam = f({1, 5}), C = f({6, 5}), C2 = sq(C),
    T2 = d(C, m([Lz, sq(Lr), g("Lw", M0), r(m(8, a(1, sq(d(Lb, Lc)))))])), Sg = a(sq(Lb), sq(Lc)), B2 = m([{1, 2}, 4, sq(Lr), Sg]), Q = d(m([4, sq(Lr), Pi]), Lz),
    %% case 1: |C| from the normalization at y_max = |y_1| = sqrt(2|C|/|A|); I = 2 int y^(3/2)/(2 sqrt(P)) with P = |A| (Y^2 - y^2)/2
    A1 = f({1, 10}), Y0 = {v, t}, S = {f, sin, [Y0]}, W = fun(K) -> bz:q({f, sqrt, [case K of 1 -> S; 3 -> {'*', S, {'*', S, S}} end]}, t, #{}, 0, half(), []) end,
    Yn = m([sq(Pi), 2, A1, d(1, sq(W(1)))]), C1 = m([{1, 2}, A1, sq(Yn)]), Iv = m([r(d(2, A1)), Yn, r(Yn), W(3)]),
    A2 = sum([m(2, B2), m([4, Lz, Lam]), n(m([4, C2, A1]))]), Lz0 = r(d(A2, m(4, sq(Lr)))), Ev = m([Q, Iv, Lz0]), S1 = m([{1, 2}, Q, Iv, Lb]), S2 = m([{1, 2}, Q, Iv, Lc]), Df = s(sq(Ev), m(4, a(sq(S1), sq(S2)))),
    Crb = m([8, C2, C1]), M1 = M0#{"Ab" => A1, "Cb" => C1, "Crb" => Crb, "T_2" => T2, "S_1" => S1, "S_2" => S2, "Lambda" => Lam},
    Tlam = d(m([sq(Q), sq(Iv), 4, Lz, Lam]), m(4, sq(Lr))), Tc = s(Tlam, Df),
    %% case 2: y_min = 0, y_max = 2 B^2/|A|, |A| = 2 B/pi
    B = f(3), Ab = d(m(2, B), Pi), Ym = d(m(2, sq(B)), Ab), Aq = m([4, C2, sq(B)]), J = m([r(d(2, Ab)), Ym, r(Ym), {4, 3}]), Lz2 = r(d(Aq, m(4, sq(Lr)))), E2 = m([Q, J, Lz2]), Lm2 = Lam,
    Sq = d(m([sq(Q), sq(J), s(a(Aq, m([4, C2, Ab])), m([4, Lz, Lm2]))]), m(4, sq(Lr))),                            % 4 (S1^2 + S2^2)
    M2 = M0#{"T_2" => T2, "S_1" => Lb, "S_2" => Lc, "Lambda" => Lm2, "E" => E2}, L2 = d(m([sq(Q), sq(J), 4, Lz, Lm2]), m(4, sq(Lr))), R2 = d(s(a(Sq, L2), sq(E2)), sq(E2)),
    [row("S.A.2", "first case, large charges: normalization", E("l1", M1), f(1)), row("S.A.2", "first case, large charges: I", E("l2", M1), Iv, d(E("l2", M1), 3)),
     row("(ecrc1)", "term with C_r2", E("t1", M1), Tc, d(m([G4, sq(Lr), Crb]), m(36, sq(Lz)))), row("(ecrc1)", "term with Lambda", E("t2", M1), Tlam, d(E("t2", M1), 9)),
     row("(ecrc2l)", "coefficient of E^2, less 1", s(E("q1", M2), 1), R2, m(8, r(d(m([Pi, Lr, C]), m([3, Lz, E2]))))), row("(ecrc2l)", "term with Lambda", E("q2", M2), L2, m(2, E("q2", M2)))].

%%% any embedding Z_0 = 2 l_p R exp(i kappa tau), W_a = 4 l_p R r_a exp(i phi_a): L = {[r_a], [r_a,0], [r_a,1], [r_a,2], [phi_a,0], [phi_a,1], [phi_a,2]}, derivatives by
%% tau, sigma_1, sigma_2. {L, [G_00 + (2 lambda^0 T_2)^2 det, G_01, G_02]/(4 l_p R)^2}
membrane(Mp, Kap, {R, R0, R1, R2, F0, F1, F2}) ->
    Sm = fun(X, Y, P, Q) -> sum([m(A, B) || {A, B} <- lists:zip(X, Y)] ++ [m([C, C, A, B]) || {C, A, B} <- lists:zip3(R, P, Q)]) end,
    L2 = sq(m([4, g("l_p", Mp), g("R", Mp)])), G00 = s(Sm(R0, R0, F0, F0), sq(d(Kap, 2))), Det = s(m(Sm(R1, R1, F1, F1), Sm(R2, R2, F2, F2)), sq(Sm(R1, R2, F1, F2))),
    Tq = m(sq(m([2, g("lz", Mp), g("T_2", Mp)])), L2), {m(d(L2, m(4, g("lz", Mp))), s(G00, m(Tq, Det))), [a(G00, m(Tq, Det)), Sm(R0, R1, F0, F1), Sm(R0, R2, F0, F2)]}.
mp() -> #{"l_p" => f({2, 3}), "R" => f({5, 4}), "lz" => f({2, 3}), "T_2" => f({3, 10}), "kappa" => f({11, 5}), "a" => f({3, 5}), "b" => f({7, 5}), "omega" => f({2, 7}), "alpha" => f({4, 5}), "gamma" => f({9, 7}), "beta" => f({3, 10})}.
names(P, L) -> maps:from_list([{P ++ [$_, $0 + I], f(X)} || {I, X} <- lists:zip(lists:seq(1, length(L)), L)]).
z(N) -> lists:duplicate(N, f(0)).
fs(L) -> [f(X) || X <- L].
%% r_3 = a sin(u), r_4 = a cos(u), u = b eta + c, and their derivatives by eta
osc34(Mp) -> U = f({4, 7}), A = g("a", Mp), B = g("b", Mp), {[m(A, sn(U)), m(A, cs(U))], [m([A, B, cs(U)]), n(m([A, B, sn(U)]))]}.
%% r_1, r_2 on the circle of radius sqrt(1 - a^2) at the angle 1.1 and their derivatives by xi, d psi/d xi = P
circle(Mp, P) -> Q = r(s(1, sq(g("a", Mp)))), U = f({11, 10}), {[m(Q, cs(U)), m(Q, sn(U))], [n(m([Q, sn(U), P])), m([Q, cs(U), P])]}.
pre(Mp) -> d(sq(m([4, g("l_p", Mp), g("R", Mp)])), m(4, g("lz", Mp))).
%% three functions with their own data: one with a stack frame of 65 slots crashes Erlang/OTP 27.3.4.12 on aarch64
neumann(E) -> neumann_general(E) ++ neumann_reduced(E) ++ neumann_charges(E) ++ strings(E).
neumann_general(E) ->
    M0 = mp(), K = g("kappa", M0), Pf = pre(M0), R = fs([{1, 2}, {2, 5}, {3, 7}, {5, 8}]), Da = fs([{2, 9}, {-3, 8}, {5, 7}, {1, 6}]), Db = fs([{4, 9}, {1, 8}, {-2, 7}, {5, 6}]),
    W1 = fs([{3, 4}, {-6, 5}, {2, 3}, {9, 8}]), W2 = fs([{7, 9}, {1, 5}, {8, 7}, {-4, 3}]), Pa = fs([{1, 9}, {5, 4}, {-7, 6}, {3, 5}]),
    N = fun(L) -> lists:foldl(fun maps:merge/2, M0, [names(P, X) || {P, X} <- L]) end,
    W12 = fun(X, Y) -> maps:from_list(lists:append([[{"omega_" ++ [$0 + I, $1], A}, {"omega_" ++ [$0 + I, $2], B}] || {I, A, B} <- lists:zip3([1, 2, 3, 4], X, Y)])) end, Z4 = z(4),
    Lg = fun(D) -> element(1, membrane(M0, K, D)) end, Al = g("alpha", M0), Be = g("beta", M0), Ga = g("gamma", M0), Sc = fun(C, L) -> [m(C, X) || X <- L] end,
    Ad = fun(X, Y) -> [a(A, B) || {A, B} <- lists:zip(X, Y)] end, De = f({2, 9}), Dt = Ad(Sc(Be, Da), Sc(De, Db)), Dm = Ad(Sc(Be, Pa), Sc(De, W2)),
    D5g = {R, Dt, Sc(Al, Da), Sc(Ga, Db), Ad(W1, Dm), Sc(Al, Pa), Sc(Ga, W2)}, Pr5 = E("L5", N([{"r", R}, {"rx", Da}, {"re", Db}, {"mx", Pa}, {"me", W2}, {"omega", W1}])),
    [row("(NmL1)", "membrane (1): Lagrangian", E("L1", maps:merge(N([{"r", R}, {"rd", Da}]), W12(W1, W2))), Lg({R, Da, Z4, Z4, Z4, W1, W2})),
     row("(NmL2)", "membrane (2): Lagrangian", E("L2", N([{"r", R}, {"rx", Da}, {"re", Db}, {"omega", W1}])), Lg({R, Z4, Da, Db, W1, Z4, Z4})),
     row("(NRam)", "membrane (3): Lagrangian", E("L3", maps:merge(N([{"r", R}, {"rd", Da}, {"md", Pa}]), W12(W1, W2))), Lg({R, Da, Z4, Z4, Pa, W1, W2})),
     row("(NRamr)", "membrane (3): in terms of C_a", E("L3r", maps:merge(N([{"r", R}, {"rd", Da}, {"C", [m([C, C, X]) || {C, X} <- lists:zip(R, Pa)]}]), W12(W1, W2))), s(Lg({R, Da, Z4, Z4, Pa, W1, W2}), m([2, Pf, sum([sq(m(C, X)) || {C, X} <- lists:zip(R, Pa)])]))),
     row("(NRmL1)", "membrane (4): Lagrangian", E("L4", N([{"r", R}, {"rx", Da}, {"re", Db}, {"mx", Pa}, {"me", W2}, {"omega", W1}])), Lg({R, Z4, Da, Db, W1, Pa, W2})),
     row("(NRmL2)", "membrane (5): Lagrangian", Pr5, Lg(D5g), a(Pr5, m(Pf, sum([m(X, X) || X <- Dt] ++ [m([C, C, s(sq(a(W, X)), sq(W))]) || {C, W, X} <- lists:zip3(R, W1, Dm)]))))].
neumann_reduced(E) ->
    M0 = mp(), K = g("kappa", M0), Pf = pre(M0), Av = g("a", M0), Bv = g("b", M0), Om = g("omega", M0), Ka = sq(d(K, 2)), W1 = fs([{3, 4}, {-6, 5}, {2, 3}, {9, 8}]),
    Pa = fs([{1, 9}, {5, 4}, {-7, 6}, {3, 5}]), N = fun(L) -> lists:foldl(fun maps:merge/2, M0, [names(P, X) || {P, X} <- L]) end,
    W12 = fun(X, Y) -> maps:from_list(lists:append([[{"omega_" ++ [$0 + I, $1], A}, {"omega_" ++ [$0 + I, $2], B}] || {I, A, B} <- lists:zip3([1, 2, 3, 4], X, Y)])) end, {R34, D34} = osc34(M0),
    {R12, D12} = circle(M0, f({5, 9})), Rc = R12 ++ R34, Wa = lists:sublist(W1, 2) ++ [Om, Om], Z2 = z(2), Z4 = z(4), W4a = lists:sublist(W1, 2) ++ Z2, W4b = Z2 ++ [Om, n(Om)],
    Lg = fun(D) -> element(1, membrane(M0, K, D)) end, Cn = fun(D, I) -> lists:nth(I, element(2, membrane(M0, K, D))) end, D1 = {Rc, D12 ++ D34, Z4, Z4, Z4, W4a, W4b},
    D2 = {Rc, Z4, D12 ++ Z2, Z2 ++ D34, Wa, Z4, Z4}, P2 = lists:sublist(Pa, 2), D3 = {Rc, D12 ++ D34, Z4, Z4, P2 ++ Z2, W4a, W4b}, D4 = {Rc, Z4, D12 ++ Z2, Z2 ++ D34, Wa, P2 ++ Z2, Z4},
    Al = g("alpha", M0), Be = g("beta", M0), Ga = g("gamma", M0), Sc = fun(C, L) -> [m(C, X) || X <- L] end, Ad = fun(X, Y) -> [a(A, B) || {A, B} <- lists:zip(X, Y)] end, De = f({2, 9}),
    D5d = {Rc, Sc(Be, D12) ++ Sc(De, D34), Sc(Al, D12) ++ Z2, Z2 ++ Sc(Ga, D34), Ad(Wa, Sc(Be, P2) ++ Z2), Sc(Al, P2) ++ Z2, Z4},
    D5 = {Rc, Sc(Be, D12) ++ Z2, Sc(Al, D12) ++ Z2, Z2 ++ Sc(Ga, D34), Ad(Wa, Sc(Be, P2) ++ Z2), Sc(Al, P2) ++ Z2, Z4},
    Aq = sq(m([8, g("lz", M0), g("T_2", M0), g("l_p", M0), g("R", M0), Av, Bv, Al, Ga])), Q5 = (N([{"r", Rc}, {"rx", D12}, {"mx", P2}, {"omega", Wa}]))#{"A" => r(Aq)},
    Cm = [m([C, C, X]) || {C, X} <- lists:zip(R12, P2)], C5 = [m(sq(C), s(m(s(Aq, sq(Be)), X), m(Be, W))) || {C, X, W} <- lists:zip3(R12, P2, lists:sublist(Wa, 2))],
    Pp = sum([m(sq(C), sq(X)) || {C, X} <- lists:zip(R12, P2)]), Ar = m([8, g("lz", M0), g("T_2", M0), g("l_p", M0), g("R", M0)]), Cir = names("C", Cm), C5n = names("C", C5),
    Q1 = maps:merge(N([{"r", Rc}, {"rd", D12}, {"md", P2}, {"C", Cm}]), W12(W4a, W4b)), Q2 = maps:merge(N([{"r", Rc}, {"rx", D12}, {"mx", P2}, {"omega", Wa}]), Cir), Q5c = maps:merge(Q5, C5n),
    Hr = fun(H, Rs, D, Fac) -> {E(H, element(1, D)), a(E(Rs, element(1, D)), m(Fac, Cn(element(2, D), 1)))} end, H1 = Hr("H1", "H1r", {Q1, D1}, 1), H2 = Hr("H2", "H2r", {Q2, D2}, 1),
    H3 = Hr("H3", "H3r", {Q1, D3}, 1), H4 = Hr("H4", "H4r", {Q2, D4}, 1), G01 = d(Cn(D5, 2), Al), H5a = E("H5", Q5c), Kw = s(Ka, sq(m(Av, Om))),
    H5b = a(E("H5r", Q5c), d(s(m(a(Aq, sq(Be)), Cn(D5, 1)), m([4, Be, Aq, G01])), s(Aq, sq(Be)))),
    [row("S.3.1", "membrane (1), Neumann: Lagrangian", E("L1c", Q1), Lg(D1)),
     row("S.3.1", "membrane (1): H, from the constraint", element(1, H1), element(2, H1)),
     row("(nl2)", "membrane (2), Neumann: Lagrangian", E("L2c", Q2), n(a(Lg(D2), m(Pf, s(Ka, sq(m(Av, Om))))))),
     row("S.3.1", "membrane (2): H, from the constraint", element(1, H2), element(2, H2)),
     row("(NRml1)", "membrane (3), Neumann-Rosochatius: Lagrangian", E("L3c", Q1), s(a(Lg(D3), m(Pf, s(Ka, sq(m(Av, Bv))))), m([2, Pf, Pp]))),
     row("S.3.2", "membrane (3): H, from the constraint", element(1, H3), element(2, H3)),
     row("S.3.2", "membrane (3): sum of omega_a1 C_a, from G_01", E("G3", Q1), Cn(D3, 2)),
     row("(ml4)", "membrane (4), r_1(s_1), r_3(s_2): Lagrangian", E("L4c", Q2), Lg(D4)),
     row("(nrl2)", "membrane (4), Neumann-Rosochatius: Lagrangian", E("L4r", Q2), n(a(Lg(D4), m(Pf, sum([Ka, n(sq(m(Av, Om))), m([2, sq(m([Ar, Av, Bv])), Pp])]))))),
     row("S.3.2", "membrane (4): H, from the constraint", element(1, H4), element(2, H4)),
     row("(nrml2)", "membrane (5), r_1(xi), r_3(eta): Lagrangian", E("L5c", Q5#{"delta" => De}), Lg(D5d)),
     row("S.3.2", "A^2", E("A2", M0), Aq),
     row("(mu')", "dmu_a/dxi, from the conserved momentum", E("mu", (Q5c)#{"C_a" => hd(C5), "r_a" => hd(R12), "omega_a" => hd(Wa)}), hd(P2)),
     row("(nrl5)", "membrane (5), Neumann-Rosochatius: Lagrangian", E("L5r", Q5c), s(n(a(Lg(D5), m(Pf, Kw))), m([2, Pf, sum([d(sq(C), m(sq(X), s(Aq, sq(Be)))) || {C, X} <- lists:zip(C5, R12)])]))),
     row("S.3.2", "membrane (5): H, from the constraints", H5a, H5b),
     row("S.3.2", "membrane (5): sum of omega_a C_a, from G_01", E("G5", Q5c), s(m(a(Aq, sq(Be)), G01), m(Be, Cn(D5, 1))))].
neumann_charges(E) ->
    M0 = mp(), K = g("kappa", M0), Av = g("a", M0), Bv = g("b", M0), Om = g("omega", M0), W1 = fs([{3, 4}, {-6, 5}, {2, 3}, {9, 8}]), Pa = fs([{1, 9}, {5, 4}, {-7, 6}, {3, 5}]),
    N = fun(L) -> lists:foldl(fun maps:merge/2, M0, [names(P, X) || {P, X} <- L]) end,
    W12 = fun(X, Y) -> maps:from_list(lists:append([[{"omega_" ++ [$0 + I, $1], A}, {"omega_" ++ [$0 + I, $2], B}] || {I, A, B} <- lists:zip3([1, 2, 3, 4], X, Y)])) end, {R34, D34} = osc34(M0),
    {R12, D12} = circle(M0, f({5, 9})), Rc = R12 ++ R34, Wa = lists:sublist(W1, 2) ++ [Om, Om], Z2 = z(2), Z4 = z(4), W4a = lists:sublist(W1, 2) ++ Z2, W4b = Z2 ++ [Om, n(Om)],
    Lg = fun(D) -> element(1, membrane(M0, K, D)) end, D2 = {Rc, Z4, D12 ++ Z2, Z2 ++ D34, Wa, Z4, Z4}, P2 = lists:sublist(Pa, 2), D3 = {Rc, D12 ++ D34, Z4, Z4, P2 ++ Z2, W4a, W4b},
    Al = g("alpha", M0), Be = g("beta", M0), Ga = g("gamma", M0), Sc = fun(C, L) -> [m(C, X) || X <- L] end, Ad = fun(X, Y) -> [a(A, B) || {A, B} <- lists:zip(X, Y)] end,
    D5 = {Rc, Sc(Be, D12) ++ Z2, Sc(Al, D12) ++ Z2, Z2 ++ Sc(Ga, D34), Ad(Wa, Sc(Be, P2) ++ Z2), Sc(Al, P2) ++ Z2, Z4},
    Aq = sq(m([8, g("lz", M0), g("T_2", M0), g("l_p", M0), g("R", M0), Av, Bv, Al, Ga])), Q5 = (N([{"r", Rc}, {"rx", D12}, {"mx", P2}, {"omega", Wa}]))#{"A" => r(Aq)},
    Cm = [m([C, C, X]) || {C, X} <- lists:zip(R12, P2)], C5 = [m(sq(C), s(m(s(Aq, sq(Be)), X), m(Be, W))) || {C, X, W} <- lists:zip3(R12, P2, lists:sublist(Wa, 2))], C5n = names("C", C5),
    Q1 = maps:merge(N([{"r", Rc}, {"rd", D12}, {"md", P2}, {"C", Cm}]), W12(W4a, W4b)), Q5c = maps:merge(Q5, C5n), Js = fun(F) -> bz:grad(fun([X]) -> F(X) end, [f(0)], 1) end,
    Up = fun(L, I, X) -> {A, [B | C]} = lists:split(I - 1, L), A ++ [a(B, X) | C] end, P4 = sq(m(2, bz:pi())), EK = m(P4, n(Js(fun(X) -> element(1, membrane(M0, a(K, X), D2)) end))),
    Jw = fun({R_, X0, X1, X2, F0, F1, F2}, I) -> Js(fun(X) -> Lg({R_, X0, X1, X2, Up(F0, I, X), F1, F2}) end) end, J2 = Jw(D2, 1), J3 = Jw(D3, 1), J5 = Jw(D5, 1),
    [row("(E)", "E", E("E", M0), EK),
     row("S.3.3", "membrane (2): J_a, density over sigma", E("J2", M0#{"omega" => hd(Wa)}), d(J2, sq(hd(R12)))),
     row("S.3.3", "membrane (2): J_a, density over sigma_1", E("J2b", M0#{"omega" => hd(Wa)}), m([2, bz:pi(), d(J2, sq(hd(R12)))])),
     row("S.3.3", "membrane (2): J_3", E("J34", M0), m([P4, {1, 2}, d(Jw(D2, 3), sq(hd(R34))), sq(Av)])),
     row("S.3.3", "membrane (3): J_a", E("J3", M0#{"C_1" => hd(Cm)}), m(P4, J3)),
     row("S.3.3", "membranes (2), (4): E/kappa by J_a", E("EJ2", (N([{"omega", Wa}]))#{"J_1" => m([P4, Jw(D2, 1)]), "J_2" => m([P4, Jw(D2, 2)])}), d(EK, K)),
     row("S.3.3", "membrane (3): E/kappa by J_a", E("EJ3", maps:merge(Q1, #{"J_1" => m(P4, Jw(D3, 1)), "J_2" => m(P4, Jw(D3, 2))})), d(EK, K)),
     row("S.3.3", "membrane (5): J_a, density over xi", E("J5", (Q5c)#{"C_a" => hd(C5), "r_a" => hd(R12), "omega_a" => hd(Wa)}), m([2, bz:pi(), d(J5, Al)])),
     row("S.3.3", "membrane (5): E, density over xi", E("E5", M0), m([d(EK, P4), 2, bz:pi(), d(1, Al)])),
     row("S.3.3", "membrane (5): sum of J_a/omega_a over E/kappa", E("EJ5", Q5c), d(m(sum([d(Jw(D5, I), lists:nth(I, Wa)) || I <- [1, 2]]), P4), d(EK, K)))].
%% strings in R x S^5, (se5), conformal gauge
strings(E) ->
    Al = f({4, 5}), Be = f({3, 10}), R = fs([{1, 2}, {2, 5}, {3, 7}]), Rx = fs([{2, 9}, {-3, 8}, {5, 7}]), Mx = fs([{1, 9}, {5, 4}, {-7, 6}]), W = fs([{3, 4}, {-6, 5}, {2, 3}]), D = s(sq(Al), sq(Be)),
    C = [m(sq(A), s(m(D, X), m(Be, Y))) || {A, X, Y} <- lists:zip3(R, Mx, W)], M = lists:foldl(fun maps:merge/2, #{"alpha" => Al, "beta" => Be, "kappa" => f(1)}, [names(P, X) || {P, X} <- [{"r", R}, {"rx", Rx}, {"mx", Mx}, {"omega", W}, {"C", C}]]),
    Kt = sum([a(sq(m(Be, X)), m(sq(A), sq(a(Y, m(Be, Z))))) || {A, X, Y, Z} <- z4(R, Rx, W, Mx)]), Ks = sum([m(sq(Al), a(sq(X), m(sq(A), sq(Z)))) || {A, X, Z} <- lists:zip3(R, Rx, Mx)]), Kx = sum([m(Al, a(m(Be, sq(X)), m([sq(A), Z, a(Y, m(Be, Z))]))) || {A, X, Y, Z} <- z4(R, Rx, W, Mx)]),
    Ph = sum([d(sq(X), m(sq(A), D)) || {A, X} <- lists:zip(R, C)]),
    %% -L = K_sigma - K_tau; the Virasoro constraints K_tau + K_sigma = kappa^2, K_x = 0 combine to H
    [row("(NRSM)", "string: Lagrangian", E("sL", M), s(s(Ks, Kt), m(2, Ph))), row("S.2", "string: Hamiltonian, from the constraints", E("sH", M), d(s(m(a(sq(Al), sq(Be)), a(Kt, Ks)), m([4, Al, Be, Kx])), D)),
     row("S.2", "string: sum of J_a/omega_a over E/kappa", E("sEJ", M), sum([d(m(sq(A), a(Y, m(Be, Z))), Y) || {A, Y, Z} <- lists:zip3(R, W, Mx)] ++ [m(d(sq(Al), D), s(1, sum([sq(A) || A <- R])))]))].
z4([A | As], [B | Bs], [C | Cs], [D | Ds]) -> [{A, B, C, D} | z4(As, Bs, Cs, Ds)];
z4([], [], [], []) -> [].
%%% 0708.0325
spikes(E) -> spike_string(E) ++ spike_membrane(E).
%% psi'^2 from the constraints, for r_1 = q cos(psi), r_2 = q sin(psi); Kw = (kappa/2)^2 - (a omega)^2
psq(Aq, Be, Q2, W1, W2, C1, C2, Kw, Psi) ->
    D = s(Aq, sq(Be)), Co = sq(cs(Psi)), Si = sq(sn(Psi)),
    d(s(d(m(a(Aq, sq(Be)), Kw), D), sum([d(sq(C1), m([D, Q2, Co])), d(sq(C2), m([D, Q2, Si])), d(m([Aq, Q2, a(m(sq(W1), Co), m(sq(W2), Si))]), D)])), m(D, Q2)).
spike_string(E) ->
    W1 = f(1), W2 = f({1, 2}), C1 = f({1, 2}), Be = f(-2), Dw = s(sq(W1), sq(W2)), T = f({5, 4}), Lam = sq(m([2, bz:pi(), T])), U = f({4, 5}),
    %% u = r_1^2 = sin(theta)^2: u'^2 from the constraints with kappa = C_1; it vanishes at Ub
    Up2 = fun(X) -> Ps = as1(r(s(1, X))), m([4, X, s(1, X), psq(f(1), Be, f(1), W1, W2, C1, f(0), sq(C1), Ps)]) end,
    [Ub] = bz:newton(fun([X]) -> [d(Up2(X), sq(s(1, X)))] end, [f({3, 10})], 40), Th0 = bz:as(r(Ub)), Tb = s(half(), Th0),
    M = #{"beta" => Be, "C_1" => C1, "omega_1" => W1, "omega_2" => W2, "T" => T, "u" => U, "ub" => Ub, "theta_0" => Th0, "tb" => Tb, "lambda" => Lam, "gamma" => bz:as(d(W2, W1)), "Delta" => f(1), "omega" => r(Dw)},
    %% twice the way from Ub to 1: dxi = |1 - beta^2| du/(2 sqrt(Dw) (1 - u) sqrt(u - Ub))
    I0 = bz:q({'/', 2, 1}, t, #{}, 0, r(s(1, Ub)), []), I1 = bz:q({'/', 2, {'+', {v, u}, {'*', {v, t}, {v, t}}}}, t, #{u => Ub}, 0, r(s(1, Ub)), []),
    Rd = r(Dw), Ew = d(m([T, C1, I1]), Rd), J1 = d(m([T, W1, I0]), Rd), J2 = n(d(m([T, W2, I0]), Rd)),
    {R, Rx, Mx, W} = {fs([{1, 2}, {2, 5}, {3, 7}]), fs([{2, 9}, {-3, 8}, {5, 7}]), fs([{1, 9}, {5, 4}, {-7, 6}]), fs([{3, 4}, {-6, 5}, {2, 3}])}, Al = f({4, 5}), Bg = f({3, 10}), Dg = s(sq(Al), sq(Bg)),
    C = [m(sq(A), s(m(Dg, X), m(Bg, Y))) || {A, X, Y} <- lists:zip3(R, Mx, W)], Mg = lists:foldl(fun maps:merge/2, #{"alpha" => Al, "beta" => Bg, "kappa" => f(1)}, [names(P, X) || {P, X} <- [{"r", R}, {"rx", Rx}, {"mx", Mx}, {"omega", W}, {"C", C}]]),
    Kt = sum([a(sq(m(Bg, X)), m(sq(A), sq(a(Y, m(Bg, Z))))) || {A, X, Y, Z} <- z4(R, Rx, W, Mx)]), Ks = sum([m(sq(Al), a(sq(X), m(sq(A), sq(Z)))) || {A, X, Z} <- lists:zip3(R, Rx, Mx)]), Kx = sum([m(Al, a(m(Bg, sq(X)), m([sq(A), Z, a(Y, m(Bg, Z))]))) || {A, X, Y, Z} <- z4(R, Rx, W, Mx)]),
    [row("(lagr-1)", "string: Lagrangian", E("sL", Mg), s(Ks, Kt)), row("(eq-mu)", "string: dmu_a/dxi", E("smu", Mg#{"C_a" => hd(C), "r_a" => hd(R), "omega_a" => hd(W)}), hd(Mx)),
     row("(hamil-1)", "string: Hamiltonian, from the constraints", E("sH", Mg), d(s(m(a(sq(Al), sq(Bg)), a(Kt, Ks)), m([4, Al, Bg, Kx])), Dg)), row("S.2", "string: u'^2 of the spike", sq(E("su", M)), Up2(U)), row("S.2", "string: turning point u-bar", E("sub", M), Ub, E("subc", M)),
     row("S.2", "string: E - T mu_1, by arccos", E("sE", M), Ew, E("sEc", M)), row("(ssse)", "string: E - T mu_1", E("sE2", M), Ew), row("S.2", "string: J1", E("sJ1", M), J1), row("S.2", "string: J2", E("sJ2", M), J2),
     row("S.2", "string: J1 by gamma", E("sJ1g", M), J1, E("sJ1gc", M)), row("S.2", "string: J2 by gamma", E("sJ2g", M), J2), row("(sssj)", "string: J1 by J2", E("ssj", M#{"J_2" => J2}), J1)].
spike_membrane(E) ->
    M0 = mp(), Av = g("a", M0), Bv = g("b", M0), Om = g("omega", M0), Al = g("alpha", M0), Be = g("beta", M0), Ga = g("gamma", M0), Q2 = s(1, sq(Av)), Q = r(Q2), Lr = m(g("l_p", M0), g("R", M0)), Psi = f({11, 10}),
    Aq = sq(m([8, g("lz", M0), g("T_2", M0), Lr, Av, Bv, Al, Ga])), Aa = r(Aq), D = s(Aq, sq(Be)), R12 = [m(Q, cs(Psi)), m(Q, sn(Psi))], {R34, D34} = osc34(M0), Pf = pre(M0),
    N = fun(L) -> lists:foldl(fun maps:merge/2, M0#{"A" => Aa, "psi" => Psi}, [names(P, X) || {P, X} <- L]) end, Z2 = z(2), Sc = fun(C, L) -> [m(C, X) || X <- L] end,
    %% omega_a, dmu_a/dxi given: psi'^2 from G_01 = 0, kappa from G_00 + (2 lambda^0 T_2)^2 det G_ij = 0
    Sol = fun(W, Mu) ->
        T = sum([m([C, C, X, s(n(d(Y, Be)), X)]) || {C, X, Y} <- lists:zip3(R12, Mu, W)]), true = fl(T) > 0, P1 = r(d(T, Q2)), Dr = [n(m(lists:nth(2, R12), P1)), m(hd(R12), P1)],
        Dt = fun(_) -> {R12 ++ R34, Sc(Be, Dr) ++ Z2, Sc(Al, Dr) ++ Z2, Z2 ++ Sc(Ga, D34), [a(Y, m(Be, X)) || {X, Y} <- lists:zip(Mu, W)] ++ [Om, Om], Sc(Al, Mu) ++ Z2, z(4)} end,
        K0 = r(m(4, hd(element(2, membrane(M0, f(0), Dt(0)))))), {L, Co} = membrane(M0, K0, Dt(0)), true = lists:all(fun(X) -> abs(fl(X)) < 1.0e-60 end, Co),
        C = [m(sq(A), s(m(D, X), m(Be, Y))) || {A, X, Y} <- lists:zip3(R12, Mu, W)],
        {m(P1, P1), K0, L, (N([{"r", R12}, {"rx", Dr}, {"mx", Mu}, {"omega", W}, {"C", C}]))#{"kappa" => K0}, Dt(0)} end,
    {Pa, Ka, La, Ma, _} = Sol(fs([{1, 3}, {3, 2}]), fs([{-1, 4}, {-5, 2}])), {Pb, _, _, Mb, _} = Sol(fs([0, {3, 2}]), fs([0, {-5, 2}])), W1c = f({1, 3}), {Pc, _, _, Mc, _} = Sol([W1c, f({3, 2})], [d(m(Be, W1c), D), f({-5, 2})]),
    Ha = lists:zip(R12, [maps:get("C_1", Ma), maps:get("C_2", Ma)]),
    S0 = E("s0", Mb), S1 = E("s1", Mb#{"szz" => S0}),
    %% the two choices of (kappa/2)^2 - (a omega)^2 with C_1 = 0
    Ca = fun(Bx, Kw, W1, W2, Nm, Tp) -> Dx = N([{"omega", [W1, W2]}]), Mx = Dx#{"beta" => f(Bx)}, V = E(Tp, Mx), {V, sq(E(Nm, Mx#{"soo" => V})), psq(Aq, f(Bx), Q2, W1, W2, f(0), n(d(m(f(Bx), Kw), W2)), Kw, Psi)} end,
    W1 = f({1, 2}), W2 = f({3, 2}), Bs = f({-19, 10}), {U0, G1, G1r} = Ca(Be, m(Q2, sq(W2)), W1, W2, "g1", "gs0"), {U1, K1, K1r} = Ca(Bs, d(m([Aq, Q2, sq(W2)]), sq(Bs)), W1, W2, "k1", "ks1"),
    %% charges at omega = 0: E, J_a, g_2 are integrals of densities N(u)/(|K| (1 - u) sqrt(u - ub)) over u from ub to 1
    Mk = fun(Bx, Kap) -> Dx = N([{"omega", [W1, W2]}]), Dx#{"beta" => f(Bx), "kappa" => Kap, "omega" => f(0), "C_1" => f(0), "C_2" => n(d(m([f(Bx), sq(Kap), {1, 4}]), W2)), "Kt" => abs1(d(m(Aa, r(s(sq(W2), sq(W1)))), s(Aq, sq(Bx))))} end,
    Mm = Mk(Be, m([2, Q, W2])), Ms = Mk(Bs, d(m([2, Aa, Q, W2]), n(Bs))),
    De = fun(M) -> d(m([bz:pi(), sq(m(2, Lr)), g("kappa", M)]), m(g("lz", M), Al)) end,
    Dj = fun(M, I, X) -> B = g("beta", M), Wi = lists:nth(I, [W1, W2]), Ci = g(lists:nth(I, ["C_1", "C_2"]), M), d(m([bz:pi(), sq(m(4, Lr)), a(m(B, Ci), m([Aq, Wi, Q2, case I of 1 -> s(1, X); 2 -> X end]))]), m([g("lz", M), Al, s(Aq, sq(B))])) end,
    Dg = fun(M, X) -> B = g("beta", M), d(a(d(g("C_2", M), m(Q2, X)), m(B, W2)), s(Aq, sq(B))) end,
    I0 = fun(Ub) -> bz:q({'/', 2, 1}, t, #{}, 0, r(s(1, Ub)), []) end, I1 = fun(Ub) -> bz:q({'/', 2, {'+', {v, u}, {'*', {v, t}, {v, t}}}}, t, #{u => Ub}, 0, r(s(1, Ub)), []) end,
    %% N(1) = 0 where the integral is finite: N(u) = N(0) (1 - u), or X (1 - 1/u)
    Fin = fun(F, M, Ub) -> true = abs(fl(F(f(1)))) < 1.0e-60, d(m(m(2, F({1, 2})), I0(Ub)), g("Kt", M)) end,
    Em = Fin(fun(X) -> s(De(Mm), d(Dj(Mm, 2, X), m(2, Q))) end, Mm, U0), Jm = Fin(fun(X) -> Dj(Mm, 1, X) end, Mm, U0), Js1 = Fin(fun(X) -> Dj(Ms, 1, X) end, Ms, U1), Js2 = Fin(fun(X) -> Dj(Ms, 2, X) end, Ms, U1),
    Tt = E("Tt", Ms), Fg = fun(X) -> s(De(Ms), m(Tt, Dg(Ms, X))) end, true = abs(fl(Fg(f(1)))) < 1.0e-60, Es = d(m(Fg({1, 2}), I1(U1)), g("Kt", Ms)),
    Ps0 = bz:as(r(U0)), Ps1 = bz:as(r(U1)), X = f({4, 5}), Sr = r(s(X, U1)), Se = r(s(X, U0)), Lt = E("lt", Ms), Bb = s(half(), Ps1),
    [row("(NRml)", "membrane: Lagrangian", E("mL", Ma), La), row("S.3", "membrane: A^2", E("mA", Ma), Aq),
     row("S.3", "membrane: Neumann-Rosochatius Lagrangian", E("mLr", Ma), s(n(a(La, m(Pf, s(sq(d(Ka, 2)), sq(m(Av, Om)))))), m([2, Pf, sum([d(sq(C), m(sq(Y), D)) || {Y, C} <- Ha])]))),
     row("(MNR00)", "membrane: H", E("mH", Ma), E("mHr", Ma)), row("(MNR01)", "membrane: sum of omega_a C_a, over the second term", d(E("mG", Ma), m(Be, sq(Ka))), f(0)), row("(pps)", "psi'^2, two spins", E("pps", Ma), Pa),
     row("(1sc)", "psi'^2, one spin", sq(E("p1", Mb#{"szz" => S0, "soo" => S1})), Pb), row("(ppt)", "psi'^2 with C_1 = 0", E("ppt", Mc), Pc), row("(2sgm)", "psi'^2, magnon", G1, G1r), row("(2sss)", "psi'^2, single spike", K1, K1r),
     row("S.3", "E, density over xi", E("cE", Ma), d(m([bz:pi(), sq(m(2, Lr)), Ka]), m(g("lz", M0), Al))),
     row("(ccsol)", "E, density over u, spike", d(E("eE", Ms), m(s(1, X), Sr)), d(De(Ms), m([g("Kt", Ms), s(1, X), Sr]))), row("(ccsol)", "J1, density over u, spike", d(E("eJ1", Ms), Sr), d(Dj(Ms, 1, X), m([g("Kt", Ms), s(1, X), Sr]))),
     row("(ccsol)", "J2, density over u, magnon", m(E("eJ2p", Mm), s(d(E("eJ2a", Mm), m(s(1, X), Se)), d(E("eJ2b", Mm), Se))), d(Dj(Mm, 2, X), m([g("Kt", Mm), s(1, X), Se]))),
     row("S.3", "magnon: E - J2/(2 sqrt(1 - a^2))", E("dg", Mm#{"J_1" => Jm, "psi_0" => Ps0}), Em), row("(ssj)", "spike: J2 by J1", E("dk", Ms#{"J_1" => Js1, "psi_1" => Ps1}), Js2), row("(sse)", "spike: E - T g_2", E("dk2", Ms#{"Tt" => Tt, "psi_1" => Ps1}), Es),
     row("S.4", "magnon: sqrt(1 - a^2) E - J2/2", E("gl", Mm#{"J_1" => Jm, "lt" => Lt, "ph" => s(half(), Ps0)}), m(Q, Em)), row("S.4", "spike: J2/2", E("kj", Ms#{"J_1" => Js1, "lt" => Lt, "ps" => Bb}), d(Js2, 2)),
     row("S.4", "spike: E - T g_2 by lambda", E("kl", Ms#{"lt" => Lt, "ps" => Bb}), Es, d(E("kl", Ms#{"lt" => Lt, "ps" => Bb}), Q)), row("S.4", "T by lambda", E("kT", Ms#{"lt" => Lt}), Tt, d(E("kT", Ms#{"lt" => Lt}), Q))].
abs1(X) -> case fl(X) < 0 of true -> n(X); false -> X end.

run(Id, Dir) ->
    F = bz:load(Dir, case Id of "hep-th/" ++ T -> "hep-th_" ++ T; _ -> Id end), E = fun(N, M) -> bz:ev(maps:get(N, F), M) end,
    bz:table(Id, title(Id), [fun() -> rows(Id, E) end]).
title("0704.3082") -> "Neumann and Neumann-Rosochatius integrable systems from membranes on AdS4 x S7";
title("0708.0325") -> "On the multi-spin magnon and spike solutions from membranes";
title("hep-th/0607116") -> "Magnon-like dispersion relation from M-theory";
title("hep-th/0612175") -> "A note on two-spin magnon-like energy-charge relations from M-theory viewpoint".
