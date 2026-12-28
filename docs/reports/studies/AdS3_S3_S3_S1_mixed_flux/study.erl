%% Strings in AdS3 x S3 x S3 x S1 with mixed flux: the formulas of the papers of formulas.config against each other and against references
%% computed here from the metric, the B-field and the action. Units: radius of AdS3 and tension 1; 1/R+ = cos(varphi), 1/R- = sin(varphi);
%% L = G (X_t X_t - X_s X_s)/2 + B(1,2) (X1_t X2_s - X2_t X1_s); on a unit sphere B(1,2) = -q chi, chi = cos(theta)^2; on AdS3 B(t,phi) = q r^2.
-module(study).
-export([run/1]).
-import(bz, [f/1, a/2, s/2, m/2, m/1, sum/1, d/2, r/1, n/1, sq/1, ip/2, sn/1, cs/1, lg/1, ex/1, fl/1, row/4, row/5, erow/4, erow/5]).
-define(Q, {1, 5}).

run(Here) ->
    {ok, L} = file:consult(filename:join(Here, "formulas.config")),
    F = maps:from_list([{K, T} || {K, _, T} <- L]), E = fun(K, X) -> bz:ev(maps:get(K, F), X) end,
    Old = fun(Id) -> M = bz:load(get(dir), Id), fun(K, X) -> bz:ev(maps:get(K, M), X) end end, B = Old("1611.00041"), T4 = Old("1404.7644"),
    put(collect, true), [begin io:format("~n## ~ts~n", [T]), {rows, _, Rows} = bz:table(Id, T, J), bz:print(Id, Rows) end || {Id, T, J} <- [
        {"flux", "The B-field and the three-form flux", [fun() -> flux(E, B) end, fun() -> equator() end]},
        {"motion", "Equations of motion of the Neumann-Rosochatius system", [fun() -> nr_ads(E) end, fun() -> nr_sphere(E) end, fun() -> spiky(E) end]},
        {"magnon", "The giant magnon with mixed flux", [fun() -> magnon(E) end, fun() -> magnon2(E) end, fun() -> integrals(E, T4) end]},
        {"finite", "Finite-size corrections", [fun() -> finite(E, T4, P, J) end || {P, J} <- [{{13, 10}, {7, 10}}, {{21, 10}, {8, 5}}]] ++ [fun() -> phase(E) end]},
        {"elliptic", "Elliptic and circular strings", [fun() -> sphere(E, T4) end, fun() -> pure(E) end, fun() -> ads(E, B) end, fun() -> circular(E) end]}]],
    ok.

h() -> pq_mp:ldexp({mp, 1, 0}, -110).
df(G, X) -> d(s(G(a(X, h())), G(s(X, h()))), m(2, h())).
%%% the three-form over the volume form
flux(E, B) ->
    Ph = bz:as({3, 5}), {C, S} = {f({4, 5}), f({3, 5})}, X = #{"q" => f(?Q), "varphi" => Ph}, Y = {1, 1},
    %% B = c(rho^2) rho^2 dchi: H = 2 (c x)'(x) rho; volume: (1 -+ k x/4)/(1 +- k x/4)^3 rho, k = 1/radius^2, x = rho^2
    Hv = fun(G, K) -> d(m(2, df(fun(Z) -> m(Z, G(Z)) end, f(Y))), d(s(1, d(m(K, Y), 4)), ip(a(1, d(m(K, Y), 4)), 3))) end,
    Fm = fun(Nm, V1, V2) -> fun(Z) -> E("1506.00218 " ++ Nm, X#{V1 => r(Z), V2 => f(0)}) end end,
    Fc = fun(K) -> fun(Z) -> d(m(?Q, r(K)), sq(a(1, d(m(K, Z), 4)))) end end,
    Tg = m(2, bz:fn(arccos, [r({4, 5})])), Vol = fun(R) -> m([ip(f(R), 3), sn(Tg), cs(Tg)]) end,
    Hb = fun(Nm, R) -> d(df(fun(T) -> B(Nm, X#{"theta" => T}) end, Tg), Vol(R)) end, Hc = fun(R) -> d(df(fun(T) -> m([?Q, R, R, sq(sn(T))]) end, Tg), Vol(R)) end,
    %% 2209.07379: R_3 = 3/2, 1/R_i^2 = b_i^2/4, alpha = 16/25
    R3 = {3, 2}, R1 = d(R3, C), R2 = d(R3, S), Bi = fun(R) -> d(2, R) end, Sh = {3, 4}, Be = {7, 10},
    Hn = fun(Nm, V, R, K) -> d(df(fun(T) -> E("2209.07379 " ++ Nm, #{V => T, "R_" ++ K => f(R), "b_" ++ [case K of "3" -> $0; _ -> hd(K) end] => Bi(R)}) end, f(Be)), m([ip(f(R), 3), sn(Be), cs(Be)])) end,
    Ha = d(df(fun(T) -> E("2209.07379 Btp", #{"shr" => T, "R_3" => f(R3), "b_0" => Bi(R3)}) end, f(Sh)), m([ip(f(R3), 3), Sh])),            % d rho = d shr/cosh
    [row("1506.00218", "(2.5) AdS3: H/volume; required 2 q", Hv(Fm("Bads", "z_1", "z_2"), f(-1)), m(2, ?Q)),
     row("1506.00218", "(2.5) S3+: H/volume; required 2 q cos(varphi)", Hv(Fm("Bp", "y_3", "y_4"), sq(C)), m([2, ?Q, C]), Hv(Fc(sq(C)), sq(C))),
     row("1506.00218", "(2.5) S3-: H/volume; required 2 q sin(varphi)", Hv(Fm("Bm", "x_6", "x_7"), sq(S)), m([2, ?Q, S]), Hv(Fc(sq(S)), sq(S))),
     row("1611.00041", "(2.16) S3+: H/volume; required 2 q cos(varphi)", Hb("bp", d(1, C)), m([2, ?Q, C]), Hc(d(1, C))),
     row("1611.00041", "(2.16) S3-: H/volume; required 2 q sin(varphi)", Hb("bm", d(1, S)), m([2, ?Q, S]), Hc(d(1, S))),
     row("2209.07379", "(2.11) AdS3: H/volume from B; required b_0", Ha, Bi(R3), m(Ha, d(R3, 2))),
     row("2209.07379", "(2.11) S3_1: H/volume from B; required b_1", Hn("B23", "beta_1", R1, "1"), Bi(R1), m(Hn("B23", "beta_1", R1, "1"), d(R1, 2))),
     row("2209.07379", "(2.11) S3_2: H/volume from B; required b_2", Hn("B56", "beta_4", R2, "2"), Bi(R2), m(Hn("B56", "beta_4", R2, "2"), d(R2, 2))),
     row("2209.07379", "-b_0^2 + b_1^2 + b_2^2 for the three radii (= 0)", sum([n(sq(Bi(R3))), sq(Bi(R1)), sq(Bi(R2))]), f(0))].
%% Near the equator of S3+, where the point-like string moves: theta'^2 as a power of x = cos(theta). C2 is regular there, C_theta makes theta' = 0.
%% A giant magnon, which needs infinite time to reach the equator, needs the power 2.
equator() ->
    S = {4, 5}, {A, U, V} = {sq(S), {2, 5}, {3, 10}}, Q = ?Q,
    Bt = fun(X) -> d(m(Q, s(1, sq(X))), sq(S)) end, Bw = fun(X) -> G = d(a(1, X), 2), d(m(Q, s(1, sq(X))), sq(m(S, a(G, d(s(1, G), S))))) end,
    U2 = fun(B, X) -> C1 = a(m([V, A, d(1, sq(S))]), m([A, U, B(f(0))])), C2 = n(m(A, B(f(0)))), Si = s(1, sq(X)),
                      sum([d(m(sq(S), sq(s(C1, m([A, U, B(X)])))), Si), d(m(sq(S), sq(a(C2, m(A, B(X))))), sq(X)), d(a(m([A, A, Si]), m([A, U, A, U, X, X])), sq(S))]) end,
    X0 = pq_mp:ldexp({mp, 1, 0}, -90), Pw = fun(B) -> G = fun(X) -> s(U2(B, pq_mp:ldexp({mp, 1, 0}, -180)), U2(B, X)) end, d(lg(d(G(X0), G(d(X0, 2)))), lg(2)) end,
    [{"1611.00041", "near the equator theta'^2 ~ cos(theta)^k: k", Pw(Bw), f(2), Pw(Bt), 1.0e-20}].

%%% 2209.07379: phases from the conserved currents, radial equation from the action, X = omega tau + g(xi), xi = al1 sigma + al2 tau
par() -> #{"alpha_1" => f({6, 5}), "alpha_2" => f({3, 10}), "T" => f(1), "R" => f(1), "alpha" => f({16, 25}), "Lam" => f(0)}.
a1() -> {6, 5}.
a2() -> {3, 10}.
%% r'' (al2^2 - al1^2) = sum g_i' (X_t^2 - X_s^2)/2 + B' (X1_t X2_s - X2_t X1_s)
rad(Gs, Bp, [{O1, P1}, {O2, P2}]) ->
    T = fun(O, P) -> a(O, m(a2(), P)) end, S = fun(P) -> m(a1(), P) end, [G1, G2] = Gs,
    d(sum([d(m(G1, s(sq(T(O1, P1)), sq(S(P1)))), 2), d(m(G2, s(sq(T(O2, P2)), sq(S(P2)))), 2), m(Bp, s(m(T(O1, P1), S(P2)), m(T(O2, P2), S(P1))))]), s(sq(a2()), sq(a1()))).
%% al1 P^s + al2 P^t of both angles
cur([G1, G2], B, [{O1, P1}, {O2, P2}]) ->
    T = fun(O, P) -> a(O, m(a2(), P)) end, S = fun(P) -> m(a1(), P) end,
    [a(m(a2(), a(m(G1, T(O1, P1)), m(B, S(P2)))), m(a1(), n(a(m(G1, S(P1)), m(B, T(O2, P2)))))), a(m(a2(), s(m(G2, T(O2, P2)), m(B, S(P1)))), m(a1(), s(m(B, T(O1, P1)), m(G2, S(P2)))))].
nr_ads(E0) ->
    E = fun(K, X) -> E0("2209.07379 " ++ K, X) end, {O0, O1} = {f({7, 10}), f({11, 10})}, P = (par())#{"omega_0" => O0, "omega_1" => O1, "b_0" => f(?Q), "C_0" => f({2, 5}), "C_1" => f({3, 10})},
    X = fun(Y) -> P#{"z_1" => r(Y), "z_0" => r(a(1, Y))} end, G = fun(Y) -> [{O0, E("g0", X(Y))}, {O1, E("g1", X(Y))}] end, C = fun(Y) -> cur([n(a(1, Y)), f(Y)], m(?Q, Y), G(Y)) end, {Y1, Y2} = {{1, 2}, {6, 5}},
    [[K1, K2], [L1, L2]] = [C(Y1), C(Y2)],
    Rp = fun(Rho, Lam) -> Y = sq(d(s(ex(Rho), ex(n(Rho))), 2)), [{_, G0}, {_, G1}] = G(Y), Z = (X(Y))#{"gz" => G0, "go" => G1, "Lam" => Lam}, {Z0, Z1} = {r(a(1, Y)), r(Y)}, Sc = m([2, Z0, Z1]),
                          D = s(sq(a1()), sq(a2())), P1 = fun(Fb) -> d(s(m(Z0, E("z1pp", Z#{"b_0" => Fb})), m(Z1, E("z0pp", Z))), D) end, L1c = d(s(m(Z0, E("z1pp", Z#{"Lam" => n(Lam)})), m(Z1, E("z0pp", Z))), D),
                          {P1(f(?Q)), P1(f({-1, 5})), rad([n(Sc), Sc], m(?Q, Sc), G(Y)), L1c} end,
    {Pr, Pc, Rf, _} = Rp(f({3, 5}), f(0)), {Pl, _, _, Pm} = Rp(f({3, 5}), f(1)),
    I = fun(Rho, W) -> Y = sq(d(s(ex(Rho), ex(n(Rho))), 2)), E("I1", (X(Y))#{"wr" => n(W)}) end, {R0, W0} = {f({3, 5}), f({2, 5})},
    [row("2209.07379", "(3.7) AdS3: current of t with g_0', at two points", K1, L1), row("2209.07379", "(3.8) AdS3: current of phi with g_1', at two points", K2, L2),
     row("2209.07379", "(3.6) AdS3: rho'' from z_0'', z_1''", Pr, Rf, Pc), row("2209.07379", "(3.6) AdS3: coefficient of the multiplier (= 0)", s(Pl, Pr), f(0), s(Pm, Pr)),
     row("2209.07379", "(3.25) AdS3: derivative of I_1 along the motion (= 0)", a(m(df(fun(Z) -> I(Z, W0) end, R0), W0), m(df(fun(Z) -> I(R0, Z) end, W0), Rf)), f(0))].
nr_sphere(E0) ->
    E = fun(K, X) -> E0("2209.07379 " ++ K, X) end, {O2, O3} = {f({7, 10}), f({11, 10})}, Q = ?Q, P = (par())#{"omega_2" => O2, "omega_3" => O3, "omega_4" => O2, "omega_5" => O3, "b_1" => f(Q), "b_2" => f(Q), "v_1" => f({2, 5}), "v_2" => f({3, 10}), "v_3" => f({2, 5}), "v_4" => f({3, 10})},
    X = fun(Y) -> P#{"r_2" => r(Y), "r_1" => r(s(1, Y)), "r_4" => r(Y), "r_3" => r(s(1, Y))} end, G = fun(Y) -> [{O2, E("f1", X(Y))}, {O3, E("f2", X(Y))}] end, C = fun(Y) -> cur([s(1, Y), f(Y)], n(m(Q, Y)), G(Y)) end,
    [[K1, K2], [L1, L2]] = [C({1, 2}), C({4, 5})], Be = f({3, 5}), Y = sq(sn(Be)), [{_, F1}, {_, F2}] = G(Y), Z = (X(Y))#{"fo" => F1, "ft" => F2}, Sc = m([2, sn(Be), cs(Be)]), Rf = rad([n(Sc), Sc], n(m(Q, Sc)), G(Y)), W0 = f({2, 5}),
    Dv = fun(Nm, Pp) -> I = fun(B, W) -> E(Nm, maps:merge((X(sq(sn(B))))#{"wr" => W}, Pp)) end, a(m(df(fun(B) -> I(B, W0) end, Be), W0), m(df(fun(W) -> I(Be, W) end, W0), Rf)) end,
    %% 1502.05203: al1 = 1, al2 = 0, the angle 1 with sin(theta)
    E2 = fun(K, Xx) -> E0("1502.05203 " ++ K, Xx) end, P2 = #{"q" => f(Q), "omega_1" => O2, "omega_2" => O3, "v_1" => f({2, 5}), "v_2" => f({3, 10})},
    Nc = fun(Yy) -> Xx = P2#{"r_1" => r(s(1, Yy)), "r_2" => r(Yy)}, {A1, A2} = {E2("a1", Xx), E2("a2", Xx)}, [a(m(s(1, Yy), A1), m([-1, Q, Yy, O3])), a(m(Yy, A2), m([Q, Yy, O2]))] end, [[M1, M2], [N1, N2]] = [Nc({1, 2}), Nc({4, 5})],
    [row("2209.07379", "(3.12) S3: current of beta_2 with f_1', at two points", K1, L1), row("2209.07379", "(3.13) S3: current of beta_3 with f_2', at two points", K2, L2), row("2209.07379", "(3.11) S3: beta_1'' from r_1'', r_2''", s(m(cs(Be), E("r2pp", Z)), m(sn(Be), E("r1pp", Z))), Rf),
     row("2209.07379", "(3.26) S3_1: derivative of I_2 along the motion (= 0)", Dv("I2", #{}), f(0)), row("2209.07379", "(3.27) S3_2: derivative of I_4 along the motion (= 0)", Dv("I4", #{}), f(0), Dv("I4", #{"v_3" => r({2, 5})})),
     row("1502.05203", "(2.11) S3: the current of phi_1, at two points", M1, N1), row("1502.05203", "(2.11) S3: the current of phi_2, at two points", M2, N2)].
%% the spiky string on S3_1 x S1, without flux; al1 = 1; omega_0 from the second constraint
spiky(E0) ->
    E = fun(K, X) -> E0("2209.07379 " ++ K, X) end, {Al, A2, O2, O3, Nu, V1, V2, V} = {{16, 25}, {3, 10}, {11, 10}, {7, 10}, {2, 5}, {-1, 5}, {1, 10}, {-3, 20}}, K = d(Al, s(1, Al)), D = s(1, sq(A2)),
    Oo = d(n(sum([m(O2, V1), m(O3, V2), m([Nu, V, K])])), m(A2, Al)), Y = {3, 10}, G = [{s(1, Y), O2, V1}, {f(Y), O3, V2}, {K, Nu, V}],
    Fp = [d(a(d(Vi, case Gi of K -> 1; _ -> Gi end), m(A2, O)), D) || {Gi, O, Vi} <- G], [F1, F2, Ps] = Fp, Z = lists:zip(G, Fp),
    Sq = fun(H) -> sum([m(Gi, H(a(O, m(A2, Fi)), Fi)) || {{Gi, O, _}, Fi} <- Z]) end, Vr = Sq(fun(T, S) -> a(sq(T), sq(S)) end), B2 = d(s(m(Al, Oo), Vr), a(1, sq(A2))), Rt2 = m(s(1, Y), B2),
    X = #{"alpha" => f(Al), "alpha_1" => f(1), "alpha_2" => f(A2), "omega_2" => f(O2), "omega_3" => f(O3), "omega_0" => r(Oo), "nu" => f(Nu), "v_1" => f(V1), "v_2" => f(V2), "v" => f(V), "r_1" => r(s(1, Y)), "r_2" => r(Y), "rpo" => m(Y, B2), "rpt" => Rt2, "fo" => F1, "ft" => F2, "ps" => Ps},
    Fl = fun(Nm, Xx) -> s(m(2, E(Nm, Xx#{"v_1" => f(0), "v_2" => f(0), "v" => f(0)})), E(Nm, Xx)) end, C2 = s(1, m(2, Y)), Yy = d(1, C2), Yp2 = m(sq(D), d(m([16, Y, s(1, Y), B2]), ip(C2, 4))), Xy = X#{"y" => Yy},
    [row("2209.07379", "(4.14) spiky: first Virasoro constraint", E("vir1", X), m(Al, Oo)), row("2209.07379", "(4.15) spiky: second Virasoro constraint (= 0)", a(E("vir2l", X), E("vir2r", X)), f(0)), row("2209.07379", "(4.16) spiky: their combination", E("vir3", X), m(Al, Oo)),
     row("2209.07379", "(4.22) spiky: (1 - al_2^2)^2 r_2'^2", E("r2p2", X), m(sq(D), Rt2), Fl("r2p2", X)), row("2209.07379", "(4.25) spiky: (1 - al_2^2)^2 y'^2", E("yp2", Xy), Yp2, Fl("yp2", Xy)),
     row("2209.07379", "(4.27) spiky: 2 y P(y)", m([2, Yy, E("Py", Xy)]), Yp2, m([2, Yy, Fl("Py", Xy)]))].

%%% the magnon of 1311.1794 and 1901.00530
tanh(X) -> U = ex(m(2, X)), d(s(U, 1), a(U, 1)).
mag(Rho, U, Q) -> G = d(1, r(s(1, sq(U)))), Qt = r(s(1, sq(Q))), {G, Qt, a(d(m([Qt, G, U]), cs(Rho)), d(m(Q, sn(Rho)), cs(Rho)))}.
%% [theta, phi_1, phi_2] at (t, x)
field(Rho, U, Q) ->
    {G, Qt, B} = mag(Rho, U, Q),
    fun(T, X) -> Th = tanh(m([cs(Rho), Qt, G, s(X, m(U, T))])), [bz:fn(arccos, [r(d(s(1, sq(Th)), a(1, sq(B))))]), a(T, bz:at(d(Th, B))), s(m([sn(Rho), Qt, G, s(T, m(U, X))]), m(Q, X))] end.
%% the three equations of motion and the two Virasoro sums
eom(Fd, Q, T0, X0) ->
    Dt = fun(I, T, X) -> df(fun(Z) -> lists:nth(I, Fd(Z, X)) end, T) end, Dx = fun(I, T, X) -> df(fun(Z) -> lists:nth(I, Fd(T, Z)) end, X) end,
    Pc = fun(T, X) -> Th = hd(Fd(T, X)), {S2, C2} = {sq(sn(Th)), sq(cs(Th))}, B = n(m(Q, C2)), [A1, A2] = [Dt(I, T, X) || I <- [2, 3]], [B1, B2] = [Dx(I, T, X) || I <- [2, 3]],
                      {a(m(S2, A1), m(B, B2)), s(m(C2, A2), m(B, B1)), n(a(m(S2, B1), m(B, A2))), s(m(B, A1), m(C2, B2))} end,
    Dv = fun(I) -> a(df(fun(Z) -> element(I, Pc(Z, X0)) end, T0), df(fun(Z) -> element(I + 2, Pc(T0, Z)) end, X0)) end,
    Th = hd(Fd(T0, X0)), Sc = m(sn(Th), cs(Th)), [T1, A1, A2] = [Dt(I, T0, X0) || I <- [1, 2, 3]], [T2, B1, B2] = [Dx(I, T0, X0) || I <- [1, 2, 3]],
    Bx = s(df(fun(Z) -> Dt(1, Z, X0) end, T0), df(fun(Z) -> Dx(1, T0, Z) end, X0)),
    E1 = s(Bx, m(Sc, sum([sq(A1), n(sq(B1)), n(sq(A2)), sq(B2), m([2, Q, s(m(A1, B2), m(A2, B1))])]))), {S2, C2} = {sq(sn(Th)), sq(cs(Th))},
    {[E1, Dv(1), Dv(2)], sum([sq(T1), sq(T2), m(S2, a(sq(A1), sq(B1))), m(C2, a(sq(A2), sq(B2)))]), sum([m(T1, T2), m([S2, A1, B1]), m([C2, A2, B2])])}.
%% {E - J1, J2} by quadrature over w = tanh, tension 1
charges(Rho, U, Q) ->
    {G, Qt, B} = mag(Rho, U, Q), K = m([cs(Rho), Qt, G]), W = {v, w}, Env = #{b => B, u => f(U), q => f(Q), k => K, a => m([sn(Rho), Qt, G])},
    Ch = {'/', 1, {'+', 1, {'*', {v, b}, {v, b}}}}, Fp = {'/', {'*', {v, b}, {v, k}}, {'+', {'*', {v, b}, {v, b}}, {'*', W, W}}}, Se = {'-', 1, {'*', W, W}},            % chi and phi_1,x over sech^2
    P1 = {'+', {'+', Ch, {'*', {v, u}, Fp}}, {'-', {'*', {'*', Ch, {v, q}}, {'-', 0, {'+', {'*', {v, u}, {v, a}}, {v, q}}}}, {'*', {'*', {v, u}, {'*', Ch, Se}}, Fp}}},
    P2 = {'+', {'*', Ch, {v, a}}, {'*', {'*', {v, q}, Ch}, {'*', Se, Fp}}}, I = fun(T) -> d(bz:q(T, w, Env, -1, 1, [0]), K) end, {I(P1), I(P2)}.
magnon(E) ->
    lists:append([begin
        Tg = fun(S) -> io_lib:format("~ts, u=~p", [S, element(1, U) / element(2, U)]) end,
        {G, Qt, B} = mag(Rho, U, Q), Pw = m(2, bz:at(d(1, B))), {Ej, J2} = charges(Rho, U, Q), X = #{"q" => f(Q), "qt" => Qt, "g" => G, "u" => f(U), "rho" => f(Rho), "hs" => f(1), "pw" => Pw, "bs" => B}, V = d(a(U, Q), a(1, m(U, Q))), {Es, V1, V2} = eom(field(Rho, U, Q), Q, f({1, 5}), f({7, 10})),
        E1 = fun(K, Y) -> E("1901.00530 " ++ K, Y) end, E3 = fun(K, Y) -> E("1311.1794 " ++ K, Y) end, M3 = E3("M", X), M1 = E1("M", X),
        [row("1901.00530", Tg("(2.18) magnon: equation of " ++ N ++ " (= 0)"), Z, f(0)) || {N, Z} <- lists:zip(["theta", "phi_1", "phi_2"], Es)] ++
        [row("1901.00530", Tg("(2.18) magnon: first Virasoro sum"), V1, f(1)), row("1901.00530", Tg("(2.18) magnon: second Virasoro sum (= 0)"), V2, f(0)),
         row("1311.1794", Tg("(3.29) b, with v = (u+q)/(1+uq)"), E3("b", X#{"v" => V}), E1("b", X)),
         row("1901.00530", Tg("(2.22) E - J1"), E1("EJ", X), Ej), row("1311.1794", Tg("(3.36) E - J1"), E3("EJ", X), Ej), row("1901.00530", Tg("(2.22) J2"), a(M1, m(Q, Pw)), J2), row("1311.1794", Tg("(3.38) J2"), a(M3, E3("J2", X)), J2),
         row("1901.00530", Tg("(2.23) dispersion relation"), E1("disp", X#{"J_2" => J2}), Ej), row("1311.1794", Tg("(3.39) dispersion relation"), E3("disp", X#{"M" => s(J2, m(Q, Pw))}), Ej),
         row("1405.6087", Tg("(8.5) dispersion relation, h = 1/2"), E("1405.6087 disp", #{"M" => s(J2, m(Q, Pw)), "kappa" => Qt, "h" => f({1, 2}), "p" => Pw}), Ej)]
      end || {Rho, U, Q} <- [{{7, 10}, {3, 10}, ?Q}, {{2, 5}, {-1, 10}, {3, 5}}]]).
%% on S3+ x S3-: Z+(A t, A x), phi_1- = B t
magnon2(E) ->
    {Rho, U, Q, Cv, Sv} = {{7, 10}, {3, 10}, ?Q, {4, 5}, {3, 5}}, {G, Qt, Bb} = mag(Rho, U, Q), Pw = m(2, bz:at(d(1, Bb))), {Ej, Jj} = charges(Rho, U, Q), C2 = sq(Cv),
    X = #{"q" => f(Q), "qt" => Qt, "g" => G, "rho" => f(Rho), "hs" => f(1), "pw" => Pw, "cv" => f(Cv), "sv" => f(Sv)}, E1 = fun(K, Y) -> E("1901.00530 " ++ K, Y) end, J2 = d(Jj, C2),
    lists:append([begin
        B = m(Sv, r(s(1, d(sq(A), C2)))), Fd = field(Rho, U, Q), {Es, V1, V2} = eom(fun(T, Y) -> Fd(m(A, T), m(A, Y)) end, Q, f({1, 5}), f({7, 10})), Ref = m(d(A, C2), Ej), T = fun(S) -> S ++ ", " ++ Nm end,
        [row("1901.00530", T("S3 x S3: sum of the |equations of motion| (= 0)"), sum([sq(Z) || Z <- Es]), f(0)), row("1901.00530", T("S3 x S3: first Virasoro sum"), a(d(V1, C2), d(sq(B), sq(Sv))), f(1)), row("1901.00530", T("S3 x S3: second Virasoro sum (= 0)"), V2, f(0)),
         row("1901.00530", T("(2.32) A^2/cos^2 + B^2/sin^2"), E1("AB", X#{"A" => f(A), "B" => B}), f(1)), row("1901.00530", T("(2.35) E - J1"), E1("EJs", X#{"A" => f(A)}), Ref), row("1901.00530", T("(2.36) dispersion relation"), E1("disps", X#{"A" => f(A), "J_2" => J2}), Ref)]
      end || {A, Nm} <- [{C2, "A=cos^2"}, {{1, 2}, "A=1/2"}]]) ++
    [row("1901.00530", "(2.35) J2 on S3+", E1("J2s", X#{"Mm" => E1("M", X)}), J2),
     row("1506.00218", "(4.5) exact dispersion, m = cos^2 J2, k = -q h", E("1506.00218 Ep", #{"m" => m(C2, J2), "kk" => f({-1, 5}), "p" => Pw, "h" => Qt}), Ej),
     erow("1506.00218", "(4.5) at small p, against (3.3), right", E("1506.00218 Ep", #{"m" => C2, "kk" => m({-1, 5}, 1 bsl 60), "p" => d({7, 10}, 1 bsl 60), "h" => m(Qt, 1 bsl 60)}), E("1506.00218 wR", #{"m" => C2, "m_j" => C2, "q" => f(Q), "p" => f({7, 10})})),
     erow("1506.00218", "(4.5) at small p, against (3.3), left", E("1506.00218 Ep", #{"m" => C2, "kk" => m({1, 5}, 1 bsl 60), "p" => d({7, 10}, 1 bsl 60), "h" => m(Qt, 1 bsl 60)}), E("1506.00218 wL", #{"m" => C2, "m_j" => C2, "q" => f(Q), "p" => f({7, 10})}))].
%% the first integrals of 1611.00041 on S3+ with b = q sin^2/cos(varphi)^2, at infinite size: Lambda_1 = A = cos^2, Lambda_2 = A u, beta = -v
integrals(E, T4) ->
    Cv = {4, 5}, A = sq(Cv), Q = ?Q, J2 = {6, 5}, P = {13, 10}, Y = #{"dph" => f(P), "J_2" => m(A, J2), "q" => f(Q), "T" => f(1)}, {U, V} = {T4("u_0", Y), T4("v_0", Y)}, S2 = A, D = s(1, sq(V)),
    B = fun(C) -> d(m(Q, s(1, C)), S2) end, L2 = m(A, U), C1 = d(m(A, a(V, m(U, Q))), S2), C2 = n(d(m(A, Q), S2)), Ct = d(m([A, A, a(1, sq(V))]), S2),
    %% chi'^2 = 4 chi (1 - chi) theta'^2, theta'^2/S2 = (C - 2 U)/(1 - v^2)^2
    X2 = fun(C) -> Si = s(1, C), m(d(m([4, C, Si, S2]), sq(D)), sum([Ct, n(d(m(S2, sq(s(C1, m(L2, B(C))))), Si)), n(d(m(S2, sq(a(C2, m(A, B(C))))), C)), n(d(a(m([A, A, Si]), m([L2, L2, C])), S2))])) end,
    G = fun(C) -> d(X2(f(C)), sq(C)) end, {X, Z} = {{1, 10}, {1, 5}}, Ld = d(s(G(X), G(Z)), s(Z, X)), Cp = a(X, d(G(X), Ld)), Tt = {v, t}, C = {'*', {v, cp}, {'-', 1, {'*', Tt, Tt}}}, Si = {'-', 1, C},
    Bt = {'/', {'*', {v, q}, Si}, {v, s2}}, F1 = {'/', {'-', {'/', {'*', {v, s2}, {'-', {v, c1}, {'*', {v, l2}, Bt}}}, Si}, {'*', {v, v}, {v, a}}}, {v, dd}}, F2 = {'/', {'-', {'/', {'*', {v, s2}, {'+', {v, c2}, {'*', {v, a}, Bt}}}, C}, {'*', {v, v}, {v, l2}}}, {v, dd}},
    Pt = {'+', {'/', {'*', Si, {'-', {v, a}, {'*', {v, v}, F1}}}, {v, s2}}, {'*', Bt, F2}}, P2 = {'-', {'/', {'*', C, {'-', {v, l2}, {'*', {v, v}, F2}}}, {v, s2}}, {'*', {'-', Bt, {v, b0}}, F1}},
    Env = #{cp => Cp, q => f(Q), s2 => S2, c1 => C1, c2 => C2, l2 => L2, a => A, v => V, dd => D, b0 => B(0)},
    I = fun(H) -> m(d(m(4, r(Cp)), r(Ld)), bz:q({'/', H, C}, t, Env, 0, 1, [])) end,
    %% the constant part of b does not matter in E - J1 with b(phi1, phi2) = -q chi/S2
    Ej = I({'-', {'/', {'*', {v, a}, {v, a}}, {v, s2}}, {'*', {v, a}, {'-', Pt, {'*', {v, b0}, F2}}}}), Jj = I(P2), Dp = I(F1),
    [row("1611.00041", "b corrected, S3+: chi'^2 is a cubic with a double root 0", d(G({3, 10}), s(Cp, {3, 10})), Ld), row("1611.00041", "b corrected, S3+: J2 of the magnon", Jj, f(J2)), row("1611.00041", "b corrected, S3+: Delta phi_1 = p", Dp, f(P)),
     row("1611.00041", "b corrected, S3+: E - J1 and (2.36) of 1901.00530", Ej, E("1901.00530 disps", #{"A" => A, "cv" => f(Cv), "J_2" => f(J2), "hs" => f(1), "pw" => f(P), "q" => f(Q), "qt" => r(s(1, sq(Q)))}))].

%%% finite size: the exact solution on S3 at eps = 2^-60; h = 1/2, chi = -q in 1405.6087
finite(E, T4, P, Jj) ->
    Q = ?Q, Ep = f({1, 1 bsl 60}), Qt2 = s(1, sq(Q)), X = nr_strings:solve4(T4, Ep, P, Jj, Q), C = nr_strings:ch4(X), {En, J1} = {element(1, C), element(2, C)}, Ej = s(En, J1), M = s(Jj, m(Q, P)), T = fun(S) -> io_lib:format("~ts, p=~p", [S, element(1, P) / element(2, P)]) end,
    Y = #{"M" => M, "kappa" => r(Qt2), "chi" => f({-1, 5}), "h" => f({1, 2}), "p" => f(P), "D" => En, "phi" => f(0)}, Le = E("1405.6087 disp", Y), Co = fun(Z) -> d(s(Z, Le), Ep) end, Z4 = #{"dph" => f(P), "J_2" => f(Jj), "q" => f(Q), "T" => f(1), "J_1" => J1, "epsilon" => Ep},
    S2 = sq(sn(d(P, 2))), Dl = E("1405.6087 delta", Y),
    %% on S3+ x S3-, A = cos^2 = 16/25: the energy is En/A, J2 = Jj/A; here = the formula of the report
    A = {16, 25}, Et = d(En, A), R = r(a(sq(s(m(A, d(Jj, A)), m(Q, P))), m([4, Qt2, S2]))), Dn = a(sq(a(M, m(Q, sn(P)))), m(4, sq(S2))), Mine = s(R, m(d(m([Qt2, S2, S2]), R), m(16, ex(n(d(m([2, A, Et, S2, R]), Dn)))))),
    [erow("1405.6087", T("(8.5) E - J1, infinite size"), Le, Ej), erow("1405.6087", T("(8.14) E - J1, coefficient of eps"), Co(E("1405.6087 fin", Y)), Co(Ej)), erow("1404.7644", T("(4.30) E - J1, coefficient of eps"), Co(T4("EsJtpf", Z4)), Co(Ej)),
     erow("1405.6087", T("(8.12) delta^2/(4 eps sin(p/2)^2)"), d(sq(Dl), m([4, Ep, S2])), f(1), d(m([8, r(S2), Dl]), m([4, Ep, S2]))), erow("1404.7644", T("(4.31) eps"), d(T4("sepsf", Z4), Ep), f(1)),
     erow("this study", T("S3+ x S3-: coefficient of eps in E - J1"), Co(Mine), Co(Ej))].
%% 1405.6087: delta and phi from the condition on the cut, delta e^(i phi) = -+ 8 sin(p/2) e^(-i p/2) exp(-(i/2) G), G = Dc/(X - 1/X - 2 chi/kappa),
%% X = r e^(i p/2), 2 sin(p/2)(r - 1/r) kappa h = M, Dc = D/(kappa h) from the charges at large x; n = 0. Corrected: half of the exponent of delta
phase(E) ->
    lists:append([begin
        K = r(s(1, sq(Ch))), Sp = sn(d(P, 2)), En = r(a(sq(M), m([16, K, K, H, H, Sp, Sp]))), Re = s(d(m(M, cs(d(P, 2))), m([2, K, H, Sp])), d(m(2, Ch), K)), Im = d(En, m([2, K, H])), N2 = a(sq(Re), sq(Im)), Dc = d(D, m(K, H)),
        X = #{"M" => f(M), "kappa" => K, "chi" => f(Ch), "h" => f(H), "p" => f(P), "D" => f(D)}, Dn = a(m([16, H, H, ip(Sp, 4)]), sq(s(M, m([2, Ch, H, sn(P)])))),
        [row("1405.6087", ["(8.12) delta from the condition on the cut, ", Nm], E("1405.6087 delta", X), m([8, Sp, ex(n(d(m(Dc, Im), m(2, N2))))]), r(m([8, Sp, E("1405.6087 delta", X)]))),
         row("1405.6087", ["(8.13) phi from the condition on the cut, ", Nm], E("1405.6087 phi", X), n(a(d(P, 2), d(m(Dc, Re), m(2, N2)))), n(a(d(P, 2), d(m([D, Sp, Sp, s(d(m(M, cs(d(P, 2))), Sp), m([4, Ch, H]))]), Dn))))]
      end || {M, Ch, H, P, D, Nm} <- [{{7, 10}, {1, 5}, {1, 2}, {13, 10}, {5, 1}, "set 1"}, {{3, 2}, {-3, 5}, {4, 5}, {21, 10}, {7, 1}, "set 2"}]]).

%%% 1502.05203 on S3, c = r_1^2: c'^2 = 4 c (1 - c) theta'^2 with theta'^2 from the first Virasoro constraint
sphere(E0, T4) ->
    E = fun(K, X) -> E0("1502.05203 " ++ K, X) end, {O1, O2, V1, Q} = {{1, 2}, {9, 10}, {1, 5}, ?Q}, V2 = n(d(m(V1, O1), O2)), C0 = {7, 10},
    Al = fun(C) -> {d(a(V1, m([Q, O2, s(1, C)])), C), d(s(V2, m([Q, O1, s(1, C)])), s(1, C))} end, Ka = fun(C) -> {A1, A2} = Al(C), a(m(C, a(sq(A1), sq(O1))), m(s(1, C), a(sq(A2), sq(O2)))) end, W2 = Ka(C0),
    Cp2 = fun(C) -> m([4, C, s(1, C), s(W2, Ka(C))]) end, Pol = pol(Cp2), Rt = {P, M, N} = nr_strings:roots3(Pol), Zt = fun(C) -> a(sq(O1), m(C, s(sq(O2), sq(O1)))) end,
    X0 = #{"q" => f(Q), "omega_1" => f(O1), "omega_2" => f(O2), "v_1" => f(V1), "v_2" => V2}, Ib = E("Ib", X0#{"r_1" => r(C0), "r_2" => r(s(1, C0)), "wr" => f(0)}), X = X0#{"Ib" => Ib, "zeta_1" => Zt(N), "zeta_2" => Zt(M), "zeta_3" => Zt(P)}, Y = X#{"kappa" => E("kap", X)},
    Av = av(Rt, #{q => f(Q), o1 => f(O1), o2 => f(O2), v1 => f(V1), v2 => V2}), {F1, F2, D1, D2} = trees(), {M1, M2, J1, J2} = {Av(F1), Av(F2), Av(D1), Av(D2)}, Cx = {3, 4},
    %% 1404.7644: chi = 1 - c, alpha = 1, beta = 0
    [row("1502.05203", "(3.3) zeta'^2 = -4 P_3(zeta) at r_1^2 = 3/4", m(-4, E("P3", X#{"zeta" => Zt(Cx)})), m(sq(s(sq(O2), sq(O1))), Cp2(Cx))),
     row("1404.7644", "(4.3) chi'^2 for the same string", T4("dchi2", #{"alpha" => f(1), "beta" => f(0), "chi" => s(1, Cx), "kappa" => r(W2), "q" => f(Q), "omega_1" => f(O1), "omega_2" => f(O2), "C_phi_1" => f(V1), "C_phi_2" => V2}), Cp2(Cx)),
     row("1502.05203", "(3.12) m_1 + q omega_2", E("m1", Y), a(M1, m(Q, O2))), row("1502.05203", "(3.15) m_2 + q omega_1", E("m2", Y), a(M2, m(Q, O1))), row("1502.05203", "(3.17) J_1", E("J1", Y), J1), row("1502.05203", "(3.19) J_2", E("J2", Y#{"mo" => M1}), J2),
     row("1502.05203", "(3.20) omega_2 J_1 + omega_1 J_2", m(O1, a(O2, m(Q, M1))), a(m(O2, J1), m(O1, J2))),
     row("1502.05203", "(2.25) H by the Uhlenbeck constants, I_2 = 1 - I_1", a(d(sum([m([O1, O1, Ib]), m([O2, O2, s(1, Ib)]), sq(V1), sq(V2)]), 2), E("H", X)), d(W2, 2))].
trees() ->
    C = {v, c}, S = {'-', 1, C}, F1 = {'/', {'+', {v, v1}, {'*', {'*', {v, q}, {v, o2}}, S}}, C}, F2 = {'/', {'-', {v, v2}, {'*', {'*', {v, q}, {v, o1}}, S}}, S},
    {F1, F2, {'-', {'*', C, {v, o1}}, {'*', {'*', {v, q}, S}, F2}}, {'+', {'*', S, {v, o2}}, {'*', {'*', {v, q}, S}, F1}}}.
pol(G) -> bz:gauss([[ip(f(X), I) || I <- [0, 1, 2, 3]] ++ [G(f(X))] || X <- [{1, 5}, {2, 5}, {3, 5}, {4, 5}]]).
av(Rt, Env) -> One = nr_strings:int3(1, Env, Rt), fun(T) -> d(nr_strings:int3(T, Env, Rt), One) end.
%% q = 1: c'^2 = -4 omega^2 (c - ca)(c - cb), c = cb - (cb - ca) sin(t)^2, dsigma ~ dt
trig(G, Env) -> [A0, A1, A2] = bz:gauss([[ip(f(X), I) || I <- [0, 1, 2]] ++ [G(f(X))] || X <- [{1, 5}, {2, 5}, {3, 5}]]), Sm = n(d(A1, A2)), Pr = d(A0, A2), Dd = r(s(sq(Sm), m(4, Pr))), {Cb, Ca} = {d(a(Sm, Dd), 2), d(s(Sm, Dd), 2)}, S = {f, sin, [{v, t}]},
    {A2, {Sm, Pr}, fun(T) -> d(m(2, bz:q({'let', c, {'-', {v, cb}, {'*', {v, ba}, {'*', S, S}}}, T}, t, Env#{cb => Cb, ba => s(Cb, Ca)}, 0, d(bz:pi(), 2), [])), bz:pi()) end}.
pure(E0) ->
    E = fun(K, X) -> E0("1502.05203 " ++ K, X) end, {O1, O2, V2} = {{1, 2}, {9, 10}, {1, 5}}, V1 = n(d(m(V2, O2), O1)), C0 = {7, 10},
    Ka = fun(C) -> A1 = d(a(V1, m(O2, s(1, C))), C), A2 = d(s(V2, m(O1, s(1, C))), s(1, C)), a(m(C, a(sq(A1), sq(O1))), m(s(1, C), a(sq(A2), sq(O2)))) end, W2 = Ka(C0),
    {_, _, Av} = trig(fun(C) -> m([4, C, s(1, C), s(W2, Ka(C))]) end, #{q => f(1), o1 => f(O1), o2 => f(O2), v1 => V1, v2 => f(V2)}), {F1, F2, D1, D2} = trees(), {M1, M2, J1, J2} = {Av(F1), Av(F2), Av(D1), Av(D2)},
    X = #{"q" => f(1), "omega_1" => f(O1), "omega_2" => f(O2), "v_1" => V1, "v_2" => f(V2)}, Ib = E("Ib", X#{"r_1" => r(C0), "r_2" => r(s(1, C0)), "wr" => f(0)}), Om = r(E("om2", X#{"Ib" => Ib})),
    %% AdS3: y = z_1^2, u_1 = -u_0 w_0/w_1; t has no winding for u_0 = w_1 R/(2 - 2 R), R = (w_0/w_1)^2; w_0 < 0 gives the sign of (4.38)
    {W0, W1} = {{-1, 2}, {7, 5}}, Rr = sq(d(W0, W1)), U0 = d(m(W1, Rr), m(2, s(1, Rr))), U1 = n(d(m(U0, W0), W1)), C = {v, c}, G = {'+', 1, C}, T0 = {'/', {'-', {'*', {v, w1}, C}, {v, u0}}, G}, T1 = {'+', {'/', {v, u1}, C}, {v, w0}},
    Kb = fun(Y) -> s(m(a(1, Y), a(sq(d(s(m(W1, Y), U0), a(1, Y))), sq(W0))), m(Y, a(sq(a(d(U1, Y), W0)), sq(W1)))) end, {A2, _, Aa} = trig(fun(Y) -> m([4, Y, a(1, Y), Kb(Y)]) end, #{w0 => f(W0), w1 => f(W1), u0 => U0, u1 => U1}),
    Op = d(r(n(A2)), 2), Xa = #{"ko" => Aa(T1), "op" => Op},
    [row("1502.05203", "(3.26) q = 1: m_1 + omega_2", m(Om, pq_sign(a(V1, O2))), a(M1, O2)), row("1502.05203", "(3.27) q = 1: m_2 + omega_1", Om, a(M2, O1)),
     row("1502.05203", "(3.32) q = 1: E^2 by the windings and J", E("E2q1", #{"J" => a(J1, J2), "mo" => M1, "mt" => M2, "omega" => Om}), W2),
     row("1502.05203", "(4.8) q = 1, AdS3: winding of t (= 0)", Aa(T0), f(0)), row("1502.05203", "(4.38) q = 1, AdS3: S by k_1 and omega'", E("Sq1", Xa), Aa({'-', {'*', C, {v, w1}}, {'*', C, T0}})), row("1502.05203", "(4.39) q = 1, AdS3: E by k_1 and omega'", E("Eq1", Xa), Aa({'-', {'*', G, {v, w0}}, {'*', C, T1}}))].
pq_sign(X) -> case fl(X) < 0 of true -> f(-1); false -> f(1) end.
%% AdS3: y = z_1^2; u_1 = -u_0 w_0/w_1; u_0 from the condition that t has no winding
ads(E0, B) ->
    E = fun(K, X) -> E0("1502.05203 " ++ K, X) end, {W0, W1, Q, Y0} = {{1, 2}, {9, 10}, ?Q, {4, 5}}, C = {v, c}, G = {'+', 1, C},
    T0 = {'/', {'-', {'*', {'*', {v, q}, {v, w1}}, C}, {v, u0}}, G}, T1 = {'+', {'/', {v, u1}, C}, {'*', {v, q}, {v, w0}}},
    St = fun(U0) -> U1 = n(d(m(U0, W0), W1)), Ka = fun(Y) -> P0 = d(s(m([Q, W1, Y]), U0), a(1, Y)), P1 = a(d(U1, Y), m(Q, W0)), s(m(a(1, Y), a(sq(P0), sq(W0))), m(Y, a(sq(P1), sq(W1)))) end, {U1, Ka} end,
    %% the turning point Y0 fixes u_0; the Virasoro constraint is used there
    [U0] = bz:newton(fun([U]) -> {_, Ka} = St(U), [Ka(f(Y0))] end, [f({3, 5})], 60), {U1, Ka} = St(U0), Yp = fun(Y) -> m([4, Y, a(1, Y), Ka(Y)]) end, Rt = {P, M, N} = nr_strings:roots3(pol(Yp)),
    Env = #{q => f(Q), w0 => f(W0), w1 => f(W1), u0 => U0, u1 => U1}, Av = av(Rt, Env), K0 = Av(T0), Mu = fun(Y) -> a(sq(W1), m(Y, s(sq(W1), sq(W0)))) end,
    X0 = #{"q" => f(Q), "w_0" => f(W0), "w_1" => f(W1), "u_0" => U0, "u_1" => U1}, Fb = E("Fb", X0#{"z_1" => r(Y0), "z_0" => r(a(1, Y0)), "wr" => f(0)}), X = X0#{"Fb" => Fb, "mu_1" => Mu(N), "mu_2" => Mu(M), "mu_3" => Mu(P), "nu" => d(s(P, M), s(P, N))},
    En = Av({'-', {'*', G, {v, w0}}, {'*', {'*', {v, q}, C}, T1}}), Sp = Av({'-', {'*', C, {v, w1}}, {'*', {'*', {v, q}, C}, T0}}), Cx = {3, 4},
    Xb = #{"alpha" => f(1), "beta" => f(0), "Lt" => f(W0), "Lp" => f(W1), "C_t" => U0, "C_phi" => U1, "C_r" => f(0), "q" => f({-1, 5}), "T" => f(1)},
    [row("1502.05203", "(4.17) mu'^2 = -4 Q_3(mu) at z_1^2 = 3/5", m(-4, E("Q3", X#{"mu" => Mu(Cx)})), m(sq(s(sq(W1), sq(W0))), Yp(Cx))),
     row("1611.00041", "(4.11) the same cubic: sum of the roots", B("ys1", Xb), sum([P, M, N])), row("1611.00041", "(4.11) the same cubic: products of two roots", B("ys2", Xb), sum([m(P, M), m(P, N), m(M, N)])), row("1611.00041", "(4.11) the same cubic: product of the roots", B("ys3", Xb), m([P, M, N])),
     row("1502.05203", "(4.23) k_1 - q w_0", E("k1", X), s(Av(T1), m(Q, W0))), row("1502.05203", "(4.28) E", E("E", X), En),
     row("1502.05203", "(4.30) S (for winding k_0 of t: S - q k_0)", E("S", X), s(Sp, m(Q, K0)))].

%%% circular strings
circular(E) ->
    {W, Mm, Q} = {{13, 10}, {2, 1}, ?Q}, Qm = m(Q, Mm), Om = r(a(sq(W), sq(Qm))), R1 = d(s(Om, Qm), m(2, Om)), R2 = s(1, R1), {F1, F2} = {a(Om, Qm), s(Om, Qm)},
    Ro = fun(O1, M1, O2, M2) -> sum([sq(O1), n(sq(M1)), n(sq(O2)), sq(M2), m([2, Q, s(m(O1, M2), m(O2, M1))])]) end, Ka2 = a(m(R1, a(sq(F1), sq(Mm))), m(R2, a(sq(F2), sq(Mm)))),
    J1 = a(m(R1, F1), m([Q, R2, Mm])), J2 = a(m(R2, F2), m([Q, R2, Mm])), Tp = m(2, bz:pi()),
    %% 1405.6087: J1 = J2 = Jt/2, m_1 = -m_2 = m, omega_i = Omega +- m chi
    Jt = f({9, 5}), Oc = E("1405.6087 Om", #{"Jt" => Jt, "chi" => f(Q), "m" => f(Mm)}), {G1, G2} = {a(Oc, Qm), s(Oc, Qm)}, {S1, S2} = {d(Jt, m(2, G1)), d(Jt, m(2, G2))}, K2 = s(1, sq(Q)), Vk = {3, 2}, Kk = {2, 1}, W2 = E("1405.6087 w2", #{"vk" => f(Vk), "k" => f(Kk), "chi" => f(Q)}),
    [row("1311.1794", "(2.47) circular string: equation of theta (= 0)", Ro(F1, f(Mm), F2, n(Mm)), f(0)), row("1311.1794", "(2.47) circular string: second Virasoro sum (= 0)", s(m([R1, F1, Mm]), m([R2, F2, Mm])), f(0)),
     row("1311.1794", "(2.49) circular string: E", E("1311.1794 Ecirc", #{"J" => m(Tp, a(J1, J2)), "hs" => f(1), "m" => f(Mm), "q" => f(Q)}), m(Tp, r(Ka2))),
     row("1405.6087", "(7.2) circular string: r_1^2 + r_2^2 with Omega", a(S1, S2), f(1)), row("1405.6087", "(7.7) circular string: equation of theta (= 0)", Ro(G1, f(Mm), G2, n(Mm)), f(0)),
     row("1405.6087", "(7.8) circular string: E^2 = m^2 kappa^2 + Omega^2", E("1405.6087 E2", #{"m" => f(Mm), "kappa" => r(K2), "Omega" => Oc}), a(m(S1, a(sq(G1), sq(Mm))), m(S2, a(sq(G2), sq(Mm))))),
     row("1405.6087", "section 7: circular string: E^2 by J and K", E("1405.6087 E2c", #{"m" => f(Mm), "kappa" => r(K2), "Js" => d(G1, 2), "Ks" => d(G2, 2)}), a(m(S1, a(sq(G1), sq(Mm))), m(S2, a(sq(G2), sq(Mm))))),
     row("1405.6087", "(7.2) circular string in AdS3: equation of rho (= 0)", sum([W2, n(sq(Kk)), n(sq(Vk)), m([2, Q, Vk, Kk])]), f(0))].
