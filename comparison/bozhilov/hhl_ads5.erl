%% The structure constants of finite-size giant magnons on AdS5 x S5 and its TsT deformation, two heavy states and one
%% light one: arXiv:1105.3084, 1106.5656, 1107.2645, 1108.3812, 1212.3485, 1304.2139. Printed formulas from
%% formulas.config in the folder of the paper; reference: the worldsheet integrals of bz:vertex and the conditions on the charges.
%% c_Delta = 1 throughout. Closed forms at v = 3/10, u = 2/5, W = 19/20 and, deformed, K = 1/50, g = 1/5; one spin: u = 0,
%% W = 81/100. Expansions at the points in points/0 and twisted/0 with eps = 2^-60: the coefficient of eps is
%% (exact - leading term)/eps, the next order changes it by a relative 1e-14 or so.
-module(hhl_ads5).
-export([ids/0, run/2]).
-import(bz, [f/1, a/2, s/2, m/2, m/1, sum/1, d/2, r/1, n/1, sq/1, ip/2, pw/2, g/1, sn/1, cs/1, lg/1, ex/1, ev/2, row/4, row/5, erow/4, erow/5, fl/1]).

ids() -> ["1105.3084", "1106.5656", "1107.2645", "1108.3812", "1212.3485", "1304.2139"].
und() -> {{3, 10}, {2, 5}, {19, 20}, f(0), f(0)}.
one() -> {{3, 10}, f(0), {81, 100}, f(0), f(0)}.
dfm() -> {{3, 10}, {2, 5}, {19, 20}, {1, 50}, {1, 5}}.
eps() -> pq_mp:ldexp({mp, 1, 0}, -60).
points() -> [{{13, 10}, {7, 10}}, {{21, 10}, {8, 5}}].
twisted() -> [{{13, 10}, {3, 5}, {1, 5}}, {{11, 5}, {11, 10}, {7, 20}}].
at(P, L) -> io_lib:format("~ts, p=~s", [L, num(P)]).
num({N, D}) -> io_lib:format("~p", [N / D]).

env({V, U, W, K, G} = X) ->
    {Cp, Cm, Cn} = bz:roots(X),
    #{"v" => V, "u" => U, "W" => W, "K" => K, "gammaT" => G, "kappa" => r(W), "chi_p" => Cp, "chi_m" => Cm, "chi_n" => Cn,
      "epsilon" => d(s(Cm, Cn), s(Cp, Cn)), "z_+" => r(Cp)}.
%% -L^2 theta part: the Lagrangian on the solution, from the metric and the first integrals
lag({V, U, W, K, G} = X, C) ->
    {Cp, Cm, Cn} = bz:roots(X), D = s(1, sq(V)), S = s(1, C), Z = s(m(V, W), m(U, K)), Be = n(V),
    Gm = d(1, a(1, m([sq(G), S, C]))), W1 = s(1, m(G, K)), W2 = a(U, m(G, Z)),
    F1 = d(sum([d(Z, S), n(m(V, s(1, m(G, K)))), n(m([G, U, C]))]), D),
    F2 = d(sum([d(K, C), n(m([U, V, s(1, m(G, K))])), n(m([G, sq(V), W])), m(G, S)]), D),
    Th = d(m([s(1, sq(U)), s(Cp, C), s(C, Cm), s(C, Cn)]), m([sq(D), C, S])),
    m(D, sum([Th, m([Gm, S, sq(s(F1, d(m(Be, W1), D)))]), m([Gm, C, sq(s(F2, d(m(Be, W2), D)))]),
              n(m(d(Gm, sq(D)), a(m(sq(W1), S), m(sq(W2), C)))), d(m([2, G, Gm, S, C, s(m(W2, F1), m(W1, F2))]), D)])).
%% the charges and angles as integrals of the densities
dens({V, U, W, K, G} = X) ->
    Z = s(m(V, W), m(U, K)), Env = #{v => V, u => U, w => W, k => K, g => G, z => Z, d => s(1, sq(V)), w1 => s(1, m(G, K)), w2 => a(U, m(G, Z))},
    [Vv, Vu, Vw, Vk, Vg, Vz, Vd, W1, W2, C] = [{v, N} || N <- [v, u, w, k, g, z, d, w1, w2, c]], M = fun bz:mul/1, S = {'-', 1, C},
    F1 = {'/', bz:add([{'/', Vz, S}, {neg, M([Vv, W1])}, {neg, M([Vg, Vu, C])}]), Vd},
    F2 = {'/', bz:add([{'/', Vk, C}, {neg, M([Vu, Vv, W1])}, {neg, M([Vg, Vv, Vv, Vw])}, M([Vg, S])]), Vd},
    Gm = {'/', 1, {'+', 1, M([Vg, Vg, S, C])}}, I = fun(T) -> bz:sigma_int(T, Env, X) end,
    {m(r(W), I(1)),
     I(M([Gm, S, bz:add([W1, {neg, M([Vv, F1])}, M([Vg, C, F2])])])),
     I(M([Gm, C, bz:add([W2, {neg, M([Vv, F2])}, {neg, M([Vg, S, F1])}])])),
     I(F1), I(F2)}.
%% lambda d Delta / d lambda at fixed J1, J2, p, times 2 pi/sqrt(lambda): Delta/2 - (J1 d1 + J2 d2) Delta/2
lam({V, U, W, _, _}) ->
    One = bz:zero(f(U)),
    Y = fun([V1, W1]) -> {V1, U, W1, f(0), f(0)}; ([V1, W1, U1]) -> {V1, U1, W1, f(0), f(0)} end,
    X0 = case One of true -> [f(V), f(W)]; false -> [f(V), f(W), f(U)] end, N = length(X0),
    Ch = fun(I) -> fun(L) -> C = bz:charges(Y(L)), case I of 0 -> s(element(1, C), element(2, C)); _ -> element(I, C) end end end,
    Is = case One of true -> [2, 4]; false -> [2, 4, 3] end, C0 = bz:charges(Y(X0)),
    Rhs = [case I of 4 -> f(0); _ -> n(d(element(I, C0), 2)) end || I <- Is],
    Rows = [[bz:grad(Ch(I), X0, J) || J <- lists:seq(1, N)] ++ [B] || {I, B} <- lists:zip(Is, Rhs)],
    Sol = bz:gauss(Rows),
    {a(d((Ch(0))(X0), 2), sum([m(bz:grad(Ch(0), X0, J), lists:nth(J, Sol)) || J <- lists:seq(1, N)])), Sol}.
%% J1 = -2 s - s log(eps/16) + eps delta
delta(P, Phi, J) -> S = sn(d(P, 2)), a(n(d(S, 2)), m(d(cs(Phi), 8), a(m(J, a(1, m(3, cs(P)))), d(m(sq(J), a(1, cs(P))), S)))).

run("1105.3084" = Id, Dir) ->
    F = bz:load(Dir, Id), E = fun(N, X) -> ev(maps:get(N, F), X) end, X1 = one(), X2 = und(), E1 = env(X1), E2 = env(X2),
    %% theta = pi/4: chi = 1/2
    Th = fun(E0) -> E0#{"theta" => d(bz:pi(), 4)} end, C1 = f({1, 2}), M = {16, 3},
    Ex = fun() -> [begin
            X = {V, U, W, _, _} = bz:solve(eps(), P, J2), C = bz:charges(X), R = r(a(sq(J2), m(4, sq(sn(d(P, 2)))))), Le = lg(eps()),
            En0 = #{"calJ_2" => J2, "calJ_1" => element(2, C), "p" => P},
            En = lists:foldl(fun(K, A) -> A#{K => E(K, A)} end, En0, ["v_0", "u_0", "v_1", "v_2", "u_1", "u_2", "chi_p0", "chi_p1", "chi_p2", "chi_m1", "W_1", "f"]),
            Fz = E("f", En), Zero = En#{"xi" => f(-4000)}, One = En#{"xi" => Fz}, L = fun(A, B) -> a(maps:get(A, En), m(maps:get(B, En), Le)) end,
            Co = fun(Q, K) -> d(s(Q, K), eps()) end, {Cp, Cm, _} = bz:roots(X), Cd = m({3, 16}, bz:vertex(dilaton, 0, X)), Lab = fun(T) -> at(P, T) end, _ = R,
            [erow("(zms)", Lab("v, coefficient of eps"), L("v_1", "v_2"), Co(V, maps:get("v_0", En))),
             erow("(zms)", Lab("u, coefficient of eps"), L("u_1", "u_2"), Co(U, maps:get("u_0", En))),
             erow("(chi)", Lab("chi_p, coefficient of eps"), L("chi_p1", "chi_p2"), Co(Cp, maps:get("chi_p0", En))),
             erow("(chi)", Lab("chi_m1"), maps:get("chi_m1", En), d(Cm, eps())),
             erow("(chi)", Lab("W_1"), maps:get("W_1", En), Co(W, 1)),
             erow("(eps)", Lab("eps/eps(J1,J2,p)"), d(E("eps", En), eps()), f(1)),
             erow("(dfsdr)", Lab("E - J1, coefficient of eps"), Co(E("dfsdr", One), E("dfsdr", Zero)), Co(s(element(1, C), element(2, C)), E("dfsdr", Zero))),
             erow("(exp2)", Lab("dyonic C3, coefficient of eps"), Co(E("exp2", One), E("exp2", Zero)), Co(Cd, E("exp2", Zero))),
             erow("(der2)", Lab("l dDelta/dl, coefficient of eps"), Co(E("der2", One), E("der2", Zero)), Co(element(1, lam(X)), E("der2", Zero)))]
          end || {P, J2} <- points()] end,
    One = fun() -> [begin
            X = bz:solve(eps(), P, f(0)), J = element(2, C = bz:charges(X)), L0 = m(2, bz:pi()), Sp = sn(d(P, 2)),
            En = #{"p" => P, "J" => J, "L" => L0}, Co = fun(Q) -> d(s(d(Q, Sp), 1), eps()) end,
            [erow("(Cexp)", at(P, "one spin C3, coefficient of eps"), Co(E("Cexp", En)), Co(m({3, 16}, bz:vertex(dilaton, 0, X)))),
             erow("dispersion", at(P, "one spin E - J, coefficient of eps"), Co(E("disp", En)), Co(d(s(element(1, C), element(2, C)), 2))),
             erow("(der1)", at(P, "l dDelta/dl, coefficient of eps"), Co(E("der1", En)), Co(element(1, lam(X))))]
          end || {P, _} <- points()] end,
    J = [fun() -> [row("(2.3)", "dX dX, one spin, chi=1/2", E("dxdx1", Th(E1)), lag(X1, C1)),
                   row("p.8", "dX dX, dyonic, chi=1/2", E("dxdx2", Th(E2)), lag(X2, C1))] end,
         fun() -> [row("(exact1)", "C3 of the dilaton, one spin", E("exact1", E1), bz:vertex(dilaton, 0, X1)),
                   row("(exact2)", "C3 of the dilaton, dyonic", E("exact2", E2), bz:vertex(dilaton, 0, X2))] end,
         fun() -> {En, Q1, _, P1, _} = dens(X1), [row("p.5", "L", E("L", E1), d(bz:sigma_int(1, #{}, X1), 2)), row("(eEJ)", "E - J, one spin", m(2, E("eEJ", E1)), s(En, Q1)),
                   row("p.6", "J, one spin", m(2, E("J", E1)), Q1), row("p.6", "p, one spin", E("p", E1), P1)] end,
         fun() -> {En, Q1, Q2, P1, _} = dens(X2), [row("p.9", "E, dyonic", E("E", E2), En), row("(cqsGM)", "J1, dyonic", E("J1", E2), Q1),
                   row("p.9", "J2, dyonic", E("J2", E2), Q2), row("p.9", "p, dyonic", E("p1", E2), P1)] end,
         fun() -> {L, [Dv, Dw]} = lam(X1), El = E1#{"lambda" => 1}, {V, _, W, _, _} = X1, Q = s(1, m(sq(V), W)),
                  De = a(m(d(n(s(1, sq(V))), sq(Q)), Dw), m(d(m([2, V, W, s(1, W)]), sq(Q)), Dv)),
                  [row("(spd)", "l dv/dl", E("dv", El), Dv), row("(spd)", "l deps/dl", E("de", El), De), row("(ddr)", "l dDelta/dl, one spin", E("ddr", E1), L),
                   row("(rel1)", "C3 = 16/3 l dDelta/dl, one spin, any eps", bz:vertex(dilaton, 0, X1), m(M, L)),
                   row("(rel1)", "C3 = 16/3 l dDelta/dl, DYONIC, any eps", bz:vertex(dilaton, 0, X2), m(M, element(1, lam(X2))))] end,
         fun() -> {Cp, Cm, _} = bz:roots(X2), {V, U, W, _, _} = X2,
                  [row("(chirel)", "chi_p + chi_m", E("sum", E2), a(Cp, Cm)),
                   row("(chirel)", "chi_p chi_m", E("prod", E2), m(Cp, Cm), d(sum([1, n(m(a(1, sq(V)), W)), sq(m(V, W))]), s(1, sq(U))))] end,
         Ex, One],
    bz:table(Id, "Three-point Correlation functions of Giant magnons with finite size", J);

run("1106.5656" = Id, Dir) ->
    F = bz:load(Dir, Id), E = fun(N, X) -> ev(maps:get(N, F), X) end, X = {_, _, _, _, G} = dfm(), En = env(X), C = f({2, 5}),
    J = [fun() -> [row("(3eqs)", "chi_p + chi_m + chi_n", E("sum", En), begin {A, B, D} = bz:roots(X), sum([A, B, D]) end),
                   row("p.5", "Lagrangian on the solution, chi=2/5", E("Lf", En#{"chi" => C}), lag(X, C))] end,
         fun() -> {Cp, _, Cn} = bz:roots(X), R = r(s(Cp, Cn)), {_, U, W, K, _} = X, {V, _, _, _, _} = X,
                  Ec = m([{16, 3}, d(1, r(s(1, sq(U)))), d(1, r(W)), d(s(R, 1), 1), s(m(s(1, sq(U)), s(1, m(G, K))), m([G, U, V, W])), bz:el_e(s(1, maps:get("epsilon", En)))]),
                  P = E("exact1", En), row1(P, bz:vertex(dilaton, 0, X), a(P, Ec)) end,
         fun() -> {E0, Q1, Q2, P1, P2} = dens(X), [row("(E)", "E", E("E", En), E0), row("(J1)", "J1", E("J1", En), Q1), row("(J2)", "J2", E("J2", En), Q2),
                   row("(p1)", "p1", E("p1", En), P1), row("(p2)", "p2", E("p2", En), P2)] end,
         fun() -> [begin
            Y = {_, _, _, K, _} = bz:solve(eps(), P, Ph, Gt), Q = bz:charges(Y), J1 = element(2, Q), C3 = bz:vertex(dilaton, 0, Y), Sp = sn(d(P, 2)), L0 = m({16, 3}, Sp),
            Ev = #{"p" => P, "Phi" => Ph, "gammaT" => Gt, "calJ_1" => J1, "v_0" => cs(d(P, 2)), "K_1" => d(K, eps()), "epsilon" => eps()}, Co = fun(Z) -> d(s(Z, L0), eps()) end,
            [erow("(ekf)", at(P, "K_1"), E("K1", Ev), d(K, eps())), erow("(ekf)", at(P, "eps/eps(J1,p)"), d(E("eps", Ev), eps()), f(1)),
             erow("(C3se)", at(P, "C3, coefficient of eps"), Co(E("C3se", Ev)), Co(C3)), erow("(pJ)", at(P, "C3, coefficient of eps"), Co(E("pJ", Ev)), Co(C3))]
          end || {P, Ph, Gt} <- twisted()] end],
    bz:table(Id, "Three-point Correlation Function of Giant Magnons in the Lunin-Maldacena background", J);

run("1107.2645" = Id, Dir) ->
    F = bz:load(Dir, Id), E = fun(N, X) -> ev(maps:get(N, F), X) end, X = und(), Y = dfm(), En = env(X), Ey = env(Y), C = f({2, 5}),
    Inf = fun(P, J2, Gt) -> R = r(a(sq(J2), m(4, sq(sn(d(P, 2)))))), {d(sn(P), R), d(J2, R), f(1), f(0), f(Gt)} end,
    J = [fun() -> [row("(Lgm)", "Lagrangian on the solution, chi=2/5", E("Lgm", En#{"chi" => C}), lag(X, C)),
                   row("(Lg)", "deformed Lagrangian on the solution, chi=2/5", E("Lg", Ey#{"chi" => C}), lag(Y, C)),
                   row("new", "primary scalar, j=1: pi^2 u^2/sqrt((1-u^2) W)", begin {_, U, W, _, _} = X, d(sq(m(bz:pi(), U)), r(m(s(1, sq(U)), W))) end, bz:vertex(primary, 1, X))] end] ++
        [fun() -> T = fun(S) -> io_lib:format("~ts, j=~b", [S, K]) end, {P, J2} = hd(points()), Z0 = {V, U, _, _, _} = Inf(P, J2, 0), Zg = Inf(P, J2, {1, 5}),
                  Ei = #{"j" => K, "v" => V, "u" => U, "p" => P, "calJ_2" => J2, "gammaT" => {1, 5}},
                  [row("(c3df)", T("dilaton"), E("c3df", En#{"j" => K}), bz:vertex(dilaton, K, X)), row("(c3prf)", T("primary scalar"), E("c3prf", En#{"j" => K}), bz:vertex(primary, K, X)),
                   row("(c3dgf)", T("dilaton, deformed"), E("c3dgf", Ey#{"j" => K}), bz:vertex(dilaton, K, Y)), row("(c3prgf)", T("primary scalar, deformed"), E("c3prgf", Ey#{"j" => K}), bz:vertex(primary, K, Y)),
                   row("(Cinf)", T("primary scalar, infinite size"), E("Cinf", Ei), infinite(K, Z0)), row("(Cinff)", T("the same in p, J2"), E("Cinff", Ei), infinite(K, Z0)),
                   row("(cginf)", T("the same, deformed"), E("cginf", Ei), infinite(K, Zg))] end || K <- [1, 2, 3]],
    bz:table(Id, "More three-point correlators of giant magnons with finite size", J);

run("1108.3812" = Id, Dir) ->
    F = bz:load(Dir, Id), E = fun(N, X) -> ev(maps:get(N, F), X) end, X = und(), X1 = one(), Y = dfm(), Dq = f({43, 10}), C = f({2, 5}),
    Q = fun(M) -> M#{"Delta_1" => Dq, "Delta_2" => Dq, "Delta_3" => Dq, "q_1" => s(1, element(3, X)), "q_2" => s(1, m(sq(element(1, X)), element(3, X)))} end,
    En = Q(env(X)), Eo = Q(env(X1)), Ey = Q(env(Y)), {Cp, Cm, _} = bz:roots(X),
    J = [fun() -> [row("(Lgm)", "Lagrangian on the solution, chi=2/5", E("Lgm", En#{"chi" => C}), lag(X, C)), row("(Lf)", "deformed Lagrangian, chi=2/5", E("Lf", Ey#{"chi" => C}), lag(Y, C)),
                   row("(3eqs)", "chi_p chi_m", E("prod", En), m(Cp, Cm)), row("(roots)", "chi_p", E("chi_p", En), Cp), row("(roots)", "chi_m", E("chi_m", En), Cm)] end] ++
        [fun() -> [row("p.6", io_lib:format("one spin, q=~b", [K]), E("one" ++ [$0 + K], Eo), bz:vertex(level, K, X1, Dq)),
                   row("p.7", io_lib:format("dyonic, q=~b", [K]), E("two" ++ [$0 + K], En), bz:vertex(level, K, X, Dq))] end || K <- [1, 2, 3]] ++
        [fun() -> [row("p.11", io_lib:format("deformed, q=~b", [K]), E("def" ++ [$0 + K], Ey), bz:vertex(level, K, Y, Dq))] end || K <- [1, 2]] ++
        [fun() -> [row("(c3df)", io_lib:format("general formula, q=~b", [K]), general(K, X, E("A", env(X)), E("B", env(X)), Dq), bz:vertex(level, K, X, Dq)),
                   row("(c3dgf)", io_lib:format("general formula, deformed, q=~b", [K]), general(K, Y, E("A", Ey), E("B", Ey), Dq), bz:vertex(level, K, Y, Dq))] end || K <- [1, 2, 3, 4]],
    bz:table(Id, "Three-point correlators: finite-size giant magnons and singlet scalar operators on higher string levels", J);

run("1212.3485" = Id, Dir) ->
    F = bz:load(Dir, Id), E = fun(N, X) -> ev(maps:get(N, F), X) end, X = und(), En = env(X), Dq = f({43, 10}),
    Odd = [fun() -> [row("(cprodd)", io_lib:format("primary scalar, j=~b, Legendre form", [2 * K + 1]), E("prodd", En#{"m" => K}), bz:vertex(primary, 2 * K + 1, X)),
                     row("(cdodd)", io_lib:format("dilaton, j=~b, Legendre form", [2 * K + 1]), E("dodd", En#{"m" => K}), bz:vertex(dilaton, 2 * K + 1, X))] end || K <- [0, 1, 2]],
    Dy = [fun() -> Y = bz:solve(eps(), P, J2), Ev = #{"p" => P, "calJ_2" => J2, "calJ_1" => element(2, bz:charges(Y))},
                   A = fun(N, V) -> ev(maps:get(N, F), Ev#{"epsilon" => V}) end, Co = fun(N) -> s(A(N, 1), A(N, 0)) end, Ns = case Kind of dilaton -> "d"; primary -> "pr" end ++ [$0 + K],
                   Mz = d(s(bz:vertex(Kind, K, Y), A(Ns, 0)), eps()), T = at(P, io_lib:format("~p j=~b, dyonic, coefficient of eps", [Kind, K])),
                   case Ns of "d1" -> [erow("p.12", T, Co(Ns), Mz, Co("d1fix"))]; _ -> [erow(case Kind of primary -> "(c" ++ [$0 + K] ++ "pr)"; _ -> "p.12-13" end, T, Co(Ns), Mz)] end
          end || {P, J2} <- points(), Kind <- [primary, dilaton], K <- [1, 2, 3, 4]],
    A2 = fun({pi2, N, D}) -> m(sq(bz:pi()), {N, D}); (Z) -> f(Z) end, {P0, _} = hd(points()), Sp = sn(d(P0, 2)),
    Az = [{pi2, 1, 4}, {16, 15}, {pi2, 1, 16}, {128, 315}, {pi2, 15, 512}, {1024, 27 * 25 * 7}, {pi2, 35, 2048}, {16384, 9 * 25 * 49 * 11}],
    Pr0 = [fun() -> Y = bz:solve(eps(), P0, f(0)), Jv = element(2, bz:charges(Y)),
                    [erow("(Cpr0)", at(P0, io_lib:format("primary j=~b, one spin, coefficient of eps", [K])),
                          case K of 2 -> m([{4, 3}, Jv, sq(Sp)]); _ -> m(A2(lists:nth(K - 2, Az)), ip(Sp, K + 1)) end, d(bz:vertex(primary, K, Y), eps()))] end || K <- lists:seq(2, 10)],
    B0 = [-4, 3, {22, 3}, 11, {72, 5}, {53, 3}, {146, 7}, 24],
    Di0 = [fun() -> Y = bz:solve(eps(), P0, f(0)), Jv = element(2, bz:charges(Y)), G1 = m([m(2, r(bz:pi())), r(bz:pi()), d(g({4 + K, 2}), g({5 + K, 2})), d(g({2 + K, 2}), g({3 + K, 2}))]),
                    Lead = m(G1, ip(Sp, K + 1)),
                    [erow("(av0)", at(P0, io_lib:format("dilaton j=~b, one spin, coefficient of eps", [K])),
                          m([G1, ip(Sp, K), {1, 16}, sum([m(lists:nth(K, B0), Sp), m(1 + 3 * K, sn(m({3, 2}, P0))), m([2 * (K + 1), a(1, cs(P0)), Jv])])]),
                          d(s(bz:vertex(dilaton, K, Y), Lead), eps()))] end || K <- lists:seq(1, 8)],
    Lev = [fun() -> Y = bz:solve(eps(), P, f(0)), Jv = element(2, bz:charges(Y)), S0 = sn(d(P, 2)), Aq = [f(lists:nth(K, L)) || L <- aq()], [Z0, Z1, Z2, Z3, Z4, Z5, Z6, Z7] = Aq, Cp = cs(P),
                    G0 = d(m(r(bz:pi()), d(g(d(Dq, 2)), g(d(a(1, Dq), 2)))), Z0), L0 = a(m(Z1, S0), m(Z2, Jv)),
                    C1 = sum([m(a(Z3, m(Z4, Cp)), S0), m(a(Z5, m(Z6, Cp)), Jv), d(m([Z7, a(1, Cp), sq(Jv)]), S0)]),
                    [erow("(vqe0)", at(P, io_lib:format("string level q=~b, coefficient of eps", [K])), C1, d(s(d(bz:vertex(level, K, Y, Dq), G0), L0), eps()), s(C1, m(Z2, delta(P, f(0), Jv))))]
           end || {P, _} <- points(), K <- lists:seq(1, 10)],
    bz:table(Id, "Leading finite-size effects on some three-point correlators in AdS5 x S5", Odd ++ Dy ++ Pr0 ++ Di0 ++ Lev);

run("1304.2139" = Id, Dir) ->
    F = bz:load(Dir, Id), E = fun(N, X) -> ev(maps:get(N, F), X) end, Dq = f({43, 10}),
    J = [fun() -> twisted_rows(E, T, Part, Dq) end || T <- twisted(), Part <- [params, primary, dilaton, levels, small]] ++
        [fun() -> {P, _} = hd(points()), Ep = f({1, 1000}), Y = bz:solve(Ep, P, f(0)), Ev = #{"p" => P, "calJ" => element(2, bz:charges(Y)), "epsilon" => 1},
                  [erow("(pr1u)", at(P, "undeformed j=1, C/eps^2 at eps=1/1000"), E("pr1u", Ev), d(bz:vertex(primary, 1, Y), sq(Ep)), f(0))] end],
    bz:table(Id, "Leading finite-size effects on some three-point correlators in TsT-deformed AdS5 x S5", J).

twisted_rows(E, {P, Ph, Gt}, Part, Dq) ->
    Y = {V, U, W, K, _} = bz:solve(eps(), P, Ph, Gt), Q = bz:charges(Y), Jv = element(2, Q), {Cp, Cm, Cn} = element(7, Q), Sp = sn(d(P, 2)), Le = lg(eps()),
    Co = fun(Z, L) -> d(s(Z, L), eps()) end, V0 = cs(d(P, 2)),
    E0 = (env(Y))#{"p" => P, "Phi" => Ph, "calJ" => Jv, "v_0" => V0, "K_1" => d(K, eps()), "chi_p0" => sq(Sp), "epsilon" => element(6, Q)},
    En = lists:foldl(fun(N, A) -> A#{N => E(N, A)} end, E0, ["v_1", "v_2", "u_1", "u_2", "chi_p1", "chi_p2", "chi_m1", "chi_n1", "W_1"]),
    L2 = fun(A, B) -> a(maps:get(A, En), m(maps:get(B, En), Le)) end, One = En#{"epsilon" => 1}, Nil = En#{"epsilon" => 0}, T = fun(X) -> at(P, X) end,
    case Part of
        params ->
            [erow("(0)", T("E - J1, coefficient of eps"), s(E("disp", One), E("disp", Nil)), Co(s(element(1, Q), Jv), m(2, Sp))), erow("(ekf)", T("K_1"), E("K1", En), d(K, eps())),
             erow("(uv)", T("v, coefficient of eps"), L2("v_1", "v_2"), Co(V, V0)), erow("(uv)", T("u, coefficient of eps"), L2("u_1", "u_2"), Co(U, 0)),
             erow("(chi)", T("chi_p, coefficient of eps"), L2("chi_p1", "chi_p2"), Co(Cp, sq(Sp))), erow("(chi)", T("chi_m1"), maps:get("chi_m1", En), d(Cm, eps())),
             erow("(chi)", T("chi_n1"), maps:get("chi_n1", En), d(Cn, eps())), erow("(chi)", T("W_1"), maps:get("W_1", En), Co(W, 1))];
        primary ->
            lists:append([begin M = d(bz:vertex(primary, I, Y), eps()), Ej = En#{"j" => I, "epsilon" => 1},
               [erow("(Cprf)", T(io_lib:format("primary j=~b, coefficient of eps", [I])), E("Cprf", Ej), M),
                erow("(Acoeffs)", T(io_lib:format("A_1 + A_2 log eps, j=~b", [I])), a(E("A1", Ej), m(E("A2", Ej), Le)), M)] end || I <- [3, 4, 5]]);
        dilaton ->
            [begin Ej = En#{"j" => I}, Z = fun(N) -> s(E(N, Ej#{"epsilon" => 1}), E(N, Ej#{"epsilon" => 0})) end,
                   erow("p.13", T(io_lib:format("dilaton j=~b, coefficient of eps", [I])), Z("dil"), Co(bz:vertex(dilaton, I, Y), E("dil", Ej#{"epsilon" => 0})), Z("dilfix")) end || I <- [1, 2, 3]];
        levels ->
            Lead = [none, {1, 8}, {1, 24}, {1, 120}, {1, 840}, {1, 2520}], A2 = [-8, -24, -120, -840, -2520], Sg = [1, -1, 1, -1, 1],  % the printed leading terms contain A2 J, over 8, -24, 120, ..
            [begin Nm = "q" ++ [$0 + I], Ed = En#{"Delta_" ++ [$0 + I] => Dq}, Gq = m(r(bz:pi()), d(g(d(Dq, 2)), g(d(a(1, Dq), 2)))),
                   C0 = E(Nm, Ed#{"epsilon" => 0}), C1 = s(E(Nm, Ed#{"epsilon" => 1}), C0),
                   Fix = s(C1, m([lists:nth(I, Sg), Gq, lists:nth(I + 1, Lead), lists:nth(I, A2), delta(P, Ph, Jv)])),
                   erow("p.14-15", T(io_lib:format("string level q=~b, coefficient of eps", [I])), C1, Co(bz:vertex(level, I, Y, Dq), C0), Fix) end || I <- [1, 2, 3, 4, 5]];
        small ->
            X2 = bz:vertex(primary, 2, Y), X1 = bz:vertex(primary, 1, Y), H = env(dfm()), R2 = bz:vertex(primary, 2, dfm()),
            [erow("(pr2f)", T("primary j=2, coefficient of eps"), E("pr2f", One), d(X2, eps())),
             row("(pr2)", "primary j=2, closed form", E("pr2", H), R2, E("pr2fix", H)),
             erow("(pr11)", T("primary j=1, over sqrt(eps)"), d(pr11(E, En, Ph), r(eps())), d(X1, r(eps())))]
    end.
%% (pr11): its two F1 have arguments near 1; F1(1/2,1/2,-b;1;1-e,1-c) = sqrt(1-n)/pi int chi^b/sqrt((1-chi)(chi-c)(chi-n)), n = (c-e)/(1-e)
pr11(_, En, Ph) ->
    #{"p" := P, "calJ" := J, "gammaT" := G, "epsilon" := Ep} = En, C = m([{1, 2}, a(1, cs(Ph)), Ep]), N = d(s(C, Ep), s(1, Ep)),
    H = fun(B) -> m(d(r(s(1, N)), bz:pi()), bz:chi_int({'^', {v, c}, B}, #{}, {f(1), C, N})) end, A = H({3, 2}), B = H({1, 2}), S = sn(d(P, 2)), Q = d(a(1, cs(P)), S), Cp = cs(P),
    m([{-1, 4}, sq(bz:pi()), sq(S), sum([m(8, A), m(-4, B), m(Ep, s(m(B, sum([1, n(m(cs(Ph), sum([9, m(2, Cp), m(J, Q)]))), m([4, G, S, sn(Ph)])])),
        m(A, sum([2, n(m([2, cs(Ph), sum([5, m(2, Cp), m(J, Q)])])), m([G, a(m(J, a(1, Cp)), m(4, S)), sn(Ph)])]))))])]).
%% one row with a correction for (exact1) of 1106.5656
row1(P, R, C) -> [row("(exact1)", "C3 of the dilaton, dyonic, deformed", P, R, C)].
%% (c3df), (c3dgf) of 1108.3812
general(Q, {V, U, W, _, _} = X, A, B, Dq) ->
    {Cp, Cm, Cn} = bz:roots(X), Ep = d(s(Cm, Cn), s(Cp, Cn)),
    H = fun(K) -> bz:appell({1, 2}, {1, 2}, -K, 1, s(1, Ep), s(1, d(Cm, Cp))) end,
    m([pw(bz:pi(), {3, 2}), d(g(d(Dq, 2)), g(d(a(1, Dq), 2))), ip(m(-2, A), Q), ip(s(1, sq(V)), 1 - Q), d(1, r(m([s(1, sq(U)), W, s(Cp, Cn)]))),
       sum([m([bz:binom(Q, K), ip(n(d(B, A)), K), ip(Cp, K), H(K)]) || K <- lists:seq(0, Q)])]).
%% primary scalar at eps = 0 from the vertex: chi from 0 to chi_p, chi = chi_p sin^2
infinite(J, {V, U, W, K, G} = X) ->
    D = s(1, sq(V)), Cp = d(s(D, sq(U)), s(1, sq(U))), {A, B} = bz:lagr(X), _ = {W, K, G},
    %% int dchi chi^(b - 1)/sqrt(Cp - chi) = Cp^(b - 1/2) B(b, 1/2)
    I = fun(Bt) -> m([d(D, r(s(1, sq(U)))), pw(Cp, s(Bt, {1, 2})), d(m(g(Bt), r(bz:pi())), g(a(Bt, {1, 2})))]) end, S = bz:sech(J, 1),
    a(m(s(m(2, bz:sech(J + 2, 1)), S), I({J, 2})), m(d(S, D), s(m(A, I({J, 2})), m(B, I({J + 2, 2}))))).
aq() -> [[8, 24, 60, 420, 2520, 27720, 180180, 180180, 3063060, 116396280], [16, -16, 152, -632, 7216, -55216, 559304, -420312, 10089896, -301915216],
         [-8, 24, -60, 420, -2520, 27720, -180180, 180180, -3063060, 116396280], [2, -66, 147, -2575, 13446, -272694, 1555993, -2484923, 37469109, -2088496586],
         [2, -10, 171, -1027, 15334, -144942, 1747825, -1523631, 41620821, -1396357874],
         [-5, 31, {-187, 2}, {1837, 2}, -6343, 86653, {-1256569, 2}, {3 * 490499, 2}, {-27342361, 2}, 587890603],
         [1, 13, {-97, 2}, {1207, 2}, -4453, 65863, {-986299, 2}, {3 * 400409, 2}, {-22747771, 2}, 500593393],
         [-1, 3, {-15, 2}, {105, 2}, -315, 3465, {-45045, 2}, {45045, 2}, {-765765, 2}, 14549535]].
