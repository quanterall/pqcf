%% Classical strings and the string/field theory duality: hep-th/0307113 (ansatzes for tau) and hep-th/0308087 (ansatzes for sigma). The general part is compared by strings_b.erl,
%% in the generic background; here are the examples. Reference: the Lagrangian of Polyakov at constant gamma^mn on two tangent vectors, in the metrics of the examples:
%% momenta and equations of motion by differences, velocities from the constraints.
-module(duality).
-export([ids/0, run/2]).
-import(bz, [f/1, a/2, s/2, m/2, m/1, sum/1, d/2, r/1, n/1, sq/1, ev/2, row/4, row/5]).
-import(m2_branes, [add/2, sc/2, e/2, df/1, half/1, mg/1]).
-import(probe_strings, [nth/2]).
ids() -> ["hep-th/0307113", "hep-th/0308087"].
%% rows of strings_b.erl whose formulas are not in the paper
skip("hep-th/0307113") -> ["B_01, Y^mu = 0", "reduced Lagrangian, Y^mu = 0", "B_01, Y^mu /= 0", "reduced Lagrangian, Y^mu /= 0"];
skip("hep-th/0308087") -> ["reduced Lagrangian, Z^mu = 0", "reduced Lagrangian, Z^mu /= 0"].
gone("hep-th/0307113") -> ["B01", "Lred", "gB01", "gLred"]; gone("hep-th/0308087") -> ["sLred", "zLred"].
run(Id, Dir) ->
    T = bz:load(Dir, [case C of $/ -> $_; _ -> C end || C <- Id]), E = fun(K, N) -> ev(maps:get(K, T), N) end,
    Eb = fun(K, N) -> case lists:member(K, gone(Id)) of true -> f(1); false -> E(K, N) end end,
    General = [fun() -> [setelement(1, R, case element(1, R) of "S.2" -> "S." ++ Sec; X -> X end) || R <- lists:flatten([F(Eb)]), not lists:member(element(2, R), skip(Id))] end || {Sec, F} <- general(Id)],
    bz:table(Id, "Classical string solutions and the string/field theory duality", General ++ [fun() -> F(E) end || F <- examples(Id)]).
general("hep-th/0307113") -> [{"2", fun strings_b:general/1}, {"2", fun strings_b:tau0/1}, {"2", fun strings_b:tau0s/1}, {"3", fun strings_b:tau1/1}, {"3", fun strings_b:tau1s/1}];
general("hep-th/0308087") -> [{"2", fun strings_b:general/1}, {"2", fun strings_b:sig0/1}, {"2", fun strings_b:sig0s/1}, {"3", fun strings_b:sig1/1}, {"3", fun strings_b:sig1s/1}, {"A", fun strings_b:stab/1}].
examples("hep-th/0307113") -> [fun dem/1, fun circ/1, fun circ2/1, fun osc/1]; examples("hep-th/0308087") -> [fun ee/1, fun spin/1, fun ads3/1, fun ads3n/1, fun hole/1, fun holes/1, fun spins/1, fun charges/1].

%%% L for a diagonal metric G and a 2-form B(X0, X1); Pr = {gamma^00, gamma^01, gamma^11, T, k}, k = T sqrt(-gamma)
dot(G, X, Y) -> sum([m([A, B, C]) || {A, B, C} <- lists:zip3(G, X, Y)]).
lag(G, B, X0, X1, {A, Bb, C, T, K}) -> a(m([{-1, 2}, K, sum([m(A, dot(G, X0, X0)), m([2, Bb, dot(G, X0, X1)]), m(C, dot(G, X1, X1))])]), m(T, B(X0, X1))).
no() -> fun(_, _) -> f(0) end.
mom(0, G, B, X0, X1, Pr) -> [half(fun(Q) -> lag(G, B, add(X0, sc(Q, e(I, length(G)))), X1, Pr) end) || I <- lists:seq(1, length(G))];
mom(1, G, B, X0, X1, Pr) -> [half(fun(Q) -> lag(G, B, X0, add(X1, sc(Q, e(I, length(G)))), Pr) end) || I <- lists:seq(1, length(G))].
sg({A, B, C, _, _}) -> d(1, r(s(sq(B), m(A, C)))).
kk(A, B, C, T) -> P = {A, B, C, T, 0}, {A, B, C, T, m(T, sg(P))}.
kl(Lz, L1, T) -> {f(-1), L1, s(sq(m([2, Lz, T])), sq(L1)), T, d(1, m(2, Lz))}.            % the parametrisation by lambda
par({A, B, C, T, _} = P) -> #{"gaa" => A, "gab" => B, "gbb" => C, "T" => T, "sg" => sg(P)}.
hyp(X) -> E = ev({f, exp, [{v, "x"}]}, #{"x" => X}), {d(a(E, d(1, E)), 2), d(s(E, d(1, E)), 2)}.
sico(X) -> {ev({f, sin, [{v, "x"}]}, #{"x" => X}), ev({f, cos, [{v, "x"}]}, #{"x" => X})}.
pi() -> ev(pi, #{}).

%%% the equation of motion for a diagonal metric: any g_ab, U, A_a of y^1, y^2
bg([P, Q]) -> [sum([2, m({1, 3}, P), m([{1, 5}, P, Q])]), sum([3, m({1, 4}, Q), m([{2, 7}, P, P])]), sum([m({1, 2}, P), m({1, 6}, sq(Q))]), a(m({1, 3}, sq(P)), m(P, Q)), s(m(P, sq(Q)), m({2, 5}, Q))].
dvals(V, W) ->
    Y = [f({3, 7}), f({5, 9})], [V1, V2] = V, Dy = fun(K) -> df(fun(H) -> nth(K, bg(add(Y, sc(H, e(1, 2))))) end) end, At = fun(H) -> add(Y, add(sc(H, V), sc(d(sq(H), 2), W))) end,
    Lg = fun(Z, [P, Q]) -> [A, B, U, C, D] = bg(Z), sum([d(sum([m(A, sq(P)), m(B, sq(Q)), U]), 2), m(C, P), m(D, Q)]) end, Pm = fun(H) -> half(fun(K) -> Lg(At(H), add(add(V, sc(H, W)), sc(K, e(1, 2)))) end) end,
    {#{"dgy" => df(fun(H) -> m(hd(bg(At(H))), a(V1, m(H, hd(W)))) end), "dga" => Dy(1), "dgb" => Dy(2), "dUa" => Dy(3), "cu" => s(Dy(5), df(fun(H) -> nth(4, bg(add(Y, sc(H, e(2, 2))))) end)), "ya" => V1, "yb" => V2}, s(df(Pm), df(fun(H) -> Lg(add(Y, sc(H, e(1, 2))), V) end))}.
dem(E) -> {N, El} = dvals([f({3, 5}), f({-4, 7})], [f({5, 6}), f({1, 8})]), [row("(dem)", "equation of motion for a diagonal metric", E("dem", N), El)].
ee(E) -> {N, El} = dvals([f({3, 5}), f(0)], [f({5, 6}), f(0)]), [row("(ee1)", "equation of motion for one coordinate", s(E("eel", N), E("eer", N)), El)].

%%% hep-th/0307113: pulsating strings. t, rho, phi or t, rho, theta_1, psi_1
rr() -> f({5, 4}). al() -> f({2, 7}). wm() -> f({3, 2}).
base() -> #{"R" => rr(), "al" => al(), "la" => d(sq(sq(rr())), sq(al())), "m" => wm()}.
ten() -> d(1, m([2, pi(), al()])).
g1(Rh) -> {C, S} = hyp(Rh), sc(sq(rr()), [n(sq(C)), f(1), sq(S)]).
g2(Rh, Tx) -> {C, _} = hyp(Rh), {S, _} = sico(Tx), sc(sq(rr()), [n(sq(C)), f(1), f(1), sq(S)]).
%% the velocity number I (all others are given), from gamma^00 G_00 = gamma^11 G_11
fromcon(I, G, X0, X1, {A, _, C, _, _}) -> r(d(s(d(m(C, dot(G, X1, X1)), A), dot(G, X0, X0)), nth(I, G))).
ng(G, X0, X1) -> m([-2, pi(), ten(), r(s(sq(dot(G, X0, X1)), m(dot(G, X0, X0), dot(G, X1, X1))))]).
en(G, X0, X1, Pr) -> m([-2, pi(), hd(mom(0, G, no(), X0, X1, Pr))]).
prs() -> [kk(f({-3, 2}), f(0), f({7, 6}), ten()), kk(f(-1), f(0), f(1), ten())].
circ(E) ->
    Rh = f({1, 2}), G = g1(Rh), X1 = [f(0), f(0), wm()], [P1, P2] = prs(), X0 = fun(Pr) -> [f(1), fromcon(2, G, [f(1), f(0), f(0)], X1, Pr), f(0)] end, U = [f(1), f({2, 5}), f(0)],
    N = fun(Pr) -> mg([base(), par(Pr), #{"rh" => Rh, "rd" => {2, 5}, "E" => en(G, X0(Pr), X1, Pr)}]) end, N1 = N(P1), V = fun(Pr) -> d(1, nth(2, X0(Pr))) end,
    %% T = 0: gamma^00 = -1, gamma^11 = -(lambda^1)^2, k = 1/(2 lambda^0)
    Lz = f({2, 3}), Lo = f(4), P0 = {f(-1), f(0), f(-16), f(0), d(1, m(2, Lz))}, Tz = E("p1T", mg([base(), #{"rh" => Rh, "lo" => Lo}])), Ez = en(G, X0(P0), X1, P0),
    [row("S.4", "circular string: G_00", E("p1G00", N1#{"rd" => f({2, 5})}), dot(G, U, U)), row("S.4", "circular string: G_11", E("p1G11", N1), dot(G, X1, X1)), row("S.4", "circular string: Nambu-Goto Lagrangian", E("p1S", N1#{"rd" => f({2, 5})}), ng(G, U, X1)),
     row("S.4", "circular string: E by R and T", E("p1Ea", N1), en(G, U, X1, P1)), row("S.4", "circular string: E by the coupling", E("p1E", N1), en(G, U, X1, P1)),
     row("S.4", "circular string, t = tau: dE/drho on the solution", f(0), df(fun(H) -> en(g1(a(Rh, H)), U, X1, P1) end)),
     row("S.4", "circular string: dtau/drho", E("p1t", N1), V(P1)), row("S.4", "circular string: dtau/drho, conformal gauge", E("p1c", N(P2)), V(P2)), row("S.4", "circular string: dtau/drho for T = 0", Tz, V(P0), d(1, r(a(d(1, sq(Tz)), d(m([2, Lz, Ez]), m(pi(), sq(rr())))))))].
circ2(E) ->
    Rh = f({1, 2}), Tx = f({4, 5}), G = g2(Rh, Tx), X1 = [f(0), f(0), f(0), wm()], [P1 = {A, _, _, _, K} | _] = prs(), Td = f({2, 5}), U = [f(1), f({1, 3}), Td, f(0)], Z = [f(1), f(0), f(0), f(0)],
    N = mg([base(), par(P1), #{"rh" => Rh, "tx" => Tx, "rd" => f({1, 3}), "td" => Td}]), Xr = nth(1, [fromcon(2, G, Z, X1, P1)]), Xt = fromcon(3, G, Z, X1, P1), Ro = fromcon(2, G, [f(1), f(0), Td, f(0)], X1, P1), X = [f(1), Ro, Td, f(0)], Ne = N#{"E" => en(G, X, X1, P1)},
    {C, _} = hyp(Rh), D2 = a(sq(Ro), sq(C)), Dt = E("p2d", Ne#{"d" => r(D2)}), Dd = s(Dt, D2), Nd = Ne#{"d" => r(D2), "dt" => Dd},
    Ac = fun(I) -> d(df(fun(H) -> lag(case I of 2 -> g2(a(Rh, H), Tx); 3 -> g2(Rh, a(Tx, H)) end, no(), X, X1, P1) end), n(m([K, A, nth(I, G)]))) end,
    [row("S.4", "string on S^5: G_00", E("p2G00", N), dot(G, U, U)), row("S.4", "string on S^5: G_11", E("p2G11", N), dot(G, X1, X1)), row("S.4", "string on S^5: Nambu-Goto Lagrangian", E("p2S", N), ng(G, U, X1)),
     row("S.4", "string on S^5: dtau/drho at fixed theta_1", E("p2r", N#{"E" => en(G, Z, X1, P1)}), d(1, Xr)), row("S.4", "string on S^5: dtau/dtheta_1 at fixed rho", E("p2t", N#{"E" => en(G, Z, X1, P1)}), d(1, Xt)),
     row("S.4", "string on S^5: (dtheta_1/dtau)^2", E("p2y", Nd), sq(Td)), row("S.4", "string on S^5: equation of motion of rho", d(df(fun(H) -> E("p2x", Nd#{"rh" => a(Rh, H)}) end), 2), Ac(2)),
     row("S.4", "string on S^5: equation of motion of theta_1", d(df(fun(H) -> E("p2y", Nd#{"tx" => a(Tx, H)}) end), 2), Ac(3)), row("S.4", "string on S^5, t = tau: dE/drho on the solution", f(0), df(fun(H) -> en(g2(a(Rh, H), Tx), U, X1, P1) end))].
%% t(tau): the upper sign is a negative drho/dtau
osc(E) ->
    Rh = f({1, 2}), G = g1(Rh), X1 = [f(0), f(0), wm()], [P1 | _] = prs(), Ud = f({9, 7}), Rd = fromcon(2, G, [Ud, f(0), f(0)], X1, P1), X0 = [Ud, Rd, f(0)], N = mg([base(), par(P1), #{"rh" => Rh, "rd" => Rd, "ud" => Ud, "E" => en(G, X0, X1, P1)}]), U = [Ud, f({2, 5}), f(0)],
    Lz = f({2, 3}), P0 = {f(-1), f(0), f(0), f(0), d(1, m(2, Lz))}, Rz = fromcon(2, G, [Ud, f(0), f(0)], X1, P0), Nz = mg([base(), #{"rh" => Rh, "lz" => Lz, "E" => en(G, [Ud, Rz, f(0)], X1, P0)}]),
    Eq = fun(H) -> R1 = a(Rh, H), G1 = g1(R1), Q = m(-2, m(pi(), hd(mom(0, G1, no(), [f(1), f(0), f(0)], X1, P1)))), V = d(en(G, X0, X1, P1), Q), sq(fromcon(2, G1, [V, f(0), f(0)], X1, P1)) end, {A, K} = {element(1, P1), element(5, P1)},
    [row("S.4", "oscillating string: G_00", E("p3G00", N#{"rd" => f({2, 5})}), dot(G, U, U)), row("S.4", "oscillating string: G_11", E("p3G11", N), dot(G, X1, X1)), row("S.4", "oscillating string: Nambu-Goto Lagrangian", E("p3S", N#{"rd" => f({2, 5})}), ng(G, U, X1)), row("S.4", "oscillating string: E", E("p3E", N), en(G, X0, X1, P1)),
     row("S.4", "oscillating string: equation of motion of rho", d(df(fun(H) -> d(1, sq(E("p3t", N#{"rh" => a(Rh, H)}))) end), 2), d(df(fun(H) -> lag(g1(a(Rh, H)), no(), X0, X1, P1) end), n(m([K, A, nth(2, G)])))), row("S.4", "oscillating string: (drho/dtau)^2 at another rho", d(1, sq(E("p3t", N#{"rh" => f({3, 7})}))), Eq(s(f({3, 7}), Rh))),
     row("S.4", "oscillating string: dtau/drho", E("p3t", N), n(d(1, Rd))), row("S.4", "oscillating string: dX^0/drho", E("p3X", N), n(d(Ud, Rd))), row("S.4", "oscillating string: dtau/drho for T = 0", E("p3T", Nz), d(1, Rz)), row("S.4", "oscillating string: dX^0/drho for T = 0", E("p3Y", Nz), n(d(Ud, Rz)))].

%%% hep-th/0308087, the spinning string: t = e tau, phi = e omega tau, rho(sigma)
sigcon(I, G, X0, X1, {A, _, C, _, _}) -> r(d(s(d(m(A, dot(G, X0, X0)), C), dot(G, X1, X1)), nth(I, G))).
spin(E) ->
    Rh = f({1, 2}), G = g1(Rh), T = f({3, 8}), P1 = kk(f({-3, 2}), f(0), f({7, 6}), T), Ec = f({4, 3}), F = fun(Om, Pr) -> X0 = [Ec, f(0), m(Ec, Om)], Z = sigcon(2, G, X0, [f(0), f(0), f(0)], Pr), {Z, mom(0, G, no(), X0, [f(0), Z, f(0)], Pr)} end,
    N = mg([par(P1), #{"R" => rr(), "rh" => Rh, "e" => Ec, "ec" => Ec, "omega" => f({3, 2})}]), {Z1, [Q0, _, Q2]} = F(f({3, 2}), P1), Lz = f({2, 3}), Lo = f({3, 10}), {Z0, [N0, _, N2]} = F(f({5, 2}), {f(-1), f(0), n(sq(Lo)), f(0), d(1, m(2, Lz))}), Nz = N#{"lz" => Lz, "lo" => Lo, "omega" => f({5, 2})},
    [row("S.4", "spinning string: P_0", E("q1P0", N), Q0), row("S.4", "spinning string: P_2", E("q1P2", N), Q2), row("(ce1)", "spinning string: density of E", E("q1E", N), n(Q0)), row("(cs1)", "spinning string: density of S", E("q1S", N), Q2), row("(ece1)", "spinning string: (drho/dsigma)^2", E("q1r", N), sq(Z1)), row("(esdf)", "spinning string: dsigma/drho", E("q1s", N), d(1, Z1)),
     row("S.4", "spinning string, T = 0: density of E", E("q1ET", Nz), n(N0)), row("S.4", "spinning string, T = 0: density of S", E("q1ST", Nz), N2), row("S.4", "spinning string, T = 0: dsigma/drho", E("q1sT", Nz), d(1, Z0))].
%%% the string in AdS3 with b_t,phi = R^2 r^2
g3(R) -> sc(sq(rr()), [n(a(1, sq(R))), d(1, a(1, sq(R))), sq(R)]).
b3(R) -> fun([A, _, B], [C, _, D]) -> m([sq(rr()), sq(R), s(m(A, D), m(B, C))]) end.
%% X1 with the momenta Q (given for the isometric coordinates Is), the coordinate J from the constraint
xs(Is, J, G, B, X0, V1, Q, {_, _, C, _, K} = Pr) -> M = mom(1, G, B, X0, V1, Pr), X1 = lists:foldl(fun({I, P}, X) -> add(X, sc(d(s(P, nth(I, M)), n(m([K, C, nth(I, G)]))), e(I, length(G)))) end, V1, lists:zip(Is, Q)), add(X1, sc(sigcon(J, G, X0, X1, Pr), e(J, length(G)))).
ze(K) -> lists:duplicate(K, f(0)).
ads3(E) ->
    R = f({3, 5}), Q2 = sq(rr()), T = f({3, 8}), Pr = {_, _, _, _, _} = kk(f({-3, 2}), f({2, 5}), f({7, 6}), T), [C1, K1, K2] = [f(1), f({5, 4}), f({3, 4})], C2 = d(m(C1, K1), K2), X0 = [C1, f(0), C2], G = g3(R), B = b3(R), Ps = [Pa, Pc] = [n(m([T, Q2, K1])), m([T, Q2, K2])],
    X1 = [Qt, Qr, Qp] = xs([1, 3], 2, G, B, X0, ze(3), Ps, Pr), [M0, _, M2] = mom(0, G, B, X0, X1, Pr), Np = mg([par(Pr), #{"R" => rr(), "r" => R, "c_1" => C1, "c_2" => C2, "k_1" => K1, "k_2" => K2, "qt" => Qt, "qr" => Qr, "qp" => Qp, "Pa" => Pa, "Pc" => Pc}]), N = Np#{"alpha" => E("q2a", Np), "beta" => E("q2b", Np), "so" => d(1, Qr)},
    V = [f({1, 5}), f({2, 3}), f({-2, 7})], [V0, Vr, V2] = V, Nv = N#{"qt" => V0, "qr" => Vr, "qp" => V2}, [O0, _, O2] = mom(0, G, B, X0, V, Pr), [S0, _, S2] = mom(1, G, B, X0, V, Pr),
    [row("(ae2)", "AdS3: Lagrangian", E("q2S", Nv), lag(G, B, X0, V, Pr)), row("(ce2)", "AdS3: density of E", E("q2E", Nv), n(O0)), row("(cs2)", "AdS3: density of S", E("q2J", Nv), O2), row("S.4", "AdS3: cP_0", E("q2P0", Nv), S0), row("S.4", "AdS3: cP_2", E("q2P2", Nv), S2),
     row("(fot)", "AdS3: dt/dsigma", E("q2t", N), Qt), row("(fot)", "AdS3: dphi/dsigma", E("q2p", N), Qp), row("(cc2)", "AdS3: second constraint with c_1 k_1 = c_2 k_2", f(0), a(m(element(2, Pr), dot(G, X0, X0)), m(element(3, Pr), dot(G, X0, X1)))), row("(ece2)", "AdS3: (dr/dsigma)^2", E("q2r", N), sq(Qr)),
     row("S.4", "AdS3: dsigma/dr, the integrand", E("q2i", N), d(1, Qr)), row("S.4", "AdS3: dsigma/dr, by the arcsine", df(fun(H) -> E("q2as", N#{"r" => a(R, H)}) end), d(1, Qr)), row("(isr)", "AdS3: r^2(sigma) at sigma(r)", E("q2rs", N#{"ss" => E("q2as", N)}), sq(R)),
     row("S.4", "AdS3: dt/dr at fixed tau", E("q2X0", N), d(Qt, Qr)), row("S.4", "AdS3: dphi/dr at fixed tau", E("q2X2", N), d(Qp, Qr)), row("S.4", "AdS3: P_0 by the constants", E("q2p0", N), M0), row("S.4", "AdS3: P_2 by the constants", E("q2p2", N), M2),
     row("(se2)", "AdS3: E/(2 pi), at one sigma", E("q2Ei", N), n(M0)), row("(ss2)", "AdS3: S/(2 pi), at one sigma", E("q2Ji", N), M2)].
ads3n(E) ->
    R = f({3, 5}), [Lz, Lo, C1, Pa, Pc] = [f({2, 3}), f({3, 10}), f(1), f({5, 4}), f({1, 2})], C2 = n(d(m(C1, Pa), Pc)), Pr = kl(Lz, Lo, f(0)), X0 = [C1, f(0), C2], G = g3(R), X1 = [Qt, Qr, Qp] = xs([1, 3], 2, G, no(), X0, ze(3), [Pa, Pc], Pr), _ = X1,
    N = #{"R" => rr(), "r" => R, "lz" => Lz, "lo" => Lo, "c_1" => C1, "Pa" => Pa, "Pc" => Pc, "so" => d(1, Qr)},
    [row("S.4", "AdS3, T = 0: dsigma/dr, the integrand", E("q3i", N), d(1, Qr)), row("S.4", "AdS3, T = 0: dsigma/dr, by the root", df(fun(H) -> E("q3s", N#{"r" => a(R, H)}) end), d(1, Qr)), row("S.4", "AdS3, T = 0: r^2(sigma) at sigma(r)", E("q3r", N#{"ss" => E("q3s", N)}), sq(R)),
     row("S.4", "AdS3, T = 0: dt/dr at fixed tau", E("q3X0", N), d(Qt, Qr)), row("S.4", "AdS3, T = 0: dphi/dr at fixed tau", E("q3X2", N), d(Qp, Qr)), row("S.4", "AdS3, T = 0: dt/dsigma", E("q3Y0", N), Qt), row("S.4", "AdS3, T = 0: dphi/dsigma", E("q3Y2", N), Qp)].

%%% the AdS5 black hole: t, r, theta, phi_1, phi_2
bm() -> f({1, 3}).
g5(R, Tx) -> {S, C} = sico(Tx), F = s(a(1, sq(d(R, rr()))), d(bm(), sq(R))), [n(F), d(1, F), sq(R), sq(m(R, S)), sq(m(R, C))].
hp() -> {f({3, 2}), f(1), kk(f({-3, 2}), f({2, 5}), f({7, 6}), f(1)), f(2), [f({1, 5}), f({1, 3}), f({1, 4})]}.
hole(E) ->
    {R, Tx, Pr = {_, Gb, Gc, T, _}, La, Ps = [Pa, Pd, Pe]} = hp(), Lc = f({2, 7}), N0 = mg([par(Pr), #{"R" => rr(), "M" => bm(), "r" => R, "tx" => Tx, "Lza" => La, "Lzc" => Lc, "Pa" => Pa, "Pd" => Pd, "Pe" => Pe}]), Ld = E("L4", N0), X0 = [La, f(0), f(0), Lc, Ld], G = g5(R, Tx), N = N0#{"Lzd" => Ld, "Dr" => E("Dr", N0)},
    V = [f({1, 5}), f({2, 3}), f({1, 4}), f({-2, 7}), f({3, 8})], [O0, _, _, O3, O4] = mom(0, G, no(), X0, V, Pr), Nv = N#{"qa" => hd(V), "qd" => nth(4, V), "qe" => nth(5, V)},
    Cg = fun(P, X) -> L = d(m(Gb, P), Gc), a(L, d(s(X, L), Gc)) end,                    % the second term divided by gamma^11
    Dd = f({-13, 10}), Rp = r(n(d(Dd, m(nth(2, G), nth(3, G))))), X1 = xs([1, 4, 5], 3, G, no(), X0, [f(0), Rp, f(0), f(0), f(0)], Ps, Pr), [M0, _, _, M3, M4] = mom(0, G, no(), X0, X1, Pr),
    [row("S.4", "black hole: density of E", E("bE", Nv), n(O0)), row("(cs31)", "black hole: density of S_1", E("bS1", Nv), O3), row("S.4", "black hole: density of S_2", E("bS2", Nv), O4),
     row("S.4", "black hole: E by the constants, at one sigma", E("cE", N), n(M0), Cg(n(Pa), E("cE", N))), row("S.4", "black hole: S_1 by the constants, at one sigma", E("cS1", N), M3, Cg(Pd, E("cS1", N))), row("S.4", "black hole: S_2 by the constants, at one sigma", E("cS2", N), M4, Cg(Pe, E("cS2", N))),
     row("S.4", "black hole: E by S_1 and S_2, at one sigma", E("cc", N#{"S_1" => M3, "S_2" => M4}), n(M0), s(E("cc", N#{"S_1" => M3, "S_2" => M4}), m([d(m([T, La]), sg(Pr)), s(1, d(bm(), sq(R))), s(1, d(1, Gc))]))), row("(cc3)", "black hole: second constraint with this Lambda_0^4", f(0), a(m(Gb, dot(G, X0, X0)), m(Gc, dot(G, X0, X1)))),
     row("S.4", "black hole: (g_22 dtheta/dsigma)^2 for any D_2", a(Dd, E("ft", N)), sq(m(nth(3, G), nth(3, X1)))), row("(fir')", "black hole: (g_11 dr/dsigma)^2 for any D_2", E("fr", N#{"Dd" => Dd, "Gr" => nth(2, G), "Gt" => nth(3, G)}), sq(m(nth(2, G), Rp)))].
holes(E) ->
    {R, Tx, Pr = {_, _, Gc, _, K}, La, Ps = [Pa, Pd, Pe]} = hp(), N0 = mg([par(Pr), #{"R" => rr(), "M" => bm(), "r" => R, "tx" => Tx, "Lza" => La, "Pa" => Pa, "Pd" => Pd, "Pe" => Pe, "c" => f({7, 8})}]), Lc = E("L3c", N0), Ld = E("L4", N0#{"Lzc" => Lc}), Lf = n(m([d(Pa, Pe), s(1, d(Pd, a(Pd, Pe))), La])), X0 = [La, f(0), f(0), Lc, Ld],
    At = fun(Q) -> N1 = N0#{"r" => Q}, N2 = N1#{"Dr" => E("Dr", N1)}, G = g5(Q, Tx), D2 = E("D2", N2), {N2, G, m(n(d(nth(2, G), nth(3, G))), D2)} end, {N, G, F1} = At(R), Rp = d(r(F1), nth(2, G)), X1 = xs([1, 4, 5], 3, G, no(), X0, [f(0), Rp, f(0), f(0), f(0)], Ps, Pr), [Qa, _, Tp, Qd, Qe] = X1, F2 = E("F2", N),
    Ed = fun(I, H) -> case I of 2 -> g5(a(R, H), Tx); 3 -> g5(R, a(Tx, H)) end end, Fo = fun(I) -> d(df(fun(H) -> lag(Ed(I, H), no(), X0, X1, Pr) end), n(m(K, Gc))) end,     % d/dsigma (g x') for x = r, theta
    Po = fun(H) -> {_, Gh, Fh} = At(a(R, m(H, Rp))), _ = Gh, r(Fh) end, Pt = fun(H) -> r(E("F2", N#{"tx" => a(Tx, m(H, Tp))})) end, Lin = n(d(element(2, Pr), Gc)),
    [row("S.4", "black hole: Lambda_0^4 for the separation", E("L4c", N0), Ld, Lf), row("(d2r)", "black hole: equation of motion of r with this D_2", df(Po), Fo(2)), row("(fit')", "black hole: (g_22 dtheta/dsigma)^2", F2, sq(m(nth(3, G), Tp))), row("(fit')", "black hole: equation of motion of theta", df(Pt), Fo(3)),
     row("S.4", "black hole: dsigma/dr", E("sr", N#{"Fa" => F1}), d(1, Rp)), row("(orb)", "black hole: orbit, by r", E("o1", N#{"Fa" => F1}), d(1, m(sq(R), Rp))), row("(orb)", "black hole: orbit, by theta", E("o2", N#{"Fb" => F2}), d(1, m(sq(R), Tp))),
     row("S.4", "black hole: dt/dsigma", E("Y0", N), Qa), row("S.4", "black hole: dphi_1/dsigma", E("Y3", N), Qd), row("S.4", "black hole: dphi_2/dsigma", E("Y4", N), Qe, a(E("Y4", N), m(Lin, s(Lf, E("L4c", N0)))))].

%%% AdS5 x S^5 with theta = gamma = pi/4: t, rho, phi, varphi, psi, varphi_1, varphi_2, varphi_3
g8(Rh, Ps) -> {C, S} = hyp(Rh), {Sp, Cp} = sico(Ps), H = d(sq(S), 2), sc(sq(rr()), [n(sq(C)), f(1), H, H, f({1, 2}), d(sq(Cp), 2), d(sq(Sp), 2), f({1, 2})]).
spins(E) ->
    Rh = f({1, 2}), Ps = f({4, 5}), G = g8(Rh, Ps), T = f({3, 8}), Pr = {A, B, C, _, K} = kk(f({-3, 2}), f({2, 5}), f({7, 6}), T), Vz = [f(3), f({1, 2}), f({2, 3}), f({1, 5}), f({3, 7}), f({1, 4})], Vo = [f({1, 7}), f({2, 5}), f({-1, 3}), f({1, 6}), f({-2, 9}), f({3, 5})],
    Em = fun([Q0, Q2, Q3, Q5, Q6, Q7], X, Y) -> [Q0, X, Q2, Q3, Y, Q5, Q6, Q7] end, Z = f(0), X0 = Em(Vz, Z, Z), X = Em(Vo, f({1, 3}), f({-2, 5})), M = mom(0, G, no(), X0, X, Pr), N0 = mg([par(Pr), #{"R" => rr(), "rh" => Rh, "ps" => Ps}]), Lv = fun(I) -> N0#{"Lv" => a(m(A, nth(I, Vz)), m(B, nth(I, Vo)))} end,
    Xl = Em(Vo, Z, Z), Mo = mom(1, G, no(), X0, Xl, Pr), Cc = fun(I) -> P = nth(I, Vz), Q = nth(I, Vo), sum([m(A, sq(P)), m([2, B, P, Q]), m(C, sq(Q))]) end, Dc = f(3), N = mg([N0, #{"C" ++ [Q] => Cc(I) || {Q, I} <- lists:zip("abcefg", [1, 2, 3, 4, 5, 6])}, #{"d" => Dc, "LP" => sum([m(P, Q) || {P, Q} <- lists:zip(Xl, Mo)])}]),
    D4 = E("D4", N), F1 = E("F1", N#{"Dd" => D4}), Rp = d(r(F1), nth(2, G)), Pp = sigcon(5, G, X0, Em(Vo, Rp, Z), Pr), F4 = E("F4", N), _ = K,
    [row("(cmle)", "AdS5 x S^5: density of -E", E("sE", Lv(1)), hd(M)), row("(cmle)", "AdS5 x S^5: density of S_1", E("sS1", Lv(2)), nth(3, M)), row("(cmle)", "AdS5 x S^5: density of S_2", E("sS2", Lv(3)), nth(4, M)), row("(cmle)", "AdS5 x S^5: density of J_1", E("sJ1", Lv(4)), nth(6, M)), row("(cmle)", "AdS5 x S^5: density of J_2", E("sJ2", Lv(5)), nth(7, M)), row("(cmle)", "AdS5 x S^5: J_3", E("sJ3", Lv(6)), m([2, pi(), nth(8, M)])),
     row("(fial)", "AdS5 x S^5: (g_44 dpsi/dsigma)^2", F4, sq(m(nth(5, G), Pp))), row("S.4", "AdS5 x S^5: dsigma/drho", E("u1", N#{"Fa" => F1}), d(1, Rp)), row("S.4", "AdS5 x S^5: dsigma/dpsi", E("u4", N#{"Fb" => F4}), d(1, Pp)),
     row("S.4", "AdS5 x S^5: dcP_0/drho on the solution", Z, df(fun(H) -> hd(mom(1, g8(a(Rh, H), Ps), no(), X0, Xl, Pr)) end)), row("S.4", "AdS5 x S^5: dcP_5/dpsi on the solution", Z, df(fun(H) -> nth(6, mom(1, g8(Rh, a(Ps, H)), no(), X0, Xl, Pr)) end))].
charges(E) ->
    Ps = f({4, 5}), T = f({3, 8}), [Ua, Ub, Uc] = [f({2, 3}), f({-3, 5}), f({7, 4})], Om = f({5, 7}), {Sp, Cp} = sico(Ps), Rt = d(rr(), r(f(2))),
    W = fun(I, H, [O1, O2, O3]) -> {Am, U} = case I of _ when I < 3 -> {Cp, a(Ua, m(O1, H))}; _ when I < 5 -> {Sp, a(Ub, m(O2, H))}; _ -> {f(1), a(Uc, m(O3, H))} end, {Sn, Cn} = sico(U), m([Rt, Am, case I rem 2 of 1 -> Cn; 0 -> Sn end]) end,
    J = fun(I, K, O) -> D = fun(L) -> df(fun(H) -> W(L, H, O) end) end, m(T, s(m(W(I, f(0), O), D(K)), m(W(K, f(0), O), D(I)))) end, P = [Om, Om, Om], Q = [Om, n(Om), Om], N = #{"R" => rr(), "T" => T, "ps" => Ps, "omega" => Om, "ua" => Ua, "ub" => Ub, "uc" => Uc}, L = [f({2, 7}), f({3, 8}), f({-1, 6})], [L5, L6, L7] = L, Nl = N#{"Lze" => L5, "Lzf" => L6, "Lzg" => L7},
    Rr = fun(Lab, K, {I1, I2}, O, Z) -> row("S.4", "charge J_" ++ Lab, E(K, N), m(Z, J(I1, I2, O))) end,
    [row("S.4", "charge J_12", E("J12", Nl), J(1, 2, L)), row("S.4", "charge J_34", E("J34", Nl), J(3, 4, L)), row("S.4", "charge J_56", E("J56", Nl), m([2, pi(), J(5, 6, L)]))] ++
    [Rr("13, upper sign", "J13p", {1, 3}, P, 1), Rr("24, upper sign", "J13p", {2, 4}, P, 1), Rr("13, lower sign", "J13m", {1, 3}, Q, 1), Rr("24, lower sign", "J13m", {2, 4}, Q, -1), Rr("14, upper sign", "J14p", {1, 4}, P, 1), Rr("23, upper sign", "J14p", {2, 3}, P, -1), Rr("14, lower sign", "J14m", {1, 4}, Q, 1), Rr("23, lower sign", "J14m", {2, 3}, Q, 1),
     Rr("15", "J15", {1, 5}, P, 1), Rr("26", "J15", {2, 6}, P, 1), Rr("16", "J16", {1, 6}, P, 1), Rr("25", "J16", {2, 5}, P, -1), Rr("35, upper sign", "J35p", {3, 5}, P, 1), Rr("35, lower sign", "J35m", {3, 5}, Q, 1), Rr("46, upper sign", "J35p", {4, 6}, P, 1), Rr("46, lower sign", "J35m", {4, 6}, Q, -1),
     Rr("36, upper sign", "J36p", {3, 6}, P, 1), Rr("36, lower sign", "J36m", {3, 6}, Q, 1), Rr("45, upper sign", "J36p", {4, 5}, P, -1), Rr("45, lower sign", "J36m", {4, 5}, Q, 1)].
