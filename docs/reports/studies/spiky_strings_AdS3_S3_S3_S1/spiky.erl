%% Rigid strings with N equal arcs on S^3 x S^1 in AdS3 x S^3 x S^3 x S^1, with NS-NS flux q: the closed solutions, their charges and their spikes,
%% and the formulas of section 4 of arXiv:2209.07379. x = r_2^2 = sin(beta)^2, xi = sigma + a tau, a = alpha_2 (alpha_1 = 1), D = 1 - a^2,
%% phi_2 = omega_2 tau + f_1(xi), phi_3 = omega_3 tau + f_2(xi), S^1 angle = nu tau + psi(xi), g = alpha/(1 - alpha), e = alpha omega_0^2:
%%   D f_1' = w_1/(1 - x) + A_1,  D f_2' = v_2/x + A_2,  D psi' = v + a nu,   A_1 = a omega_2 + q omega_3,  A_2 = a omega_3 + q omega_2
%%   x'^2 = 4 k (x_p - x)(x - x_m)(x - x_3),  k = (1 - q^2)(omega_2^2 - omega_3^2)/D^2,   x_3 =< 0 =< x_m =< x =< x_p =< 1
-module(spiky).
-export([run/1]).
-import(bz, [f/1, a/2, s/2, m/2, m/1, sum/1, d/2, r/1, n/1, sq/1, ip/2, sn/1, lg/1, row/4, row/5, erow/4]).
-define(AL, {16, 25}).
-define(G, {16, 9}).

run(Here) ->
    {ok, L} = file:consult(filename:join(Here, "formulas.config")), F = maps:from_list([{K, T} || {K, _, T} <- L]), E = fun(K, X) -> bz:ev(maps:get(K, F), X) end, Y = {f({1, 10}), f({3, 10}), f({-1, 20})},
    Ro = fun(Q, Nu) -> fun() -> general(Q, {3, 1, 0, 1}, Y, {1, 1}, -1, Nu) end end, Cu = fun(Q, Ns, X0, St, Nu) -> fun() -> cusp(Q, Ns, X0, St, Nu) end end,
    All = [{"A  q=0", Ro(0, solve)}, {"A  q=1/5", Ro({1, 5}, solve)}, {"A  q=3/5", Ro({3, 5}, solve)},
           {"B  q=0", Cu(0, {5, 1, 1}, {1, 10}, {{507, 1000}, {-38, 1000}}, {2, 5})}, {"B  q=1/5", Cu({1, 5}, {5, 1, 1}, {1, 10}, {{507, 1000}, {-38, 1000}}, {2, 5})},
           {"C  q=0", Cu(0, {3, 1, 0}, {1, 10}, {{813, 1000}, 0}, {2, 5})}, {"C  q=1/5", Cu({1, 5}, {3, 1, 0}, {1, 10}, {{813, 1000}, 0}, {2, 5})},
           {"D  q=0", Cu(0, {5, 1, 1}, {3, 10}, {{527, 10000}, {-735, 10000}}, {2, 5})}, {"D  q=1/5", Cu({1, 5}, {5, 1, 1}, {3, 10}, {{527, 10000}, {-735, 10000}}, {2, 5})},
           {"E  q=0", fun() -> projected(0) end}, {"E  q=1/5", fun() -> projected({1, 5}) end}],
    Id = "2209.07379",
    io:format("The closed strings: roots of the cubic, constants and charges (E, J_1, J_2, J in the units 2 pi T R^2)~n"),
    [begin So = Fn(), {X1, X2, X3} = maps:get(y, So), {M1, M2, M} = maps:get(ms, So), {Ec, J1, J2, J} = clo(So),
         io:format("~s: N=~b, windings ~b ~b ~b~n   x_m=~.8f x_p=~.8f x_3=~.8f a=~.8f omega_2=~.8f omega_3=~.8f nu=~.8f v=~.8f~n   E=~.8f J_1=~.8f J_2=~.8f J=~.8f~n",
                   [Nm, maps:get(n, So), M1, M2, M] ++ [bz:fl(V) || V <- [X1, X2, X3] ++ [maps:get(K, So) || K <- [a, o2, o3, nu, v]] ++ [Ec, J1, J2, J]]) end || {Nm, Fn} <- All],
    put(collect, true), [begin io:format("~n## ~ts~n", [T]), {rows, _, Rows} = bz:table(I, T, J), bz:print(I, Rows) end || {I, T, J} <- [
        {"motion", "The closed strings solve the equations of motion", [fun() -> motion(Nm, So()) end || {Nm, So} <- All]},
        {"charges", "Energy and angular momenta, elliptic integrals against quadrature", [fun() -> charges(Nm, So()) end || {Nm, So} <- All]},
        {"spikes", "Spikes", [fun() -> spikes(Nm, So()) end || {Nm, So} <- All]},
        {"paper", "Section 4 of 2209.07379 on string A, q = 0", [fun() -> paper(Id, E, (Ro(0, solve))()) end]},
        {"krt", "Comparison with hep-th/0607044 and with the giant magnon", [fun() -> krt(E, (Cu(0, {5, 1, 1}, {1, 10}, {{507, 1000}, {-38, 1000}}, 0))()) end] ++ [fun() -> magnon(Q, O3) end || {Q, O3} <- [{0, {3, 10}}, {{1, 5}, {3, 10}}, {{3, 5}, {-1, 5}}]]}]],
    ok.

h() -> pq_mp:ldexp({mp, 1, 0}, -110).
df(H, X) -> d(s(H(a(X, h())), H(s(X, h()))), m(2, h())).
%%% shape: averages over an arc of 1/(1 - x) and 1/x, K, k, and W_1 = w_1/D, V_2 = v_2/D without their signs
shape(N, {Xm, Xp, X3}) ->
    M1 = d(s(Xm, X3), s(Xp, X3)), De = s(Xp, Xm), K = bz:el_kc(M1), I1 = d(bz:el_pic(n(d(De, s(1, Xp))), M1), m(s(1, Xp), K)),
    I2 = case bz:zero(Xm) of true -> f(0); false -> d(bz:el_pic(d(De, Xp), M1), m(Xp, K)) end, Kk = d(sq(d(m(N, K), bz:pi())), s(Xp, X3)),
    #{k => Kk, bigk => K, m1 => M1, i1 => I1, i2 => I2, w => r(m([Kk, s(1, Xp), s(1, Xm), s(1, X3)])), v2 => r(n(m([Kk, Xp, Xm, X3])))}.
%% the string with the roots Y and the windings M1, M2 (of f_1, f_2) and M of the S^1; Sg: signs of w_1, v_2; Sa: sign of a.
%% At given Y and windings, A_1/D and A_2/D do not depend on q, and a^2 = q^2 + (1 - q^2) a_0^2
general(Q, {N, M1, M2, M}, {Xm, Xp, X3} = Y, {S1, S2}, Sa, Nu0) ->
    #{k := K, i1 := I1, i2 := I2, w := Wa, v2 := Va} = Sh = shape(N, Y), W = m(S1, Wa), V = m(S2, Va), P1 = s(M1, m(W, I1)), P2 = s(M2, m(V, I2)), A02 = d(s(sq(P1), sq(P2)), K),
    A = m(Sa, r(a(sq(Q), m(s(1, sq(Q)), A02)))), D = s(1, sq(A)), De = s(sq(A), sq(Q)), [A1, A2, W1, V2] = [m(D, X) || X <- [P1, P2, W, V]], O2 = d(s(m(A, A1), m(Q, A2)), De), O3 = d(s(m(A, A2), m(Q, A1)), De),
    %% e and nu: the x^2 coefficient of the cubic and the second Virasoro constraint
    B = sum([m([sq(D), K, s(1, sum([Xm, Xp, X3]))]), m(D, sq(O2)), sq(A1), m([2, W1, A1]), m([2, V2, A2])]),
    Nu = case Nu0 of solve -> d(s(n(sum([d(m(A, B), D), m(O2, W1), m(O3, V2), m([Q, O2, O3])])), m([A, ?G, M, M, D])), m([?G, M, D])); _ -> f(Nu0) end,
    Ee = d(sum([B, m([D, ?G, sq(Nu)]), m([?G, sq(m(M, D))])]), D),
    maps:merge(Sh, #{q => f(Q), n => N, ms => {M1, M2, M}, y => Y, a => A, a02 => A02, d => D, a1 => A1, a2 => A2, w1 => W1, vt => V2, o2 => O2, o3 => O3, nu => Nu, v => s(m(M, D), m(A, Nu)), e => Ee}).
%% spikes at x_0: w_1 = -A_1 (1 - x_0), v_2 = -A_2 x_0, no winding on the S^1. The unknowns are the other two roots, {Z, X3}
cusp(Q, {N, M1, M2}, X0, {Z0, X30}, Nu) ->
    Rt = fun(Z, X3) -> case bz:fl(s(Z, X0)) > 0 of true -> {f(X0), Z, X3}; false -> {Z, f(X0), X3} end end,
    G1 = fun(Z, X3) -> #{i1 := I1, w := W} = shape(N, Rt(Z, X3)), P = d(M1, s(1, m(s(1, X0), I1))), s(sq(W), sq(m(P, s(1, X0)))) end,
    G2 = fun(Z, X3) -> #{i2 := I2, v2 := V} = shape(N, Rt(Z, X3)), P = d(M2, s(1, m(X0, I2))), s(sq(V), sq(m(P, X0))) end,
    [Z, X3] = case M2 of 0 -> bz:newton(fun([U]) -> [G1(U, f(0))] end, [f(Z0)], 20) ++ [f(0)]; _ -> bz:newton(fun([U, T]) -> [G1(U, T), G2(U, T)] end, [f(Z0), f(X30)], 20) end,
    #{i1 := I1, i2 := I2} = shape(N, Rt(Z, X3)), Sg = fun(X) -> case bz:fl(X) > 0 of true -> -1; false -> 1 end end,
    (general(Q, {N, M1, M2, 0}, Rt(Z, X3), {Sg(d(M1, s(1, m(s(1, X0), I1)))), case M2 of 0 -> 1; _ -> Sg(d(M2, s(1, m(X0, I2)))) end}, -1, Nu))#{x0 => f(X0)}.

%% winding 1 on the S^1 and f_1' = 0 at x_m = 1/10: a spike in the projection to S^2, (beta_1, phi_2), only
projected(Q) ->
    G = fun(Z) -> #{i1 := I1, w := W} = shape(3, {f({1, 10}), Z, f({-1, 20})}), s(sq(W), sq(d({9, 10}, s(1, m({9, 10}, I1))))) end, [Z] = bz:newton(fun([U]) -> [G(U)] end, [f({8, 10})], 20),
    #{i1 := I1} = shape(3, {f({1, 10}), Z, f({-1, 20})}), S1 = case bz:fl(s(1, m({9, 10}, I1))) > 0 of true -> -1; false -> 1 end,
    (general(Q, {3, 1, 0, 1}, {f({1, 10}), Z, f({-1, 20})}, {S1, 1}, -1, solve))#{xp => f({1, 10})}.

%%% the motion: x(xi) by Jacobi's sn, the phases' derivatives by their first integrals
x(#{y := {Xm, Xp, X3}, k := K, m1 := M1}, Xi) -> S = bz:fn(jsn, [m(Xi, r(m(K, s(Xp, X3)))), s(1, M1)]), s(Xp, m(s(Xp, Xm), sq(S))).
fp(#{w1 := W, vt := V, a1 := A1, a2 := A2, d := D, nu := Nu, v := Vs, a := A}, X) -> {d(a(d(W, s(1, X)), A1), D), d(a(case bz:zero(V) of true -> f(0); false -> d(V, X) end, A2), D), d(a(Vs, m(A, Nu)), D)}.
%% the Lagrangian on S^3 x S^1 for the rigid ansatz, G (T T - S S)/2 + B(phi_2, phi_3)(..), B = q sin(beta)^2; radius^2 taken out
lagr(#{a := A, o2 := O2, o3 := O3, nu := Nu, q := Q}, Be, Bp, {F1, F2, Ps}) ->
    X = sq(sn(Be)), T = fun(O, F) -> s(sq(a(O, m(A, F))), sq(F)) end,
    a(d(sum([m(s(sq(A), 1), sq(Bp)), m(s(1, X), T(O2, F1)), m(X, T(O3, F2)), m(?G, T(Nu, Ps))]), 2), m([Q, X, s(m(O2, F2), m(O3, F1))])).
motion(Nm, #{a := A, o2 := O2, o3 := O3, nu := Nu, e := Ee, n := N, ms := {M1, M2, M}} = So) ->
    Be = fun(Xi) -> bz:as(r(x(So, Xi))) end, Bp = fun(Xi) -> df(Be, Xi) end, Fs = fun(Xi) -> fp(So, x(So, Xi)) end, X0 = {3, 20}, T = fun(L) -> Nm ++ "  " ++ L end,
    Pd = fun(I, Xi) -> F0 = Fs(Xi), df(fun(Z) -> lagr(So, Be(Xi), Bp(Xi), setelement(I, F0, a(element(I, F0), Z))) end, f(0)) end,
    El = s(df(fun(Xi) -> df(fun(Z) -> lagr(So, Be(Xi), a(Bp(Xi), Z), Fs(Xi)) end, f(0)) end, X0), df(fun(Z) -> lagr(So, a(Be(X0), Z), Bp(X0), Fs(X0)) end, f(0))),
    {F1, F2, Ps} = Fs(X0), X = x(So, X0), Gs = [{s(1, X), O2, F1}, {X, O3, F2}, {?G, Nu, Ps}], B2 = sq(Bp(X0)),
    V1 = a(m(a(1, sq(A)), B2), sum([m(G, a(sq(a(O, m(A, F))), sq(F))) || {G, O, F} <- Gs])), V2 = a(m(A, B2), sum([m([G, F, a(O, m(A, F))]) || {G, O, F} <- Gs])),
    P = arc(So, 1), [I1, I2] = [arc(So, {'+', {'/', {v, u}, Z}, {v, w}}, Env) || {Z, Env} <- phases(So)],
    [row("", T("equation of beta_1 (= 0)"), El, f(0)), row("", T("equation of phi_2 (= 0)"), df(fun(Xi) -> Pd(1, Xi) end, X0), f(0)), row("", T("equation of phi_3 (= 0)"), df(fun(Xi) -> Pd(2, Xi) end, X0), f(0)),
     row("", T("first Virasoro constraint: e"), V1, Ee), row("", T("second Virasoro constraint (= 0)"), V2, f(0)), row("", T("closed: N arcs have the length 2 pi"), m(N, P), m(2, bz:pi())),
     row("", T("winding of phi_2"), d(m(N, I1), m(2, bz:pi())), f(M1)), row("", T("winding of phi_3"), d(m(N, I2), m(2, bz:pi())), f(M2)), row("", T("winding on S1"), Ps, f(M))].
phases(#{w1 := W, vt := V, a1 := A1, a2 := A2, d := D}) -> [{{'-', 1, {v, x}}, #{u => d(W, D), w => d(A1, D)}}, {case bz:zero(V) of true -> 1; false -> {v, x} end, #{u => d(V, D), w => d(A2, D)}}].
%% int dxi F(x) over one arc, by quadrature: x = x_p - (x_p - x_m) sin(p)^2
arc(So, F) -> arc(So, F, #{}).
arc(#{y := {Xm, Xp, X3}, k := K}, F, Env) ->
    S = {f, sin, [{v, p}]}, T = {'let', x, {'-', {v, xp}, {'*', {v, de}, {'*', S, S}}}, {'/', F, {f, sqrt, [{'*', {v, kk}, {'-', {v, x}, {v, xt}}}]}}},
    m(2, bz:q(T, p, Env#{xp => Xp, de => s(Xp, Xm), kk => K, xt => X3}, 0, d(bz:pi(), 2), [])).
%%% charges in the units of the paper, E = omega_0, J_i = (..)/alpha, J = (..)/(1 - alpha), times 2 pi T R^2; <x> = x_3 + (x_p - x_3) E/K
clo(#{y := {_, Xp, X3}, m1 := M1, bigk := K} = So) ->
    #{a := A, d := D, o2 := O2, o3 := O3, w1 := W, vt := V, a1 := A1, a2 := A2, q := Q, nu := Nu, v := Vs, e := Ee, i1 := I1} = So, Av = a(X3, d(m(s(Xp, X3), bz:el_ec(M1)), K)), Bv = s(1, Av),
    %% p_1 = (1 - x)(omega_2 + a f_1') + q x f_2',  p_2 = x (omega_3 + a f_2') - q x f_1'
    J1 = a(m(O2, Bv), d(sum([m([A, W]), m([A, A1, Bv]), m([Q, V]), m([Q, A2, Av])]), D)), J2 = a(m(O3, Av), d(sum([m(A, V), m([A, A2, Av]), n(m([Q, W, s(I1, 1)])), n(m([Q, A1, Av]))]), D)),
    {r(d(Ee, ?AL)), d(J1, ?AL), d(J2, ?AL), d(a(Nu, d(m(A, a(Vs, m(A, Nu))), D)), s(1, ?AL))}.
charges(Nm, #{n := N, a := A, q := Q, o2 := O2, o3 := O3} = So) ->
    {_, J1, J2, _} = clo(So), [{Z1, #{u := U1, w := U2}}, {Z2, #{u := U3, w := U4}}] = phases(So), T = fun(L) -> Nm ++ "  " ++ L end, X = {v, x},
    F1 = {'+', {'/', {v, u1}, Z1}, {v, u2}}, F2 = {'+', {'/', {v, u3}, Z2}, {v, u4}}, Env = #{u1 => U1, u2 => U2, u3 => U3, u4 => U4, a => A, q => Q, ot => O2, oh => O3},
    P1 = {'+', {'*', {'-', 1, X}, {'+', {v, ot}, {'*', {v, a}, F1}}}, {'*', {'*', {v, q}, X}, F2}}, P2 = {'-', {'*', X, {'+', {v, oh}, {'*', {v, a}, F2}}}, {'*', {'*', {v, q}, X}, F1}},
    I = fun(P) -> d(m(N, arc(So, P, Env)), m([2, bz:pi(), ?AL])) end,
    [row("", T("J_1"), J1, I(P1)), row("", T("J_2"), J2, I(P2)), row("", T("k = (1 - q^2)(omega_2^2 - omega_3^2)/D^2"), d(m(s(1, sq(Q)), s(sq(O2), sq(O3))), sq(s(1, sq(A)))), maps:get(k, So))].

%%% at the turning points: phi_2' and |X_sigma|^2; beta - beta_0 as a power of phi_2 - phi_2(0) along the string at fixed time
spikes(Nm, #{y := {Xm, Xp, _}, k := K, d := D, o2 := O2, o3 := O3, nu := Nu, e := Ee} = So) ->
    T = fun(L) -> Nm ++ "  " ++ L end, V2 = fun(X) -> {F1, F2, Ps} = fp(So, X), sum([m(s(1, X), sq(F1)), m(X, sq(F2)), m(?G, sq(Ps))]) end, Xs = maps:get(x0, So, Xm),
    %% x near the turning point Xs: x = Xs + c xi^2; dphi_2 = f_1' dxi. The exponent from two distances
    Pw = fun() ->
        {_, Xo} = case bz:zero(s(Xs, Xm)) of true -> {1, Xp}; false -> {-1, Xm} end, X3 = element(3, maps:get(y, So)), C = n(m([K, s(Xs, Xo), s(Xs, X3)])),
        Ph = fun(Z) -> bz:q({'+', {'/', {v, u}, {'-', 1, {'+', {v, x0}, {'*', {v, c}, {'*', {v, t}, {v, t}}}}}}, {v, w}}, t, (element(2, hd(phases(So))))#{x0 => Xs, c => C}, 0, Z, []) end,
        [Z1, Z2] = [pq_mp:ldexp({mp, 1, 0}, -J) || J <- [30, 31]], d(m(2, lg(2)), lg(d(Ph(Z1), Ph(Z2)))) end,
    #{a := A, w1 := W1} = So,
    case maps:is_key(xp, So) of
        true -> [row("", T("projection: phi_2' at x_m (= 0)"), element(1, fp(So, Xm)), f(0)), row("", T("|X_sigma|^2 at x_m by the S1 and phi_3, > 0.01"), case bz:fl(V2(Xm)) > 0.01 of true -> f(1); false -> f(0) end, f(1)),
                 erow("", T("projection: beta - beta_0 ~ (phi - phi_0)^k, k"), Pw(), f({2, 3}))] ++
                [row("2209.07379", T("p. 19: y_2 = -a omega_2/(2 v_1 + a omega_2)"), n(d(m(A, O2), a(m(2, W1), m(A, O2)))), d(1, s(1, m(2, Xm)))) || bz:zero(maps:get(q, So))];
        false -> spikes1(So, T, V2, Xs, Pw) end.
spikes1(#{y := {Xm, Xp, _}, d := D, o2 := O2, o3 := O3, nu := Nu, e := Ee} = So, T, V2, Xs, Pw) ->
    case maps:is_key(x0, So) of
        true -> [row("", T("spike: |X_sigma|^2 at x_0 (= 0)"), V2(Xs), f(0)), row("", T("spike: speed^2 of the point; light: e"), sum([m(s(1, Xs), sq(O2)), m(Xs, sq(O3)), m(?G, sq(Nu))]), Ee),
                 erow("", T("spike: beta - beta_0 ~ (phi - phi_0)^k, k"), Pw(), f({2, 3})),
                 row("", T("spike at the lower (+1) or upper (-1) end of x; sign of D"), case bz:zero(s(Xs, Xm)) of true -> f(1); false -> f(-1) end, case bz:fl(D) > 0 of true -> f(1); false -> f(-1) end)];
        false -> [row("", T("round: least |X_sigma|^2 at the two ends > 0"), case bz:fl(V2(Xm)) > 0.01 andalso bz:fl(V2(Xp)) > 0.01 of true -> f(1); false -> f(0) end, f(1)), erow("", T("round: beta - beta_0 ~ (phi - phi_0)^k, k"), Pw(), f(2))]
    end.

%%% section 4 of 2209.07379: y = 1/(1 - 2 x), 0 < y_1 =< 1 =< y_2 =< y =< y_3 here
paper(Id, E0, #{y := {Xm, Xp, X3}, a := A, d := D, o2 := O2, o3 := O3, w1 := V1, vt := V2, nu := Nu, v := V, e := Ee, n := N} = So) ->
    Yy = fun(X) -> d(1, s(1, m(2, X))) end, [Y1, Y2, Y3] = [Yy(X) || X <- [X3, Xm, Xp]], Ro = fun(K, X) -> row(Id, K, E0(Id ++ " " ++ element(1, X), element(2, X)), element(3, X)) end, _ = Ro,
    Z0 = #{"alpha" => f(?AL), "alpha_1" => f(1), "alpha_2" => A, "omega_2" => O2, "omega_3" => O3, "omega_0" => r(d(Ee, ?AL)), "nu" => Nu, "v" => V, "v_1" => V1, "v_2" => V2, "y_1" => Y1, "y_2" => Y2, "y_3" => Y3, "n" => f(N), "m" => f(1)},
    E = fun(K, X) -> E0(Id ++ " " ++ K, X) end, Aa = d(s(sq(O3), sq(O2)), m([Y1, Y2, Y3])), Y0 = Yy({1, 5}), Fl = fun(K, X) -> s(m(2, E(K, X#{"v_1" => f(0), "v_2" => f(0), "v" => f(0)})), E(K, X)) end,
    %% F_1 .. F_6 by quadrature, y = y_2 + (y_3 - y_2) sin(p)^2
    S = {f, sin, [{v, p}]}, Y = {v, y}, Fi = fun(H) -> bz:q({'let', y, {'+', {v, y2}, {'*', {v, dy}, {'*', S, S}}}, {'/', {'*', 2, H}, {f, sqrt, [{'*', Y, {'-', Y, {v, y1}}}]}}}, p, #{y1 => Y1, y2 => Y2, dy => s(Y3, Y2)}, 0, d(bz:pi(), 2), []) end,
    Fv = [F1, _, _, _, F5, F6] = [Fi(H) || H <- [1, {'/', {'-', 1, Y}, Y}, {'/', {'+', 1, Y}, Y}, Y, {'/', Y, {'+', 1, Y}}, {'/', Y, {'-', 1, Y}}]],
    %% the elliptic integrals of the appendix, k^2 = -Mu < 0
    Mu = d(m(Y1, s(Y3, Y2)), m(Y3, s(Y2, Y1))), Dl = {f, sqrt, [{'+', 1, {'*', {v, mu}, {'*', S, S}}}]}, El = fun(H, Nn) -> bz:q(H, p, #{mu => Mu, nn => Nn}, 0, d(bz:pi(), 2), []) end,
    Zk = Z0#{"KK" => El({'/', 1, Dl}, f(0)), "EE" => El(Dl, f(0))}, Pp = fun(K) -> El({'/', 1, {'*', Dl, {'-', 1, {'*', {v, nn}, {'*', S, S}}}}}, E(K, Z0)) end,
    Z = maps:merge(Z0#{"a" => Aa}, maps:from_list(lists:zip(["Fa", "Fb", "Fc", "Fd", "Fe", "Ff"], Fv))), Ra = r(m(-2, Aa)), {Ec, J1, J2, J} = clo(So), Pn = fun(X, C) -> d(m([X, C, bz:pi()]), N) end,
    Py = m([Aa, s(Y0, Y1), s(Y0, Y2), s(Y0, Y3)]), F1p = fp(So, {1, 5}), Bx = m([2, r(s(m(4, {1, 5}), m(4, {1, 25}))), f({1, 2})]), Xp2 = m([4, d(m(s(sq(O2), sq(O3)), 1), sq(D)), s(Xp, {1, 5}), s({1, 5}, Xm), s({1, 5}, X3)]),
    [row(Id, "(4.27) P(y) = a (y - y_1)(y - y_2)(y - y_3), y = 5/3", E("Py", Z0#{"y" => Y0}), Py, Fl("Py", Z0#{"y" => Y0})), row(Id, "(4.29) a by the constants", E("ay", Z0), Aa, Fl("ay", Z0)),
     row(Id, "(4.31) y_1 by y_2 and y_3", E("y1", Z0), Y1, E("y1", Z0#{"v" => f(0), "nu" => r(a(sq(Nu), sq(V)))})), row(Id, "(4.32) v_2^2 by the roots", E("v22", Z0), sq(V2), n(E("v22", Z0))), row(Id, "(4.32) v_1^2 by the roots", E("v12", Z0), sq(V1), n(E("v12", Z0))),
     row(Id, "(4.33) length of the string", E("per", Z), m(2, bz:pi())), row(Id, "(4.34) winding m on S1", E("m", Z), f(1)), row(Id, "(4.35) second Virasoro constraint", E("vir", Z), n(m(A, Ee))), row(Id, "(4.36) no winding of phi_3 (= 0)", E("m2", Z), f(0)),
     row(Id, "(4.37) J_1", E("J1", Z), Pn(J1, ?AL)), row(Id, "(4.37) J_2; corrected: factor F_1 in the first term", E("J2", Z), Pn(J2, ?AL), s(m(d(m(V2, A), Ra), F1), d(m(O3, lists:nth(2, Fv)), m(2, Ra)))), row(Id, "(4.37) E", E("E", Z), Pn(Ec, 1)), row(Id, "(4.37) J", E("J", Z), Pn(J, s(1, ?AL))),
     row(Id, "(4.39) angle phi_2 of half an arc", E("dphi", Z), d(bz:pi(), N)), row(Id, "(4.42) slope d beta/d phi_2 at y = 5/3", E("slope", Z#{"y" => Y0, "Pp" => Py}), d(d(r(Xp2), Bx), element(1, F1p)), m(E("slope", Z#{"y" => Y0, "Pp" => r(Py)}), Y0)),
     %% (1 - y_1)(1 - y_2)(y_3 - 1) < 0: the printed m is imaginary; its square, by y_3 -> 2 - y_3
     begin M43 = E("m43", Z#{"y_3" => s(2, Y3)}), row(Id, "(4.43) m^2; corrected: y_2 - 1, + term with v", n(sq(M43)), f(1), sq(a(M43, d(m([V, N, F1]), m(bz:pi(), Ra))))) end] ++
    [row(Id, "(5." ++ Eq ++ ") F_" ++ [I], E([$F, I], Zk), lists:nth(I - $0, Fv)) || {Eq, I} <- [{"2", $1}, {"2", $2}, {"2", $3}]] ++
    [row(Id, "(5." ++ Eq ++ ") F_" ++ [I], m(E([$F, I], Zk), Pp([$F, I, $n])), R) || {Eq, I, R} <- [{"6", $4, lists:nth(4, Fv)}, {"7", $5, F5}, {"8", $6, F6}]].

%%% hep-th/0607044, section 2: C_a = v_a, beta/alpha = a, kappa^2 = e, two of its three planes; without motion on the S^1
krt(E0, #{a := A, d := D, o2 := O2, o3 := O3, w1 := C1, vt := C2, e := Ee, k := K, y := {Xm, Xp, X3}} = So) ->
    Id = "th/0607044", X = f({1, 5}), Z = #{"alpha" => f(1), "beta" => A, "C_1" => C1, "omega_1" => O2, "r_1" => r(s(1, X))}, Xq = m([4, K, s(Xp, X), s(X, Xm), s(X, X3)]), R2 = d(Xq, m([4, X, s(1, X)])),          % r_1'^2 + r_2'^2
    H = sum([m(D, R2), d(a(d(sq(C1), s(1, X)), d(sq(C2), X)), D), d(a(m(sq(O2), s(1, X)), m(sq(O3), X)), D)]), De = s(sq(O2), sq(O3)), {Ec, J1, J2, _} = clo(So), Wr = m(sq(D), R2),
    F1 = sum([s(1, X), d(Wr, De), d(sq(a(m(C1, r(d(X, s(1, X)))), m(C2, r(d(s(1, X), X))))), De)]), F2 = s(X, a(d(Wr, De), d(sq(a(m(C1, r(d(X, s(1, X)))), m(C2, r(d(s(1, X), X))))), De))),
    [row(Id, "sec. 2: mu_1' of string B", E0("hep-th_0607044 mu", Z), element(1, fp(So, X))), row(Id, "sec. 2: sum omega_a C_a + beta kappa^2 (= 0)", sum([m(O2, C1), m(O3, C2), m(A, Ee)]), f(0)),
     row(Id, "sec. 2: H of string B", H, m(Ee, E0("hep-th_0607044 H", Z))), row(Id, "sec. 2: kappa^2 by C_a and F_a", sum([m(sq(O2), F1), m(sq(O3), F2), sq(C1), sq(C2), m([-2, C1, C2])]), m(a(1, sq(A)), Ee)),
     row(Id, "sec. 2: E by J_a/omega_a", d(m(d(sum([1, m(A, a(d(C1, O2), d(C2, O3)))]), D), Ec), r(d(Ee, ?AL))), m(?AL, a(d(J1, O2), d(J2, O3))))].
%% infinite arcs (the orientation of the flux is opposite to 1311.1794: J_2 + q p): x_3 = x_m = 0 and a spike at the equator x = 0; omega_2 = 1, a = -1/2; tension 1. x = x_p (1 - w^2), dxi = dw/(c (1 - w^2)), c^2 = k x_p
magnon(Q, O3) ->
    A = f({-1, 2}), D = s(1, sq(A)), A1 = a(A, m(Q, O3)), A2 = a(m(A, O3), Q), De = m(D, s(1, sq(O3))), K = d(m(s(1, sq(Q)), s(1, sq(O3))), sq(D)), Xp = d(s(De, sq(A2)), sum([De, sq(A1), n(sq(A2))])), C = r(m(K, Xp)),
    Env = #{xp => Xp, q => f(Q), a => A, o => f(O3), au => d(A1, D), av => d(A2, D)}, W = {v, w}, X = {'*', {v, xp}, {'-', 1, {'*', W, W}}}, U = {'/', {v, xp}, {'-', 1, X}}, F1 = {'-', 0, {'*', {v, au}, U}},     % f_1'/(1 - w^2)
    I = fun(T) -> d(bz:q(T, w, Env, -1, 1, []), C) end, P = I(F1), Fx = {'*', {'-', 1, {'*', W, W}}, F1}, Om = {'+', {v, o}, {'*', {v, a}, {v, av}}},
    Ej = I({'-', {v, xp}, {'+', {'*', {'*', {'-', 1, X}, {v, a}}, F1}, {'*', {'*', {v, q}, {v, xp}}, {v, av}}}}), J2 = I({'-', {'*', {v, xp}, Om}, {'*', {'*', {v, q}, {v, xp}}, Fx}}), T = fun(L) -> io_lib:format("q=~.1f, omega_3=~.1f: ~s", [bz:fl(f(Q)), bz:fl(f(O3)), L]) end,
    Dis = r(a(sq(a(J2, m(Q, P))), m([4, s(1, sq(Q)), sq(sn(d(P, 2)))]))),
    [row("1311.1794", T("infinite arcs: E - J_1 of one arc"), Ej, Dis)].
