#!/usr/bin/env escript
%% -*- erlang -*- coding: utf-8
%% The numbers of three papers on mesons in holographic models, recalculated with PQCF.
%%   rebar3 compile && escript comparison/holographic/mesons.escript soft | hard | fit | sakai
%% soft:  Karch, Katz, Son, Stephanov, hep-ph/0602229
%% hard:  Erlich, Katz, Son, Stephanov, hep-ph/0501128, with the quark mass and the pion's own equations
%% fit:   the same paper, the parameters fitted again
%% sakai: Sakai, Sugimoto, hep-th/0412141, with the scalar mesons, the couplings and the Skyrme constant
%% Eigenvalues by pq_ode, systems of equations with their integrals by pq_jet, single integrals by pq_mpk (Rust).
-mode(compile).
-define(P, 140).
-define(D, 14).                                   % digits of pq_jet

main([What]) ->
    ok = io:setopts([{encoding, unicode}]),
    Root = filename:join(filename:dirname(filename:absname(escript:script_name())), "../.."),
    [code:add_patha(D) || D <- filelib:wildcard(filename:join(Root, "_build/default/lib/*/ebin"))],
    case What of "soft" -> soft(); "hard" -> hard(); "fit" -> fit(); "sakai" -> sakai() end;
main(_) -> io:format("escript comparison/holographic/mesons.escript soft | hard | fit | sakai~n"), halt(1).

%%% helpers
n(X) when is_list(X) -> pq_mp:from_string(X, ?P);
n(X) -> pq_mp:from(X, ?P).
fl(X) -> pq_mp:to_float(n(X)).
rat(X) -> case n(X) of {mp, M, E} when E < 0 -> {rat, M, 1 bsl (-E)}; {mp, M, E} -> M bsl E end.
s(X) -> {sym, X}.
add(L) -> {add, L}.
mul(L) -> {mul, L}.
pow(A, B) -> {pow, A, B}.
jet(Rhs, X, Ys, X0, Y0, X1) -> {ok, R} = pq_jet:integrate(Rhs, X, Ys, X0, Y0, X1, #{digits => ?D}), R.
pmap(F, L) ->
    Me = self(),
    Rs = [begin R = make_ref(), spawn_link(fun() -> Me ! {R, F(X)} end), R end || X <- L],
    [receive {R, V} -> V end || R <- Rs].
row(Cells) -> io:format("| ~ts |~n", [lists:join(" | ", Cells)]).
head(T, Cells) -> io:format("~n## ~ts~n~n", [T]), row(Cells), row(["---" || _ <- Cells]).
f(X, D) -> io_lib:format("~.*f", [D, fl(X)]).

%%% hep-ph/0602229
soft() ->
    io:format("# The soft wall, arXiv:hep-ph/0602229~n"),
    Z = s(z),
    V = fun(S) -> add([pow(Z, 2), 2 * (S - 1), mul([{rat, 4 * S * S - 1, 4}, pow(Z, -2)])]) end,
    Spec = pmap(fun(S) -> {ok, E} = pq_ode:eigenvalues(V(S), z, #{right => {dirichlet, 9}, range => {1, 4 * (S + 3) + 2}, grid => 50, digits => 20}), {S, E} end, [1, 2, 3, 4, 5]),
    head("Squared masses, units of the dilaton's coefficient", ["spin S", "n", "calculated", "4(n + S)"]),
    [row([integer_to_list(S), integer_to_list(N), X, integer_to_list(4 * (N + S))]) || {S, E} <- Spec, {N, X} <- lists:zip(lists:seq(0, length(E) - 1), E)],
    %% v_n = z^2 (1 + ...) = exp(z^2/2) z^(1/2) phi, phi = z^(3/2) (1 + ...): v_n''(0) = 2 / sqrt(int phi^2)
    head("Decay constants of the rho mesons, g5^2 F^2", ["n", "calculated", "8(n + 1)", "g5^2 F^2 / m^2"]),
    [begin
         {ok, #{norm := I}} = pq_ode:frobenius_solution(V(1), z, 4 * (N + 1), #{b => 9, digits => 20}),
         F2 = pq_mp:divide(n(4), n(I), ?P), row([integer_to_list(N), pq_mp:to_string(F2, 15), integer_to_list(8 * (N + 1)), f(fl(F2) / (4 * (N + 1)), 6)])
     end || N <- [0, 1, 2, 3]],
    %% int dz (m^2 - V)^(-1/2) between the turning points, V = z^2 + 3/(4 z^2), z^2 = m^2/2 + a sin t
    head("Distance of the levels from the classical oscillation", ["m²", "integral", "π / integral, as printed", "2π / integral", "distance of the levels"]),
    [begin
         A2 = {E * E - 3, 4},
         T = {'let', a, {f, sqrt, [A2]}, {'let', w, {'+', {E, 2}, {'*', {v, a}, {f, sin, [{v, t}]}}},
              {'/', {'*', {v, a}, {f, cos, [{v, t}]}}, {'*', {'*', 2, {f, sqrt, [{v, w}]}},
                  {f, sqrt, [{'-', {'-', E, {v, w}}, {'/', {3, 4}, {v, w}}}]}}}}},
         H = pq_mp:ldexp(pq_mp:pi(?P), -1), I = case pq_mpk:integrate(T, t, #{}, pq_mp:neg(H), H, [], 100) of {mp, _, _} = Q -> Q; {ok, Q} -> Q; {Q, _} -> Q end,
         row([integer_to_list(E), f(I, 10), f(math:pi() / fl(I), 8), f(2 * math:pi() / fl(I), 8), "4"])
     end || E <- [4, 20, 100]].

%%% hep-ph/0501128: everything in units of z_m; Mu = m_q z_m, S3 = sigma z_m^3, g5^2 = 4 pi^2
g2() -> 4 * math:pi() * math:pi().
g2x() -> mul([4, {const, pi}, {const, pi}]).
%% integrated over x = ln u, where the solutions are smooth down to the smallest cutoff; e^x once as a state
h(Mu, S3) -> add([rat(Mu), mul([rat(S3), pow(s(u), 2)])]).
%% (A'/u)' = (g^2 h^2 - q^2) A / u from the wall (A = 1, A' = 0) to u = Eps: {A, A'/u, int A^2/u}
axial(Mu, S3, Q2, Eps) ->
    [_, A, Y, N] = jet([s(u), mul([pow(s(u), 2), s(y)]), mul([add([mul([g2x(), pow(h(Mu, S3), 2)]), mul([-1, rat(Q2)])]), s(a)]), pow(s(a), 2)],
                       x, [u, a, y, i], 0, [1, 1, 0, 0], math:log(Eps)),
    {fl(A), fl(Y), -fl(N)}.
%% the pion's equations for w = pi - phi, y = phi'/u: w' = u y (q^2/(g^2 h^2) - 1), y' = -g^2 h^2 w / u, with the
%% rho meson r beside them: {w, y, norm of the pion, norm of the rho, coupling integral}
pion(Mu, S3, Q2, Eps) ->
    U2 = pow(s(u), 2), H2 = pow(h(Mu, S3), 2), J = pq_mp:besselj_zero(0, 1, ?P), J2 = rat(pq_mp:mul(J, J, ?P)),
    Dens = add([mul([U2, pow(s(y), 2), pow(g2x(), -1)]), mul([H2, pow(s(w), 2)])]),
    [_, W, Y, _, _, Nr, Np, I] =
        jet([s(u), mul([U2, s(y), add([mul([rat(Q2), pow(mul([g2x(), H2]), -1)]), -1])]), mul([-1, g2x(), H2, s(w)]),
             mul([U2, s(q)]), mul([-1, J2, s(r)]), pow(s(r), 2), Dens, mul([s(r), Dens])],
            x, [u, w, y, r, q, nr, np, i], 0, [1, 1, 0, 1, 0, 0, 0, 0], math:log(Eps)),
    {fl(W), fl(Y), -fl(Np), -fl(Nr), -fl(I)}.
secant(F, X0, X1) -> secant(F, X0, F(X0), X1, F(X1), 0).
secant(_, _, _, X, F, K) when F == 0.0; K > 25 -> X;
secant(F, X0, F0, X1, F1, K) ->
    X2 = X1 - F1 * (X1 - X0) / (F1 - F0),
    case abs(X2 - X1) < 1.0e-11 * abs(X2) of true -> X2; false -> secant(F, X1, F1, X2, F(X2), K + 1) end.
fpi20(Mu, S3, Eps) -> {A, Y, _} = axial(Mu, S3, 0, Eps), math:sqrt(-Y / A / g2()).

%% all observables in MeV for z_m = 1/Zi, m_q = Mq, sigma = Sc^3; Cut in 1/MeV for eq. (20)
model(Zi, Mq, Sc, Cut) ->
    Mu = Mq / Zi, S3 = math:pow(Sc / Zi, 3), E0 = 1.0e-9, G = math:sqrt(g2()), J = fl(pq_mp:besselj_zero(0, 1, ?P)),
    [Ma, Pi, F20] = pmap(fun(F) -> F() end,
        [fun() ->
             Q = secant(fun(X) -> element(1, axial(Mu, S3, X, E0)) end, 17.0, 17.5), {_, Y, N} = axial(Mu, S3, Q, E0),
             {Zi * math:sqrt(Q), Zi * math:sqrt(abs(Y) / G / math:sqrt(N))} end,
         fun() ->
             Q0 = 2 * Mu * S3 / 0.08, Q = secant(fun(X) -> element(1, pion(Mu, S3, X, E0)) end, Q0, Q0 * 1.02), {_, Y, Np, Nr, I} = pion(Mu, S3, Q, E0),
             {Zi * math:sqrt(Q), Zi * abs(Y) / g2() / math:sqrt(Np), G * abs(I) / Np / math:sqrt(Nr)} end,
         fun() -> Zi * fpi20(Mu, S3, Cut * Zi) end]),
    {Ma1, Fa} = Ma, {Mpi, Fex, Gr} = Pi, J1 = fl(pq_mp:besselj(1, n(J), ?P)),
    #{m_pi => Mpi, m_rho => Zi * J, m_a1 => Ma1, f_pi => F20, f_ex => Fex, gor => math:sqrt(2 * Mq * Sc * Sc * Sc) / F20,
      f_rho => Zi * math:sqrt(J * math:sqrt(2) / J1 / G), f_a1 => Fa, g => Gr}.

obs() -> [{m_pi, "pion mass", 139.6, 139.6, 141, 2}, {m_rho, "ρ mass", 775.8, 775.8, 832, 2}, {m_a1, "a₁ mass", 1230, 1363, 1220, 1}, {f_pi, "f_π, eq. (20)", 92.4, 92.4, 84.0, 2},
          {f_rho, "F_ρ^(1/2)", 345, 329, 353, 1}, {f_a1, "F_a₁^(1/2)", 433, 486, 440, 1}, {g, "g_ρππ", 6.03, 4.48, 5.29, 3}].
rms(M, Keys, F) -> math:sqrt(lists:sum([math:pow(F(M, O) / element(3, O) - 1, 2) || O <- Keys]) / 4).
val(M, O) -> maps:get(element(1, O), M).

tables(T, Ta, Pa, Pb) ->
    [A, B] = pmap(fun([X, Y, Z]) -> model(X, Y, Z, 1.0e-10) end, [Pa, Pb]),
    head(T, ["observable", "measured", "A, paper", "A, calculated", "B, paper", "B, calculated"]),
    [row([Name, num(X), num(Ap), f(val(A, O), D), num(Bp), f(val(B, O), D)]) || {_, Name, X, Ap, Bp, D} = O <- obs()],
    head("Parameters in MeV and the rms error, " ++ Ta, ["model", "1/z_m", "m_q", "σ^(1/3)", "rms error, paper", "from the paper's table", "calculated"]),
    [row([M, f(X, 2), f(Y, 4), f(Z, 2), Pr, f(100 * rms(x, obs(), fun(_, O) -> element(I, O) end), 1) ++ " %", f(100 * rms(R, obs(), fun val/2), 1) ++ " %"])
     || {M, [X, Y, Z], Pr, I, R} <- [{"A", Pa, "15 %", 4, A}, {"B", Pb, "9 %", 5, B}]], {A, B}.

hard() ->
    io:format("# The hard wall, arXiv:hep-ph/0501128~n"),
    {A, B} = tables("Table II in MeV, with the printed parameters", "printed parameters", [323, 2.29, 327], [346, 2.3, 308]),
    head("The pion's decay constant in MeV", ["definition", "A", "B"]),
    Fp = fun(Mq, C) -> [f(Zi * fpi20((Mq * Q) / Zi, math:pow(Sc / Zi, 3), C * Zi), 3) || {Zi, Q, Sc} <- [{323, 2.29, 327}, {346, 2.3, 308}]] end,
    [row([T | R]) || {T, R} <- pmap(fun({T, Mq, C}) -> {T, Fp(Mq, C)} end,
        [{"eq. (20), no quark mass", 0.0, 1.0e-10}, {"eq. (20), cutoff 10⁻⁴ / MeV", 1, 1.0e-4}, {"eq. (20), cutoff 10⁻⁶ / MeV", 1, 1.0e-6}, {"eq. (20), cutoff 10⁻⁸ / MeV", 1, 1.0e-8},
         {"eq. (20), cutoff 10⁻¹⁰ / MeV", 1, 1.0e-10}, {"eq. (20), cutoff 10⁻¹² / MeV", 1, 1.0e-12}])],
    row(["pion's own equations, no cutoff", f(maps:get(f_ex, A), 3), f(maps:get(f_ex, B), 3)]), row(["paper", "92.4", "84.0"]),
    head("The pion mass in MeV", ["method", "A", "B"]),
    row(["pion's own equations", f(maps:get(m_pi, A), 3), f(maps:get(m_pi, B), 3)]),
    Gor = fun(F, Mq, Sc) -> f(math:sqrt(2 * Mq * Sc * Sc * Sc) / F, 3) end,
    row(["Gell-Mann-Oakes-Renner relation, f_π of eq. (20)", Gor(maps:get(f_pi, A), 2.29, 327), Gor(maps:get(f_pi, B), 2.3, 308)]),
    row(["the same, f_π of the pion's own equations", Gor(maps:get(f_ex, A), 2.29, 327), Gor(maps:get(f_ex, B), 2.3, 308)]), row(["paper", "139.6", "141"]).

%% the fits: A to the masses of the rho meson and the pion and f_pi, B to all seven observables with equal relative weights
fit() ->
    io:format("# The hard wall, arXiv:hep-ph/0501128: the two fits~n"),
    Res = fun([Zi, Mq, Sc]) -> M = model(Zi, Mq, Sc, 1.0e-10), [val(M, O) / element(3, O) - 1 || O <- obs()] end,
    Three = fun(X) -> [A, B, _, C | _] = Res(X), [A, B, C] end,
    [Pa, Pb] = pmap(fun(F) -> F() end, [fun() -> newton(Three, [323.0, 2.29, 327.0], 3) end, fun() -> newton(Res, [346.0, 2.3, 308.0], 4) end]),
    tables("Table II in MeV, with our own fits", "our own fits", Pa, Pb).
num(X) when is_integer(X) -> integer_to_list(X);
num(X) -> io_lib:format("~p", [X]).

%% Gauss and Newton: least squares of the residuals F(X), derivatives by differences
newton(_, X, 0) -> X;
newton(F, X, K) ->
    Ix = lists:seq(1, length(X)),
    [R0 | Rs] = pmap(F, [X | [[case I of J -> V * 1.0001; _ -> V end || {J, V} <- lists:enumerate(X)] || I <- Ix]]),
    Js = [[(B - A) / 1.0e-4 || {A, B} <- lists:zip(R0, R)] || R <- Rs], Dot = fun(A, B) -> lists:sum([P * Q || {P, Q} <- lists:zip(A, B)]) end,
    D = gauss([[Dot(A, B) || B <- Js] ++ [-Dot(A, R0)] || A <- Js]),
    newton(F, [V * (1 + Dv) || {V, Dv} <- lists:zip(X, D)], K - 1).
gauss([[A, B]]) -> [B / A];
gauss(Rows) ->
    [P | T] = lists:sort(fun(A, B) -> abs(hd(A)) >= abs(hd(B)) end, Rows),
    Xs = gauss([[X - hd(R) / hd(P) * Y || {X, Y} <- lists:zip(tl(R), tl(P))] || R <- T]),
    Cs = tl(P), [(lists:last(Cs) - lists:sum([C * X || {C, X} <- lists:zip(lists:droplast(Cs), Xs)])) / hd(P) | Xs].

%%% hep-th/0412141
sakai() ->
    io:format("# The model of Sakai and Sugimoto, arXiv:hep-th/0412141~n"),
    U = s(u),
    %% u = (1 + Z^2)^(1/3); the scalars' wave function is u^(3/2) times the solution, which makes one exponent at infinity zero
    Vec = #{p2 => add([pow(U, 4), mul([-1, U])]), p1 => add([mul([{rat, 5, 2}, pow(U, 3)]), -1]), p0 => 0, q => mul([{rat, 9, 4}, U])},
    Sca = #{p2 => add([pow(U, 5), mul([-1, pow(U, 2)])]), p1 => add([mul([{rat, 11, 2}, pow(U, 4)]), mul([-4, U])]), p0 => {rat, -9, 4}, q => mul([{rat, 9, 4}, pow(U, 2)])},
    Ev = fun({C, Side}) -> {ok, L} = pq_ode:eigenvalues_sl(C, u, #{left => {1, Side}, right => larger, match => 2, range => {0.1, 12.5}, grid => 60, digits => 20}), L end,
    [Ve, Vo, Se, So] = pmap(Ev, [{Vec, smaller}, {Vec, larger}, {Sca, smaller}, {Sca, larger}]),
    Merge = fun(A, B) -> lists:sort(fun({X, _}, {Y, _}) -> fl(X) =< fl(Y) end, [{X, "even"} || X <- A] ++ [{X, "odd"} || X <- B]) end,
    Tab = fun(T, L, Paper) -> head(T, ["n", "wave function", "calculated", "paper"]),
                              [row([integer_to_list(N), Par, X, Pp]) || {N, {{X, Par}, Pp}} <- lists:enumerate(lists:zip(lists:sublist(L, 4), Paper))] end,
    Vs = Merge(Ve, Vo), Ss = Merge(Se, So),
    Tab("Vector and axial-vector mesons, squared masses", Vs, ["0.67", "1.6", "2.9", "4.5"]),
    Tab("Scalar and pseudoscalar mesons, squared masses", Ss, ["3.3", "5.3", "not given", "not given"]),
    [L1, L2, L3] = [fl(element(1, X)) || X <- lists:sublist(Vs, 3)], Sc1 = fl(element(1, hd(Ss))),
    {I3, Ip, Mis} = couplings(element(1, hd(Vs))),
    Th = {v, t}, H = pq_mp:ldexp(pq_mp:pi(?P), -1),
    Bt = {'*', {'^', {f, cos, [Th]}, {-4, 3}}, {'^', {'-', {'/', {'*', pi, pi}, 4}, {'*', Th, Th}}, 2}},
    B0 = case pq_mpk:integrate(Bt, t, #{}, 0, H, [], 80) of {mp, _, _} = Q -> Q; {ok, Q} -> Q; {Q, _} -> Q end, B = 2 * fl(B0),
    head("Ratios and couplings", ["quantity", "calculated", "paper"]),
    Pi = math:pi(),
    [row([T, f(X, 5), Pp]) || {T, X, Pp} <-
        [{"a₁ mass² / ρ mass²", L2 / L1, "2.4"}, {"ρ(1450) mass² / ρ mass²", L3 / L1, "4.3"}, {"a₀(1450) mass² / ρ mass²", Sc1 / L1, "4.9"},
         {"integral of three ρ mesons, I(v³)", I3, "0.45"}, {"integral of a ρ meson and two pions, I(vπ²)", Ip, "1.6"}, {"I(v³) I(vπ²)", I3 * Ip, "0.72"},
         {"π λ₁ I(vπ²)² / 4, two in the KSRF relation", Pi / 4 * Ip * Ip * L1, "1.3"}, {"π λ₁ I(vπ²) / (8 I(v³)), one for a universal coupling", Pi / 8 * Ip * L1 / I3, "0.93"},
         {"constant b of the Skyrme term", B, "15.25"}]],
    io:format("~nThe two halves of the ρ meson's wave function meet with a relative step of ~.2e in the derivative.~n", [Mis]).

%% K psi' = p, p' = -lambda K^(-1/3) psi with int K^(-1/3) {psi^2, psi^3, psi (1 - 4 atan(Z)^2 / pi^2)}: from Z = 0 to 1,
%% and from infinity in c = Z^(-1/3), where psi = c^3 (1 + a1 c^2 + a2 c^4 + a3 c^6) with the paper's coefficients
couplings(L) ->
    Lr = rat(L), Lf = fl(L), Z = s(z), K = add([1, pow(Z, 2)]), K3 = pow(K, {rat, -1, 3}), Wt = fun(A) -> add([1, mul([-4, pow({const, pi}, -2), pow(A, 2)])]) end,
    [Pa, Pp, _, A2, A3, Ap] = jet([mul([s(p), pow(K, -1)]), mul([-1, Lr, K3, s(y)]), pow(K, -1), mul([K3, pow(s(y), 2)]), mul([K3, pow(s(y), 3)]), mul([K3, s(y), Wt(s(a))])],
                                 z, [y, p, a, i2, i3, ip], 0, [1, 0, 0, 0, 0, 0], 1),
    Cc = s(c), Kc = add([1, pow(Cc, 6)]), Dz = mul([3, pow(Cc, -2), pow(Kc, {rat, -1, 3})]), C0 = 1.0e-3, W = C0 * C0,
    [C1, C2, C3] = [-0.9 * Lf, 81 / 280 * Lf * Lf, -1 / 3 - 27 / 560 * Lf * Lf * Lf],
    Y0 = C0 * W * (1 + C1 * W + C2 * W * W + C3 * W * W * W), P0 = -(1 + W * W * W) * (1 + 5 / 3 * C1 * W + 7 / 3 * C2 * W * W + 3 * C3 * W * W * W),
    [Pb, Pq, _, B2, B3, Bp] = jet([mul([-3, s(p), pow(Cc, 2), pow(Kc, -1)]), mul([Lr, Dz, s(y)]), mul([-3, pow(Cc, 2), pow(Kc, -1)]), mul([Dz, pow(s(y), 2)]), mul([Dz, pow(s(y), 3)]), mul([Dz, s(y), Wt(s(a))])],
                                 c, [y, p, a, i2, i3, ip], C0, [Y0, P0, pq_mp:atan(pq_mp:divide(n(1), n(C0 * W), ?P), ?P), 3 / 5 * math:pow(C0, 5) * (1 + 10 / 7 * C1 * W), 3 / 8 * math:pow(C0, 8),
                                                                12 / 5 / math:pi() * math:pow(C0, 5) * (1 + 5 / 7 * C1 * W)], 1),
    R = fl(Pa) / fl(Pb), Two = 2 * (fl(A2) + R * R * fl(B2)), Three = 2 * (fl(A3) + R * R * R * fl(B3)), P = 2 * (fl(Ap) + R * fl(Bp)),
    {Three / math:pow(Two, 1.5), P / math:sqrt(Two), abs(R * fl(Pq) / fl(Pp) - 1)}.
