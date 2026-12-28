%% Membranes rotating on a manifold with G2 holonomy, hep-th/0511253, and the strings and D2-branes of its type IIA reduction, hep-th/0605157.
%% Reference: the metric, evaluated on the tangent vectors of the embedding, in the gauge-fixed action and its constraint; the integrals over r from
%% 3l to r_1 of the first integral; the limits themselves at r_1 = 2^40. Lauricella's F_D^(n) of the printed formulas: bz:lauricella.
-module(g2_branes).
-export([ids/0, run/2]).
-import(bz, [f/1, a/2, s/2, m/2, m/1, sum/1, d/2, r/1, n/1, sq/1, ip/2, sn/1, cs/1, lg/1, ex/1, ev/2, row/4, row/5, erow/4, erow/5]).

ids() -> ["hep-th/0511253", "hep-th/0605157"].
fl(X) -> bz:fl(f(X)).
half() -> d(bz:pi(), 2).
p(X, Y) -> bz:pw(f(X), f(Y)).
g(K, M) -> f(maps:get(K, M)).
hyp(X, Y) -> r(a(sq(X), sq(Y))).
dot(X, Y) -> sum([m(P, Q) || {P, Q} <- lists:zip(X, Y)]).
cross([A, B, C], [X, Y, Z]) -> [s(m(B, Z), m(C, Y)), s(m(C, X), m(A, Z)), s(m(A, Y), m(B, X))].
scale(K, L) -> [m(K, X) || X <- L].

%%% the metric: A^2, B^2, C^2, D^2 at r with l = 3 r_0/2
fs(R, L) ->
    L3 = m(3, L), #{a2 => d(m(s(R, L), a(R, L3)), 12), b2 => d(m(a(R, L), s(R, L3)), 12), c2 => d(m(s(R, L3), a(R, L3)), m(s(R, L), a(R, L))), d2 => d(sq(R), 9), one => f(1)}.
at(W, F) -> sum([m(X, maps:get(K, F)) || {K, X} <- W]).
%% components of dX = {r', psi', psit', theta', thetat', phi', phit'} along the seven vielbeins at the angles {psi, psit, theta, thetat}
seven(R, L, {Ps, Pt, Th, Tt}, {Dr, Dps, Dpt, Dth, Dtt, Dph, Dpq}) ->
    F = fs(R, L), [A, B, C, D] = [r(maps:get(K, F)) || K <- [a2, b2, c2, d2]], {S1, S2, S3} = sigma(Ps, Th, Dps, Dth, Dph), {T1, T2, T3} = sigma(Pt, Tt, Dpt, Dtt, Dpq),
    [m(A, s(S1, T1)), m(A, s(S2, T2)), m(D, s(S3, T3)), m(B, a(S1, T1)), m(B, a(S2, T2)), m([{2, 3}, L, C, a(S3, T3)]), d(Dr, C)].
sigma(Ps, Th, Dps, Dth, Dph) -> {a(m([sn(Ps), sn(Th), Dph]), m(cs(Ps), Dth)), s(m([cs(Ps), sn(Th), Dph]), m(sn(Ps), Dth)), a(m(cs(Th), Dph), Dps)}.
%% induced metric of the vectors {T', X', the seven} in units of l_11^2
g2(R, L, An, {T1, X1, Y1}, {T2, X2, Y2}) -> sum([n(m(T1, T2)), dot(X1, X2), dot(seven(R, L, An, Y1), seven(R, L, An, Y2))]).
%% {K, V} / l_11^2 with the unit tl = 2 lambda^0 T_2 l_11, from -(tl)^2 det G_ij at r' = 1 and 0 and from G_00; the constraints G_0i = 0
kv(M, An, V0, V1, {T2, X2, Y2}) ->
    R = g("r", M), L = g("l", M), G = fun(X, Y) -> g2(R, L, An, X, Y) end, Det = fun(V2) -> s(m(G(V1, V1), G(V2, V2)), sq(G(V1, V2))) end,
    D0 = Det({T2, X2, setelement(1, Y2, f(0))}), D1 = Det({T2, X2, setelement(1, Y2, f(1))}), Tl2 = sq(ten(M)),
    true = lists:all(fun(X) -> abs(fl(G(V0, X))) < 1.0e-60 end, [V1, {T2, X2, Y2}]),
    {n(m(Tl2, s(D1, D0))), s(m(Tl2, D0), G(V0, V0))}.
ten(M) -> m([2, g("lz", M), g("T_2", M), g("l_11", M)]).

%%% a motion: kk, w: K = -(tl)^2 kk/C^2, U = u0^2 - w, both sums over A^2, B^2, C^2, D^2, 1; r_1 = 3l + Do, U(r_1) = 0
u02(M) -> at(maps:get(w, M), fs(g("r_1", M), g("l", M))).
ends(M) -> M#{"r_1" => a(m(3, g("l", M)), g("Do", M)), "r" => a(m(3, g("l", M)), g("Dr", M))}.
%% int F (kk/(C^2 U))^(1/2) dr from 3l to r = 3l + Do sin(p)^2; U = (r_1 - r) h(r), and the zeros of C^2 and U at the ends cancel dr
int(F, M) -> int(F, M, half()).
int(F, M, Up) ->
    R = {v, r}, L = {v, l}, X = {v, x}, Q = {v, q}, Pw = {'+', R, {'*', 3, L}}, Rl = {'*', {'-', R, L}, {'+', R, L}}, K = maps:get(kk, M), W = maps:get(w, M),
    Tr = fun(a2) -> {'/', {'*', {'-', R, L}, Pw}, 12}; (b2) -> {'/', {'*', {'+', R, L}, X}, 12}; (c2) -> {'/', {'*', X, Pw}, Rl}; (d2) -> {'/', {'*', R, R}, 9}; (one) -> {'/', 1, 1};
            (hc) -> {f, sqrt, [{f, sqrt, [{'/', {'*', X, Pw}, Rl}]}]} end,
    H = fun(a2) -> {'/', {'+', {'+', R, Q}, {'*', 2, L}}, 12}; (b2) -> {'/', {'-', {'+', R, Q}, {'*', 2, L}}, 12}; (d2) -> {'/', {'+', R, Q}, 9};
           (c2) -> {'/', {'*', {'*', 8, {'*', L, L}}, {'+', R, Q}}, {'*', Rl, {'*', {'-', Q, L}, {'+', Q, L}}}} end,
    Sum = fun(Fn, Ls) -> bz:add([{'*', C, Fn(N)} || {N, C} <- Ls]) end, Sp = {f, sin, [{v, p}]}, L1 = g("l", M), Do = g("Do", M), Z = r(d(L1, Do)),
    T = {'let', x, {'*', {v, dx}, {'*', Sp, Sp}}, {'let', r, {'+', {'*', 3, L}, X}, {'*', {'*', 2, Tr(F)}, {f, sqrt, [{'/', {'*', Sum(Tr, K), Rl}, {'*', Pw, Sum(H, W)}}]}}}},
    bz:q(T, p, #{dx => Do, l => L1, q => g("r_1", M)}, 0, Up, case fl(Z) < 0.1 andalso fl(Z) < 0.5 * fl(Up) of true -> [Z]; false -> [] end).
upto(M) -> bz:as(r(d(g("Dr", M), g("Do", M)))).
sigma(M) -> m(ten(M), int(one, M, upto(M))).
norm(M) -> d(m(ten(M), int(one, M)), bz:pi()).
%% the paper's unit of the charges: E = pi^2 l_11^2 Lambda_0^0/lambda^0, that is half of (cmom) with 0 < delta, sigma < 2 pi
ch(M, W) -> m([2, bz:pi(), g("T_2", M), ip(g("l_11", M), 3), sum([m(X, int(F, M)) || {F, X} <- W])]).
en(M) -> d(m([sq(bz:pi()), sq(g("l_11", M)), g("Lz", M)]), g("lz", M)).

%%% parameters; L0, L1, L2 the flat vectors
base() -> ends(#{"l" => f({2, 3}), "T_2" => f({3, 10}), "l_11" => f({5, 4}), "lz" => f({2, 3}), "Do" => f({9, 5}), "Dr" => f({4, 5}), "Lp" => f({3, 5}), "Lm" => f({6, 5}), "Lq" => f({9, 10}), "Lo" => f({4, 5}), "Ls" => f({3, 5}),
                 "Lw" => f({1, 10}), "Lv" => f({7, 10}), l0 => [f({3, 10}), f({-1, 5}), f({1, 2})], l1 => [f(1), f({1, 2}), f({1, 3})], l2 => [f({1, 2}), f({1, 3}), f({-1, 4})]}).
mij(M, Lz) -> [X, Y, Z] = [maps:get(K, M) || K <- [l0, l1, l2]], I = fun(P, Q) -> s(dot(P, Q), d(m(dot(X, P), dot(X, Q)), sq(Lz))) end, {I(Y, Y), I(Y, Z), I(Z, Z)}.
detm({A, B, C}) -> s(m(A, C), sq(B)).
four(M) -> C = m(d(m(4, sq(g("l", M))), 9), sq(g("Lp", M))), [{c2, C}, {d2, sq(g("Lm", M))}].
psi(M, K) -> m(d(m(16, sq(g("l", M))), 9), sq(g(K, M))).
%% kk and w of the eight embeddings; 1 and 4 have kk = M_11
emb(1, M) -> flat(M#{w => [{a2, sq(g("Lm", M))}, {b2, sq(g("Lp", M))}]});
emb(2, M) -> curved(M#{kk => [{a2, m(4, sq(g("Ls", M)))}], w => [{b2, sq(g("Lp", M))}]});
emb(3, M) -> curved(M#{kk => [{d2, sq(g("Lo", M))}], w => [hd(four(M))]});
emb(4, M) -> flat(M#{w => four(M)});
emb(5, M) -> curved(M#{kk => [{a2, sq(g("Lo", M))}, {c2, psi(M, "Lw")}], w => [{b2, sq(g("Lp", M))}]});
emb(6, M) -> curved(M#{kk => [{b2, sq(g("Lq", M))}, {c2, psi(M, "Lw")}], w => [{a2, sq(g("Lm", M))}]});
emb(7, M) -> curved(M#{kk => [{a2, sq(g("Lo", M))}, {b2, sq(g("Lq", M))}], w => [{c2, psi(M, "Lv")}]});
emb(8, M) -> curved(M#{kk => [{c2, psi(M, "Lw")}], w => [{a2, sq(g("Lm", M))}, {b2, sq(g("Lp", M))}]}).
curved(M) -> V2 = u02(M), L0 = maps:get(l0, M), Lz = r(a(V2, dot(L0, L0))), M#{"v_0" => r(V2), "Lz" => Lz, "Vz" => r(dot(L0, L0))}.
%% Lambda_0^0 from u_0^2 = Lz^2 - L0^2 - tl^2 det M; with limit: lambda^0 from the normalization
flat(M) ->
    U = u02(M), L0 = maps:get(l0, M), Q0 = dot(L0, L0), Lim = maps:is_key(limit, M), I1 = case Lim of true -> int(one, M#{kk => [{one, f(1)}]}); false -> f(1) end,
    Tl2 = fun(M11) -> case Lim of true -> d(sq(d(bz:pi(), I1)), M11); false -> sq(ten(M)) end end,
    F = fun([Z]) -> {M11, _, _} = Mij = mij(M, Z), [d(s(sum([sq(Z), n(Q0), n(m(Tl2(M11), detm(Mij)))]), U), U)] end,
    [Lz] = bz:newton(F, [r(sum([U, Q0, m(Tl2(f(1)), detm(mij(M, r(a(U, Q0)))))]))], 40), {M11, _, _} = Mij = mij(M, Lz),
    M1 = M#{"Lz" => Lz, "M_11" => M11, "Md" => detm(Mij), "u_0" => r(U), "Vz" => r(Q0), kk => [{one, M11}]}, case Lim of true -> normed(M1); false -> M1 end.
normed(M) -> M#{"lz" => d(g("lz", M), norm(M))}.
%% the limit: r_1 - 3l = 2^40, lambda^0 from the normalization, L0 as large as u_0 and L2 as large as u_0/(2 lambda^0 T_2 l_11)
big(N, M0) -> big(N, M0, 40).
big(N, M0, P) ->
    B = pq_mp:ldexp({mp, 1, 0}, P), {B0, B2} = case N =:= 3 orelse N =:= 7 orelse (N =:= 4 andalso zero(M0)) of true -> {f(1), sq(B)}; false -> {B, B} end,
    M = ends(M0#{"Do" => B, limit => true, l0 => scale(B0, maps:get(l0, M0)), l2 => scale(B2, maps:get(l2, M0))}),
    M1 = emb(N, M), case lists:member(N, [1, 4]) of true -> M1; false -> normed(M1) end.
zero(M) -> bz:zero(g("Lm", M)).
%% momenta and the vectors of the energy-charge relations
charges(M, L) ->
    E = en(M), K = d(E, g("Lz", M)), Pv = scale(K, maps:get(l0, M)), L1 = maps:get(l1, M), X = cross(L1, maps:get(l2, M)), Y = cross(X, Pv), N = fun(V) -> r(dot(V, V)) end,
    maps:merge(M#{"E" => E, "Pb" => N(Pv), "Vn" => N(L1), "Vp" => dot(L1, Pv), "Va" => N(X), "Vb" => N(Y)}, maps:from_list([{Nm, ch(M, W)} || {Nm, W} <- L])).
%% P_theta, P_theta~: the sum is 2 B^2 Lambda^+, the difference 2 A^2 Lambda^-
theta(M) -> S = ch(M, [{b2, g("Lp", M)}]), D = ch(M, [{a2, g("Lm", M)}]), {a(S, D), s(S, D)}.
tiny(X) -> case abs(fl(X)) < 1.0e-60 of true -> f(0); false -> X end.
c43(M) -> m(d(m(4, sq(g("l", M))), 9), g("Lp", M)).

jobs("hep-th/0511253", E) ->
    [fun() -> F(E) end || F <- [fun metric/1, fun first/1, fun firstg/1, fun limit1/1, fun second/1, fun third/1, fun fourth/1, fun limit4/1, fun fourthg/1, fun limit4g/1, fun small/1, fun fifth/1, fun seventh/1, fun limit7/1,
                                fun eighth/1, fun limit8/1, fun(_) -> rules() end, fun(_) -> anglesm() end]];
jobs("hep-th/0605157", E) -> [fun() -> F(E) end || F <- [fun backgrounds/1, fun strings/1, fun string2/1, fun string3/1, fun stringlim/1, fun br1/1, fun br2/1, fun br3/1, fun br4/1, fun br6/1, fun branelim/1, fun(_) -> angles10() end]].

%%% the background
metric(E) ->
    M = base(), L = g("l", M), R = g("r", M), R0 = d(m(2, L), 3), Env = #{"r" => R, "r_0" => R0, "C" => r(maps:get(c2, fs(R, L)))}, F = fs(R, L), H = pq_mp:ldexp({mp, 1, 0}, -100),
    S = fun(K, X) -> r(maps:get(K, fs(X, L))) end, D = fun(K) -> m(S(c2, R), d(s(S(K, a(R, H)), S(K, s(R, H))), m(2, H))) end,
    [A, B, C, Dd] = [S(K, R) || K <- [a2, b2, c2, d2]], C0 = m(R0, C), Q = fun(X, Y) -> d(X, Y) end,
    [row("(G2-3)", "A(r), B(r): product", m(E("mA", Env), E("mB", Env)), m(A, B)),
     row("(G2-1)", "A' of the first-order equations of G2 holonomy", D(a2), d(a(d(sum([sq(B), n(sq(A)), sq(Dd)]), m(B, Dd)), Q(C0, A)), 4)), row("(G2-1)", "B' of the first-order equations", D(b2), d(s(d(sum([sq(A), n(sq(B)), sq(Dd)]), m(A, Dd)), Q(C0, B)), 4)),
     row("(G2-1)", "D' of the first-order equations", D(d2), d(sum([sq(A), sq(B), n(sq(Dd))]), m([2, A, B]))), row("(G2-1)", "(r_0 C)' of the first-order equations", m(R0, D(c2)), m(d(sq(C0), 4), s(d(1, sq(B)), d(1, sq(A))))),
     row("(G2-g)", "coefficient of (g^6)^2", E("g6", Env), m(sq(R0), maps:get(c2, F)), sq(C0)), row("S.2", "coefficient of (g^6)^2 at infinity", E("g6i", Env), sq(R0), sq(R0))].

%%% embedding 1
tan1(M) -> [T0, X0, X1, X2] = [maps:get(K, M) || K <- ["Lz", l0, l1, l2]], Z = fun(X) -> d(dot(X0, X), T0) end, O = f(0), Nul = {O, O, O, O, O, O, O}, {{T0, X0, Nul}, {Z(X1), X1, Nul}, {Z(X2), X2, Nul}}.
an() -> {f({1, 3}), f({1, 3}), f({4, 5}), f({7, 5})}.
first(E) ->
    M0 = (base())#{"Lm" => f(0), "Lp" => f({6, 5})}, M = emb(1, M0), {V0, V1, V2} = tan1(M), {T, X, _} = V0, O = f(0), W = d(g("Lp", M), 2), {K, V} = kv(M, an(), {T, X, {O, O, O, W, W, O, O}}, V1, V2), L2 = sq(g("l_11", M)),
    F = fs(g("r", M), g("l", M)), Q = M#{"A" => r(maps:get(a2, F)), "B" => r(maps:get(b2, F)), "C" => r(maps:get(c2, F))}, P = ch(M, [{b2, g("Lp", M)}]),
    [row("S.4.1", "K_rr, from det G_ij", E("K1", Q), m(L2, K)), row("S.4.1", "V, from G_00 and det G_ij", E("V1", Q), m(L2, V)), row("S.4.1", "theta = theta~: r_1", E("r1a", M), g("r_1", M)), row("S.4.1", "theta = theta~: r_2", E("r2a", M), s(m(2, g("l", M)), g("r_1", M))),
     row("(u02)", "u_0^2 from the constraint", E("u0", Q), sq(g("u_0", M))),
     row("(EP1)", "E, with (cmom), both periods 2 pi", E("EP", M), m(2, en(M)), m(2, E("EP", M)))] ++ first2(E, sol(M, 1), P).
first2(E, M, P) ->
    [row("(s1)", "theta = theta~: sigma(r)", E("s1", M), sigma(M)), row("(nc1)", "period, F_D^(5) with an argument 1", E("n1z", M), m([2, bz:pi(), norm(M)])), row("(nc1)", "period, first form", E("n1A", M), m([2, bz:pi(), norm(M)])), row("(nc1)", "period, second form", E("n1B", M), m([2, bz:pi(), norm(M)])),
     row("(cmom1)", "P_theta, first form", E("p1A", M), P), row("(cmom1)", "P_theta, second form", E("p1B", M), P)].
%% r_2: the other zero of U
sol(M, N) when N =:= 1; N =:= 8 -> [{a2, A}, {b2, B}] = maps:get(w, M), M#{"r_2" => s(d(m([2, g("l", M), s(B, A)]), a(A, B)), g("r_1", M))};
sol(M, 2) -> M#{"r_2" => s(m(2, g("l", M)), g("r_1", M))};
sol(M, 3) -> M#{"r_2" => n(g("r_1", M))}.
firstg(E) ->
    M = sol(emb(1, base()), 1), {P, Pt} = theta(M), Q = M#{"k" => E("kk", M)}, S = d(a(P, Pt), 2), D = d(s(P, Pt), 2),
    [row("S.4.1", "general case: r_1", E("r1b", Q), g("r_1", M)), row("S.4.1", "general case: r_2", E("r2b", Q), g("r_2", M)), row("(sg1)", "sigma(r)", E("s1g", M), sigma(M)), row("(ncg1)", "normalization, first form", E("n1gA", M), norm(M)), row("(ncg1)", "normalization, second form", E("n1gB", M), norm(M)),
     row("(cmomg1t1)", "(P_theta + P_theta~)/2, first form", E("psA", M), S), row("(cmomg1t1)", "(P_theta + P_theta~)/2, second form", E("psB", M), S), row("(cmomg1t2)", "(P_theta - P_theta~)/2, first form", E("pdA", M), D), row("(cmomg1t2)", "(P_theta - P_theta~)/2, second form", E("pdB", M), D)].
orth() -> [f({1, 5}), f({-1, 5}), f({-3, 10})].                                    % orthogonal to L1
ratio(E, X, Y, Q) -> d(E(X, Q), E(Y, Q)).
limit1(E) ->
    B = base(), Ch = fun(M0) -> M = big(1, M0), {P, Pt} = theta(M), charges(M#{"pa" => P, "pb" => Pt}, []) end, Eq = (B)#{"Lm" => f(0)}, No = [f(0), f(0), f(0)], Par = scale({3, 2}, maps:get(l1, B)),
    M = Ch(B), Me = Ch(Eq), M1 = Ch(Eq#{l0 => No, l2 => Par}), M2 = Ch(Eq#{l0 => No}), M3 = Ch(Eq#{l0 => orth(), l2 => Par}), G1 = Ch(B#{l0 => No, l2 => Par}), G2 = Ch(B#{l0 => No}), G3 = Ch(B#{l0 => orth(), l2 => Par}), E2 = fun(X) -> sq(g("E", X)) end,
    Hl = fun(X, Y) -> d(X(g("pa", M), g("pb", M)), Y) end,
    [erow("S.4.1", "limit: Lambda_0^+, theta = theta~", E("l1n", Me), g("Lp", Me)), erow("S.4.1", "limit: P_theta, theta = theta~", E("l1p", Me), g("pa", Me)), erow("(Eg1)", "energy-charge relation: ratio of the terms", ratio(E, "Eg1x", "Eg1y", Me), f(1)),
     erow("(p1)", "E^2(P_theta)", E("e1", M1), E2(M1)), erow("(p2)", "E^2(P_theta), L1 x L2", E("e2", M2), E2(M2)), erow("(p3)", "E^2(P, P_theta)", E("e3", M3), E2(M3)),
     erow("S.4.1", "limit: ((Lambda_0^+)^2 + (Lambda_0^-)^2)^(1/2)", E("l1g", M), hyp(g("Lp", M), g("Lm", M))), erow("S.4.1", "limit: (P_theta + P_theta~)/2", E("l1s", M), Hl(fun bz:a/2, 2)), erow("S.4.1", "limit: (P_theta - P_theta~)/2", E("l1d", M), Hl(fun bz:s/2, 2)),
     erow("(Egg1)", "energy-charge relation: ratio of the terms", ratio(E, "Egg1x", "Egg1y", M), f(1)), erow("S.4.1", "E^2(P_theta, P_theta~)", E("g1", G1), E2(G1)), erow("S.4.1", "E^2(P_theta, P_theta~), L1 x L2", E("g2", G2), E2(G2)), erow("(sscb)", "E^2(P, P_theta, P_theta~)", E("g3", G3), E2(G3)),
     erow("(sg1SCl)", "limit of sigma(r), first form", E("c1A", M), sigma(M)), erow("(sg1SCl)", "limit of sigma(r), second form", E("c1B", M), sigma(M))].

%%% embeddings 2 and 3
abc(M) -> F = fs(g("r", M), g("l", M)), M#{"A" => r(maps:get(a2, F)), "B" => r(maps:get(b2, F)), "C" => r(maps:get(c2, F)), "D" => r(maps:get(d2, F))}.
v0(M) -> {g("Lz", M), maps:get(l0, M)}.
kv2(M, An, A0, A1, K2) -> {T, X} = v0(M), N3 = [f(0), f(0), f(0)], {K, V} = kv(M, An, {T, X, A0}, {f(0), N3, A1}, {f(0), N3, list_to_tuple([m(K2, Y) || Y <- tuple_to_list(A1)])}), L2 = sq(g("l_11", M)), {m(L2, K), m(L2, V)}.
second(E) ->
    M = sol(emb(2, base()), 2), O = f(0), H = d(g("Lp", M), 2), S = g("Ls", M), {K, V} = kv2(M, an(), {O, O, O, H, H, O, O}, {O, O, O, S, n(S), O, O}, {2, 5}), Q = abc(M), P = ch(M, [{b2, g("Lp", M)}]),
    B = big(2, base()), C = charges(B, [{"pa", [{b2, g("Lp", B)}]}]),
    [row("S.4.2", "K_rr, from det G_ij", E("K2", Q), K), row("S.4.2", "V, from G_00", E("V2", Q), V), row("S.4.2", "r_1", E("r1c", M), g("r_1", M)), row("(r'II)", "r_2", E("r2c", M), g("r_2", M)), row("(s2)", "sigma(r)", E("s2", M), sigma(M)),
     row("(nc2)", "normalization, first form", E("n2A", M), norm(M)), row("(nc2)", "normalization, second form", E("n2B", M), norm(M)), row("(cmom2)", "P_theta, first form", E("p2A", M), P), row("(cmom2)", "P_theta, second form", E("p2B", M), P),
     erow("S.4.2", "limit: (Lambda_0^+)^2", E("l2n", C), sq(g("Lp", C))), erow("S.4.2", "limit: P_theta", E("l2p", C), g("pa", C)), erow("(EPc2)", "E^2(P, P_theta)", E("E2", C), sq(g("E", C))),
     erow("(SCls2)", "limit of sigma(r), first form", E("c2A", C), sigma(C)), erow("(SCls2)", "limit of sigma(r), second form", E("c2B", C), sigma(C))].
third(E) ->
    M = sol(emb(3, base()), 3), O = f(0), H = d(g("Lp", M), 2), S = d(g("Lo", M), 2), {K, V} = kv2(M, an(), {O, H, H, O, O, O, O}, {O, S, n(S), O, O, O, O}, {2, 5}), Q = abc(M), P = ch(M, [{c2, c43(M)}]),
    [row("S.4.3", "K_rr, from det G_ij", E("K3", Q), K), row("S.4.3", "V, from G_00", E("V3", Q), V), row("S.4.3", "r_1", E("r1d", M), g("r_1", M)), row("(s3)", "sigma(r)", E("s3", M), sigma(M)),
     row("(nc3)", "normalization, first form", E("n3A", M), norm(M)), row("(nc3)", "normalization, second form", E("n3B", M), norm(M)), row("(cmom3)", "P_+, first form", E("p3A", M), P), row("(cmom3)", "P_+, second form", E("p3B", M), P)] ++ limit3(E).
limit3(E) ->
    B0 = base(), Ch = fun(M0) -> M = big(3, M0, 30), charges(M, [{"pp", [{c2, c43(M)}]}]) end, C = Ch(B0), Z = Ch(B0#{l0 => [f(0), f(0), f(0)]}), P = g("pp", C), L = g("l", C), X = m([sq(bz:pi()), g("T_2", C), ip(g("l_11", C), 3), g("Lo", C)]),
    Lead = m(d(9, m(4, sq(L))), sq(P)), Next = m(m(3, p(m(3, X), {2, 3})), p(P, {4, 3})), Ex = s(sq(g("E", C)), sq(g("Pb", C))), Ep = s(1, sq(d(m(3, g("v_0", C)), m([2, L, g("Lp", C)])))), S0 = C#{"Pb" => f(0)},
    %% the printed relation without P^2: its first term alone, then the rest
    Pr = E("E3", S0), Pl = m(d(9, m(2, sq(L))), sq(P)),
    [erow("S.4.3", "limit: Lambda_0^+ (..)^(3/2)", E("l3n", C), m(g("Lp", C), p(Ep, {3, 2}))), erow("S.4.3", "limit: P_+", E("l3p", C), P, d(m([8, X, ip(L, 3)]), m(9, p(Ep, {3, 2})))),
     erow("(EPc3)", "E^2 - P^2, leading term", Pr, Ex, Lead), erow("(EPc3)", "next term, over P_+^(4/3)", d(s(Pr, Pl), p(P, {4, 3})), d(s(Ex, Lead), p(P, {4, 3})), d(Next, p(P, {4, 3}))),
     erow("S.4.3", "E(P_+), P = 0", E("E3q", Z), g("E", Z), r(a(m(d(9, m(4, sq(L))), sq(g("pp", Z))), m(m(3, p(m(3, X), {2, 3})), p(g("pp", Z), {4, 3}))))),
     erow("(s3scl)", "limit of sigma(r), first form", E("c3A", C), sigma(C), m(E("c3A", C), r(2))), erow("(s3scl)", "limit of sigma(r), second form", E("c3B", C), sigma(C), m(E("c3B", C), r(2)))].

%%% embedding 4
fourth(E) ->
    M = sol(emb(4, (base())#{"Lm" => f(0)}), 3), P = ch(M, [{c2, c43(M)}]),
    [row("S.4.4", "psi = psi~: r_1", E("r1e", M), g("r_1", M)), row("(s4)", "psi = psi~: sigma(r)", E("s4", M), sigma(M)), row("(nc4)", "normalization, first form", E("n4A", M), norm(M)), row("(nc4)", "normalization, second form", E("n4B", M), norm(M)),
     row("(cmom4)", "P_+, first form", E("p4A", M), P), row("(cmom4)", "P_+, second form", E("p4B", M), P)].
%% corrected relation: E^2 - P^2 - tl^2 det M ... = (3/(2l))^2 P_+^2 (1 + e (log(128/(9 e)) - 1)), e = 2^(7/2) pi T l_11^3 l^2 M_11^(1/2)/(3 P_+)
r4(C) -> L = g("l", C), P = g("pp", C), Ep = d(m([p(2, {7, 2}), bz:pi(), g("T_2", C), ip(g("l_11", C), 3), sq(L), r(g("M_11", C))]), m(3, P)), m(d(m(9, sq(P)), m(4, sq(L))), a(1, m(Ep, s(lg(d(128, m(9, Ep))), 1)))).
md(C) -> m(sq(m([2, sq(bz:pi()), g("T_2", C), ip(g("l_11", C), 3)])), g("Md", C)).
limit4(E) ->
    B = (base())#{"Lm" => f(0)}, No = [f(0), f(0), f(0)], Par = scale({3, 2}, maps:get(l1, B)), Ch = fun(M0) -> M = big(4, M0, 30), charges(M, [{"pp", [{c2, c43(M)}]}]) end, C = Ch(B), C1 = Ch(B#{l0 => No, l2 => Par}), C2 = Ch(B#{l0 => No}), C3 = Ch(B#{l0 => orth(), l2 => Par}),
    Ep = fun(X) -> s(1, sq(d(m(3, g("u_0", X)), m([2, g("l", X), g("Lp", X)])))) end, E2 = fun(X) -> sq(g("E", X)) end, Co = fun(X) -> sum([sq(g("Pb", X)), md(X), r4(X)]) end, L1 = m(d(9, sq(g("l", C1))), sq(g("pp", C1))), Lt = d(L1, 4),
    [erow("S.4.4", "limit: pi Lambda_0^+ (..)", E("l4n", C), m([bz:pi(), g("Lp", C), Ep(C)])), erow("S.4.4", "limit: P_+", E("l4p", C), g("pp", C)), erow("(Eg4)", "energy-charge relation: ratio of the terms", ratio(E, "Eg4x", "Eg4y", C), f(1)), erow("(Eg4)", "E^2(P_+) with P^2 and L1 x L2 subtracted", E("e41", C#{"Vn" => r(g("M_11", C))}), sum([E2(C), n(sq(g("Pb", C))), n(md(C))]), r4(C)),
     erow("(p41)", "E^2(P_+)", E("e41", C1), E2(C1), Co(C1)), erow("(p41)", "term next to P_+^2, over P_+", d(s(E("e41", C1), L1), g("pp", C1)), d(s(E2(C1), Lt), g("pp", C1)), d(s(Co(C1), Lt), g("pp", C1))), erow("S.4.4", "E(P_+)", E("e41q", C1), g("E", C1), r(Co(C1))),
     erow("(p42)", "E^2(P_+), L1 x L2", E("e42", C2), E2(C2), Co(C2)), erow("(p43)", "E^2(P, P_+)", E("e43", C3), E2(C3), Co(C3)), erow("S.4.4", "limit of sigma(r), first form", E("c4A", C), sigma(C)), erow("S.4.4", "limit of sigma(r), second form", E("c4B", C), sigma(C))].
fourthg(E) ->
    M0 = emb(4, base()), L = g("l", M0), Lz = E("qu", M0), Ll = E("ql", M0), Q = M0#{"u" => Lz, "Lambda" => Ll}, [{c2, Wc}, {d2, Wd}] = maps:get(w, M0), L2 = sq(L), R2 = r(s(L2, d(m([72, L2, Wc]), m(Wd, s(sq(g("r_1", M0)), L2))))),
    M = M0#{"r_2" => R2, "r_3" => n(g("r_1", M0)), "r_4" => n(R2)}, {V0, V1, V2} = tan1(M), {T, X, _} = V0, O = f(0), Hp = d(g("Lp", M), 2), Hm = d(g("Lm", M), 2), {K, V} = kv(M, an(), {T, X, {O, a(Hp, Hm), s(Hp, Hm), O, O, O, O}}, V1, V2), A = abc(M), Ls = sq(g("l_11", M)),
    [row("S.4.4", "K_rr, from det G_ij", E("K4", A), m(Ls, K)), row("S.4.4", "V, from G_00 and det G_ij", E("V4", A), m(Ls, V))] ++ [row("S.4.4", "r_" ++ integer_to_list(I), E("q" ++ integer_to_list(I), Q), g("r_" ++ integer_to_list(I), M)) || I <- [1, 2, 3, 4]] ++ fourthg2(E, M).
fourthg2(E, M) ->
    P = ch(M, [{c2, c43(M)}]), Pm = ch(M, [{d2, g("Lm", M)}]),
    [row("(s4g)", "sigma(r)", E("s4g", M), sigma(M)), row("(nc4g)", "normalization, first form", E("n4gA", M), norm(M)), row("(nc4g)", "normalization, second form", E("n4gB", M), norm(M), E("n4gC", M)),
     row("(cmom4g+)", "P_+, first form", E("p4gA", M), P), row("(cmom4g+)", "P_+, second form", E("p4gB", M), P), row("(cmom4g-)", "P_-, first form", E("m4gA", M), Pm), row("(cmom4g-)", "P_-, second form", E("m4gB", M), Pm)].
limit4g(E) ->
    B = base(), No = [f(0), f(0), f(0)], Par = scale({3, 2}, maps:get(l1, B)), Ch = fun(M0, K, P) -> M = big(4, M0#{"Lp" => pq_mp:ldexp(f(K), P)}, max(P, 40)), charges(M, [{"pp", [{c2, c43(M)}]}, {"pm", [{d2, g("Lm", M)}]}]) end,
    C = Ch(B, {1, 3}, 40), C1 = Ch(B#{l0 => No, l2 => Par}, {1, 3}, 40), C2 = Ch(B#{l0 => No}, {1, 3}, 40), C3 = Ch(B#{l0 => orth(), l2 => Par}, {1, 3}, 40), Cx = Ch(B#{l0 => No, l2 => Par}, 1 bsl 14, 70), E2 = fun(X) -> sq(g("E", X)) end, Lx = d(m(3, g("pp", Cx)), m(2, g("l", Cx))),
    %% sigma(r) at fixed Lambda_0^+, where r_2 -> l, and at the Lambda_0^+ with r_2 = 0
    Cs = Ch(B, {3, 5}, 0), M0 = Ch(B, {1, 3}, 40), Cz = Ch(B, d(m(g("Lm", M0), r(s(sq(g("r_1", M0)), sq(g("l", M0))))), m(r(32), g("l", M0))), 0),
    Z = fun(K) -> n(d(g("Dr", Cs), m(K, g("l", Cs)))) end, H = {1, 2}, Hm = {-1, 2}, Fd = fun(B0, Zs) -> bz:lauricella(f(H), [f(X) || X <- B0], f({3, 2}), Zs) end, Kf = m(d(3, r(8)), d(Fd([Hm, Hm, H], [Z(2), Z(4), Z(6)]), Fd([-1, 1, -1, H], [Z(2), Z(3), Z(4), Z(6)]))),
    [erow("S.4.4", "limit: Lambda_0^-", E("l4gn", C), g("Lm", C)), erow("S.4.4", "limit: P_+, Lambda_0^- /= 0", E("l4gp", C), g("pp", C)), erow("S.4.4", "limit: P_-", E("l4gm", C), g("pm", C)), erow("(Egg4)", "energy-charge relation: ratio of the terms", ratio(E, "Egg4x", "Egg4y", C), f(1)),
     erow("(p41g)", "E^2(P_+, P_-)", E("g41", C1), E2(C1)), erow("S.4.4", "E(P_+, P_-)", E("g41q", C1), g("E", C1)), erow("S.4.4", "E - (3/2l) P_+", s(E("g41e", Cx), Lx), s(g("E", Cx), Lx)), erow("(p42g)", "E^2(P_+, P_-), L1 x L2", E("g42", C2), E2(C2)), erow("(p43g)", "E^2(P, P_+, P_-)", E("g43", C3), E2(C3)),
     erow("S.4.4", "limit of sigma(r), first form", E("c4gA", Cs), sigma(Cs), m(Kf, E("c4gA", Cs))), erow("S.4.4", "limit of sigma(r), second form", E("c4gB", Cs), sigma(Cs), m(Kf, E("c4gB", Cs))), erow("S.4.4", "limit of sigma(r), first form, if r_2 = 0", E("c4gA", Cz), sigma(Cz))].
%% section 5: small against large charges
small(E) ->
    N3 = [f(0), f(0), f(0)], B = (base())#{"Lm" => f(0), l0 => N3, l2 => N3}, Ch = fun(P) -> M = big(1, B, P), charges(M, [{"pa", [{b2, g("Lp", M)}]}]) end, S = Ch(-60), L = Ch(40), Q = fun(M) -> d(g("E", M), r(g("pa", M))) end,
    [erow("S.5", "E_l(P_theta), large charges", E("El", L), g("E", L)), erow("S.5", "E_s(P_theta), small charges", E("Es", S), g("E", S)), erow("S.5", "E_l/E_s at the same charge", E("Er", #{}), d(Q(L), Q(S)))].

%%% appendix B
fifth(E) ->
    M0 = emb(5, base()), O = f(0), H = d(g("Lp", M0), 2), S = d(g("Lo", M0), 2), W = g("Lw", M0), P2 = half(), {K, V} = kv2(M0, {f({1, 3}), f({1, 3}), P2, P2}, {O, O, O, O, O, H, H}, {O, W, W, O, O, S, n(S)}, {2, 5}),
    M = zeros(sol(M0, 2)), T = g("w_1", M), P = ch(M, [{b2, g("Lp", M)}]), Q = abc(M), Z = fun(X) -> E("w5", M0#{"t" => T, "Lw" => X}) end,
    B0 = big(5, base()), B = charges(zeros(B0), [{"pp", [{b2, g("Lp", B0)}]}]), S0 = big(6, base()), S6 = charges(S0, [{"pm", [{a2, g("Lm", S0)}]}]),
    [row("S.B.1", "K_rr, from det G_ij", E("K5", Q), K), row("S.B.1", "V, from G_00", E("V5", Q), V), row("S.B.1", "cubic polynomial at the zero w_1 of K_rr", Z(W), f(0), tiny(Z(d(W, g("Lo", M))))), row("S.B.1", "sigma(r)", E("s5", M), sigma(M)),
     row("S.B.1", "normalization, first form", E("n5A", M), norm(M)), row("S.B.1", "normalization, second form", E("n5B", M), norm(M)), row("S.B.1", "P_+, first form", E("p5A", M), P), row("S.B.1", "P_+, second form", E("p5B", M), P),
     erow("S.B.1", "limit: E^2(P, P_+)", E("E5", B), sq(g("E", B))), erow("S.B.1", "limit of sigma(r), first form", E("c5A", B), sigma(B)), erow("S.B.1", "limit of sigma(r), second form", E("c5B", B), sigma(B)),
     erow("S.B.2", "embedding 6, limit: E^2(P, P_-)", E("E6", S6), sq(g("E", S6)))].
%% zeros of (t - l)^2 (t + l) + (64 l^2/3) x^2 (t - 3l), x = Lambda_1^psi/Lambda_1^-
zeros(M) ->
    L = g("l", M), C = m(d(m(64, sq(L)), 3), sq(d(g("Lw", M), g("Lo", M)))), F = fun(T) -> a(m(sq(s(T, L)), a(T, L)), m(C, s(T, m(3, L)))) end, D = fun(T) -> sum([m([2, s(T, L), a(T, L)]), sq(s(T, L)), C]) end, W = r(C),
    [W1, W2, W3] = [bz:newton1(F, D, X, 60) || X <- [a(L, W), s(L, W), n(m({13, 10}, L))]], true = fl(s(W1, W2)) > 0.01, true = fl(s(W2, W3)) > 0.01, M#{"w_1" => W1, "w_2" => W2, "w_3" => W3}.
seventh(E) ->
    M0 = emb(7, base()), O = f(0), P2 = half(), V7 = g("Lv", M0), Dp = d(a(g("Lq", M0), g("Lo", M0)), 2), Dm = d(s(g("Lq", M0), g("Lo", M0)), 2), {K, V} = kv2(M0, {f({1, 3}), f({1, 3}), P2, P2}, {O, V7, V7, O, O, O, O}, {O, O, O, O, O, Dp, Dm}, {2, 5}),
    M = sol(M0#{"w_+" => E("w7p", M0), "w_-" => E("w7m", M0)}, 3), P = ch(M, [{c2, d(psi(M, "Lv"), V7)}]), Q = abc(M), Kn = fun(T) -> at(maps:get(kk, M), fs(T, g("l", M))) end,
    [row("S.B.3", "K_rr, from det G_ij", E("K7", Q), K), row("S.B.3", "V, from G_00", E("V7", Q), V), row("S.B.3", "r_1", E("r1f", M), g("r_1", M)), row("S.B.3", "K_rr C^2 at w_+", Kn(g("w_+", M)), f(0)), row("S.B.3", "K_rr C^2 at w_-", tiny(Kn(g("w_-", M))), f(0)), row("S.B.3", "sigma(r)", E("s7", M), sigma(M)),
     row("S.B.3", "normalization, first form", E("n7A", M), norm(M)), row("S.B.3", "normalization, second form", E("n7B", M), norm(M)), row("S.B.3", "P_psi, first form", E("p7A", M), P), row("S.B.3", "P_psi, second form", E("p7B", M), P)].
limit7(E) ->
    M0 = big(7, base(), 30), M = M0#{"w_+" => E("w7p", M0), "w_-" => E("w7m", M0)}, C = charges(M, [{"ps", [{c2, d(psi(M, "Lv"), g("Lv", M))}]}]), P = g("ps", C), L = g("l", C), S = a(sq(g("Lq", C)), sq(g("Lo", C))), X = m([sq(bz:pi()), g("T_2", C), ip(g("l_11", C), 3)]),
    Lead = m(d(9, m(16, sq(L))), sq(P)), Nx = m([{9, 4}, p(X, {2, 3}), p(S, {1, 3})]), Ex = s(sq(g("E", C)), sq(g("Pb", C))), Pr = E("E7", C#{"Pb" => f(0)}), P43 = p(P, {4, 3}),
    [erow("S.B.3", "limit: E^2 - P^2, leading term", Pr, Ex), erow("S.B.3", "limit: next term, over P_psi^(4/3)", d(s(Pr, Lead), P43), d(s(Ex, Lead), P43), Nx), erow("S.B.3", "limit of sigma(r), first form", E("c7A", C), sigma(C)), erow("S.B.3", "limit of sigma(r), second form", E("c7B", C), sigma(C))].
eighth(E) ->
    M = sol(emb(8, base()), 8), O = f(0), P2 = half(), W = g("Lw", M), Lp = g("Lp", M), Lm = g("Lm", M), {K, V} = kv2(M, {f({1, 3}), f({1, 3}), P2, P2}, {O, O, O, O, O, d(a(Lp, Lm), 2), d(s(Lp, Lm), 2)}, {O, W, W, O, O, O, O}, {2, 5}), Q = abc(M),
    Ma = emb(8, (base())#{"Lp" => Lm}), Mb = emb(8, (base())#{"Lp" => m(2, Lm)}), Pp = ch(M, [{b2, Lp}]), Pm = ch(M, [{a2, Lm}]), Nn = m(bz:pi(), norm(M)),
    [row("S.B.4", "K_rr, from det G_ij", E("K8", Q), K), row("S.B.4", "V, from G_00", E("V8", Q), V), row("S.B.4", "r_+", E("r8p", M), g("r_1", M)), row("S.B.4", "r_-", E("r8m", M), g("r_2", M)), row("S.B.4", "case 1: r_1", E("r8a", Ma), g("r_1", Ma)), row("S.B.4", "case 2: r_1", E("r8b", Mb), g("r_1", Mb)),
     row("S.B.4", "case 3: r_1", E("r8c", M), g("r_1", M)), row("S.B.4", "case 3: r_2", E("r8d", M), g("r_2", M)), row("S.B.4", "sigma(r)", E("s8", M), sigma(M)), row("S.B.4", "sigma(r_1) = pi, first form", E("n8A", M), Nn), row("S.B.4", "sigma(r_1) = pi, second form", E("n8B", M), Nn),
     row("S.B.4", "sigma(r_1) = pi, arcsin form", E("n8C", M), Nn), row("S.B.4", "P_+, first form", E("p8A", M), Pp), row("S.B.4", "P_+, second form", E("p8B", M), Pp), row("S.B.4", "P_-, first form", E("m8A", M), Pm), row("S.B.4", "P_-, second form", E("m8B", M), Pm)].
limit8(E) ->
    M = big(8, base()), C0 = charges(M, [{"pp", [{b2, g("Lp", M)}]}, {"pm", [{a2, g("Lm", M)}]}]), C = ends(C0#{"Dr" => m({2, 5}, g("Do", C0))}), Sg = sigma(C), P = hyp(g("pp", C), g("pm", C)), X = m([sq(bz:pi()), g("T_2", C), ip(g("l_11", C), 3), g("l", C), g("Lw", C)]), Fx = r(d(P, X)), Am = m(p(27, {1, 4}), Fx),
    Q = fun(N) -> d(E(N, C), Sg) end, Co = d(m(2, bz:as({2, 5})), Sg), Dr = g("Dr", C),
    [erow("S.B.4", "limit: normalization (= 1)", E("l8n", C), f(1)), erow("S.B.4", "limit: P_+", E("l8p", C), g("pp", C), d(E("l8p", C), r(2))), erow("S.B.4", "limit: P_-", E("l8m", C), g("pm", C), d(E("l8m", C), r(2))), erow("S.B.4", "limit: E^2(P, P_+, P_-)", E("E8", C), sq(g("E", C)), a(sq(g("Pb", C)), m([r({256, 3}), X, P]))),
     erow("S.B.4", "limit of sigma(r), F_D form, over sigma", Q("c8A"), f(1), Co), erow("S.B.4", "limit of sigma(r), arcsin form, over sigma", Q("c8C"), f(1), Co), erow("S.B.4", "limit of r(sigma) - 3l, over Delta r", d(s(E("c8D", C#{"si" => Sg}), m(3, g("l", C))), Dr), f(1), d(m(Am, sn(d(Sg, 2))), Dr))].

%%% appendix A: the rules for F_D^(n), written for the number of variables given
rules() ->
    F = fun(A, B, C, Z) -> bz:lauricella(f(A), [f(X) || X <- B], f(C), [f(X) || X <- Z]) end, G = fun bz:g/1, A = f({3, 4}), C = f({9, 4}), Bs = [{1, 2}, {-1, 2}, {1, 3}], Zs = [{1, 5}, {-2, 3}, {2, 5}], Ga = fun(P, Q) -> d(m([G(X) || X <- P]), m([G(X) || X <- Q])) end,
    Pf = m([p(s(1, Z), n(f(B))) || {B, Z} <- lists:zip(Bs, Zs)]), Z7 = f({3, 5}), Z8 = f({1, 3}), Cb = s(A, s(C, 1)), W = fun(Z) -> n(d(sq(Z), s(1, sq(Z)))) end, Tw = fun(Z) -> [n(d(Z, s(1, Z))), d(Z, a(1, Z))] end, B1 = f({1, 3}), B2 = f({2, 5}), Zz = f({1, 2}),
    K7 = d(Ga([d(A, 2), C], [A, s(C, d(A, 2))]), 2), K8 = d(Ga([d(A, 2), C], [A, s(C, d(A, 2))]), p(2, s(C, A))),
    [row("S.A", "F_D^(3): the series against Euler's integral", series(A, Bs, C, [{1, 5}, {-1, 6}, {1, 7}]), F(A, Bs, C, [{1, 5}, {-1, 6}, {1, 7}])),
     row("S.A", "rule 2, n = 3", m(Pf, F(s(C, A), Bs, C, [d(Z, s(Z, 1)) || Z <- Zs])), F(A, Bs, C, Zs)), row("S.A", "rule 3, n = 3, b_i = 1/2", m(Ga([C, sum([C, n(A), {-1, 2}])], [s(C, A), s(C, {1, 2})]), F(A, tl(Bs), s(C, {1, 2}), tl(Zs))), F(A, Bs, C, [1 | tl(Zs)])),
     row("S.A", "rule 6, n = 3", F(A, [{5, 6}, {-1, 2}], C, [{1, 5}, {-2, 3}]), F(A, Bs, C, [{1, 5}, {-2, 3}, {1, 5}])), row("S.A", "rule 7, n = 2", m(K7, F(d(A, 2), [B1, B2], s(C, d(A, 2)), [sq(Z7), sq(Z8)])), F(A, [Cb, B1, B1, B2, B2], C, [-1, Z7, n(Z7), Z8, n(Z8)])),
     row("S.A", "rule 8, n = 2", m(K8, F(s(C, A), [B1, B2], s(C, d(A, 2)), [W(Z7), W(Z8)])), F(s(C, A), [Cb, B1, B1, B2, B2], C, [{1, 2}] ++ Tw(Z7) ++ Tw(Z8))), row("S.A", "rule 9", f32(A, B1, C, sq(Zz)), F(A, [B1, B1], C, [Zz, n(Zz)]))].
poch(_, 0) -> f(1);
poch(A, N) -> m(poch(A, N - 1), a(A, N - 1)).
%% sum over the total degree: coefficients of prod (1 - z_i t)^(-b_i)
series(A, Bs, C, Zs) ->
    N = 60, P1 = fun(B, Z) -> [d(m(poch(B, K), ip(f(Z), K)), poch(1, K)) || K <- lists:seq(0, N)] end, Mul = fun(X, Y) -> [sum([m(lists:nth(I + 1, X), lists:nth(K - I + 1, Y)) || I <- lists:seq(0, K)]) || K <- lists:seq(0, N)] end,
    [L1 | Ls] = [P1(B, Z) || {B, Z} <- lists:zip(Bs, Zs)], sum([m(X, d(poch(A, K), poch(C, K))) || {X, K} <- lists:zip(lists:foldl(Mul, L1, Ls), lists:seq(0, N))]).
f32(A, B, C, Z) -> F = fun(X, K) -> poch(X, K) end, sum([d(m([F(d(A, 2), K), F(d(a(A, 1), 2), K), F(B, K), ip(Z, K)]), m([F(d(C, 2), K), F(d(a(C, 1), 2), K), poch(1, K)])) || K <- lists:seq(0, 90)]).

%%% hep-th/0605157: the metric r_0^(1/2) {C [-dt^2 + dx^2 + A^2 (g1^2 + g2^2) + B^2 (g3^2 + g4^2) + D^2 g5^2] + dr^2/C}; backgrounds 1, 2, 3 of
%% section 4 with the angles x_1, x_2 = (theta_1, theta_2), (theta_1, phi_2), (phi_1, phi_2)
ten(M, Bg, {T, X, Dr, X1, X2}, {T_, X_, Dr_, X1_, X2_}) ->
    F = fs(g("r", M), g("l", M)), C = r(maps:get(c2, F)), [G1, G2] = [five(M, Bg, P, Q) || {P, Q} <- [{X1, X2}, {X1_, X2_}]], W = [maps:get(K, F) || K <- [a2, a2, b2, b2, d2]],
    m(r(g("r_0", M)), a(m(C, sum([n(m(T, T_)), dot(X, X_) | [m([P, Q, K]) || {P, Q, K} <- lists:zip3(G1, G2, W)]])), d(m(Dr, Dr_), C))).
five(M, Bg, X1, X2) ->
    O = f(0), P = g("pz", M), [Ta, Tb] = [g(K, M) || K <- ["ta", "tb"]], {T1, T2, F1, F2} = case Bg of 1 -> {X1, X2, O, O}; 2 -> {X1, O, O, X2}; 3 -> {O, O, X1, X2} end, {S1, S2} = {m(sn(Ta), F1), m(sn(Tb), F2)},
    [sum([n(S1), n(m(cs(P), S2)), m(sn(P), T2)]), sum([T1, n(m(sn(P), S2)), n(m(cs(P), T2))]), sum([n(S1), m(cs(P), S2), n(m(sn(P), T2))]), sum([T1, m(sn(P), S2), m(cs(P), T2)]), a(m(cs(Ta), F1), m(cs(Tb), F2))].
%% -g(v, v)/(r_0^(1/2) C) of a rotation {X1, X2} as a sum over A^2, B^2, D^2
form(M, Bg, X1, X2) -> [G1, G2, G3, G4, G5] = five(M, Bg, X1, X2), [{a2, a(sq(G1), sq(G2))}, {b2, a(sq(G3), sq(G4))}, {d2, sq(G5)}].
%% the weights of the momentum conjugate to x_1 or x_2: half of the derivative of the form with respect to the velocity
mom(M, Bg, I) -> A = g("La", M), B = g("Lb", M), {P, Q} = case I of 1 -> {form(M, Bg, a(A, 1), B), form(M, Bg, s(A, 1), B)}; 2 -> {form(M, Bg, A, a(B, 1)), form(M, Bg, A, s(B, 1))} end, [{K, d(s(X, Y), 4)} || {{K, X}, {K, Y}} <- lists:zip(P, Q)].
base2() -> M = base(), M#{"r_0" => d(m(2, g("l", M)), 3), "T" => f({5, 4}), "T_D2" => f({3, 10}), "La" => f({3, 5}), "Lb" => f({6, 5}), "Lw" => f({4, 5}), "pz" => f({7, 10}), "ta" => f({4, 5}), "tb" => f({6, 5})}.
%% kind: 0 = string, 1 = D2-brane along x^I, 2 = D2-brane wound on the angles by {W1, W2}
rot(M0, Bg, Kind) ->
    W = form(M0, Bg, g("La", M0), g("Lb", M0)), M1 = M0#{w => W}, V2 = u02(M1), L0 = maps:get(l0, M0), Lz = r(a(V2, dot(L0, L0))), {Mm, _, _} = mij(M1, Lz), F = fs(g("r", M1), g("l", M1)), [{a2, Wa}, {b2, Wb}, {d2, Wd}] = W, C = r(maps:get(c2, F)),
    Kk = case Kind of 0 -> [{c2, f(1)}]; 1 -> [{one, Mm}]; {W1, W2} -> form(M0, Bg, W1, W2) end, S = sum([Wa, Wb, m(d(4, 3), Wd)]), {Ap, Am} = case Bg of 3 -> {Wa, Wb}; _ -> {Wb, Wa} end,
    M1#{kk => Kk, "v_0" => r(V2), "Lz" => Lz, "M" => Mm, "Vq" => dot(L0, maps:get(l1, M0)), "Vn" => r(dot(maps:get(l1, M0), maps:get(l1, M0))), "ap" => Ap, "am" => Am, "ad" => Wd, "r_2" => s(d(m([2, g("l", M0), s(Wb, Wa)]), S), g("r_1", M0)),
        "A" => r(maps:get(a2, F)), "B" => r(maps:get(b2, F)), "C" => C, "D" => r(maps:get(d2, F)), "Phi" => a(m({3, 4}, lg(g("r_0", M0))), m({3, 2}, lg(C)))}.
wound(M0, Bg, W1, W2) -> M = rot(M0, Bg, {W1, W2}), [{a2, Ka}, {b2, Kb}, _] = maps:get(kk, M), {Bp, Bm} = case Bg of 1 -> {Ka, Kb}; _ -> {Kb, Ka} end, M#{"bp" => Bp, "bm" => Bm}.
%% charges per velocity: string (scm); D2-brane in the unit of (Dcm), half of (cmom) with both periods 2 pi
chs(M, W) -> m([2, g("T", M), r(g("r_0", M)), sum([m(X, int(F, M)) || {F, X} <- W])]).
chd(M, W) -> m([2, bz:pi(), g("T_D2", M), sum([m(X, int(F, M)) || {F, X} <- W])]).
xi(M) -> m([2, g("lz", M), g("T_D2", M), p(g("r_0", M), {1, 4}), int(hc, M, upto(M))]).
one(F) -> [{F, f(1)}].

%%% strings
backgrounds(E) ->
    M = base2(), X = [f({1, 2}), f({1, 5}), f({2, 7})], [Xa, Xb, Xr, T] = [f({2, 5}), f({-3, 4}), f({3, 10}), f({9, 10})], Q = (rot(M, 1, 0))#{"xa" => Xa, "xb" => Xb, "xr" => Xr, "xf" => s(dot(X, X), sq(T))}, V = {T, X, Xr, Xa, Xb},
    [row("(" ++ L ++ ")", "ds^2 on a tangent vector, background " ++ integer_to_list(I), E("m" ++ integer_to_list(I), Q), ten(M, I, V, V)) || {I, L} <- [{1, "1G"}, {2, "3G'"}, {3, "2G'"}]].
minus00(M, Bg) -> V = {g("Lz", M), maps:get(l0, M), f(0), g("La", M), g("Lb", M)}, n(ten(M, Bg, V, V)).
strings(E) ->
    M0 = rot(base2(), 1, 0), M = M0#{"k" => E("k", M0)}, Ia = chs(M, one(a2)), Ib = chs(M, one(b2)), Q = M#{"IA" => Ia, "IB" => Ib}, One = M#{kk => one(one)},
    [row("S.4", "string 1: potential U, from G_00", E("U1", M), minus00(M, 1)), row("(vL1)", "Lambda_+^2", E("a1p", M), g("ap", M)), row("(vL1)", "Lambda_-^2", E("a1m", M), g("am", M)), row("(mm)", "r_1", E("r1", M), g("r_1", M)), row("(mm)", "r_2", E("r2", M), g("r_2", M)),
     row("(ssG1)", "xi^1(r)", E("s1", M), int(one, One, upto(One))), row("(EP1)", "E/Lambda_0^0", E("EP1", M), chs(M, one(one))), row("(IA)", "I_A", E("IA", M), Ia), row("(IB)", "I_B", E("IB", M), Ib),
     row("(pt12)", "P_theta_1", E("Pa1", Q), chs(M, mom(M, 1, 1))), row("(pt12)", "P_theta_2", E("Pb1", Q), chs(M, mom(M, 1, 2)))].
string2(E) ->
    M = rot(base2(), 2, 0), Ia = chs(M, one(a2)), Ib = chs(M, one(b2)), Id = chs(M, one(d2)), Q = M#{"IA" => Ia, "IB" => Ib, "ID" => Id}, One = M#{kk => one(one)},
    [row("(ecG3')", "string 2: potential U, from G_00", E("U2", M), minus00(M, 2)), row("(LBar)", "Lambda_+^2 with a bar", E("a2p", M), g("ap", M)), row("(LBar)", "Lambda_-^2 with a bar", E("a2m", M), g("am", M)), row("(LBar)", "Lambda_D^2", E("d2", M), g("ad", M)),
     row("(ssG3')", "xi^1(r)", E("s2", M), int(one, One, upto(One))), row("(EP2)", "E/Lambda_0^0", E("EP2", M), chs(M, one(one))), row("(JA)", "J_A", E("JA", M), Ia), row("(JB)", "J_B", E("JB", M), Ib), row("(JD)", "J_D", E("JD", M), Id, m(E("JD", M), a(1, d(g("Do", M), m(3, g("l", M)))))),
     row("(am12)", "P_theta", E("Pa2", Q), chs(M, mom(M, 2, 1))), row("(am12)", "P_phi", E("Pb2", Q), chs(M, mom(M, 2, 2)))].
string3(E) ->
    M = rot(base2(), 3, 0), Ia = chs(M, one(a2)), Ib = chs(M, one(b2)), Id = chs(M, one(d2)), Q = M#{"IA" => Ia, "IB" => Ib, "ID" => Id},
    [row("(ecG2')", "string 3: potential U, from G_00", E("U3", M), minus00(M, 3)), row("(LTilde)", "Lambda_+^2 with a tilde", E("a3p", M), g("ap", M)), row("(LTilde)", "Lambda_-^2 with a tilde", E("a3m", M), g("am", M)), row("(LTilde)", "Lambda_D^2 with a tilde", E("d3", M), g("ad", M)),
     row("(Pf1)", "P_phi_1", E("Pa3", Q), chs(M, mom(M, 3, 1))), row("(Pf2)", "P_phi_2", E("Pb3", Q), chs(M, mom(M, 3, 2)))].
%% the limit r_1 = 2^40, with the charges
far(M0, Bg, Kind) -> B = pq_mp:ldexp({mp, 1, 0}, 40), M1 = ends(M0#{"Do" => B, l0 => scale(B, maps:get(l0, M0))}), M = case Kind of {W1, W2} -> wound(M1, Bg, W1, W2); _ -> rot(M1, Bg, Kind) end, charged(M, Bg, case Kind of 0 -> fun chs/2; _ -> fun chd/2 end).
charged(M, Bg, Ch) ->
    K = Ch(M, one(one)), Pv = scale(K, maps:get(l0, M)), L1 = maps:get(l1, M), M#{ek => K, "E" => m(K, g("Lz", M)), "Pb" => r(dot(Pv, Pv)), "Vn" => r(dot(L1, L1)), "Vp" => dot(L1, Pv), "pa" => Ch(M, mom(M, Bg, 1)), "pb" => Ch(M, mom(M, Bg, 2))}.
stringlim(E) ->
    B = base2(), M1 = far(B, 1, 0), M2 = far(B, 2, 0), M3a = far(B, 3, 0), M3 = M3a#{"Delta" => E("De", M3a)}, M4 = far(B#{"ta" => f(0), "tb" => f(0)}, 3, 0), M5 = far(B#{"tb" => f(0)}, 2, 0), E2 = fun(M) -> sq(g("E", M)) end,
    %% next term of (pc3G'): - 36 T r_0 (3 r_0)^(1/2) (pi T (3 r_0)^(1/2)/6)^(1/2) Q^(1/2), Q = (2 P_theta^2 + 3 P_psi^2)^(1/2)
    Q = r(a(m(2, sq(g("pa", M5))), m(3, sq(g("pb", M5))))), T = g("T", M5), R0 = g("r_0", M5), R3 = r(m(3, R0)), Ld = E("pc3", M5), Nx = n(m([36, T, R0, R3, r(d(m([bz:pi(), T, R3]), 6))])), Sq = r(Q),
    [erow("S.4", "string 1, limit: E/Lambda_0^0", E("l1E", M1), maps:get(ek, M1)), erow("S.4", "string 1, limit: I_A = I_B", E("l1I", M1), chs(M1, one(a2))), erow("(EG1)", "string 1: E^2(P, P_theta_1, P_theta_2)", E("EG1", M1), E2(M1)), erow("(EG3')", "string 2: E^2(P, P_theta, P_phi)", E("EG3", M2), E2(M2)),
     erow("(EG2')", "string 3: E^2(P, P_phi_1, P_phi_2)", E("EG2", M3), E2(M3)), erow("(pc2G')", "string 3, theta_1 = theta_2 = 0: E^2(P, P_phi)", E("pc2", M4), E2(M4)), erow("(pc3G')", "string 2, theta_2 = 0: E^2(P, P_theta_1, P_psi_1)", Ld, E2(M5)),
     erow("(pc3G'h)", "next term of (pc3G'), over (2P^2 + 3P^2)^(1/4)", d(s(E("pch", M5), Ld), Sq), d(s(E2(M5), Ld), Sq), Nx)].

%%% D2-branes. K from det G_ij at r' = 1, V from G_00; the brane is wound by V1 and moves with V0; G_12 from c = 2/5
dkv(M, Bg, V0, V1) ->
    {T1, X1, _, A1, B1} = V1, C = f({2, 5}), V2 = fun(Dr) -> {m(C, T1), scale(C, X1), f(Dr), m(C, A1), m(C, B1)} end, G = fun(X, Y) -> ten(M, Bg, X, Y) end, Det = fun(Dr) -> s(m(G(V1, V1), G(V2(Dr), V2(Dr))), sq(G(V1, V2(Dr)))) end,
    true = abs(fl(G(V0, V1))) < 1.0e-60, true = abs(fl(Det(0))) < 1.0e-60, Ph = ex(n(g("Phi", M))), {n(m([sq(m([2, g("lz", M), g("T_D2", M)])), Det(1), Ph])), n(m(G(V0, V0), Ph))}.
v0d(M) -> {g("Lz", M), maps:get(l0, M), f(0), g("La", M), g("Lb", M)}.
flatd(M) -> {d(g("Vq", M), g("Lz", M)), maps:get(l1, M), f(0), f(0), f(0)}.
d2kv(E, I, M, Bg, V1) -> {K, V} = dkv(M, Bg, v0d(M), V1), N = integer_to_list(I), W = "D2-brane " ++ N ++ ": ", [row("S.5", W ++ "K_rr, from det G_ij", E("K" ++ N, M), K), row("S.5", W ++ "V, from G_00", E("V" ++ N, M), V)].
br1(E) ->
    M = rot(base2(), 1, 1), Ia = chd(M, one(a2)), Ib = chd(M, one(b2)), Q = M#{"IA" => Ia, "IB" => Ib},
    [row("(DM)", "M", E("M", M), d(ten(M, 1, flatd(M), flatd(M)), m(r(g("r_0", M)), g("C", M))))] ++ d2kv(E, 1, M, 1, flatd(M)) ++
    [row("(D2s1)", "xi^2(r)", E("x1", M), xi(M)), row("(DEP1)", "E/Lambda_0^0", E("DE1", M), chd(M, one(one))), row("(DEP1)", "E, with (cmom), both periods 2 pi", m(E("DE1", M), g("Lz", M)), m([2, chd(M, one(one)), g("Lz", M)]), m([2, E("DE1", M), g("Lz", M)])),
     row("(IDA1)", "I_A1", E("DA1", M), Ia), row("(IDB1)", "I_B1", E("DB1", M), Ib), row("(Dpt12)", "P_theta_1", E("DPa1", Q), chd(M, mom(M, 1, 1))), row("(Dpt12)", "P_theta_2", E("DPb1", Q), chd(M, mom(M, 1, 2)))].
br3(E) ->
    M = rot(base2(), 2, 1), Ia = chd(M, one(a2)), Ib = chd(M, one(b2)), Id = chd(M, one(d2)), Q = M#{"IA" => Ia, "IB" => Ib, "ID" => Id}, M5 = rot(base2(), 3, 1), Q5 = M5#{"IA" => chd(M5, one(a2)), "IB" => chd(M5, one(b2)), "ID" => chd(M5, one(d2))},
    d2kv(E, 3, M, 2, flatd(M)) ++ [row("S.5", "D2-brane 3: J_D1", E("DD1", M), Id), row("S.5", "D2-brane 3: P_theta", E("DPa3", Q), chd(M, mom(M, 2, 1))), row("S.5", "D2-brane 3: P_phi", E("DPb3", Q), chd(M, mom(M, 2, 2)))] ++
    d2kv(E, 5, M5, 3, flatd(M5)) ++ [row("(D5Pf1)", "P_phi_1", E("DPa5", Q5), chd(M5, mom(M5, 3, 1))), row("(D5Pf2)", "P_phi_2", E("DPb5", Q5), chd(M5, mom(M5, 3, 2)))].
wind(M, S) -> {f(0), [f(0), f(0), f(0)], f(0), g("Lw", M), m(S, g("Lw", M))}.
br2(E) ->
    B = base2(), W = g("Lw", B), M0 = wound(B#{"Lb" => g("La", B)}, 1, W, n(W)), T = fun(M) -> at(maps:get(kk, M0), fs(M, g("l", M0))) end, L = g("l", M0),
    %% zeros of the printed polynomial and of K_rr
    K = d(s(g("bp", M0), g("bm", M0)), a(g("bp", M0), g("bm", M0))), R = r(a(3, sq(K))), Vp = m(L, a(K, R)), Vm = m(L, s(K, R)), true = abs(fl(E("po", M0#{"t" => Vp}))) < 1.0e-60, Pr = M0#{"v_+" => Vp, "v_-" => Vm}, Co = M0#{"v_+" => n(Vm), "v_-" => n(Vp)},
    Ia = chd(M0, one(a2)), Ib = chd(M0, one(b2)), Q = M0#{"IA" => Ia, "IB" => Ib}, P2 = fun(N, X) -> {E(N, Pr), X, E(N, Co)} end, Row = fun(Eq, S, {X, Y, Z}) -> row(Eq, S, X, Y, Z) end,
    d2kv(E, 2, M0, 1, wind(M0, -1)) ++ [row("S.5", "D2-brane 2: Lambda_1+^2", E("b2p", M0), g("bp", M0)), row("S.5", "D2-brane 2: Lambda_1-^2", E("b2m", M0), g("bm", M0)), row("S.5", "D2-brane 2: Lambda_+^2 (check)", E("c2p", M0), g("ap", M0)), row("S.5", "D2-brane 2: Lambda_-^2 (check)", E("c2m", M0), g("am", M0)),
     row("S.5", "D2-brane 2: K_rr at the zero v_+", tiny(T(Vp)), f(0), tiny(T(n(Vp)))), Row("(D2s2)", "xi^2(r)", P2("x2", xi(M0))), Row("(DEP2)", "E/Lambda_0^0", P2("DE2", chd(M0, one(one)))), Row("S.5", "D2-brane 2: I_A2", P2("DA2", Ia)), Row("S.5", "D2-brane 2: I_B2", P2("DB2", Ib)),
     row("S.5", "D2-brane 2: P_theta", E("DP2", Q), chd(M0, mom(M0, 1, 1)))].
br4(E) ->
    B = (base2())#{"pz" => f(0), "La" => f(0)}, M0 = wound(B, 2, g("Lw", B), f(0)), M = M0#{"w_+" => E("w4p", M0), "w_-" => E("w4m", M0), "Lambda" => r(E("L4", M0))}, Lb = g("Lb", M), Ch = fun(F) -> chd(M, [{F, Lb}]) end, Ia = Ch(a2), Ib = Ch(b2), Id = Ch(d2), Q = M#{"IA" => Ia, "IB" => Ib, "ID" => Id}, L2 = sq(g("Lambda", M)),
    d2kv(E, 4, M, 2, wind(M, 0)) ++ [row("S.5", "D2-brane 4: r_1", E("r4", M), g("r_1", M), m(3, r(d(a(m(2, sq(g("v_0", M))), m(L2, sq(g("l", M)))), a(m(3, L2), m(2, g("ad", M))))))), row("(D2s4)", "xi^2(r)", E("x4", M), xi(M)), row("(DEP4)", "E/Lambda_0^0", E("DE4", M), chd(M, one(one))),
     row("S.5", "D2-brane 4: J_A2", E("DA4", M), Ia), row("S.5", "D2-brane 4: J_B2", E("DB4", M), Ib), row("S.5", "D2-brane 4: J_D2", E("DD4", M), Id), row("S.5", "D2-brane 4: P_phi", E("DP4", Q), chd(M, mom(M, 2, 2)))].
br6(E) ->
    B = base2(), W = g("Lw", B), Tz = g("ta", B), M0 = wound(B#{"tb" => Tz, "tz" => Tz, "La" => g("Lb", B)}, 3, W, n(W)), M = M0#{"u_+" => E("u6p", M0), "u_-" => E("u6m", M0)}, Ia = chd(M, one(a2)), Ib = chd(M, one(b2)), Id = chd(M, one(d2)), Q = M#{"IA" => Ia, "IB" => Ib, "ID" => Id},
    d2kv(E, 6, M, 3, wind(M, -1)) ++ [row("S.5", "D2-brane 6: Lambda_1+^2", E("b6p", M), g("bp", M)), row("S.5", "D2-brane 6: Lambda_1-^2", E("b6m", M), g("bm", M)), row("S.5", "D2-brane 6: Lambda_+^2 (hat)", E("c6p", M), g("ap", M)), row("S.5", "D2-brane 6: Lambda_-^2 (hat)", E("c6m", M), g("am", M)), row("S.5", "D2-brane 6: Lambda_D^2 (hat)", E("d6", M), g("ad", M)),
     row("S.5", "D2-brane 6: K_rr at u_+", tiny(at(maps:get(kk, M), fs(g("u_+", M), g("l", M)))), f(0))] ++ br6b(E, M, Q, Ia, Ib, Id).
br6b(E, M, Q, Ia, Ib, Id) ->
    [row("S.5", "D2-brane 6: xi^2(r)", E("x6", M), xi(M)), row("(DEP6)", "E/Lambda_0^0", E("DE6", M), chd(M, one(one))), row("S.5", "D2-brane 6: K_A2", E("DA6", M), Ia), row("S.5", "D2-brane 6: K_B2", E("DB6", M), Ib), row("S.5", "D2-brane 6: K_D2", E("DD6", M), Id), row("S.5", "D2-brane 6: P_phi", E("DP6", Q), chd(M, mom(M, 3, 1)))].
branelim(E) ->
    B = base2(), W = g("Lw", B), Tz = g("ta", B), E2 = fun(M) -> sq(g("E", M)) end, M1 = far(B, 1, 1), Mo = far(B#{l0 => orth()}, 1, 1), M2 = far(B#{"Lb" => g("La", B)}, 1, {W, n(W)}), M3 = far(B, 2, 1), M4 = far(B#{"pz" => f(0), "La" => f(0)}, 2, {W, f(0)}), M5 = far(B, 3, 1),
    M6 = far(B#{"tb" => Tz, "tz" => Tz, "La" => g("Lb", B)}, 3, {W, n(W)}), Rt = fun(I, M) -> X = ratio(E, "ED" ++ I ++ "x", "ED" ++ I ++ "y", M), {X, d(X, 729)} end, {R1, C1} = Rt("1", M1), {R3, C3} = Rt("3", M3), {R5, C5} = Rt("5", M5), K1 = E("lDE", M1), Eo = E("ED1c", Mo), Po = sq(g("Pb", Mo)),
    [erow("S.5", "D2-brane 1, limit: E/Lambda_0^0", K1, maps:get(ek, M1), m([K1, 3, r(3)])), erow("S.5", "D2-brane 1, limit: I_A1 = I_B1", E("lDI", M1), chd(M1, one(a2))), erow("(ED1)", "ratio of the terms", R1, f(1), C1), erow("S.5", "E^2(P, P_theta_1, P_theta_2), L1.P = 0", Eo, E2(Mo), a(Po, m(27, s(Eo, Po)))),
     erow("(ED2)", "D2-brane 2: E^2(P, P_theta)", E("ED2", M2), E2(M2)), erow("S.5", "D2-brane 3: ratio of the sides", R3, f(1), C3), erow("(ED4)", "D2-brane 4: E^2(P, P_phi)", E("ED4", M4), E2(M4)), erow("(ED5)", "D2-brane 5: ratio of the sides", R5, f(1), C5),
     erow("S.5", "D2-brane 6, limit: r_1", E("r6", M6), g("r_1", M6)), erow("(ED6)", "D2-brane 6: E^2(P, P_phi)", E("ED6", M6), E2(M6))].

title("hep-th/0511253") -> "Exact rotating membrane solutions on a G2 manifold and their semiclassical limits";
title("hep-th/0605157") -> "Rotating strings and D2-branes in type IIA reduction of M-theory on G2 manifold and their semiclassical limits".
run(Id, Dir) ->
    "hep-th/" ++ No = Id, T = bz:load(Dir, "hep-th_" ++ No), E = fun(N, Env) -> ev(maps:get(N, T), maps:filter(fun(K, _) -> is_list(K) end, Env)) end,
    bz:table(Id, title(Id), jobs(Id, E)).

%%% the equations of motion of all coordinates, also of those that are kept fixed: Y = {r, the angles}, L = W (G_00 - t^2 det G_ij) for a brane and
%%% G_00 - G_11 for a string, V0, V1, V2 = c V1 + r' d_r constant in the angles. S: the forms at Y, the metric g_rr, the factor of the flat part, W
sys(11, L) -> #{fac => fun(_) -> f(1) end, w => fun(_) -> f(1) end, forms => fun([R, Ps, Pt, Th, Tt, _, _], V) -> seven(R, L, {Ps, Pt, Th, Tt}, list_to_tuple(V)) end};
sys(10, L) ->
    R0 = d(m(2, L), 3), Q = r(R0), C = fun(R) -> r(maps:get(c2, fs(R, L))) end,
    #{fac => fun([R | _]) -> m(Q, C(R)) end, w => fun([R | _]) -> d(1, r(m(ip(Q, 3), ip(C(R), 3)))) end,
      forms => fun([R, Ps, Ta, Tb, _, _], [Dr, Dp, Da, Db, Pa, Pb]) ->
          F = fs(R, L), [A, B, D] = [r(maps:get(K, F)) || K <- [a2, b2, d2]], H = C(R), K = r(m(Q, H)), [Xa, Xb] = [m(sn(Ta), Pa), m(sn(Tb), Pb)], U = s(m(cs(Ps), Xb), m(sn(Ps), Db)), Z = a(m(sn(Ps), Xb), m(cs(Ps), Db)),
          [m([K, A, a(Xa, U)]), m([K, A, s(Da, Z)]), m([K, B, s(U, Xa)]), m([K, B, a(Da, Z)]), m([K, D, sum([Dp, m(cs(Ta), Pa), m(cs(Tb), Pb)])]), m(r(d(Q, H)), Dr)] end}.
%% length of the vector of the equations, (g^MN E_M E_N)^(1/2), so that it does not depend on the coordinates. Fl = {G_00, G_11, G_12, G_22} of the flat part
motion({Dim, Kind, Y0, V0, V1, Ce, Fl}) ->
    #{fac := Fac, w := Wf, forms := Fo} = sys(Dim, f({2, 3})), {F00, F11, F12, F22} = Fl, T2 = f({9, 16}), N = length(Y0), B = [[case I of J -> f(1); _ -> f(0) end || J <- lists:seq(1, N)] || I <- lists:seq(1, N)], Er = hd(B), Add = fun(P, K, V) -> [a(X, m(K, Z)) || {X, Z} <- lists:zip(P, V)] end,
    Vs = fun(Y) -> G = fun(X, Z) -> dot(Fo(Y, X), Fo(Y, Z)) end, Fc = Fac(Y), G00 = a(m(Fc, F00), G(V0, V0)), G11 = a(m(Fc, F11), G(V1, V1)), Grr = G(Er, Er),
        Rp = case Kind of string -> r(d(n(a(G00, G11)), Grr)); brane -> Dz = m(sq(Fc), s(m(F11, F22), sq(F12))), r(d(s(d(n(G00), T2), Dz), m(Grr, G11))) end, {Rp, case Kind of string -> Add(V1, Rp, Er); brane -> Add(scale(Ce, V1), Rp, Er) end} end,
    Gs = fun(Y, X) -> Fc = Fac(Y), P = [Fo(Y, Z) || Z <- X], G = fun(I, J, F) -> a(m(Fc, F), dot(nth(I, P), nth(J, P))) end, G end,
    Lag = fun(Y, V2) -> case Kind of
        string -> G = Gs(Y, [V0, V2]), s(G(1, 1, F00), G(2, 2, F11));
        brane -> G = Gs(Y, [V0, V1, V2]), m(Wf(Y), s(G(1, 1, F00), m(T2, s(m(G(2, 2, F11), G(3, 3, F22)), sq(G(2, 3, F12)))))) end end,
    Mom = fun(Y) -> {_, V2} = Vs(Y), Bf = [Fo(Y, E) || E <- B], Lo = fun(X) -> Q = Fo(Y, X), [dot(Q, E) || E <- Bf] end, case Kind of
        string -> [scale(f(2), Lo(V0)), scale(f(-2), Lo(V2))];
        brane -> G = Gs(Y, [V0, V1, V2]), W = Wf(Y), [L1, L2] = [Lo(V1), Lo(V2)], K = m([-2, T2, W]), [scale(m(2, W), Lo(V0)), scale(K, Add(scale(G(3, 3, F22), L1), n(G(2, 3, F12)), L2)), scale(K, Add(scale(G(2, 2, F11), L2), n(G(2, 3, F12)), L1))] end end,
    {_, V2} = Vs(Y0), H = pq_mp:ldexp({mp, 1, 0}, -90), Dirs = case Kind of string -> [V0, V2]; brane -> [V0, V1, V2] end, Df = fun(X, Z) -> d(s(X, Z), m(2, H)) end,
    Dp = [begin P = nth(I, Mom(Add(Y0, H, V))), Q = nth(I, Mom(Add(Y0, n(H), V))), [Df(X, Z) || {X, Z} <- lists:zip(P, Q)] end || {I, V} <- lists:zip(lists:seq(1, length(Dirs)), Dirs)],
    Eq = [s(Df(Lag(Add(Y0, H, E), V2), Lag(Add(Y0, n(H), E), V2)), sum([nth(I, X) || X <- Dp])) || {I, E} <- lists:zip(lists:seq(1, N), B)],
    Bf = [Fo(Y0, E) || E <- B], Up = bz:gauss([[dot(X, Z) || Z <- Bf] ++ [Q] || {X, Q} <- lists:zip(Bf, Eq)]), Nm = r(a(dot(Up, Eq), pq_mp:ldexp({mp, 1, 0}, -150))), case fl(Nm) < 1.0e-20 of true -> f(0); false -> Nm end.
nth(I, L) -> lists:nth(I, L).
wrap(X) -> C = f({2, 5}), {C, {f(-40), f(X), m(C, X), m(sq(C), X)}}.
%% the eight membranes; psi = psit, and theta = thetat = pi/2 for the last four
anglesm() ->
    R = f({13, 5}), H = half(), [W, P, Q] = [f({7, 10}), f({3, 10}), f({2, 5})], O = f(0), {C, F0} = wrap(0), Fm = {f(-40), f(1), f({1, 3}), f({1, 2})}, A = [R, f({1, 3}), f({1, 3}), f({4, 5}), f({7, 5}), f(0), f(0)], B = [R, f({1, 3}), f({1, 3}), H, H, f(0), f(0)], V = fun(Ps, Pt, Th, Tt, Ph, Pq) -> [O, Ps, Pt, Th, Tt, Ph, Pq] end,
    Z = V(O, O, O, O, O, O), L = [{1, A, V(O, O, W, P, O, O), Z, Fm}, {2, A, V(O, O, W, W, O, O), V(O, O, P, n(P), O, O), F0}, {3, A, V(W, W, O, O, O, O), V(P, n(P), O, O, O, O), F0}, {4, A, V(W, P, O, O, O, O), Z, Fm},
         {5, B, V(O, O, O, O, W, W), V(Q, Q, O, O, P, n(P)), F0}, {6, B, V(O, O, O, O, W, n(W)), V(Q, Q, O, O, P, P), F0}, {7, B, V(W, W, O, O, O, O), V(O, O, O, O, P, Q), F0}, {8, B, V(O, O, O, O, W, P), V(Q, Q, O, O, O, O), F0}],
    [row("S.4", "motion: membrane " ++ integer_to_list(I), f(0), motion({11, brane, Y, V0, V1, C, F})) || {I, Y, V0, V1, F} <- L].
%% the strings and the D2-branes; in the names of the rows, t1, t2, f1, f2, psi are theta_1, theta_2, phi_1, phi_2, psi_1. Given are psi_1, theta_1, theta_2; the velocities V0, V1 of psi_1, theta_1, theta_2, phi_1, phi_2. limit: 2^-40 from the poles, where the length is as small
angles10() ->
    R = f({13, 5}), H = half(), [W, P, Q] = [f({7, 10}), f({3, 10}), f({2, 5})], O = f(0), Ps = f({7, 10}), Ta = f({4, 5}), Tb = f({6, 5}), Nr = pq_mp:ldexp({mp, 1, 0}, -40), Z = [O, O, O, O, O, O], {C, F0} = wrap(0), {C, F1} = wrap(1),
    V = fun(X, Y, U, Pa, Pb) -> [O, X, Y, U, Pa, Pb] end, Va = V(O, W, P, O, O), Vb = V(O, W, O, O, P), Vc = V(O, O, O, W, P), Wa = V(O, Q, n(Q), O, O), Wc = V(O, O, O, Q, n(Q)), Sa = V(O, W, W, O, O), Sc = V(O, O, O, W, W),
    L = fun(Tx, K, Y, V0, V1, F, B) -> M = motion({10, K, [R | Y] ++ [O, O], V0, V1, C, F}), row(case K of string -> "S.4"; _ -> "S.5" end, "motion: " ++ Tx, O, case B =:= limit andalso fl(M) < 1.0e-10 of true -> O; false -> M end) end,
    Lz = fun(Tx, K, Y, V0, V1, F, _) -> L(Tx, K, Y, V0, V1, F, limit) end, Lx = fun(Tx, K, Y, V0, V1, F) -> L(Tx, K, Y, V0, V1, F, exact) end,
    Two = fun(Tag, K, F) -> [Lx(Tag ++ " (t1,t2): psi = 7/10", K, [Ps, Ta, Tb], Va, Z, F), Lx(Tag ++ " (t1,t2): psi = 0", K, [O, Ta, Tb], Va, Z, F),
        Lx(Tag ++ " (t1,f2): psi = 7/10, t2 = 6/5", K, [Ps, Ta, Tb], Vb, Z, F), Lx(Tag ++ " (t1,f2): psi = 0, t2 = pi/2", K, [O, Ta, H], Vb, Z, F), Lx(Tag ++ " (t1,f2): psi = t2 = pi/2", K, [H, Ta, H], Vb, Z, F),
        Lx(Tag ++ " (f1,f2): psi = 0, t = 4/5, 6/5", K, [O, Ta, Tb], Vc, Z, F), Lx(Tag ++ " (f1,f2): psi = 0, t = pi/2", K, [O, H, H], Vc, Z, F), Lz(Tag ++ " (f1,f2): psi = 7/10, t -> 0", K, [Ps, Nr, Nr], Vc, Z, F, limit)] end,
    Two("string", string, {f(-40), O, O, O}) ++ [Lx("string (t1,psi+f2): t2 -> 0", string, [Ps, Ta, Nr], V(Q, W, O, O, P), Z, {f(-40), O, O, O})] ++ Two("D2-brane", brane, F1) ++
    [Lx("D2-brane 2: psi = 7/10", brane, [Ps, Ta, Tb], Sa, Wa, F0), Lx("D2-brane 2: psi = 0", brane, [O, Ta, Tb], Sa, Wa, F0),
     Lx("D2-brane 4: psi = 0, t2 = 6/5", brane, [O, Ta, Tb], V(O, O, O, O, W), V(O, Q, O, O, O), F0), Lx("D2-brane 4: psi = 0, t2 = pi/2", brane, [O, Ta, H], V(O, O, O, O, W), V(O, Q, O, O, O), F0), Lz("D2-brane 4: psi = 0, t2 -> 0", brane, [O, Ta, Nr], V(O, O, O, O, W), V(O, Q, O, O, O), F0, limit),
     Lx("D2-brane 6: psi = 0, t = 6/5", brane, [O, Tb, Tb], Sc, Wc, F0), Lx("D2-brane 6: psi = 7/10, t = pi/2", brane, [Ps, H, H], Sc, Wc, F0), Lx("D2-brane 6: psi = 0, t = pi/2", brane, [O, H, H], Sc, Wc, F0)].
