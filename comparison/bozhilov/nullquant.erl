%% The null string and null branes, their quantization and critical dimension: hep-th/9711136. Reference: Poisson brackets of functionals and of the Fourier modes in the exact algebra of
%% superalg.erl (pq_grass, in Rust); central terms from the two-point functions of each vacuum, as finite sums of integers; central extensions from the linear equations of the Jacobi identity.
-module(nullquant).
-export([ids/0, run/2, jobs/1, ghosts/0, env/1, gpairs/0, cent/4]).
-import(bz, [row/4, row/5]).
-import(superalg, [z/0, c/1, c/2, add/2, sub/2, neg/1, sum/1, mul/2, prod/1, sc/2, d/2, inv/1, even/1, odd/2, num/1, rn/1, at0/1]).
ids() -> ["hep-th/9711136"].
run(Id, Dir) ->
    T = bz:load(Dir, "hep-th_9711136"), E = fun(K, N) -> superalg:ev(maps:get(K, T), N) end,
    bz:table(Id, "Tensionless branes and the null string critical dimension", jobs(E)).
jobs(E) -> [fun() -> put(sg, 1), F(E) end || F <- [fun algebra/1, fun charge/1, fun flowing/1, fun modes/1, fun central/1, fun extensions/1, fun super/1]].
rw(Tag, What, P, R) -> row(Tag, What, nm(P), nm(R)).
rw(Tag, What, P, R, C) -> row(Tag, What, nm(P), nm(R), nm(C)).
nm(X) when is_integer(X); is_tuple(X), tuple_size(X) =:= 2 -> bz:f(X);
nm(X) -> bz:f(num(X)).

%% plain numbers
rc(Tag, What, P, R) -> row(Tag, What, nc(P), nc(R)).
rc(Tag, What, P, R, C) -> row(Tag, What, nc(P), nc(R), nc(C)).
nc(X) when is_integer(X); is_tuple(X), tuple_size(X) =:= 2 -> bz:f(X);
nc(X) -> {A, 0, B} = superalg:body(X), bz:f({A, B}).

%%% x^mu, p_mu, mu = 0 .. 4 (the last is the added coordinate x_{D-1}); two dimensions along the brane
mus() -> [0, 1, 2, 3, 4].
eta(0) -> -1;
eta(_) -> 1.
xp() -> maps:from_list([{{K, M}, even({K, M})} || K <- [x, p], M <- mus()]).
pairs() -> [{{x, M}, {p, M}, -1} || M <- mus()].
g(K, Z) -> maps:get(K, Z).
p2(Ms, Z) -> sum([sc(eta(M), mul(g({p, M}, Z), g({p, M}, Z))) || M <- Ms]).
px(Ms, J, Z) -> sum([mul(g({p, M}, Z), d(J, g({x, M}, Z))) || M <- Ms]).
ab(X, Y, J, Ep) -> #{"ta" => neg(d(J, mul(Ep, X))), "tb" => neg(mul(d(J, Ep), Y))}.
algebra(E) ->
    Z = xp(), Ep = even(eps), B = fun(F, G) -> superalg:brk(F, even, Ep, G, Z, pairs()) end, Al = [0, 1, 2, 3], T2 = {9, 4}, Psi = fun(X) -> add(p2(Al, X), c(T2)) end, Psa = fun(J) -> fun(X) -> px(Al, J, X) end end, Ph = fun(X) -> p2(mus(), X) end, Pha = fun(J) -> fun(X) -> px(mus(), J, X) end end,
    Mix = fun(K, F1, F2) -> E(K, #{"ta" => neg(d(1, mul(Ep, F2))), "tb" => neg(mul(d(2, Ep), F1))}) end, P0 = Psi(Z),
    %% the consistency conditions: d_a lambda^0 = 0 = d_a lambda^a
    L0 = c({7, 3}), L1 = superalg:subst(even(l1), z(), superalg:s2()), L2 = superalg:subst(even(l2), superalg:s1(), z()), H0 = fun(X) -> sum([mul(L0, Psi(X)), mul(L1, (Psa(1))(X)), mul(L2, (Psa(2))(X))]) end, Hb = fun(G) -> superalg:brk(H0, even, c(1), G, Z, pairs()) end, Tr = fun(X) -> neg(add(mul(L1, d(1, X)), mul(L2, d(2, X)))) end,
    [rw("S.2", "bracket of psi_0 and psi_1", E("psb", (ab(P0, P0, 1, Ep))#{"tq" => neg(sc(T2, d(1, Ep)))}), B(Psi, Psa(1))), rw("S.2", "bracket of psi_1 and psi_2", Mix("pss", (Psa(1))(Z), (Psa(2))(Z)), B(Psa(1), Psa(2))),
     rw("S.2", "psi_0 is conserved for d_a lambda^0 = d_a lambda^a = 0", Tr(P0), Hb(Psi)), rw("(3)", "bracket of phi_0 and phi_1", E("phb", ab(Ph(Z), Ph(Z), 1, Ep)), B(Ph, Pha(1))), rw("(3)", "bracket of phi_1 and phi_2", Mix("phs", (Pha(1))(Z), (Pha(2))(Z)), B(Pha(1), Pha(2)))].

%%% the BRST charge; eta^0, eta^a: {gl, 0 | 1 | 2}, P: {pl, ..}
gen4() -> [3, 4, 5, 6].
ghosts() -> maps:merge(xp(), maps:from_list([{{K, I}, odd({K, I}, gen4())} || K <- [gl, pl], I <- [0, 1, 2]])).
gpairs() -> pairs() ++ [{{gl, I}, {pl, I}, 1} || I <- [0, 1, 2]].
env(Z) ->
    G = fun(I) -> g({gl, I}, Z) end, P = fun(I) -> g({pl, I}, Z) end,
    maps:from_list([{"Tz", p2(mus(), Z)}, {"Tj_1", px(mus(), 1, Z)}, {"Tj_2", px(mus(), 2, Z)}, {"ez", G(0)}, {"eh_1", G(1)}, {"eh_2", G(2)}, {"dv", add(d(1, G(1)), d(2, G(2)))}, {"dez_1", d(1, G(0))}, {"dez_2", d(2, G(0))}, {"Pz", P(0)}, {"Ph_1", P(1)}, {"Ph_2", P(2)}, {"dPz_1", d(1, P(0))}, {"dPz_2", d(2, P(0))}] ++
        [{"dE_" ++ [$0 + I, $0 + J], d(J, G(I))} || I <- [1, 2], J <- [1, 2]] ++ [{"dP_" ++ [$0 + I, $0 + J], d(J, P(I))} || I <- [1, 2], J <- [1, 2]]).
charge(E) ->
    Z = ghosts(), Q = fun(X) -> E("Q", env(X)) end, S = fun(X) -> superalg:flow(Q, c(1), X, gpairs()) end, S1 = S(Z), N = env(Z),
    Q2 = S(maps:map(fun(K, X) -> add(g(K, Z), mul(superalg:gen(2), X)) end, S1)), W = fun(F) -> sum([sc(rn({w, K}), pq_grass:coeff(X, [2], left)) || {{A, _} = K, X} <- maps:to_list(Q2), lists:member(A, F)]) end,
    Sq = fun(X) -> #{mz := Mz} = X, B = [sub(g({xt, M}, X), sum([mul(g({mj, J}, X), d(J, g({x, M}, X))) || J <- [1, 2]])) || M <- mus()], E("L", #{"mz" => Mz, "sq" => sum([sc(eta(M), mul(Y, Y)) || {M, Y} <- lists:zip(mus(), B)])}) end,
    Zl = maps:merge(Z, maps:from_list([{{xt, M}, even({xt, M})} || M <- mus()] ++ [{{mj, J}, even({mj, J})} || J <- [1, 2]] ++ [{mz, add(c(4), sub(even(mz), at0(even(mz))))}])), #{mz := Mz} = Zl, Pu = [mul(inv(sc(2, Mz)), sub(g({xt, M}, Zl), sum([mul(g({mj, J}, Zl), d(J, g({x, M}, Zl))) || J <- [1, 2]]))) || M <- mus()], Zp = maps:merge(Zl, maps:from_list([{{p, M}, sc(eta(M), X)} || {M, X} <- lists:zip(mus(), Pu)])),
    Lh = sub(sum([mul(g({p, M}, Zp), g({xt, M}, Zp)) || M <- mus()]), sum([mul(Mz, p2(mus(), Zp)) | [mul(g({mj, J}, Zp), px(mus(), J, Zp)) || J <- [1, 2]]])),
    [rw("S.2", "{Q, {Q, z}} = 0, z = x, p", W([x, p]), z()), rw("S.2", "{Q, {Q, z}} = 0, z = eta", W([gl]), z()), rw("S.2", "{Q, {Q, z}} = 0, z = P", W([pl]), z())] ++ [rw("S.2", "total constraint phi_" ++ integer_to_list(J), E("f" ++ integer_to_list(J), N), g({pl, J}, S1)) || J <- [0, 1, 2]] ++
    [rw("S.2", "Lagrangian density L from the Hamiltonian", Sq(Zl), Lh)] ++ [rw("S.2", "ghost Lagrangian: the coefficient of mu^" ++ integer_to_list(J), E("g" ++ integer_to_list(J), N), sub(g({pl, J}, S1), maps:get(case J of 0 -> "Tz"; _ -> "Tj_" ++ integer_to_list(J) end, N))) || J <- [0, 1, 2]].

%%% the solution of the equations of motion with H_chi; tau = s3, z^a = Lambda^a tau + sigma^a
flowing(E) ->
    [L0 | La] = [c(rn({la, J})) || J <- [0, 1, 2]], T = superalg:mono3({0, 0, 1}), Y = ghosts(), Gt = mul(L0, T), [Z1, Z2] = [add(mul(L, T), S) || {L, S} <- lists:zip(La, [superalg:s1(), superalg:s2()])], At = fun(X) -> superalg:subst(X, Z1, Z2) end, F = maps:map(fun(_, X) -> At(X) end, Y),
    N = env(F), G = fun(K) -> g(K, F) end, Eta = fun(M, X) -> sc(eta(M), X) end,
    Sol = maps:from_list([{{x, M}, E("sx", #{"yn" => G({x, M}), "gt" => Gt, "pn" => Eta(M, G({p, M}))})} || M <- mus()] ++ [{{p, M}, G({p, M})} || M <- mus()] ++ [{{gl, 0}, E("se", #{"ze" => G({gl, 0}), "gt" => Gt, "dv" => maps:get("dv", N)})}, {{pl, 0}, G({pl, 0})}] ++
        [{{gl, J}, G({gl, J})} || J <- [1, 2]] ++ [{{pl, J}, E("sP", #{"Pn" => G({pl, J}), "gt" => Gt, "dPn" => maps:get("dPz_" ++ integer_to_list(J), N)})} || J <- [1, 2]]),
    H = fun(X) -> M = env(X), sum([mul(L0, E("f0", M)) | [mul(L, E("f" ++ integer_to_list(J), M)) || {J, L} <- lists:zip([1, 2], La)]]) end, Dt = superalg:flow(H, c(1), Sol, gpairs()), W = fun(M, Ks, Fn) -> sum([sc(rn({w, K}), Fn(maps:get(K, M))) || K <- Ks]) end,
    Ms = env(Sol), Tot = [E("f" ++ integer_to_list(J), N) || J <- [0, 1, 2]], [F0 | _] = Tot,
    [rw("(5)", "equation of motion of " ++ Nm, W(Sol, Ks, fun(X) -> d(3, X) end), W(Dt, Ks, fun superalg:neg/1)) || {Nm, Ks} <- [{"x", [{x, M} || M <- mus()]}, {"p", [{p, M} || M <- mus()]}, {"eta^0", [{gl, 0}]}, {"P_0", [{pl, 0}]}, {"eta^a", [{gl, 1}, {gl, 2}]}, {"P_a", [{pl, 1}, {pl, 2}]}]] ++
    [rw("S.2", "phi_0 total on the solution", F0, E("f0", Ms))] ++ [rw("S.2", "phi_" ++ integer_to_list(J) ++ " total on the solution", E("rel", #{"fa" => lists:nth(J + 1, Tot), "gt" => Gt, "dfz" => d(J, F0)}), E("f" ++ integer_to_list(J), Ms)) || J <- [1, 2]].

%%% Fourier modes for p = 2: p^nu_k, x^nu_k = i eta X, {X_-k, p_k} = 1; c_k, b_k = -i B, {c_k, B_-k} = 1; cb^a_k, bb_{a,k}
box(N) -> [{A, B} || A <- lists:seq(-N, N), B <- lists:seq(-N, N)].
ngv({A, B}) -> {-A, -B}.
plus({A, B}, {C, D}) -> {A + C, B + D}.
mpairs() -> [{{xm, M, ngv(K)}, {pm, M, K}, -1} || M <- [0, 1], K <- box(2)] ++ [{{cm, J, K}, {bm, J, ngv(K)}, 1} || J <- [0, 1, 2], K <- box(2)].
mfields() -> V = fun(K) -> lists:member(K, [{0, 0}, {1, 0}, {0, 1}, {-1, 0}, {1, -1}]) end, maps:from_list([{{F, M, K}, case V(K) of true -> at0(even({F, M, K})); false -> z() end} || F <- [xm, pm], M <- [0, 1], K <- box(2)] ++ [{{F, J, K}, case V(K) of true -> at0(odd({F, J, K}, gen4())); false -> z() end} || F <- [cm, bm], J <- [0, 1, 2], K <- box(2)]).
md(K, Z) -> maps:get(K, Z, z()).
b0(J, K, Z) -> mul(c(0, -1), md({bm, J, K}, Z)).
xv(M, K, Z) -> mul(c(0, eta(M)), md({xm, M, K}, Z)).                         % x^nu with upper index; X has a lower one
tp() -> c({13, 2}).                                                         % (2 pi)^p: any number
%% the printed modes; the index a = 1, 2
cn(E, N, Z) -> sum([E("Cn", #{"tp" => tp(), "pp" => sc(eta(M), mul(md({pm, M, K}, Z), md({pm, M, plus(N, ngv(K))}, Z)))}) || K <- box(2), M <- [0, 1]]).
dn(E, A, N, Z) -> sum([E("Dn", #{"nna" => c(element(A, N)), "kka" => c(element(A, K)), "px" => sc(eta(M), mul(md({pm, M, K}, Z), xv(M, plus(N, ngv(K)), Z)))}) || K <- box(2), M <- [0, 1]]).
cg(E, N, Z) -> sum([E("Cg", #{"nna" => c(element(A, N)), "kka" => c(element(A, K)), "bc" => mul(b0(0, plus(N, K), Z), md({cm, A, ngv(K)}, Z))}) || K <- box(2), A <- [1, 2]]).
dg(E, A, N, Z) ->
    sum([E("Dg", #{"nna" => c(element(A, N)), "kka" => c(element(A, K)), "nnb" => c(element(B, N)), "dac" => c(dl(A, C)), "dbc" => c(dl(B, C)), "bc" => case {B, C} of {1, 1} -> mul(b0(0, plus(N, K), Z), md({cm, 0, ngv(K)}, Z)); _ -> z() end, "bbc" => mul(b0(C, plus(N, K), Z), md({cm, B, ngv(K)}, Z))}) || K <- box(2), B <- [1, 2], C <- [1, 2]]).
dl(A, A) -> 1;
dl(_, _) -> 0.
ct(E, N, Z) -> add(cn(E, N, Z), cg(E, N, Z)).
dt(E, A, N, Z) -> add(dn(E, A, N, Z), dg(E, A, N, Z)).
%% (2 pi)^p times the coefficient of exp(-i n z) in phi^tot, with p(z) = sum p_k, y(z) = - i (2 pi)^-p sum x_k, eta(z) = sum c_k, P(z) = i (2 pi)^-p sum b_k: these give (6) and {x, p} = 1 = {eta, P}
fourier(E, F, N, Z) ->
    Ti = inv(tp()), Dk = fun(A, K, X) -> mul(c(0, -element(A, K)), X) end,
    mul(tp(), sum([begin
        L = plus(N, ngv(K)), P = fun(J) -> prod([c(0, 1), Ti, b0(J, K, Z)]) end, H = fun(J) -> md({cm, J, L}, Z) end, X = fun(M) -> prod([c(0, -1), Ti, xv(M, L, Z)]) end,
        E(F, maps:from_list([{"Tz", sum([sc(eta(M), mul(md({pm, M, K}, Z), md({pm, M, L}, Z))) || M <- [0, 1]])}] ++ [{"Tj_" ++ [$0 + A], sum([sc(eta(M), mul(md({pm, M, K}, Z), Dk(A, L, X(M)))) || M <- [0, 1]])} || A <- [1, 2]] ++ [{"ez", H(0)}, {"Pz", P(0)}, {"dv", add(Dk(1, L, H(1)), Dk(2, L, H(2)))}] ++
            [{"eh_" ++ [$0 + A], H(A)} || A <- [1, 2]] ++ [{"dez_" ++ [$0 + A], Dk(A, L, H(0))} || A <- [1, 2]] ++ [{"Ph_" ++ [$0 + A], P(A)} || A <- [1, 2]] ++ [{"dPz_" ++ [$0 + A], Dk(A, K, P(0))} || A <- [1, 2]] ++ [{"dE_" ++ [$0 + A, $0 + B], Dk(B, L, H(A))} || A <- [1, 2], B <- [1, 2]] ++ [{"dP_" ++ [$0 + A, $0 + B], Dk(B, K, P(A))} || A <- [1, 2], B <- [1, 2]]))
    end || K <- box(2)])).
modes(E) ->
    Z = mfields(), N = {1, 0}, M = {0, 1}, NM = {1, 1}, NN = {-1, 0}, Gl = fun(F) -> put(glob, true), S = superalg:flow(F, c(1), Z, mpairs()), erase(glob), S end, B = fun(S, G) -> superalg:var(G, even, S, Z) end,
    [Sc, Sd1] = [Gl(F) || F <- [fun(X) -> ct(E, N, X) end, fun(X) -> dt(E, 1, N, X) end]], Ct = fun(K) -> ct(E, K, Z) end, Dt = fun(A, K) -> dt(E, A, K, Z) end, El = fun(A, K) -> c(element(A, K)) end,
    Dd = fun(A, Bi, K, L) -> sum([E("aDD", #{"dac" => c(dl(A, C)), "dbc" => c(dl(Bi, C)), "nnb" => El(Bi, K), "mma" => El(A, L), "Dt" => Dt(C, plus(K, L))}) || C <- [1, 2]]) end,
    [rw("(8)", "modes of phi_0 total, n = (1, 0)", Ct(N), fourier(E, "f0", N, Z)), rw("(8)", "modes of phi_1 total, n = (1, -1)", Dt(1, {1, -1}), fourier(E, "f1", {1, -1}, Z)), rw("(8)", "modes of phi_2 total, n = (1, 0)", Dt(2, N), fourier(E, "f2", N, Z)), rw("(9)", "bracket of C_n and C_m", z(), B(Sc, fun(X) -> ct(E, M, X) end)),
     rw("(9)", "bracket of C_n and D_{1,m}, m = -n", E("aCD", #{"nna" => El(1, N), "mma" => El(1, NN), "Ct" => Ct({0, 0})}), B(Sc, fun(X) -> dt(E, 1, NN, X) end)), rw("(9)", "bracket of C_n and D_{2,m}", E("aCD", #{"nna" => El(2, N), "mma" => El(2, M), "Ct" => Ct(NM)}), B(Sc, fun(X) -> dt(E, 2, M, X) end)),
     rw("(9)", "bracket of D_{1,n} and D_{1,m}, m = -n", Dd(1, 1, N, NN), B(Sd1, fun(X) -> dt(E, 1, NN, X) end)), rw("(9)", "bracket of D_{1,n} and D_{2,m}, m = (-1, 1)", Dd(1, 2, N, {-1, 1}), B(Sd1, fun(X) -> dt(E, 2, {-1, 1}, X) end))].

%%% central terms. An operator D_n = sum w(i, j) A_i B_j, i + j = n, [A_i, B_j} = delta_{i+j}; bosons A = p, B = x, w = -j; ghosts A = b, B = c: w = n + j for b c and for the component a of bb cb, w = j for its other
%% components. The vacuum gives <A_i B_-i> = V(i), <B_i A_-i> = V'(i) with V(i) -+ V'(-i) = 1. The central term of [D_n, D_-n] - 2 n D_0 with a normal ordered D_0: <D_n D_-n> - <D_-n D_n>
w(x, _, J) -> -J;
w(gh, N, J) -> N + J;
w(other, _, J) -> J.
stat(x) -> -1;
stat(_) -> 1.
%% Va: the operators of negative modes annihilate the vacuum (as printed); vb: those of positive modes; Z0: 1 if A_0 annihilates <0|'s partner, that is <A_0 B_0> = Z0
v(va, I, Z0) -> if I < 0 -> 1; I =:= 0 -> Z0; true -> 0 end;
v(vb, I, Z0) -> if I > 0 -> 1; I =:= 0 -> Z0; true -> 0 end.
vv(T, Vac, I, Z0) -> stat(T) * (1 - v(Vac, -I, Z0)).
two(T, Vac, N, Z0) -> lists:sum([w(T, N, J) * w(T, -N, -I) * v(Vac, I, Z0) * vv(T, Vac, J, Z0) || I <- lists:seq(-abs(N) - 1, abs(N) + 1), J <- [N - I]]).
cent(T, Vac, N, Z0) -> two(T, Vac, N, Z0) - two(T, Vac, -N, Z0).
central(E) ->
    N = 5, M = 3, C = fun(K, D, X, Be) -> E(K, #{"DD" => c(D), "nna" => c(X), "be" => c(Be), "al" => c({3, 7})}) end, Dd = 7, Ma = fun(Vac, X) -> Dd * cent(x, Vac, X, 0) end, Gh = fun(Vac, X) -> 2 * cent(gh, Vac, X, 0) end,
    %% 6 times the coefficient of n^3 in s n^3 + t n, from n = 1, 2; the critical dimension: s_x D + s_gh = 0
    Cub = fun(F) -> F(2) - 2 * F(1) end, Sx = Cub(fun(X) -> cent(x, va, X, 0) end), Cd = fun(P) -> quo(-Cub(fun(X) -> 2 * cent(gh, va, X, 0) + (P - 1) * cent(other, va, X, 0) end), Sx) end, Be = beta(26),
    %% orderings with all modes alike: <A_i B_-i> = 1/2, <B_i A_-i> = -+1/2 for every i (normal ordering), 1 and 0 for every i (particle-like); the sums over i of the two products are equal term by term, i -> i - n
    Pr = fun(T, X, I) -> w(T, X, X - I) * w(T, -X, -I) end, Al = fun(T, Va, Vb) -> F = fun(X, I) -> mulr({Pr(T, X, I), 1}, mulr(Va, Vb)) end, lists:foldl(fun superalg:radd/2, {0, 1}, lists:append([[F(N, I), mulr({-1, 1}, F(-N, I - N))] || I <- lists:seq(-20, 20)])) end,
    [rc("S.3", "central term of the matter part, D = 7, n = 5", C("c", Dd, N, 0), c(Ma(va, N)), neg(C("c", Dd, N, 0))), rc("S.3", "the same with <0| and |0> exchanged", C("c", Dd, N, 0), c(Ma(vb, N))), rc("S.3", "central term of the ghost part, n = 5", C("cg", Dd, N, 0), c(Gh(va, N)), neg(C("cg", Dd, N, 0))),
     rc("S.3", "the same with <0| and |0> exchanged", C("cg", Dd, N, 0), c(Gh(vb, N))), rc("S.3", "ghost part: the other choice for the zero modes", C("cg", Dd, M, 0), c(2 * cent(gh, vb, M, 1))),
     rc("S.3", "[D_n, D_m]: central term, |0> and <0| exchanged", C("cD", Dd, N, {3, 5}), c(add_r(Ma(vb, N) + Gh(vb, N), {2 * N * 3, 5}))), rc("S.3", "[C_n, D_m]: central term of the shift alpha", C("cC", Dd, N, 0), sc(2 * N, c({3, 7}))),
     rc("S.3", "critical dimension of the null string, p = 1", 26, Cd(1)), rc("S.3", "beta for D = 26, |0> as printed", 2, Be, -2), rc("S.3", "beta for D = 26, |0> and <0| exchanged", 2, -Be), rc("S.3", "critical dimension in a subalgebra, p = 2", E("dim", #{"pz" => c(2)}), c(Cd(2))), rc("S.3", "critical dimension in a subalgebra, p = 3", E("dim", #{"pz" => c(3)}), c(Cd(3))),
     rc("S.3", "normal ordering: central term, matter", 0, Al(x, {1, 2}, {-1, 2})), rc("S.3", "normal ordering: central term, ghosts", 0, Al(gh, {1, 2}, {1, 2})), rc("S.3", "particle-like ordering: central term, matter", 0, Al(x, {1, 1}, {0, 1})), rc("S.3", "particle-like ordering: central term, ghosts", 0, Al(gh, {1, 1}, {0, 1}))].
quo(A, B) -> S = case B < 0 of true -> -1; false -> 1 end, {S * A, S * B}.
add_r(A, {P, Q}) -> {A * Q + P, Q}.
%% 2 beta n + D c_x(n) + c_gh(n) = 0 for D = 26: beta from n = 1, the same from n = 4
beta(D) -> F = fun(X) -> -(D * cent(x, va, X, 0) + 2 * cent(gh, va, X, 0)) end, B = F(1) div 2, true = F(4) =:= 8 * B, true = F(1) =:= 2 * B, B.

%%% central extensions d(n, m) = delta_{n+m, 0} f(n): the solutions of the Jacobi identities on a box of modes, by elimination modulo a prime
-define(P, 2147483647).
%% unknowns {a, b, n}: [B_{a,n}, B_{b,-n}]; {a, n}: [A_n, B_{a,-n}]
extensions(E) ->
    B1 = [{A, 0} || A <- lists:seq(-7, 7)], B2 = [{A, B} || A <- lists:seq(-2, 2), B <- lists:seq(-2, 2)], V = fun(K) -> rn({ext, K}) end, Ld = fun(As, Bx) -> dim_bb(As, Bx) end,
    Dab = fun(A, B, N) -> num(E("dab", #{"bea" => c(V({be, A})), "beb" => c(V({be, B})), "nna" => c(element(A, N)), "nnb" => c(element(B, N))})) end, Da = fun(A, N) -> num(E("da", #{"al" => c(V(al)), "nna" => c(element(A, N))})) end,
    Sd = fun(A, _, N) -> num(E("sD", #{"sa" => c(V({s, A})), "ta" => c(V({t, A})), "nna" => c(element(A, N))})) end, Sc = fun(A, N) -> num(E("sC", #{"qa" => c(V({q, A})), "ra" => c(V({r, A})), "nna" => c(element(A, N))})) end, Tr = [{{1, 2}, {-2, 1}}, {{2, -1}, {1, 1}}, {{3, 1}, {-1, 2}}],
    Rb = fun(F, As) -> lists:foldl(fun(X, S) -> superalg:radd(S, superalg:radd({0, 1}, mulr(rn({tr, X}), res_bb(F, X)))) end, {0, 1}, [{A, N, B, M, C} || A <- As, B <- As, C <- As, {N, M} <- Tr]) end, Ra = fun(F, As) -> lists:foldl(fun(X, S) -> superalg:radd(S, mulr(rn({tr, X}), res_ab(F, X))) end, {0, 1}, [{A, N, B, M} || A <- As, B <- As, {N, M} <- Tr]) end,
    [rw("App.", "p = 1: independent central terms of [B_n, B_m]", 2, Ld([1], B1)), rw("App.", "p = 1: independent central terms of [A_n, B_m]", 2, dim_ab([1], B1)), rw("App.", "p = 2: independent central terms of [B_{a,n}, B_{b,m}]", 2, Ld([1, 2], B2)), rw("App.", "p = 2: independent central terms of [A_n, B_{a,m}]", 1, dim_ab([1, 2], B2)),
     rw("App.", "d_{ab} in the Jacobi identity, p = 2", 0, Rb(Dab, [1, 2])), rw("App.", "d_a in the Jacobi identity, p = 2", 0, Ra(Da, [1, 2])), rw("App.", "subalgebra a = 1: [B, B] in the Jacobi identity", 0, Rb(Sd, [1])), rw("App.", "subalgebra a = 2: [A, B] in the Jacobi identity", 0, Ra(Sc, [2]))].
mulr({A, B}, {C, D}) -> superalg:radd({A * C, B * D}, {0, 1}).
%% the central part of [B_{a,n}, [B_{b,m}, B_{c,l}]] + cyclic with l = -n-m: a list {Coefficient, a, b, n} for the terms f_{ab}(n)
jac_bb({A, N, B, M, C}) ->
    L = ngv(plus(N, M)), T = fun(A1, N1, B1, M1, C1, L1) -> [{element(C1, M1), A1, B1, N1}, {-element(B1, L1), A1, C1, N1}] end, T(A, N, B, M, C, L) ++ T(B, M, C, L, A, N) ++ T(C, L, A, N, B, M).
res_bb(F, X) -> lists:foldl(fun({K, A, B, N}, S) -> superalg:radd(S, mulr({K, 1}, F(A, B, N))) end, {0, 1}, jac_bb(X)).
%% [A_l, [B_{a,n}, B_{b,m}]] = [[A_l, B_{a,n}], B_{b,m}] - [[A_l, B_{b,m}], B_{a,n}], l = -n-m; f_a(l): [A_l, B_{a,-l}]
jac_ab({A, N, B, M}) -> L = ngv(plus(N, M)), [{element(B, N), A, L}, {-element(A, M), B, L}, {-(element(A, L) - element(A, N)), B, plus(L, N)}, {element(B, L) - element(B, M), A, plus(L, M)}].
res_ab(F, X) -> lists:foldl(fun({K, A, N}, S) -> superalg:radd(S, mulr({K, 1}, F(A, N))) end, {0, 1}, jac_ab(X)).
dim_bb(As, Bx) ->
    In = fun(N) -> lists:member(N, Bx) end, U = [{A, B, N} || A <- As, B <- As, N <- Bx], Anti = [[{1, {A, B, N}}, {1, {B, A, ngv(N)}}] || {A, B, N} <- U], J = [[{K, {P, Q, R}} || {K, P, Q, R} <- jac_bb({A, N, B, M, C})] || A <- As, B <- As, C <- As, N <- Bx, M <- Bx, In(plus(N, M))], length(U) - rank(Anti ++ J).
dim_ab(As, Bx) -> In = fun(N) -> lists:member(N, Bx) end, length(As) * length(Bx) - rank([[{K, {P, Q}} || {K, P, Q} <- jac_ab({A, N, B, M})] || A <- As, B <- As, N <- Bx, M <- Bx, In(plus(N, M))]).
rank(Rows) -> maps:size(lists:foldl(fun(R, Pv) -> V = lists:foldl(fun({K, U}, M) -> maps:update_with(U, fun(X) -> md_p(X + K) end, md_p(K), M) end, #{}, R), case reduce(maps:filter(fun(_, X) -> X =/= 0 end, V), Pv) of none -> Pv; {U, W} -> Pv#{U => W} end end, #{}, Rows)).
md_p(X) -> ((X rem ?P) + ?P) rem ?P.
reduce(V, _) when map_size(V) =:= 0 -> none;
reduce(V, Pv) -> U = lists:min(maps:keys(V)), X = maps:get(U, V), case Pv of #{U := W} -> reduce(maps:filter(fun(_, Y) -> Y =/= 0 end, maps:fold(fun(K, Y, M) -> maps:update_with(K, fun(Q) -> md_p(Q - X * Y) end, md_p(-X * Y), M) end, V, W)), Pv); _ -> I = inv_p(X, ?P - 2, 1), {U, maps:map(fun(_, Y) -> md_p(Y * I) end, V)} end.
inv_p(_, 0, R) -> R;
inv_p(B, E, R) -> inv_p(B * B rem ?P, E div 2, case E band 1 of 1 -> R * B rem ?P; _ -> R end).

%%% the supersymmetric algebra (12): its Jacobi identity for T_a^A, T_b^B, T_0 with A different from B. X = int f T_1^A acts on T_0 by the printed bracket: {T_0, T_1^A} = [T_0 + T_0] d_1 delta
super(E) ->
    T = even(t0), [F, G] = [even(ff), even(gg)], Act = fun(J, H, X) -> neg(E("s12", #{"ta" => mul(H, d(J, X)), "tb" => sum([mul(H, z()), sc(2, mul(d(J, H), X))])})) end,
    Lhs = sub(Act(1, F, Act(2, G, T)), Act(2, G, Act(1, F, T))),
    %% the same T_a for all A: the bracket of T_1[f], T_2[g] is T_2[f d_1 g] - T_1[g d_2 f], up to the common sign
    One = neg(sub(Act(2, mul(F, d(1, G)), T), Act(1, mul(G, d(2, F)), T))),
    [rw("(12)", "Jacobi identity of T_1^A, T_2^B, T_0, A not equal to B", z(), Lhs), rw("(12)", "the same for one common set T_a", One, Lhs)].
