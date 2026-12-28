%% Tensionless superbranes: hep-th/9806134, hep-th/9901153, hep-th/9901160. Reference: the graded Poisson brackets of the constraints as functionals of the canonical variables, the equations of
%% motion from the Hamiltonian, the variations of the action, all in the exact superspace algebra of superalg.erl. The numbers in the table are a fixed linear combination of all coefficients
%% of an element of the algebra. Spinors: v^{+-} and D^alpha as in the paper; the functions with a free spinor index are contracted with constant spinors k, l.
-module(superbranes).
-export([ids/0, run/2]).
-compile([export_all, nowarn_export_all]).
-import(bz, [row/4, row/5]).
-import(superalg, [z/0, c/1, c/2, add/2, sub/2, neg/1, sum/1, mul/2, prod/1, sc/2, d/2, inv/1, root/1, dot/2, ldot/2, up/1, vec/1, vadd/2, vsc/2, app/3, slash/3, even/1, odd/2, flow/4, brk/6, var/4, num/1, rn/1, at0/1]).
ids() -> ["hep-th/9806134", "hep-th/9901153", "hep-th/9901160"].
run(Id, Dir) ->
    T = bz:load(Dir, [case C of $/ -> $_; _ -> C end || C <- Id]), bz:table(Id, "Tensionless superbranes", jobs(Id, fun(K, N) -> superalg:ev(maps:get(K, T), N) end)).
jobs(Id, E) ->
    put(sg, 1), H = superalg:harmonics(), N = case Id of "hep-th/9901160" -> 2; _ -> 1 end, J = fun(F) -> fun() -> put(sg, 1), put(harm, H), put(susy, N), put(id, Id), F(E) end end,
    Ham = [fun constraints/1, fun appendix/1, fun harmonic/1, fun decomposition/1, fun hats/1, fun lorentz/1, fun brst/1], Lag = [fun motion/1, fun action/1, fun kappa/1], [J(F) || F <- case Id of "hep-th/9806134" -> Ham; "hep-th/9901153" -> Lag; _ -> Lag ++ Ham end].
rw(Tag, What, P, R) -> row(tag(Tag), What, nm(P), nm(R)).
rw(Tag, What, P, R, C) -> row(tag(Tag), What, nm(P), nm(R), nm(C)).
tag("S.b") -> case get(susy) of 1 -> "S.2"; _ -> "S.3" end;                       % the Hamiltonian formulation: Section 2 of hep-th/9806134, 3 of 9901160
tag("S.l") -> case get(susy) of 1 -> "S.3"; _ -> "S.2" end;                       % the Lagrangian formulation: Section 3 of hep-th/9901153, 2 of 9901160
tag("(L)") -> case get(susy) of 1 -> "S.3"; _ -> "(L)" end;
tag("(diff)") -> case get(susy) of 1 -> "(r)"; _ -> "(diff)" end;
tag(T) -> T.
%% an equality of functions: the values and the first derivatives at the point 0
rj(Tag, What, P, R) -> J = fun(X) -> sum([X | [sc(rn({jet, K}), d(K, X)) || K <- [1, 2, 3]]]) end, rw(Tag, What, J(P), J(R)).
nm(X) -> bz:f(num(X)).

%%% fields: polynomials of sigma^1, sigma^2; four odd generators 3 .. 6
l16() -> lists:seq(0, 15).
sus() -> lists:seq(1, get(susy)).
fields() ->
    G = [3, 4, 5, 6], #{vp := Vp, vm := Vm, ua := Ua} = get(harm), Uv = superalg:null(Vp),
    P0 = [even({p, M}) || M <- lists:seq(0, 9)], B = superalg:body(ldot(P0, Uv)), {X, 0, D} = B, [{Mk, {Y, 0, Dy}} | _] = [{M, V} || {M, U} <- lists:zip(lists:seq(0, 9), Uv), M > 0, {Q, _, _} = V <- [superalg:body(U)], Q =/= 0],       % p^+ = 9/4 at sigma = 0
    Sh = c(superalg_div(superalg:radd({9, 4}, {-X, D}), {Y, Dy})), P = [case M of Mk -> add(Pm, Sh); _ -> Pm end || {M, Pm} <- lists:zip(lists:seq(0, 9), P0)],
    maps:from_list([{{x, M}, even({x, M})} || M <- lists:seq(0, 9)] ++ [{{p, M}, Pm} || {M, Pm} <- lists:zip(lists:seq(0, 9), P)] ++ [{{th, A, I}, odd({th, A, I}, G)} || A <- sus(), I <- l16()] ++ [{{pt, A, I}, odd({pt, A, I}, G)} || A <- sus(), I <- l16()] ++
        [{{ps, A, I}, odd({ps, A, I}, G)} || A <- sus(), I <- lists:seq(1, 8)] ++ [{{v, p, I}, W} || {I, W} <- lists:zip(l16(), Vp)] ++ [{{v, m, I}, W} || {I, W} <- lists:zip(l16(), Vm)] ++ [{{u, A, M}, W} || {A, U} <- lists:zip(lists:seq(1, 8), Ua), {M, W} <- lists:zip(lists:seq(0, 9), U)] ++
        [{{pv, S, I}, c(rn({pv, S, I}))} || S <- [p, m], I <- l16()] ++ [{{pu, A, M}, c(rn({pu, A, M}))} || A <- lists:seq(1, 8), M <- lists:seq(0, 9)]).
superalg_div({A, B}, {C, D}) -> case C * B < 0 of true -> {-A * D, -B * C}; false -> {A * D, B * C} end.
pairs() -> [{{x, M}, {p, M}, -1} || M <- lists:seq(0, 9)] ++ [{{th, A, I}, {pt, A, I}, 1} || A <- sus(), I <- l16()] ++ [{{ps, A, I}, {ps, A, I}, c(0, -1)} || A <- sus(), I <- lists:seq(1, 8)].
jpairs() -> [{{x, M}, {p, M}, -1} || M <- lists:seq(0, 9)] ++ [{{ps, A, I}, {ps, A, I}, c(0, -1)} || A <- sus(), I <- lists:seq(1, 8)].
gpairs() -> [{{v, S, I}, {pv, S, I}, -1} || S <- [p, m], I <- l16()] ++ [{{u, A, M}, {pu, A, M}, -1} || A <- lists:seq(1, 8), M <- lists:seq(0, 9)].
fv(K, Z) when K =:= x; K =:= p -> [maps:get({K, M}, Z) || M <- lists:seq(0, 9)].
fs(K, A, Z) -> [maps:get({K, A, I}, Z) || I <- l16()].
fu(K, A, Z) -> [maps:get({K, A, M}, Z) || M <- lists:seq(0, 9)].
dl(J, L) -> [d(J, X) || X <- L].
%% constant spinors, one for each supersymmetry
kl(N) -> [[c(rn({N, A, I})) || I <- l16()] || A <- sus()].
con(K, F) -> sum([dot(X, F(A)) || {A, X} <- lists:zip(sus(), K)]).
eps() -> even(eps).

%%% T_0, T_j, D: D^alpha = -i p_theta^alpha - (p-slash theta)^alpha, H = up; with lower index H = low
t0(Z) -> P = fv(p, Z), ldot(P, P).
dal(E, H, A, Z) -> [E("D", #{"pt" => X, "pst" => Y}) || {X, Y} <- lists:zip(fs(pt, A, Z), slash(H, fv(p, Z), fs(th, A, Z)))].
tj(E, J, Z) -> E("Tj", #{"px" => dot(fv(p, Z), dl(J, fv(x, Z))), "pth" => sum([dot(fs(pt, A, Z), dl(J, fs(th, A, Z))) || A <- sus()])}).
%% index 10 = down position of P-slash: p-slash with p_mu sigma^mu
ab(X, Y, J, Ep) -> #{"ta" => neg(d(J, mul(Ep, X))), "tb" => neg(mul(d(J, Ep), Y))}.
constraints(E) ->
    Z = fields(), Pr = pairs(), Ep = eps(), B = fun(F, Par, G) -> brk(F, Par, Ep, G, Z, Pr) end, {K, L} = {kl(k), kl(l)}, T0 = fun t0/1, Tj = fun(J) -> fun(X) -> tj(E, J, X) end end,
    D = fun(W, H) -> fun(X) -> con(W, fun(A) -> dal(E, H, A, X) end) end end, P = fv(p, Z), Tq = t0(Z), Kp = fun(H) -> con(K, fun(A) -> slash(H, P, lists:nth(A, L)) end) end,
    %% T_alpha = p-slash_{alpha beta} D^beta
    Ta = fun(W) -> fun(X) -> con(W, fun(A) -> slash(low, fv(p, X), dal(E, up, A, X)) end) end end, [T1, T2] = [(Tj(J))(Z) || J <- [1, 2]], Dk = (D(K, low))(Z), Tk = (Ta(K))(Z),
    R = B(Ta(K), odd, Ta(L)), Pt = mul(E("bTT", #{"pkl" => Kp(low), "Tz" => Tq}), Ep),
    Irr = fun(S) -> con(K, fun(A) -> Da = dal(E, up, A, Z), [E("dep", #{"psT" => X, "Da" => Y, "Tz" => sc(S, Tq)}) || {X, Y} <- lists:zip(slash(up, P, slash(low, P, Da)), Da)] end) end,
    [rw("S.b", "bracket of T_0 and T_1", E("b0j", ab(Tq, Tq, 1, Ep)), B(T0, even, Tj(1))), rw("S.b", "bracket of T_0 and D", z(), B(T0, even, D(K, low))), rw("S.b", "bracket of T_1 and T_2", E("bjk", #{"ta" => neg(d(1, mul(Ep, T2))), "tb" => neg(mul(d(2, Ep), T1))}), B(Tj(1), even, Tj(2))),
     rw("S.b", "bracket of T_1 and D", E("bjD", ab(Dk, z(), 1, Ep)), B(Tj(1), even, D(K, low))), rw("S.b", "bracket of D and D", mul(E("bDD", #{"pkl" => Kp(low)}), Ep), B(D(K, low), odd, D(L, low))),
     rw("S.b", "bracket of T_1 and T_alpha", E("bjT", ab(Tk, Tk, 1, Ep)), B(Tj(1), even, Ta(K))), rw("S.b", "bracket of T_alpha and T_beta", Pt, R, neg(Pt)), rw("S.b", "dependence of T_alpha and T_0", Irr(1), z(), Irr(-1))].

%%% the conventions of the appendix
appendix(E) ->
    W = hd(kl(w)), Ks = hd(kl(k)), Q = fun(H, Ms, X) -> lists:foldr(fun(M, {S, Y}) -> {case S of up -> low; low -> up end, app(S, M, Y)} end, {H, X}, Ms) end, V = fun(Ms) -> {_, Y} = Q(up, Ms, W), dot(Ks, Y) end,
    An = fun(Ms) -> Pm = perms(Ms), sum([sc({S, length(Pm)}, V(P)) || {S, P} <- Pm]) end, W2 = hd(kl(v)), Vt = fun(Ms) -> Pm = perms(Ms), sum([sc({S, length(Pm)}, begin {_, Y} = Q(up, P, Ks), dot(W, Y) end) || {S, P} <- Pm]) end,
    F = fun(A, B, C, D) -> sum([sc(superalg:eta(M), mul(dot(A, app(up, M, B)), dot(C, app(up, M, D)))) || M <- lists:seq(0, 9)]) end, W3 = hd(kl(q)),
    Cl = fun(M, N) -> E("cl", #{"de" => case M =:= N of true -> sc(superalg:eta(M), dot(Ks, W)); false -> z() end}) end,
    Sx = fun(M, Ns) -> E("sx", #{"sa" => An([M | Ns]), "sb" => sum([case N =:= M of true -> sc(superalg:eta(M) * (1 - 2 * (I rem 2)), An(lists:delete(N, Ns))); false -> z() end || {I, N} <- lists:zip(lists:seq(1, length(Ns)), Ns)])}) end,
    Lh = fun(M, Ns) -> Pm = perms(Ns), sum([sc({S, length(Pm)}, V([M | P])) || {S, P} <- Pm]) end, Ss = fun(S, Ms) -> E("ss", #{"ms" => c(1 - 2 * (S rem 2)), "st" => Vt(Ms)}) end,
    G11 = [begin Y = lists:foldr(fun(M, X) -> app(case (M rem 2) of 1 -> H1; 0 -> H2 end, M, X) end, W, lists:seq(0, 9)), dot(Ks, Y) end || {H1, H2} <- [{up, low}, {low, up}]],
    [rw("App.", "sigma-matrices: anticommutator, mu = nu = 0", Cl(0, 0), sc(2, V([0, 0]))), rw("App.", "sigma-matrices: anticommutator, mu = nu = 4", Cl(4, 4), sc(2, V([4, 4]))), rw("App.", "sigma-matrices: anticommutator, mu = 3, nu = 7", Cl(3, 7), add(V([3, 7]), V([7, 3]))),
     rw("App.", "symmetry of sigma_mu", Ss(0, [3]), An([3])), rw("App.", "symmetry of sigma_{mu nu rho}", Ss(1, [1, 4, 6]), An([1, 4, 6])), rw("App.", "symmetry of sigma with five indices", Ss(2, [0, 2, 3, 5, 9]), An([0, 2, 3, 5, 9])),
     rw("App.", "product of sigma^mu and sigma^{nu rho}", Sx(2, [2, 5]), Lh(2, [2, 5])), rw("App.", "product of sigma^mu and sigma^{nu rho lambda}", Sx(5, [1, 5, 8]), Lh(5, [1, 5, 8])), rw("App.", "Fierz identity", z(), sum([F(W, Ks, W2, W3), F(Ks, W2, W, W3), F(W2, W, Ks, W3)])),
     rw("App.", "Gamma^11: the two blocks have opposite signs", neg(lists:nth(2, G11)), hd(G11))].
perms([]) -> [{1, []}];
perms(L) -> [{S * (1 - 2 * (I rem 2)), [X | P]} || {I, X} <- lists:zip(lists:seq(0, length(L) - 1), L), {S, P} <- perms(lists:sublist(L, I) ++ lists:nthtail(I + 1, L))].

%%% the harmonics: sigma^+-, sigma^a acting on spinors; w sigma^a sigma^b p = w_alpha sigma^{a alpha gamma} sigma^b_{gamma beta} p^beta
sv(p, Z) -> superalg:null(fs(v, p, Z));
sv(m, Z) -> superalg:null(fs(v, m, Z));
sv(A, Z) when is_integer(A) -> fu(u, A, Z);
sv({M}, Z) -> sum_v([vsc(X, fu(u, A, Z)) || {A, X} <- lists:zip(lists:seq(1, 8), M)]).
sum_v(L) -> lists:foldl(fun superalg:vadd/2, [z() || _ <- lists:seq(0, 9)], L).
%% slash with a vector with lower index: V_mu sigma^mu
ch([], _, W, _) -> W;
ch([V | T], H, W, Z) -> slash(H, case V of {vec, X} -> X; _ -> sv(V, Z) end, ch(T, case H of up -> low; low -> up end, W, Z)).
%% sigma^{ab} = (sigma^a sigma^b - sigma^b sigma^a)/2 between two others
chab(L, A, B, R, H, W, Z) -> vsc(c({1, 2}), vadd(ch(L ++ [A, B] ++ R, H, W, Z), [neg(X) || X <- ch(L ++ [B, A] ++ R, H, W, Z)])).
i_ab(E, A, B, Z) ->
    S = fun(S) -> dot(fs(v, S, Z), chab([], A, B, [], up, fs(pv, S, Z), Z)) end,
    E("Iab", #{"uab" => dot(sv(A, Z), upv(pvu(B, Z))), "uba" => dot(sv(B, Z), upv(pvu(A, Z))), "vsp" => S(p), "vsm" => S(m)}).
upv(X) -> X.
pvu(A, Z) when is_integer(A) -> fu(pu, A, Z);                                 % p_u^{a nu}, nu upper
pvu({M}, Z) -> sum_v([vsc(X, fu(pu, A, Z)) || {A, X} <- lists:zip(lists:seq(1, 8), M)]).
i_r(E, Z) -> E("Ir", #{"vsp" => dot(fs(v, p, Z), fs(pv, p, Z)), "vsm" => dot(fs(v, m, Z), fs(pv, m, Z))}).
i_s(E, S, A, Z) -> O = case S of p -> m; m -> p end, E("I" ++ atom_to_list(S), #{"uab" => dot(sv(S, Z), pvu(A, Z)), "vsp" => dot(fs(v, O, Z), ch([S, A], up, fs(pv, O, Z), Z))}).
so8(K) -> {[c(rn({so8, K, I})) || I <- lists:seq(1, 8)]}.
gb(F, G, Z) -> put(glob, true), R = brk(F, even, c(1), G, Z, gpairs()), erase(glob), R.
harmonic(E) ->
    Z = fields(), [A, B, C, D] = Ab = [{"a", so8(a)}, {"b", so8(b)}, {"c", so8(c)}, {"d", so8(d)}], {_, {Va}} = A, _ = {B, C, D}, V = fun({_, X}) -> X end,
    Cx = maps:from_list([{"Cx_" ++ X ++ Y, dot(element(1, U), element(1, W))} || {X, U} <- Ab, {Y, W} <- Ab]), Io = maps:from_list([{"Io_" ++ X ++ Y, i_ab(E, U, W, Z)} || {X, U} <- Ab, {Y, W} <- Ab]),
    Is = maps:from_list([{"I" ++ atom_to_list(S) ++ "_" ++ X, i_s(E, S, U, Z)} || {X, U} <- Ab, S <- [p, m]]), N = (maps:merge(maps:merge(Cx, Io), Is))#{"Ir" => i_r(E, Z)},
    Ia = fun(X, Y) -> fun(Q) -> i_ab(E, V(X), V(Y), Q) end end, Si = fun(S, X) -> fun(Q) -> i_s(E, S, V(X), Q) end end, Ir = fun(Q) -> i_r(E, Q) end, Up = sv(p, Z), Um = sv(m, Z),
    [rw("S.b", "harmonics: squares of u^+ and u^-", z(), add(ldot(Up, Up), sc(2, ldot(Um, Um)))), rw("S.b", "harmonics: product of u^+ and u^-", c(-1), ldot(Up, Um)), rw("S.b", "harmonics: u^+ and u^- with u^a", z(), add(ldot(Up, sv(V(A), Z)), sc(2, ldot(Um, sv(V(A), Z))))), rw("S.b", "harmonics: product of u^a and u^b", maps:get("Cx_ab", N), ldot(sv({Va}, Z), sv(V(B), Z))),
     rw("S.b", "bracket of I^ab and I^cd", E("aII", N), gb(Ia(A, B), Ia(C, D), Z)), rw("S.b", "bracket of I^-+ and I^+a", E("aRIp", N), gb(Ir, Si(p, A), Z)), rw("S.b", "bracket of I^-+ and I^-a", E("aRIm", N), gb(Ir, Si(m, A), Z)),
     rw("S.b", "bracket of I^ab and I^+c", E("aIIp", N), gb(Ia(A, B), Si(p, C), Z)), rw("S.b", "bracket of I^ab and I^-c", E("aIIm", N), gb(Ia(A, B), Si(m, C), Z)), rw("S.b", "bracket of I^+a and I^-b", E("aPM", N), gb(Si(p, A), Si(m, B), Z)),
     rw("S.b", "bracket of I^+a and I^+b", z(), gb(Si(p, A), Si(p, B), Z)), rw("S.b", "bracket of I^-a and I^-b", z(), gb(Si(m, A), Si(m, B), Z))].

%%% D^a, G^a and the constraints with the variables Psi
pplus(Z) -> dot(up(fv(p, Z)), sv(p, Z)).
dau(E, A, Z) -> dal(E, up, A, Z).
%% D^a = (v^+ sigma^a p-slash)_beta D^beta, G^a = (1/2)(v^- sigma^a sigma^+)_beta D^beta
d_a(E, A, V, Z) -> dot(fs(v, p, Z), ch([V, {vec, fv(p, Z)}], up, dau(E, A, Z), Z)).
g_a(E, A, V, Z) -> E("Ga", #{"vD" => dot(fs(v, m, Z), ch([V, p], up, dau(E, A, Z), Z))}).
psa(A, V, Z) -> Ps = [maps:get({ps, A, I}, Z) || I <- lists:seq(1, 8)], case V of {M} -> dot(M, Ps); I -> lists:nth(I, Ps) end.
gh_a(E, A, V, Z) -> add(g_a(E, A, V, Z), E("Gh", #{"pp" => pplus(Z), "Ps" => psa(A, V, Z)})).
%% (p-slash sigma^+ sigma^a v^-)^alpha X_a
psg(X, Z) -> ch([{vec, fv(p, Z)}, p], up, slash(up, sum_v([vsc(Xa, fu(u, A, Z)) || {A, Xa} <- lists:zip(lists:seq(1, 8), X)]), fs(v, m, Z)), Z).
sgv(X, Z) -> slash(up, sum_v([vsc(Xa, fu(u, A, Z)) || {A, Xa} <- lists:zip(lists:seq(1, 8), X)]), fs(v, p, Z)).
%% odd coefficients stand to the right of the even spinors, so the order does not matter
that(E, A, Z) -> Pp = pplus(Z), [E("Th2", #{"pp" => Pp, "Da" => X, "sP" => Y}) || {X, Y} <- lists:zip(dau(E, A, Z), psg([psa(A, I, Z) || I <- lists:seq(1, 8)], Z))].
tjh(E, J, Z) -> E("Tjh", #{"Tj" => tj(E, J, Z), "psp" => sum([mul(X, d(J, X)) || A <- sus(), I <- lists:seq(1, 8), X <- [psa(A, I, Z)]])}).
%% j^{ab} = (i/4)(v^- sigma_c sigma^{ab} sigma^+ sigma_d v^-) Psi^c Psi^d
jab(E, A, B, Z) -> E("jab", #{"jj" => sum([begin L = slash_l(psu(S, Z), fs(v, m, Z)), R = slash(up, psu(S, Z), fs(v, m, Z)), dot(L, chab([], A, B, [p], low, R, Z)) end || S <- sus()])}).
psu(S, Z) -> sum_v([vsc(psa(S, I, Z), fu(u, I, Z)) || I <- lists:seq(1, 8)]).
slash_l(P, W) -> slash(up, P, W).                                            % (w sigma_c)^alpha = sigma_c w: symmetric matrices
pb(Z) -> {[dot(up(fv(p, Z)), fu(u, I, Z)) || I <- lists:seq(1, 8)]}.
jma(E, A, Z) -> E("jma", #{"pp" => pplus(Z), "jp" => jab(E, A, pb(Z), Z)}).
decomposition(E) ->
    Z = fields(), Pr = pairs(), Ep = eps(), B = fun(F, Par, G) -> brk(F, Par, Ep, G, Z, Pr) end, {K, _} = {kl(k), kl(l)}, Pp = pplus(Z), [Va, Vb] = [so8(a), so8(b)], Cab = dot(element(1, Va), element(1, Vb)), Rg = lists:seq(1, 8), S1 = hd(lists:reverse(sus())),
    Zp = fun(F) -> [F(I) || I <- Rg] end, Dc = fun(X) -> con(K, fun(A) -> dau(E, A, X) end) end,
    Rev = con(K, fun(A) -> [E("rev", #{"pp" => Pp, "sD" => X, "sG" => Y}) || {X, Y} <- lists:zip(sgv(Zp(fun(I) -> d_a(E, A, I, Z) end), Z), psg(Zp(fun(I) -> g_a(E, A, I, Z) end), Z))] end),
    Th1 = con(K, fun(A) -> [E("Th1", #{"pp" => Pp, "sD" => X, "sG" => Y}) || {X, Y} <- lists:zip(sgv(Zp(fun(I) -> d_a(E, A, I, Z) end), Z), psg(Zp(fun(I) -> gh_a(E, A, I, Z) end), Z))] end), N = #{"Cx_ab" => Cab, "pp" => Pp, "Tz" => t0(Z)},
    Vec = fun() -> A = [even({vv, M}) || M <- lists:seq(0, 9)], Dn = fun(U) -> ldot(A, U) end, {Up, Um} = {sv(p, Z), sv(m, Z)}, Q = lists:zip([Up, Um], [Dn(Um), Dn(Up)]), I = 4, [{U1, A1}, {U2, A2}] = Q, W = sum_v([vsc(Dn(fu(u, J, Z)), fu(u, J, Z)) || J <- Rg]),
        [rw("S.3", "a vector by its harmonic components", E("vec", #{"uAp" => mul(lists:nth(I, U1), A1), "uAm" => mul(lists:nth(I, U2), A2), "uAa" => lists:nth(I, W)}), lists:nth(I, A))] end,
    [rw("(rev)", "decomposition of D", Rev, Dc(Z)), rw("S.b", "bracket of D^a and D^b", mul(E("bDa", N), Ep), B(fun(X) -> d_a(E, S1, Va, X) end, odd, fun(X) -> d_a(E, S1, Vb, X) end)), rw("S.b", "bracket of D^a and G^b", z(), B(fun(X) -> d_a(E, S1, Va, X) end, odd, fun(X) -> g_a(E, S1, Vb, X) end)),
     rw("S.b", "bracket of G^a and G^b", mul(E("bGa", N), Ep), B(fun(X) -> g_a(E, S1, Va, X) end, odd, fun(X) -> g_a(E, S1, Vb, X) end)), rw("S.b", "bracket of the new G^a and G^b", z(), B(fun(X) -> gh_a(E, S1, Va, X) end, odd, fun(X) -> gh_a(E, S1, Vb, X) end)),
     rw("S.b", "the two forms of the new T_alpha", Th1, con(K, fun(A) -> that(E, A, Z) end))] ++ case get(susy) of 1 -> Vec(); _ -> [] end.

%%% the algebra of the new constraints
hats(E) ->
    Z = fields(), Pr = pairs(), Ep = eps(), B = fun(F, Par, G) -> brk(F, Par, Ep, G, Z, Pr) end, {K, L} = {kl(k), kl(l)}, Tj = fun(J) -> fun(X) -> tjh(E, J, X) end end, Th = fun(W) -> fun(X) -> con(W, fun(A) -> that(E, A, X) end) end end,
    [T1, T2] = [(Tj(J))(Z) || J <- [1, 2]], Tq = t0(Z), Tk = (Th(K))(Z), Spk = con(K, fun(A) -> ch([p], up, lists:nth(A, L), Z) end),
    %% global generators on a density without x
    Dz = fun(I, J) -> put(glob, true), G = flow(I, c(1), Z, gpairs()), erase(glob), maps:merge(G, case J of none -> #{}; _ -> flow(J, c(1), Z, jpairs()) end) end, Gb = fun(I, J, G) -> var(G, even, Dz(I, J), Z) end, {Va, Vb} = {so8(a), so8(b)}, Pp = pplus(Z), Pa = dot(element(1, Va), element(1, pb(Z))),
    Ps = fun(A) -> {[psa(A, I, Z) || I <- lists:seq(1, 8)]} end, SP = con(K, fun(A) -> chab([p], Va, Ps(A), [], up, fs(v, m, Z), Z) end), SQ = con(K, fun(A) -> ch([p, Va, Ps(A)], up, fs(v, m, Z), Z) end),
    Im = fun(X) -> E("hmT", #{"pp" => Pp, "pTk" => mul(Pa, Tk), "sPT" => mul(X, Tq)}) end,
    [rw("S.b", "new constraints: T_0 and T_1", E("h0j", ab(Tq, Tq, 1, Ep)), B(fun t0/1, even, Tj(1))), rw("S.b", "new constraints: T_1 and T_2", E("hjk", #{"ta" => neg(d(1, mul(Ep, T2))), "tb" => neg(mul(d(2, Ep), T1))}), B(Tj(1), even, Tj(2))),
     rw("S.b", "new constraints: T_1 and T_alpha", E("hjT", ab(Tk, Tk, 1, Ep)), B(Tj(1), even, Th(K))), rw("S.b", "new constraints: T_alpha and T_beta", mul(E("hTT", #{"spkl" => Spk, "Tz" => Tq}), Ep), B(Th(K), odd, Th(L))),
     rw("S.b", "new constraints: I^-+ and T_alpha", E("hRT", #{"Tk" => Tk}), Gb(fun(X) -> i_r(E, X) end, none, Th(K))), rw("S.b", "new constraints: I^+a and T_alpha", z(), Gb(fun(X) -> i_s(E, p, Va, X) end, none, Th(K))),
     rw("S.b", "new constraints: I^ab and T_alpha", z(), Gb(fun(X) -> i_ab(E, Va, Vb, X) end, fun(X) -> jab(E, Va, Vb, X) end, Th(K))),
     rw("S.b", "new constraints: I^-a and T_alpha", Im(SP), Gb(fun(X) -> i_s(E, m, Va, X) end, fun(X) -> jma(E, Va, X) end, Th(K)), Im(SQ))].
lorentz(E) ->
    Z = fields(), Ab = [{"a", so8(a)}, {"b", so8(b)}, {"c", so8(c)}, {"d", so8(d)}], V = fun(X) -> proplists:get_value(X, Ab) end,
    %% {global part, density}
    Ia = fun(A, B) -> {fun(X) -> i_ab(E, V(A), V(B), X) end, fun(X) -> jab(E, V(A), V(B), X) end} end, Im = fun(A) -> {fun(X) -> i_s(E, m, V(A), X) end, fun(X) -> jma(E, V(A), X) end} end, O = fun(_) -> z() end, Ip = fun(A) -> {fun(X) -> i_s(E, p, V(A), X) end, O} end, Ir = {fun(X) -> i_r(E, X) end, O},
    Fl = fun({I, J}) -> put(glob, true), G = flow(I, c(1), Z, gpairs()), erase(glob), {G, flow(J, c(1), Z, jpairs())} end,
    Fs = maps:from_list(superalg:pmap(fun({K, X}) -> {K, Fl(X)} end, [{{ab, "a", "b"}, Ia("a", "b")}, {{ab, "c", "d"}, Ia("c", "d")}, {r, Ir}, {{p, "a"}, Ip("a")}, {{p, "c"}, Ip("c")}, {{m, "a"}, Im("a")}, {{m, "b"}, Im("b")}, {{m, "c"}, Im("c")}])),
    Br = fun({Ka, {_, J1}}, {Kb, {I2, J2}}) -> {G1, L1} = maps:get(Ka, Fs), {G2, _} = maps:get(Kb, Fs), {var(I2, even, G1, Z), sub(var(J2, even, maps:merge(G1, L1), Z), var(J1, even, G2, Z))} end, W = fun({X, Y}) -> add(X, sc({5, 7}, Y)) end, Va = fun({I, J}) -> W({I(Z), J(Z)}) end,
    Nm = [X ++ Y || {X, _} <- Ab, {Y, _} <- Ab], N = maps:from_list([{"Cx_" ++ [X, Y], dot(element(1, V([X])), element(1, V([Y])))} || [X, Y] <- Nm] ++ [{"Io_" ++ [X, Y], Va(Ia([X], [Y]))} || [X, Y] <- Nm] ++ [{"Ip_" ++ X, Va(Ip(X))} || {X, _} <- Ab] ++ [{"Im_" ++ X, Va(Im(X))} || {X, _} <- Ab] ++ [{"Ir", Va(Ir)}]),
    G = fun(ab, A, B) -> {{ab, A, B}, Ia(A, B)}; (p, A, _) -> {{p, A}, Ip(A)}; (m, A, _) -> {{m, A}, Im(A)}; (r, _, _) -> {r, Ir} end,
    [rw("S.b", "new constraints: " ++ T, E(K, N), W(Br(A, B))) || {T, K, A, B} <- [{"I^ab and I^cd", "hII", G(ab, "a", "b"), G(ab, "c", "d")}, {"I^-+ and I^+a", "hRp", G(r, 0, 0), G(p, "a", 0)}, {"I^-+ and I^-a", "hRm", G(r, 0, 0), G(m, "a", 0)}, {"I^ab and I^+c", "hIp", G(ab, "a", "b"), G(p, "c", 0)}, {"I^ab and I^-c", "hIm", G(ab, "a", "b"), G(m, "c", 0)}, {"I^+a and I^-b", "hpm", G(p, "a", 0), G(m, "b", 0)}]] ++
    [rw("S.b", "new constraints: I^-a and I^-b", sc({5, 7}, E("hmm", #{"pp" => pplus(Z), "jo" => jab(E, V("a"), V("b"), Z), "Tz" => t0(Z)})), W(Br(G(m, "a", 0), G(m, "b", 0))))].

%%% the numbers (v^- sigma_c sigma^{ab} sigma^+ sigma_d v^-), (sigma^+ sigma^{ab} v^-)^alpha for the fixed harmonics, computed once
tables(Z) ->
    Vm = fs(v, m, Z), R8 = lists:seq(1, 8), Sd = [ch([A], up, Vm, Z) || A <- R8], Ps = [ch([p], low, X, Z) || X <- Sd], Tr = fun(L) -> list_to_tuple(L) end,
    Up2 = fun(A, X) -> ch([A], low, X, Z) end, Lw = fun(A, X) -> ch([A], up, X, Z) end,
    Pb = maps:from_list(superalg:pmap(fun(B) -> {B, [Lw(B, X) || X <- Ps]} end, R8)), Sv = maps:from_list([{B, Lw(B, Vm)} || B <- R8]),
    M = maps:from_list(superalg:pmap(fun({A, B}) -> {{A, B}, case A =:= B of true -> none; false -> Q = [vsc(c({1, 2}), vadd(Up2(A, X), [neg(Y0) || Y0 <- Up2(B, Y)])) || {X, Y} <- lists:zip(maps:get(B, Pb), maps:get(A, Pb))], [Tr([dot(L, X) || X <- Q]) || L <- Sd] end} end, [{A, B} || A <- [1, 2, 3], B <- R8])),
    X = maps:from_list(superalg:pmap(fun({A, B}) -> P = ch([p, A], up, maps:get(B, Sv), Z), {{A, B}, {P, case A =:= B of true -> [z() || _ <- P]; false -> P end}} end, [{A, B} || A <- [1, 2, 3], B <- R8])), #{j => M, x => X}.

%%% the BRST charge Omega^min = g + int rho: g with the global ghosts, a, b, c = 1, 2, 3, a closed part of the algebra. The global ghosts: eta_ab (gh, ab), eta_-+ (gh, r), eta_+a, eta_-a (gh, p | m, a), and the
%%% momenta with gP; the fields eta^0, eta^j, eta^alpha (gl) and P (pl). Var = sab: with sigma^{ab} as printed; prod: with sigma^a sigma^b
ab3() -> [{1, 2}, {1, 3}, {2, 3}].
gkeys() -> [{ab, A, B} || {A, B} <- ab3()] ++ [r] ++ [{S, A} || S <- [p, m], A <- [1, 2, 3]].
ghosts(Z) ->
    G = [3, 4, 5, 6], maps:merge(Z, maps:from_list([{{K, I}, odd({K, I}, G)} || K <- [gl, pl], I <- [0, 1, 2]] ++ [{{K, A, I}, even({K, A, I})} || K <- [gl, pl], A <- sus(), I <- l16()] ++ [{{K, X}, at0(odd({K, X}, G))} || K <- [gh, gP], X <- gkeys()])).
lpairs() -> pairs() ++ [{{gl, I}, {pl, I}, 1} || I <- [0, 1, 2]] ++ [{{gl, A, I}, {pl, A, I}, -1} || A <- sus(), I <- l16()].
last(K, Deps, F) -> case get({last, K}) of {Deps, V} -> V; _ -> V = F(), put({last, K}, {Deps, V}), V end.
dig(A, I) -> [lists:nth((A - 1) * 16 + I + 1, "0123456789abcdefghijklmnopqrstuv")].
sel(Ks, Z) -> maps:filter(fun(K, _) -> lists:member(element(1, K), Ks) end, Z).
%% the values of the names in the formulas: {the local ones, the ghosts of I}
names(E, Var, Z) ->
    U = last(u, sel([u, v], Z), fun() -> sel([u, v], Z) end), P = last(p, sel([p], Z), fun() -> sel([p], Z) end), M = last(ps, sel([ps], Z), fun() -> sel([ps], Z) end), Up = maps:merge(U, P),
    Pp = last(pp, {U, P}, fun() -> pplus(Up) end),
    Mt = last(mt, {U, P, M, sel([x, th, pt], Z)}, fun() -> maps:from_list([{"Tz", t0(Z)}, {"Tj_1", tjh(E, 1, Z)}, {"Tj_2", tjh(E, 2, Z)}] ++ [{"Th_" ++ dig(A, I), X} || A <- sus(), {I, X} <- lists:zip(l16(), that(E, A, Z))]) end),
    J = last(j, {Var, U, P, M}, fun() -> #{j := Tj, x := Tx} = get(tab), Ja = fun(A, B) when A =:= B -> z(); (A, B) -> E("jab", #{"jj" => sum([mul(psa(S, C, Z), dot(tuple_to_list(Row), [psa(S, D, Z) || D <- lists:seq(1, 8)])) || S <- sus(), {C, Row} <- lists:zip(lists:seq(1, 8), maps:get({A, B}, Tj))])}) end,
        Pv = lists:zip(lists:seq(1, 8), element(1, pb(Up))), Jm = fun(A) -> E("jma", #{"pp" => Pp, "jp" => sum([mul(Pb, Ja(A, B)) || {B, Pb} <- Pv])}) end, Xs = fun(A, S) -> lists:foldl(fun(B, X) -> {Pr, Sa} = maps:get({A, B}, Tx), vadd(X, [mul(Y, psa(S, B, Z)) || Y <- case Var of sab -> Sa; prod -> Pr end]) end, [z() || _ <- l16()], lists:seq(1, 8)) end,
        maps:from_list([{"jo_" ++ [$0 + A, $0 + B], X} || {A0, B0} <- ab3(), Q <- [Ja(A0, B0)], {A, B, X} <- [{A0, B0, Q}, {B0, A0, neg(Q)}]] ++ [{"jo_" ++ [$0 + A, $0 + A], z()} || A <- [1, 2, 3]] ++ [{"jm_" ++ [$0 + A], Jm(A)} || A <- [1, 2, 3]] ++
        [{"pau_" ++ [$0 + A], X} || {A, X} <- lists:sublist(Pv, 3)] ++ [{"Xs_" ++ dig(S, I) ++ [$0 + A], X} || S <- sus(), A <- [1, 2, 3], {I, X} <- lists:zip(l16(), Xs(A, S))]) end),
    {maps:merge(maps:merge(maps:merge(Mt, J), genv(Z)), #{"pp" => Pp}), gnum(Z), J}.
rho(E, Var, Z) ->
    {N, Gn, J} = names(E, Var, Z),
    Jn = maps:merge(cons(E, Z, none), maps:from_list([{"Io_" ++ D, X} || {"jo_" ++ D, X} <- maps:to_list(J)] ++ [{"Im_" ++ D, X} || {"jm_" ++ D, X} <- maps:to_list(J)])), G0 = maps:merge(Gn, maps:from_list([{K, z()} || K = [$P | _] <- maps:keys(Gn)])),
    sum([E("Ob", N), sc({1, 2}, E("Od", maps:merge(N, Gn))), E("Og", maps:merge(G0, Jn))]).
%% the fields of the ghosts under the names of the formulas
genv(Z) ->
    L = fun(K) -> maps:get(K, Z) end, S = [{dig(A, I), {A, I}} || A <- sus(), I <- l16()],
    Se = last(se, {sel([gl], Z), sel([v], Z)}, fun() -> lists:append([ch([p], up, [L({gl, A, I}) || I <- l16()], Z) || A <- sus()]) end),
    maps:from_list([{"ez", L({gl, 0})}, {"eh_1", L({gl, 1})}, {"eh_2", L({gl, 2})}, {"dv", add(d(1, L({gl, 1})), d(2, L({gl, 2})))}, {"dez_1", d(1, L({gl, 0}))}, {"dez_2", d(2, L({gl, 0}))}, {"Pz", L({pl, 0})}, {"Ph_1", L({pl, 1})}, {"Ph_2", L({pl, 2})}, {"dPz_1", d(1, L({pl, 0}))}, {"dPz_2", d(2, L({pl, 0}))},
        {"ese", sum([mul(L({gl, A, I}), X) || {{_, {A, I}}, X} <- lists:zip(S, Se)])}] ++ [{"dE_" ++ [$0 + I, $0 + J], d(J, L({gl, I}))} || I <- [1, 2], J <- [1, 2]] ++ [{"dP_" ++ [$0 + I, $0 + J], d(J, L({pl, I}))} || I <- [1, 2], J <- [1, 2]] ++
        [{"eA_" ++ D, L({gl, A, I})} || {D, {A, I}} <- S] ++ [{"PA_" ++ D, L({pl, A, I})} || {D, {A, I}} <- S] ++ [{"dA_" ++ D ++ [$0 + J], d(J, L({gl, A, I}))} || {D, {A, I}} <- S, J <- [1, 2]] ++ [{"dPA_" ++ D ++ [$0 + J], d(J, L({pl, A, I}))} || {D, {A, I}} <- S, J <- [1, 2]] ++ [{"se_" ++ D, X} || {{D, _}, X} <- lists:zip(S, Se)]).
gnum(Z) ->
    L = fun(K) -> maps:get(K, Z) end, An = fun(K, N) -> [{N ++ [$0 + A, $0 + B], case A < B of true -> L({K, {ab, A, B}}); false when A =:= B -> z(); false -> neg(L({K, {ab, B, A}})) end} || A <- [1, 2, 3], B <- [1, 2, 3]] end, V = fun(K, S, N) -> [{N ++ [$0 + A], L({K, {S, A}})} || A <- [1, 2, 3]] end,
    maps:from_list(An(gh, "eo_") ++ An(gP, "Po_") ++ V(gh, p, "ep_") ++ V(gh, m, "em_") ++ V(gP, p, "Pp_") ++ V(gP, m, "Pq_") ++ [{"er", L({gh, r})}, {"Pr", L({gP, r})}]).
%% the constraints I at the global variables
cons(E, Z, Q) -> F = fun(X) -> case Q of none -> z(); _ -> X() end end,
    maps:from_list([{"Io_" ++ [$0 + A, $0 + B], F(fun() -> i_ab(E, A, B, Z) end)} || A <- [1, 2, 3], B <- [1, 2, 3]] ++ [{"Ip_" ++ [$0 + A], F(fun() -> i_s(E, p, A, Z) end)} || A <- [1, 2, 3]] ++ [{"Im_" ++ [$0 + A], F(fun() -> i_s(E, m, A, Z) end)} || A <- [1, 2, 3]] ++ [{"Ir", F(fun() -> i_r(E, Z) end)}]).
gl(E, Z) -> C = last(cons, sel([u, v, pu, pv], Z), fun() -> cons(E, Z, all) end), E("Og", maps:merge(C, gnum(Z))).
%% s z = {Omega, z}: the fields, and the global u, v, eta
sfield(E, Var, Z, Ok) ->
    put(tab, tables(Z)), Fi = fun(L) -> [X || X <- L, Ok(element(1, X))] end, L = flow(fun(X) -> rho(E, Var, X) end, c(1), Z, Fi(lpairs())), Gp = [{{v, S, I}, {pv, S, I}, -1} || S <- [p, m], I <- l16()] ++ [{{u, A, M}, {pu, A, M}, -1} || A <- lists:seq(1, 8), M <- lists:seq(0, 9)],
    G = lists:append(superalg:pmap(fun({Q, P, S}) -> [{Q, sc(S, superalg:fder(fun(X) -> gl(E, X) end, c(1), Z, P, even))}] end, Fi(Gp))) ++ lists:append(superalg:pmap(fun(K) -> [{{gh, K}, sc(case K of {ab, _, _} -> {1, 2}; _ -> 1 end, superalg:fder(fun(X) -> gl(E, X) end, c(1), Z, {gP, K}, odd))}] end, gkeys())),
    maps:merge(L, maps:from_list(G)).
%% the second step for the components 1, 4, 9 of the spinors and vectors; its result at sigma = 0 takes one derivative, so terms of the first order in sigma are enough
few({K, _, I}) when K =/= ps -> lists:member(I, [1, 4, 9]);
few({x, I}) -> lists:member(I, [1, 4, 9]);
few(_) -> true.
brst(E) ->
    Z = ghosts(fields()), W = fun(Q, F) -> sum([mul(c(rn({w, K})), X) || {K, X} <- maps:to_list(Q), F(K)]) end,
    %% theta, p_theta, eta^j, P_j, u, v do not meet the term with sigma^{ab} in the first step
    S0 = sfield(E, prod, Z, fun(_) -> true end), Sab = fun({K, _, _}) -> not lists:member(K, [th, pt, u, v]); ({gl, J}) -> J =:= 0; (_) -> true end,
    Sz = fun(Var) -> S = case Var of prod -> S0; sab -> maps:merge(S0, sfield(E, sab, Z, Sab)) end, Zz = maps:map(fun(_, X) -> pq_grass:new(pq_grass:terms(X), 1) end, maps:merge(Z, maps:map(fun(K, X) -> add(maps:get(K, Z), mul(superalg:gen(2), X)) end, S))), maps:map(fun(_, X) -> pq_grass:coeff(X, [2], left) end, sfield(E, Var, Zz, fun few/1)) end,
    [Q1, Q2, Gh] = superalg:pmap(fun(ghost) -> ghost(E, Z); (V) -> Sz(V) end, [sab, prod, ghost]),
    Gh ++ [rw("(O)", "{Omega, {Omega, z}} = 0, z = " ++ N, W(Q1, F), z(), W(Q2, F)) || {N, F} <- [{"x, p", fun({K, _}) -> K =:= x orelse K =:= p; (_) -> false end}, {"theta, p_theta, Psi", fun({K, _, _}) -> lists:member(K, [th, pt, ps]); (_) -> false end}, {"eta^0, eta^j", fun({gl, _}) -> true; (_) -> false end}, {"eta^alpha", fun({gl, _, _}) -> true; (_) -> false end},
        {"P_0", fun({pl, 0}) -> true; (_) -> false end}, {"P_j", fun({pl, I}) -> I > 0; (_) -> false end}, {"P_alpha", fun({pl, _, _}) -> true; (_) -> false end}, {"u, v", fun({K, _, _}) -> K =:= u orelse K =:= v; (_) -> false end}, {"the ghosts of I", fun({gh, _}) -> true; (_) -> false end}]].
%% the ghost parts G^gh = {Omega, P} - G for the BRST charge with sigma^a sigma^b, and the second form of the charge
ghost(E, Z) ->
    put(tab, tables(Z)), Rho = fun(X) -> rho(E, prod, X) end, Gl = fun(X) -> gl(E, X) end, {N, Gn, Jn} = names(E, sab, Z), {Np, _, _} = names(E, prod, Z),
    All = fun(M) -> maps:merge(M, Gn) end, Fr = fun(F, K, Par) -> superalg:fder(F, c(1), Z, K, Par) end, A3 = fun(K) -> maps:get(K, N) end,
    Lc = [{"T_0", E("G0", N), E("G0", N), sub(Fr(Rho, {gl, 0}, odd), A3("Tz"))}, {"T_1", E("G1", N), E("G1", N), sub(Fr(Rho, {gl, 1}, odd), A3("Tj_1"))}, {"T_2", E("G2", N), E("G2", N), sub(Fr(Rho, {gl, 2}, odd), A3("Tj_2"))},
          {"T_alpha, alpha = 4", E("GA", All(N)), E("GA", All(Np)), sub(Fr(Rho, {gl, 1, 3}, even), A3("Th_3"))}],
    C = cons(E, Z, all), W = fun(X, Y) -> add(X, sc({5, 7}, Y)) end, Cn = fun(K) -> maps:get(K, C) end, Jd = fun(K) -> maps:get(K, Jn, z()) end,
    Gb = fun(K, S, I, J) -> W(sub(sc(S, Fr(Gl, {gh, K}, odd)), I), sub(sc(S, Fr(Rho, {gh, K}, odd)), J)) end, O = z(),
    Gc = [{"I^12", W(E("Gab", Gn), O), W(E("Gab", Gn), O), Gb({ab, 1, 2}, {1, 2}, Cn("Io_12"), Jd("jo_12"))}, {"I^-+", W(E("Gr", Gn), E("Grd", All(N))), W(E("Gr", Gn), E("Grd", All(N))), Gb(r, 1, Cn("Ir"), O)}, {"I^+1", W(E("Gp", Gn), O), W(E("Gp", Gn), O), Gb({p, 1}, 1, Cn("Ip_1"), O)},
          {"I^-1", W(E("Gm", Gn), E("Gmd", All(N))), W(E("Gm", Gn), E("Gmd", All(Np))), Gb({m, 1}, 1, Cn("Im_1"), Jd("jm_1"))}],
    [rw("(O)", "ghost part of " ++ T, P, R, Q) || {T, P, Q, R} <- Lc ++ Gc] ++ [rw("(O)", "second form of the BRST charge", W(omega2(E, N, All(N), C, Jn), z()), W(omega1(E, sab, Z), z()))].
omega1(E, Var, Z) -> add(rho(E, Var, Z), sc({3, 11}, gl(E, Z))).
%% sum (G + G^gh/2) eta: the free indices of the printed G^gh stand for all their values by a change of the names
omega2(E, N, A, C, J) ->
    Ren = fun(Ps) -> maps:merge(A, maps:from_list([{X, maps:get(Y, A)} || {X, Y} <- Ps, maps:is_key(Y, A)])) end, H = fun(K, M) -> sc({1, 2}, E(K, M)) end, Dg = [dig(S, I) || S <- sus(), I <- l16()], G = fun(K) -> maps:get(K, A) end,
    Sp = fun(D) -> E("GA", Ren([{"PA_3", "PA_" ++ D}, {"se_3", "se_" ++ D}, {"dPA_31", "dPA_" ++ D ++ "1"}, {"dPA_32", "dPA_" ++ D ++ "2"}] ++ [{"Xs_3" ++ [X], "Xs_" ++ D ++ [X]} || X <- "123"])) end,
    %% I^+a, I^-a, I^ab for the other a, b: a permutation of 1, 2, 3
    Pm = fun(Q) -> R = fun(X) -> maps:get(X, Q, X) end, Ren([{K ++ [X, Y], K ++ [R(X), R(Y)]} || K <- ["eo_", "Po_", "jo_"], X <- "123", Y <- "123"] ++ [{K ++ [X], K ++ [R(X)]} || K <- ["ep_", "em_", "Pp_", "Pq_", "pau_"], X <- "123"] ++ [{"Xs_" ++ D ++ [X], "Xs_" ++ D ++ [R(X)]} || D <- Dg, X <- "123"]) end,
    Pr = fun(1) -> #{}; (2) -> #{$1 => $2, $2 => $1}; (3) -> #{$1 => $3, $3 => $1} end, Pab = fun(1, 2) -> #{}; (1, 3) -> #{$2 => $3, $3 => $2}; (2, 3) -> #{$1 => $2, $2 => $3, $3 => $1} end, Cn = fun(K) -> maps:get(K, C) end, Jd = fun(K) -> maps:get(K, J, z()) end, R3 = [1, 2, 3], Sx = fun(K, I) -> K ++ [$0 + I] end,
    Local = sum([mul(add(G("Tz"), H("G0", A)), G("ez")), mul(add(G("Tj_1"), H("G1", A)), G("eh_1")), mul(add(G("Tj_2"), H("G2", A)), G("eh_2"))] ++ [mul(add(G("Th_" ++ D), sc({1, 2}, Sp(D))), G("eA_" ++ D)) || D <- Dg] ++
        [d(1, E("Ot", N)), d(2, E("Ot", N#{"eh_1" => G("eh_2"), "eh_2" => G("eh_1"), "Ph_1" => G("Ph_2"), "Ph_2" => G("Ph_1")}))] ++ [mul(H("Grd", A), G("er"))] ++ [mul(add(Jd(Sx("jm_", I)), H("Gmd", Pm(Pr(I)))), G(Sx("em_", I))) || I <- R3] ++ [sc(2, mul(Jd("jo_" ++ [$0 + I, $0 + K]), G("eo_" ++ [$0 + I, $0 + K]))) || {I, K} <- ab3()]),
    Glob = sum([sc(2, mul(add(Cn("Io_" ++ [$0 + I, $0 + K]), H("Gab", Pm(Pab(I, K)))), G("eo_" ++ [$0 + I, $0 + K]))) || {I, K} <- ab3()] ++ [mul(add(Cn("Ir"), H("Gr", A)), G("er"))] ++ [mul(add(Cn(Sx(Q, I)), H(F, Pm(Pr(I)))), G(Sx(X, I))) || {Q, F, X} <- [{"Ip_", "Gp", "ep_"}, {"Im_", "Gm", "em_"}], I <- R3]), add(Local, sc({3, 11}, Glob)).

%%% the equations of motion from H_0 and their solutions
vx(F) -> sum([sc(rn({vx, M}), F(M)) || M <- lists:seq(0, 9)]).               % one number from a vector
motion(E) ->
    G = [3, 4, 5, 6], K = kl(k), Z = fields(), Mz = even(mz), Mj = [even({mj, J}) || J <- [1, 2]], Ma = [[odd({ma, A, I}, G) || I <- l16()] || A <- sus()], Ht = fun(X) -> sum([mul(Mz, t0(X))] ++ [mul(M, tj(E, J, X)) || {J, M} <- lists:zip([1, 2], Mj)] ++ [dot(M, dal(E, low, A, X)) || {A, M} <- lists:zip(sus(), Ma)]) end,
    Fl = maps:map(fun(_, X) -> neg(X) end, flow(Ht, c(1), Z, pairs())), Dv = sum([d(J, M) || {J, M} <- lists:zip([1, 2], Mj)]), Tr = fun(F) -> sum([mul(M, d(J, F)) || {J, M} <- lists:zip([1, 2], Mj)]) end,
    W = [{x, vx(fun(M) -> maps:get({x, M}, Fl) end), vx(fun(M) -> maps:get({x, M}, Z) end)}, {p, vx(fun(M) -> maps:get({p, M}, Fl) end), vx(fun(M) -> maps:get({p, M}, Z) end)}, {th, con(K, fun(A) -> fs(th, A, Fl) end), con(K, fun(A) -> fs(th, A, Z) end)}, {pt, con(K, fun(A) -> fs(pt, A, Fl) end), con(K, fun(A) -> fs(pt, A, Z) end)}],
    Rh = rhs(E, K, Mz, Ma, Dv, up(fv(p, Z)), Z), Nm = #{x => "x", p => "p", th => "theta", pt => "p_theta"},
    [rj("(em)", "equation of motion of " ++ maps:get(Q, Nm), P, sub(R, Tr(F))) || {{Q, R, F}, {_, P}} <- lists:zip(W, Rh)] ++ solution(E, G, K, Nm) ++ string(E, G, K, Nm).
%% the right-hand sides of (em); Pu: p with upper index; vx uses x^nu, p_nu
mst(Ma, Z, M) -> sum([dot(X, app(low, M, fs(th, A, Z))) || {A, X} <- lists:zip(sus(), Ma)]).
rhs(E, K, Mz, Ma, Dv, Pu, Z) ->
    P = fv(p, Z), [{x, vx(fun(M) -> E("emx", #{"mz" => Mz, "pn" => lists:nth(M + 1, Pu), "mst" => mst(Ma, Z, M)}) end)}, {p, vx(fun(M) -> E("emp", #{"dmu" => Dv, "pn" => lists:nth(M + 1, P)}) end)},
     {th, con(K, fun(A) -> [E("emt", #{"mal" => X}) || X <- lists:nth(A, Ma)] end)}, {pt, con(K, fun(A) -> [E("emq", #{"dmu" => Dv, "pt" => X, "mps" => Y}) || {X, Y} <- lists:zip(fs(pt, A, Z), slash(low, P, lists:nth(A, Ma)))] end)}].
%% (d_tau - mu^j d_j) of a solution, and the right-hand sides of (em) on it; tau = s1, sigma^j = s2, s3
check(E, K, Mz, Mj, Ma, Sol, Tag, Nm) ->
    D = fun(F) -> sub(d(1, F), sum([mul(M, d(J, F)) || {J, M} <- lists:zip([2, 3], Mj)])) end, Dv = sum([d(J, M) || {J, M} <- lists:zip([2, 3], Mj)]),
    L = [{x, D(vx(fun(M) -> maps:get({x, M}, Sol) end))}, {p, D(vx(fun(M) -> maps:get({p, M}, Sol) end))}, {th, D(con(K, fun(A) -> fs(th, A, Sol) end))}, {pt, D(con(K, fun(A) -> fs(pt, A, Sol) end))}],
    [rj(Tag, "solution for " ++ maps:get(Q, Nm) ++ " in its equation", P, R) || {{Q, P}, {_, R}} <- lists:zip(L, rhs(E, K, Mz, Ma, Dv, up(fv(p, Sol)), Sol))].
solution(E, G, K, Nm) ->
    Mz = c(rn(mz0)), Mj = [c(rn({mj0, J})) || J <- [1, 2]], Ma = [[at0(odd({ma, A, I}, G)) || I <- l16()] || A <- sus()], T = superalg:s1(), [Z1, Z2] = [add(mul(M, T), S) || {M, S} <- lists:zip(Mj, [superalg:s2(), superalg:mono3({0, 0, 1})])],
    F = maps:map(fun(_, X) -> superalg:subst(X, Z1, Z2) end, fields()), Pu = up(fv(p, F)),
    S = maps:from_list([{{p, M}, E("gp", #{"pn" => X})} || {M, X} <- lists:zip(lists:seq(0, 9), fv(p, F))] ++ [{{th, A, I}, E("gt", #{"tet" => X, "tz" => T, "mal" => Y})} || A <- sus(), {I, X, Y} <- lists:zip3(l16(), fs(th, A, F), lists:nth(A, Ma))] ++
        [{{pt, A, I}, E("gq", #{"pt" => X, "tz" => T, "mps" => Y})} || A <- sus(), {I, X, Y} <- lists:zip3(l16(), fs(pt, A, F), slash(low, fv(p, F), lists:nth(A, Ma)))]),
    X = fun(N) -> maps:from_list([{{x, M}, E(N, #{"xn" => maps:get({x, M}, F), "tz" => T, "mz" => Mz, "pn" => lists:nth(M + 1, Pu), "mst" => mst(Ma, S, M), "mstz" => mst(Ma, F, M)})} || M <- lists:seq(0, 9)]) end,
    check(E, K, Mz, Mj, Ma, maps:merge(S, X("gx1")), "(gsp)", Nm) ++ [rj("(gsp)", "the two forms of the solution for x", vx(fun(M) -> maps:get({x, M}, X("gx2")) end), vx(fun(M) -> maps:get({x, M}, X("gx1")) end))].
%% p = 1 with mu^0, mu, mu^alpha depending on sigma; 1/mu a polynomial
string(E, G, K, Nm) ->
    S2 = superalg:s2(), Of = fun(X) -> superalg:subst(X, z(), S2) end, In = fun superalg:int2/1, Mi = Of(even(mi)), Mu = inv(Mi), Mz = Of(even(mz1)), Ma = [[Of(odd({mb, A, I}, G)) || I <- l16()] || A <- sus()], W = add(superalg:s1(), In(Mi)),
    F = maps:map(fun(_, X) -> superalg:subst(X, z(), W) end, fields()), Pu = up(fv(p, F)), Mm = [[mul(Mi, X) || X <- L] || L <- Ma], Id = [[In(X) || X <- L] || L <- Mm], Ia = In(prod([Mz, Mi, Mi])),
    S = maps:from_list([{{x, M}, E("sx1", #{"gw" => maps:get({x, M}, F), "ia" => Ia, "fw" => lists:nth(M + 1, Pu), "ib" => sum([dot(X, app(low, M, fs(th, A, F))) || {A, X} <- lists:zip(sus(), Id)]), "ic" => In(sum([dot(app(low, M, X), Y) || {X, Y} <- lists:zip(Mm, Id)]))})} || M <- lists:seq(0, 9)] ++
        [{{p, M}, E("sp", #{"mi" => Mi, "fw" => X})} || {M, X} <- lists:zip(lists:seq(0, 9), fv(p, F))] ++ [{{th, A, I}, E("st", #{"zw" => X, "id" => Y})} || A <- sus(), {I, X, Y} <- lists:zip3(l16(), fs(th, A, F), lists:nth(A, Id))] ++
        [{{pt, A, I}, E("sq", #{"mi" => Mi, "hw" => X, "ie" => Y})} || A <- sus(), {I, X, Y} <- lists:zip3(l16(), fs(pt, A, F), slash(low, fv(p, F), lists:nth(A, Id)))]),
    check(E, K, Mz, [Mu, z()], Ma, S, "(gs1)", Nm).

%%% the action. xi = (tau, sigma^1, sigma^2) = (s1, s2, s3); the fields {x, nu}, {th, A, alpha}, {vj, J}
lfields() ->
    G = [3, 4, 5, 6], Mz = add(c(3), mul(c(1), sub(even3(mz), at0(even3(mz))))), Mq = add(Mz, c(1)), maps:from_list([{{x, M}, even3({x, M})} || M <- lists:seq(0, 9)] ++ [{{th, A, I}, odd3({th, A, I}, G)} || A <- sus(), I <- l16()] ++ [{mz, Mq}] ++ [{{mj, J}, even3({mj, J})} || J <- [1, 2]]).
even3(K) -> superalg:even3(K).
odd3(K, G) -> superalg:odd3(K, G).
tsd(N, J, Z) -> sum([dot(fs(th, A, Z), app(low, N, dl(J + 1, fs(th, A, Z)))) || A <- sus()]).
%% theta sigma^nu w
tsw(N, Z, W) -> sum([dot(fs(th, A, Z), app(low, N, X)) || {A, X} <- lists:zip(sus(), W)]).
yv(E, J, Z) -> [E("Y", #{"dx" => d(J + 1, X), "tdt" => tsd(N, J, Z)}) || {N, X} <- lists:zip(lists:seq(0, 9), fv(x, Z))].
vs(Z) -> [maps:get({vj, J}, Z) || J <- [0, 1, 2]].
comb(V, Ys) -> [dot(V, Y) || Y <- superalg:tr(Ys)].                         % V^J Y_J
lv(E, Z) -> Y = comb(vs(Z), [yv(E, J, Z) || J <- [0, 1, 2]]), ldot(Y, Y).
vary(G, Dz, Z) -> var(G, even, Dz, Z).
withv(E, Z) -> #{mz := Mz} = Z, maps:merge(Z, maps:from_list([{{vj, 0}, E("V0", #{"mz" => Mz})}] ++ [{{vj, J}, E("Vj", #{"mz" => Mz, "mj" => maps:get({mj, J}, Z)})} || J <- [1, 2]])).
action(E) ->
    Z = withv(E, lfields()), G = [3, 4, 5, 6], #{mz := Mz} = Z, Mj = [maps:get({mj, J}, Z) || J <- [1, 2]], D = fun(F, Q) -> sub(d(1, F), sum([mul(M, d(J, F)) || {J, M} <- lists:zip([2, 3], Q)])) end, R9 = lists:seq(0, 9),
    %% the printed L(mu)
    Lx = fun(X) -> #{mz := M0} = X, Q = [maps:get({mj, J}, X) || J <- [1, 2]], B = [E("Lx", #{"mz" => M0, "Dx" => D(Y, Q), "tDt" => sum([dot(fs(th, A, X), app(low, N, [D(W, Q) || W <- fs(th, A, X)])) || A <- sus()])}) || {N, Y} <- lists:zip(R9, fv(x, X))], prod([c(4), M0, ldot(B, B)]) end,
    %% from the Hamiltonian: mu^alpha = -i (d_tau - mu^j d_j) theta, p from the equation for x, any p_theta
    Ma = [[mul(c(0, -1), D(X, Mj)) || X <- fs(th, A, Z)] || A <- sus()], Pu = [mul(inv(sc(2, Mz)), add(D(X, Mj), mst(Ma, Z, N))) || {N, X} <- lists:zip(R9, fv(x, Z))], Pt = [[odd3({pt, A, I}, G) || I <- l16()] || A <- sus()], P = up(Pu),
    Tc = fun(J, Q) -> E("Tj", #{"px" => dot(P, dl(J + 1, fv(x, Z))), "pth" => sum([dot(X, dl(J + 1, fs(th, A, Z))) || {A, X} <- lists:zip(sus(), Q)])}) end, Da = fun(Q) -> [[E("D", #{"pt" => X, "pst" => Y}) || {X, Y} <- lists:zip(W, slash(low, P, fs(th, A, Z)))] || {A, W} <- lists:zip(sus(), Q)] end,
    H0 = sum([mul(Mz, ldot(P, P))] ++ [mul(M, Tc(J, Pt)) || {J, M} <- lists:zip([1, 2], Mj)] ++ [dot(X, Y) || {X, Y} <- lists:zip(Ma, Da(Pt))]), Lh = sub(Tc(0, Pt), H0),
    %% the momentum of theta from L: L(d_tau theta + e k) with an odd k
    Mom = [[mul(c(0, 1), X) || X <- slash(low, P, fs(th, A, Z))] || A <- sus()], K = [[odd3({ko, A, I}, [7, 8]) || I <- l16()] || A <- sus()], Lt = vary(Lx, maps:from_list([{{th, A, I}, mul(superalg:s1(), at0(X))} || {A, W} <- lists:zip(sus(), K), {I, X} <- lists:zip(l16(), W)]), Z),
    Ko = [[at0(X) || X <- W] || W <- K], Var = fun(Q, X) -> vary(Lx, #{Q => X}, Z) end,
    Id = fun(F) -> [F(J) || J <- [0, 1, 2]] end, Ys = Id(fun(J) -> yv(E, J, Z) end), V = vs(Z), VY = comb(V, Ys),
    Et = [[at0(odd3({et, A, I}, [7, 8])) || I <- l16()] || A <- sus()], Dth = fun(W) -> [{{th, A, I}, X} || {A, S} <- lists:zip(sus(), W), {I, X} <- lists:zip(l16(), S)] end,
    Su = maps:from_list(Dth(Et) ++ [{{x, N}, E("sux", #{"tdt" => tsw(N, Z, Et)})} || N <- R9]), Ep = [even3({ep, J}) || J <- [0, 1, 2]], Dv = sum([d(J + 1, X) || {J, X} <- lists:zip([0, 1, 2], Ep)]), Lie = fun(X) -> sum([mul(Y, d(J + 1, X)) || {J, Y} <- lists:zip([0, 1, 2], Ep)]) end,
    Scal = fun(X) -> E("diff", #{"ta" => Lie(X), "tb" => z(), "tc" => z(), "wa" => z(), "td" => z()}) end, L = lv(E, Z),
    Di = maps:from_list([{{x, N}, Scal(X)} || {N, X} <- lists:zip(R9, fv(x, Z))] ++ [{{th, A, I}, Scal(X)} || A <- sus(), {I, X} <- lists:zip(l16(), fs(th, A, Z))] ++ [{{vj, J}, dvj(E, Lie, V, Ep, Dv, J)} || J <- [0, 1, 2]]),
    Dy = fun(J, K0) -> E("diff", #{"ta" => Lie(ldot(lists:nth(J + 1, Ys), lists:nth(K0 + 1, Ys))), "tb" => sum([add(mul(d(J + 1, X), ldot(Y, lists:nth(K0 + 1, Ys))), mul(d(K0 + 1, X), ldot(lists:nth(J + 1, Ys), Y))) || {X, Y} <- lists:zip(Ep, Ys)]), "tc" => z(), "wa" => z(), "td" => z()}) end,
    %% arbitrary variations
    Vx = [even3({dx, N}) || N <- R9], Vt = [[odd3({dt, A, I}, [7, 8]) || I <- l16()] || A <- sus()], Vv = [even3({dvv, J}) || J <- [0, 1, 2]], Lz = even3(lam), Lf = fun(X) -> lv(E, X) end, Lam = [[E("lt", #{"lz" => Lz, "Vdt" => X}) || X <- superalg:tr_dot(V, [dl(J + 1, fs(th, A, Z)) || J <- [0, 1, 2]])] || A <- sus()],
    Vdt = [superalg:tr_dot(V, [dl(J + 1, fs(th, A, Z)) || J <- [0, 1, 2]]) || A <- sus()],
    [rj("(L)", "the Lagrangian density from the Hamiltonian", Lx(Z), Lh), rj("S.l", "the Lagrangian density in terms of V^J", L, Lx(Z)), rj("S.l", "mu^0 gives the constraint T_0", neg(ldot(P, P)), Var(mz, c(1))), rj("S.l", "mu^1 gives the constraint T_1", neg(Tc(1, Mom)), Var({mj, 1}, c(1))),
     rw("S.l", "the momentum of theta from L", sum([dot(X, Y) || {X, Y} <- lists:zip(Mom, Ko)]), Lt), rj("S.l", "D_alpha = 0 for this momentum", sum([dot(X, Y) || {X, Y} <- lists:zip(Da(Mom), Ko)]), z()),
     rw("S.l", "supersymmetry: variation of Y_1, contracted", z(), vx(fun(N) -> vary(fun(X) -> lists:nth(N + 1, yv(E, 1, X)) end, Su, Z) end)), rw("S.l", "supersymmetry: variation of L", z(), vary(Lf, Su, Z)),
     rw("(diff)", "diffeomorphisms: Y_0 Y_1 is a tensor", Dy(0, 1), vary(fun(X) -> ldot(yv(E, 0, X), yv(E, 1, X)) end, Di, Z)), rw("S.l", "diffeomorphisms: variation of L", sum([d(J + 1, mul(X, L)) || {J, X} <- lists:zip([0, 1, 2], Ep)]), vary(Lf, Di, Z)),
     rw("(eqm)", "equation of x: variation of L", sc(2, sum([d(J + 1, mul(Vj, ldot(VY, Vx))) || {J, Vj} <- lists:zip([0, 1, 2], V)] ++ [neg(mul(d(J + 1, mul(Vj, Y)), W)) || {J, Vj} <- lists:zip([0, 1, 2], V), {Y, W} <- lists:zip(up(VY), Vx)])), vary(Lf, maps:from_list([{{x, N}, X} || {N, X} <- lists:zip(R9, Vx)]), Z)),
     rw("(eqm)", "equation of theta: variation of L", mul(c(0, -4), sum([dot(X, slash(low, up(VY), Y)) || {X, Y} <- lists:zip(Vdt, Vt)])), vary(Lf, maps:from_list(Dth(Vt) ++ [{{x, N}, mul(c(0, -1), tsw(N, Z, Vt))} || N <- R9]), Z)),
     rj("(eqm)", "equation of V: variation of L", sc(2, sum([mul(X, ldot(VY, Y)) || {X, Y} <- lists:zip(Vv, Ys)])), vary(Lf, maps:from_list([{{vj, J}, X} || {J, X} <- lists:zip([0, 1, 2], Vv)]), Z)),
     rw("S.l", "the lambda symmetry: variation of L", z(), vary(Lf, maps:from_list(Dth(Lam) ++ [{{x, N}, E("lx", #{"tdt" => tsw(N, Z, Lam)})} || N <- R9]), Z))] ++ case get(susy) of 2 -> []; 1 -> stress(E, Z, Ys, V, VY, L) end.
dvj(E, Lie, V, Ep, Dv, J) -> X = lists:nth(J + 1, V), E("diff", #{"ta" => Lie(X), "tb" => z(), "tc" => sum([mul(Y, d(K + 1, lists:nth(J + 1, Ep))) || {K, Y} <- lists:zip([0, 1, 2], V)]), "wa" => c({1, 2}), "td" => mul(X, Dv)}).
%% T^J_K = d/de L(Y_J + e Y_K) - delta^J_K L
tjk(E, Ys, V, VY, J, K) -> B = [E("T", #{"Vk" => lists:nth(J + 1, V), "Yk" => X, "de" => c(case J of K -> 1; _ -> 0 end), "VY" => Y}) || {X, Y} <- lists:zip(lists:nth(K + 1, Ys), VY)], ldot(B, VY).
stress(E, _, Ys, V, VY, L) ->
    Mk = mul(superalg:gen(0), superalg:gen(1)), Le = fun(J, K) -> Y1 = [case I of J -> vadd(Y, vsc(Mk, lists:nth(K + 1, Ys))); _ -> Y end || {I, Y} <- lists:zip([0, 1, 2], Ys)], Q = comb(V, Y1), superalg:part(even, ldot(Q, Q)) end,
    [rj("(t)", "stress tensor T^" ++ [$0 + J] ++ "_" ++ [$0 + K], tjk(E, Ys, V, VY, J, K), case J of K -> sub(Le(J, K), L); _ -> Le(J, K) end) || {J, K} <- [{0, 1}, {1, 1}]] ++ [rj("(t)", "trace of the stress tensor, p = 2", E("Tr", #{"pz" => c(2), "Lz" => L}), sum([tjk(E, Ys, V, VY, J, J) || J <- [0, 1, 2]]))].

%%% kappa-symmetry
dkap(E, K, Z) ->
    V = vs(Z), Ys = [yv(E, J, Z) || J <- [0, 1, 2]], VY = up(comb(V, Ys)), T = [[E("kt", #{"VYk" => X}) || X <- slash(up, VY, W)] || W <- K], Vd = vdk(K, Z),
    maps:from_list([{{th, A, I}, X} || {A, W} <- lists:zip(sus(), T), {I, X} <- lists:zip(l16(), W)] ++ [{{x, N}, E("kx", #{"tdt" => tsw(N, Z, T)})} || N <- lists:seq(0, 9)] ++ [{{vj, J}, E("kV", #{"Vk" => X, "Vdk" => Vd})} || {J, X} <- lists:zip([0, 1, 2], V)]).
vdk(K, Z) -> V = vs(Z), sum([dot(superalg:tr_dot(V, [dl(J + 1, fs(th, A, Z)) || J <- [0, 1, 2]]), W) || {A, W} <- lists:zip(sus(), K)]).
kappa(E) ->
    Z = maps:merge(lfields(), maps:from_list([{{vj, J}, even3({vj, J})} || J <- [0, 1, 2]])), K1 = [[odd3({k1, A, I}, [7, 8]) || I <- l16()] || A <- sus()], K2 = [[odd3({k2, A, I}, [9, 10]) || I <- l16()] || A <- sus()], Dk = dkap(E, K1, Z), Lf = fun(X) -> lv(E, X) end, R3 = [0, 1, 2],
    Ys = [yv(E, J, Z) || J <- R3], V = vs(Z), VY = comb(V, Ys), Td = fun(J, P) -> sum([dot(dl(J + 1, fs(th, A, Z)), slash(low, up(lists:nth(P + 1, Ys)), fs(th, A, Dk))) || A <- sus()]) end, Dw = [even3({dvv, J}) || J <- R3],
    Kl = E("kL", maps:from_list([{"VYY_" ++ [$0 + P], ldot(VY, Y)} || {P, Y} <- lists:zip(R3, Ys)] ++ [{"Vq_" ++ [$0 + P], X} || {P, X} <- lists:zip(R3, V)] ++ [{"dVq_" ++ [$0 + P], X} || {P, X} <- lists:zip(R3, Dw)] ++ [{"Vdk", vdk(K1, Z)}])),
    [rw("(k)", "kappa variation of Y_0 Y_1", E("kY", #{"tYa" => Td(0, 1), "tYb" => Td(1, 0)}), vary(fun(X) -> ldot(yv(E, 0, X), yv(E, 1, X)) end, Dk, Z)), rw("S.l", "kappa variation of L for any variation of V^J", Kl, vary(Lf, maps:merge(Dk, maps:from_list([{{vj, J}, X} || {J, X} <- lists:zip(R3, Dw)])), Z)),
     rw("(k)", "kappa-invariance of L", z(), vary(Lf, Dk, Z))] ++ closure(E, K1, K2).
%% fields on the equations of motion: V constant, V^J d_J = V^0 (d_tau - mu d_sigma), z = sigma + mu tau, theta = theta_0(z) + tau k-slash chi, x = X(z) + tau (k - i theta_0 sigma k-slash chi), k null, k X' = - i theta_0 k-slash theta_0'
shell() ->
    G = [3, 4, 5, 6], Mu = rn(mu), S2 = superalg:s2(), T = superalg:s1(), Zz = add(S2, sc(Mu, T)), Of = fun(X) -> superalg:subst(X, z(), S2) end, At = fun(X) -> superalg:subst(X, z(), Zz) end, #{vp := Vp, vm := Vm} = get(harm), K = superalg:null(Vp), N = [neg(X) || X <- up(superalg:null(Vm))],
    Th0 = [[Of(odd({t0, A, I}, G)) || I <- l16()] || A <- sus()], Ch = [slash(up, K, [at0(odd({chi, A, I}, G)) || I <- l16()]) || A <- sus()], X0 = [Of(even({xo, M})) || M <- lists:seq(0, 9)],
    Q = superalg:int2(sub(mul(c(0, -1), sum([dot(W, slash(low, K, dl(2, W))) || W <- Th0])), dot(K, dl(2, X0)))), X1 = vadd(X0, vsc(Q, N)), V0 = rn(v0),
    maps:from_list([{{x, M}, add(At(X), mul(T, sub(Ku, mul(c(0, 1), sum([dot([At(Y) || Y <- W], app(low, M, C)) || {W, C} <- lists:zip(Th0, Ch)])))))} || {M, X, Ku} <- lists:zip3(lists:seq(0, 9), X1, up(K))] ++ [{{th, A, I}, add(At(X), mul(T, Y))} || {A, W, C} <- lists:zip3(sus(), Th0, Ch), {I, X, Y} <- lists:zip3(l16(), W, C)] ++
        [{{vj, 0}, c(V0)}, {{vj, 1}, neg(sc(Mu, c(V0)))}, {{vj, 2}, z()}]).
closure(E, K1, K2) ->
    Z = shell(), R3 = [0, 1, 2], K = kl(k), V = vs(Z), Ys = [yv(E, J, Z) || J <- R3], VY = comb(V, Ys), Vdt = [superalg:tr_dot(V, [dl(J + 1, fs(th, A, Z)) || J <- R3]) || A <- sus()],
    Em = sum([vx(fun(N) -> sum([d(J + 1, mul(Vj, lists:nth(N + 1, VY))) || {J, Vj} <- lists:zip(R3, V)]) end), con(K, fun(A) -> slash(low, up(VY), lists:nth(A, Vdt)) end)] ++ [sc(rn({ys, J}), ldot(VY, Y)) || {J, Y} <- lists:zip(R3, Ys)]),
    [D1, D2] = [dkap(E, W, Z) || W <- [K1, K2]], Com = fun(Key) -> G = fun(W) -> fun(X) -> maps:get(Key, dkap(E, W, X)) end end, sub(vary(G(K2), D1, Z), vary(G(K1), D2, Z)) end,
    [Q1, Q2] = [vdk(W, Z) || W <- [K1, K2]], Kc = [[E("ck", #{"ka" => mul(Q1, Y), "kb" => mul(Q2, X)}) || {X, Y} <- lists:zip(A, B)] || {A, B} <- lists:zip(K1, K2)], Lz = E("clam", #{"kYk" => sum([dot(X, slash(up, up(VY), Y)) || {X, Y} <- lists:zip(K1, K2)])}), Ep = [E("ce", #{"Vk" => X, "lz" => Lz}) || X <- V],
    Dk = dkap(E, Kc, Z), Lie = fun(X) -> sum([mul(Y, d(J + 1, X)) || {J, Y} <- lists:zip(R3, Ep)]) end, Lam = [[E("lt", #{"lz" => Lz, "Vdt" => X}) || X <- W] || W <- Vdt], Dv = sum([d(J + 1, X) || {J, X} <- lists:zip(R3, Ep)]), Few = [1, 4, 9], G2 = con(K, fun(A) -> slash(up, up(VY), slash(low, up(VY), [c(rn({gg, A, I})) || I <- l16()])) end),
    [rj("(eqm)", "the test solution of the equations of motion", Em, z()), rw("S.l", "commutator of two kappa-transformations of theta", sum([sc(rn({w, A, I}), maps:get({th, A, I}, Dk)) || A <- sus(), I <- Few]), sum([sc(rn({w, A, I}), Com({th, A, I})) || A <- sus(), I <- Few])),
     rw("S.l", "commutator of two kappa-transformations of x", sum([sc(rn({w, N}), sum([maps:get({x, N}, Dk), Lie(maps:get({x, N}, Z)), E("lx", #{"tdt" => tsw(N, Z, Lam)})])) || N <- Few]), sum([sc(rn({w, N}), Com({x, N})) || N <- Few])),
     rw("S.l", "commutator of two kappa-transformations of V^J", sum([sc(rn({w, J}), dvj(E, Lie, V, Ep, Dv, J)) || J <- R3]), sum([sc(rn({w, J}), Com({vj, J})) || J <- R3])), rj("S.l", "the square of Gamma on the equations of motion", z(), G2)] ++
    case get(susy) of 2 -> []; 1 -> [rw("(con)", "the stress tensor on the equations of motion", z(), sum([sc(rn({t, J, P}), tjk(E, Ys, V, VY, J, P)) || J <- R3, P <- R3]))] end.
