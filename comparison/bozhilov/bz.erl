%% Shared by the checks of P. Bozhilov's papers: arithmetic at ?W bits, the evaluation of a formula read from the
%% paper's LaTeX (formulas.config in the folder of the paper, made by extract.py), the giant magnons' roots, charges and moments, the solution
%% of the conditions on (v, u, W, K), and the table of results.
-module(bz).
-compile([export_all, nowarn_export_all]).
-define(P, 150).
-define(W, 400).
-define(RUST, #{kernel => rust}).            % fails rather than falling back to Erlang without the library

%%% arithmetic
f(X) -> pq_mp:from(X, ?W).
a(X, Y) -> pq_mp:add(f(X), f(Y), ?W).
s(X, Y) -> pq_mp:sub(f(X), f(Y), ?W).
m(X, Y) -> pq_mp:mul(f(X), f(Y), ?W).
m(L) -> lists:foldl(fun m/2, f(1), L).
sum(L) -> lists:foldl(fun a/2, f(0), L).
d(X, Y) -> pq_mp:divide(f(X), f(Y), ?W).
r(X) -> pq_mp:sqrt(f(X), ?W).
n(X) -> pq_mp:neg(f(X)).
pi() -> pq_mp:pi(?W).
lg(X) -> pq_mp:log(f(X), ?W).
ex(X) -> pq_mp:exp(f(X), ?W).
sn(X) -> pq_mp:sin(f(X), ?W).
cs(X) -> pq_mp:cos(f(X), ?W).
g(X) -> pq_mp:gamma(f(X), ?W).
at(X) -> pq_mp:atan(f(X), ?W).
as(X) -> at(d(X, r(s(1, sq(X))))).
sq(X) -> m(X, X).
fl({mp, M, E}) when M =/= 0, E > 900 -> 1.0e300 * (M / abs(M));          % beyond a float
fl(X) -> pq_mp:to_float(X).
zero({mp, M, _}) -> M =:= 0.
ip(_, 0) -> f(1);
ip(X, N) when N < 0 -> d(1, ip(X, -N));
ip(X, N) -> m(X, ip(X, N - 1)).
binom(N, K) -> lists:foldl(fun(I, B) -> B * (N - I + 1) div I end, 1, lists:seq(1, K)).
%% X^Y: integer and half-integer Y without logarithms
pw(X, Y) ->
    T = m(2, Y), N = round(fl(T)),
    case zero(s(T, N)) andalso abs(N) < 200 of
        true when N rem 2 =:= 0 -> ip(f(X), N div 2);
        true -> ip(r(X), N);
        false -> ex(m(Y, lg(X)))
    end.
%% at m, and at m = 1 - M1
el_k(M) -> k1('K', [M]).
el_e(M) -> k1('E', [M]).
el_kc(M1) -> k1('Kc', [M1]).
el_ec(M1) -> k1('Ec', [M1]).
el_pic(N, M1) -> k1('Pic', [N, M1]).
k1(F, L) -> pq_mpk:eval({f, F, [f(X) || X <- L]}, #{}, ?W, ?RUST).
%% int over the variable X of the tree T
q(T, X, Env, Lo, Hi, Br) -> pq_mpk:integrate(T, X, Env, f(Lo), f(Hi), Br, ?P, ?RUST).

%%% formulas from the LaTeX
load(Dir, Id) ->
    [F0] = filelib:wildcard(filename:join([Dir, "../../docs/reports/strings", "arXiv_" ++ Id ++ "_*", "formulas.config"])), {ok, L} = file:consult(F0),
    T = maps:from_list([{N, A} || {N, _Tex, A} <- L]), case get(instead) of undefined -> T; F -> F(T) end.       % thesis.erl puts the formulas of another text here
%% in Rust (pq_mpk); Gamma, Legendre's polynomials, Appell's F1 and inverse sines, which the kernel does not have, first, as numbers
ev(T, E) -> pq_mpk:eval(prep(T, E), E, ?W, ?RUST).
prep({f, F, L}, E) when F =:= 'Gamma'; F =:= legendre; F =:= appell; F =:= lauricella; F =:= jsn; F =:= jcn; F =:= jdn; F =:= jacp; F =:= incF; F =:= incE; F =:= incP; F =:= arctan; F =:= arcsin; F =:= arccos -> fn(F, [ev(X, E) || X <- L]);
prep({f, hyp2f1, [A, B, C, 1]}, E) -> [X, Y, Z] = [ev(Q, E) || Q <- [A, B, C]], d(m(g(Z), g(s(s(Z, X), Y))), m(g(s(Z, X)), g(s(Z, Y))));   % Gauss
prep({f, hyp2f1, [A, B, C, Z]}, E) ->                                                                    % z < -0.9: Euler's integral
    case [ev(Q, E) || Q <- [A, B, C, Z]] of [A1, B1, C1, Z1] -> case fl(Z1) < -0.9 of true -> appell(A1, B1, f(0), C1, Z1, f(0)); false -> {f, hyp2f1, [A1, B1, C1, Z1]} end end;
prep({f, F, L}, E) -> {f, F, [prep(X, E) || X <- L]};
prep({O, X, Y}, E) when O =:= '+'; O =:= '-'; O =:= '*'; O =:= '/'; O =:= '^' -> {O, prep(X, E), prep(Y, E)};
prep(X, _) -> X.
fn('Gamma', [X]) -> g(X);
fn(arctan, [X]) -> at(X);
fn(arcsin, [X]) -> as(X);
fn(arccos, [X]) -> s(d(pi(), 2), as(X));
fn(incF, [X, M]) -> fn(incP, [X, f(0), M]);
fn(incE, [X, M]) -> q({f, sqrt, [{'-', 1, {'*', {v, m}, {'*', {f, sin, [{v, p}]}, {f, sin, [{v, p}]}}}}]}, p, #{m => M}, 0, X, []);
fn(incP, [X, N, M]) -> S = {f, sin, [{v, p}]}, Q = fun(K) -> {'-', 1, {'*', {v, K}, {'*', S, S}}} end, q({'/', 1, {'*', Q(n), {f, sqrt, [Q(m)]}}}, p, #{m => M, n => N}, 0, X, []);
fn(F, [U, M]) when F =:= jsn; F =:= jcn; F =:= jdn -> maps:get(F, jacobi(U, M));
fn(jacp, [N, A, B, Z]) -> jacobi_p(round(fl(N)), A, B, Z);
fn(legendre, [N, X]) -> legendre(round(fl(N)), X);
fn(appell, [A, B1, B2, C, X, Y]) -> appell(A, B1, B2, C, X, Y);
fn(lauricella, [A | L]) -> N = (length(L) - 1) div 2, {B, [C | Z]} = lists:split(N, L), lauricella(A, B, C, Z).
%% Jacobi's sn, cn, dn (u, k^2), 0 <= k^2 < 1, by descending Landen (Gauss) steps
jacobi(U, M) ->
    Up = fun Up(A, B, C, L) -> case abs(fl(C)) < 1.0e-110 of true -> {A, L}; false -> A1 = d(a(A, B), 2), C1 = d(s(A, B), 2), Up(A1, r(m(A, B)), C1, [{A1, C1} | L]) end end,
    {An, L} = Up(f(1), r(s(1, M)), r(M), []), F0 = m([ip(2, length(L)), An, U]),
    Phi = lists:foldl(fun({A1, C1}, F) -> d(a(F, as(m(d(C1, A1), sn(F)))), 2) end, F0, L),
    S = sn(Phi), #{jsn => S, jcn => cs(Phi), jdn => r(s(1, m(M, sq(S))))}.
%% F1 by Euler's integral, a >= 1/2, c - a >= 1/2, x, y < 1
appell(A, B1, B2, C, X, Y) ->
    P = fun(Q, Z) -> {'^', Q, Z} end, Tt = {v, t}, U = {v, u}, One = fun(Z, Zc) -> {'+', Zc, {'*', Z, U}} end,
    T = {'let', u, {'-', 1, Tt}, mul([P(Tt, s(A, 1)), P(U, s(s(C, A), 1)), P(One(f(X), s(1, X)), n(B1)), P(One(f(Y), s(1, Y)), n(B2))])},
    m(d(g(C), m(g(A), g(s(C, A)))), q(T, t, #{}, 0, 1, [{1, 2} | [Z || Z <- [X, Y], fl(Z) > 0]])).
%% Lauricella's F_D^(n), any n, a and c - a positive multiples of 1/4, z_i <= 1: Euler's integral with t = sin(p)^2, so that
%% int 2 sin^(2a - 1) cos^(2c - 2a - 1) prod (1 - z_i sin^2)^(-b_i) dp has no singular end for a, c - a >= 1/2; z_i = 1 joins the cosine
lauricella(A, B, C, Z) ->
    P = {v, p}, Sn = {v, sn}, Cn = {v, cn}, C2 = {'*', Cn, Cn}, Bz = lists:zip(B, Z), One = f(1),
    Unit = fun(X) -> zero(s(X, One)) end, Bc = sum([Bi || {Bi, Zi} <- Bz, Unit(Zi)]),
    F = [{'^', {'+', s(1, Zi), {'*', Zi, C2}}, n(Bi)} || {Bi, Zi} <- Bz, not Unit(Zi)],
    T = {'let', sn, {f, sin, [P]}, {'let', cn, {f, cos, [P]}, mul([{'^', Sn, s(m(2, A), 1)}, {'^', Cn, s(m(2, s(s(C, A), Bc)), 1)} | F])}},
    H = d(pi(), 2), Br = [case fl(Zi) < 0 of true -> r(d(1, s(1, Zi))); false -> s(H, r(s(1, Zi))) end || Zi <- Z, abs(fl(Zi)) > 0.5, fl(s(1, Zi)) > 0.0],
    m([2, d(g(C), m(g(A), g(s(C, A)))), q(T, p, #{}, 0, H, uniq(Br, f(0), H))]).
%% break points, ascending, inside (Lo, Hi) and apart from each other
uniq(L, Lo, Hi) ->
    lists:reverse(lists:foldl(fun(X, [Y | _] = R) -> case fl(d(s(X, Y), X)) > 0.2 andalso fl(d(s(Hi, X), Hi)) > 1.0e-30 of true -> [X | R]; false -> R end;
                                 (X, []) -> case fl(s(X, Lo)) > 0.0 andalso fl(s(Hi, X)) > 0.0 of true -> [X]; false -> [] end end,
                              [], lists:sort(fun(X, Y) -> fl(s(Y, X)) >= 0.0 end, L))).
mul([T]) -> T;
mul([A | L]) -> {'*', A, mul(L)}.
add([T]) -> T;
add([A | L]) -> {'+', A, add(L)}.

%% Jacobi's polynomial P_N^(A,B)(Z), any real A, B
jacobi_p(N, A, B, Z) ->
    Bin = fun(X, K) -> lists:foldl(fun(I, P) -> d(m(P, s(X, I - 1)), I) end, f(1), lists:seq(1, K)) end, [P, Q] = [d(s(Z, 1), 2), d(a(Z, 1), 2)],
    sum([m([Bin(a(N, A), N - K), Bin(a(N, B), K), ip(P, K), ip(Q, N - K)]) || K <- lists:seq(0, N)]).
legendre(0, _) -> f(1);
legendre(1, X) -> X;
legendre(N, X) -> d(s(m([2 * N - 1, X, legendre(N - 1, X)]), m(N - 1, legendre(N - 2, X))), N).

%%% the giant magnon on R x S^3, TsT-deformed with G (G = 0, K = 0: undeformed)
%% X = {V, U, W, K, G}: {chi_p, chi_m, chi_n}, the roots of the cubic with the coefficients the papers give
roots({V, U, W, K, G}) ->
    _ = G, U1 = s(1, sq(U)),
    S = d(sum([2, n(m(a(1, sq(V)), W)), n(sq(U))]), U1),
    Q = d(sum([1, n(m(a(1, sq(V)), W)), sq(s(m(V, W), m(U, K))), n(sq(K))]), U1),
    R = n(d(sq(K), U1)),
    Cp0 = d(a(S, r(s(sq(S), m(4, Q)))), 2),
    case zero(f(K)) of
        true -> {Cp0, d(Q, Cp0), f(0)};
        false ->
            Cp = newton1(fun(X) -> s(m(a(m(s(X, S), X), Q), X), R) end,
                         fun(X) -> a(m(s(m(3, X), m(2, S)), X), Q) end, Cp0, 60),
            S2 = s(S, Cp), P2 = d(R, Cp), Cm = d(a(S2, r(s(sq(S2), m(4, P2)))), 2),
            {Cp, Cm, d(P2, Cm)}
    end.
newton1(_, _, X, 0) -> X;
newton1(F, D, X, N) ->
    H = d(F(X), D(X)), X1 = s(X, H),
    case zero(H) orelse abs(fl(H)) < 1.0e-110 of true -> X1; false -> newton1(F, D, X1, N - 1) end.
%% {E, J1, J2, p1, p2, eps, roots} (script letters) by K, E, Pi
charges({V, U, W, K, G} = X) ->
    {Cp, Cm, Cn} = Rt = roots(X), R = s(Cp, Cn), Ep = d(s(Cm, Cn), R), S = r(R), T = d(2, r(s(1, sq(U)))),
    KK = d(el_kc(Ep), S), EE = m(el_ec(Ep), S), Z = s(m(V, W), m(U, K)),
    {m([T, s(1, sq(V)), r(W), KK]),
     m(T, s(m(sum([1, n(Cn), n(m(V, Z))]), KK), EE)),
     m(T, a(m(s(m(U, Cn), m(V, K)), KK), m(U, EE))),
     m(T, sum([m([d(Z, s(1, Cp)), d(1, S), pi_co(n(d(s(Cp, Cm), s(1, Cp))), Ep)]),
               n(m(a(m(V, s(1, m(G, K))), m([G, U, Cn])), KK)), n(m([G, U, EE]))])),
     m(T, sum([case zero(f(K)) of true -> 0; false -> m([d(K, Cp), d(1, S), pi_co(s(1, d(Cm, Cp)), Ep)]) end,
               n(m(sum([m(U, V), m([G, V, Z]), n(m(G, s(1, Cn)))]), KK)), n(m(G, EE))])), Ep, Rt}.
pi_co(N, Ep) -> el_pic(N, Ep).
%% int over the worldsheet of chi^B: int_{-L}^{L} dsigma = 2 int dchi/chi'. Smooth integrands:
%% chi = Cn + (Cm - Cn) cosh(t)^2 up to Cp/2, chi = Cp - t^2 above
moment(B, {V, U, _, _, _} = X) ->
    Key = {moment, B, X},
    case get(Key) of
        undefined ->
            I = m(d(s(1, sq(V)), r(s(1, sq(U)))), chi_int({'^', {v, c}, B}, #{}, roots(X))), put(Key, I), I;
        I -> I
    end.
%% F: a tree in the variable c = chi and those of Env
sigma_int(F, Env, {V, U, _, _, _} = X) -> m(d(s(1, sq(V)), r(s(1, sq(U)))), chi_int(F, Env, roots(X))).
%% int dchi F(chi) / sqrt((Cp - chi)(chi - Cm)(chi - Cn))
chi_int(F, Env, {Cp, Cm, Cn}) ->
    H = d(Cp, 2), D = s(Cm, Cn), Z = r(d(s(H, Cm), D)), Top = lg(a(Z, r(a(sq(Z), 1)))), C = {v, c}, T = {v, t},
    E1 = Env#{cp => Cp, cm => Cm, cn => Cn, dmn => D},
    A = q({'let', e, {f, exp, [T]}, {'let', h, {'/', {'+', {v, e}, {'/', 1, {v, e}}}, 2}, {'let', c, {'+', {v, cn}, {'*', {v, dmn}, {'*', {v, h}, {v, h}}}},
           {'/', {'*', 2, F}, {f, sqrt, [{'-', {v, cp}, C}]}}}}}, t, E1, 0, Top, brk(Top)),
    B = q({'let', c, {'-', {v, cp}, {'*', T, T}}, {'/', {'*', 2, F}, {f, sqrt, [{'*', {'-', C, {v, cm}}, {'-', C, {v, cn}}}]}}}, t, E1, 0, r(s(Cp, H)), []),
    a(A, B).
brk(T) -> N = trunc(fl(T)) div 6, [m(T, {I, N + 1}) || I <- lists:seq(1, N)].
%% int sech(sqrt(W) t)^D dt over the line
sech(D, W) -> m(r(d(pi(), W)), d(g(d(D, 2)), g(d(a(D, 1), 2)))).
%% the normalized structure constants / c, from the vertices of Roiban and Tseytlin: dilaton with momentum j, primary
%% scalar j, singlet scalar of level q - 1 with dimension Dq. L = -(A - B chi)/(1 - v^2)
vertex(K, J, X) -> vertex(K, J, X, none).
vertex(Kind, J, {V, _, W, _, _} = X, Dq) -> {A, B} = lagr(X), vertex(Kind, J, X, Dq, s(1, sq(V)), A, B, W).
vertex(dilaton, J, X, _, D, A, B, W) ->
    m(sech(4 + J, W), a(m(s(W, d(A, D)), moment({J, 2}, X)), m(d(B, D), moment({J + 2, 2}, X))));
vertex(primary, J, X, _, D, A, B, W) ->
    S = sech(J, W),
    a(m([s(m(2, sech(J + 2, W)), S), W, moment({J, 2}, X)]), m(d(S, D), s(m(A, moment({J, 2}, X)), m(B, moment({J + 2, 2}, X)))));
vertex(level, J, X, Dq, D, A, B, W) ->
    m([sech(Dq, W), ip(D, -J), sum([m([binom(J, I), ip(n(A), J - I), ip(B, I), moment({2 * I, 2}, X)]) || I <- lists:seq(0, J)])]).
lagr({V, U, W, K, G}) ->
    {sum([2, n(m(a(1, sq(V)), W)), n(m([2, G, K]))]),
     m(2, sum([1, n(m(G, K)), n(m(U, sum([U, n(m([G, U, K])), m([G, V, W])])))]))}.

%%% (v, u, W, K) at a given eps, momentum p, J2 and twist Phi = p2 - G J1
solve(Ep, P, J2) ->
    S2 = sq(sn(d(P, 2))), R = r(a(sq(J2), m(4, S2))), V0 = d(sn(P), R), U0 = d(J2, R), T = sum([1, n(sq(U0)), n(sq(V0))]),
    W1 = n(d(sq(T), m(s(1, sq(U0)), s(1, sq(V0))))),
    X = fun([V, U, Q]) -> {V, U, a(1, m(Q, Ep)), f(0), f(0)} end,
    X(newton(fun(L) -> C = charges(X(L)), [s(element(3, C), J2), s(element(4, C), P), d(s(element(6, C), Ep), Ep)] end, [V0, U0, W1], 12)).
solve(Ep, P, Phi, G) ->                                   % J2 = 0
    Sp = sn(d(P, 2)), V0 = cs(d(P, 2)), K1 = d(m(ip(Sp, 3), sn(Phi)), 2), Q0 = sq(Sp),
    U1 = d(m([K1, V0, s(lg(4), d(lg(Ep), 2))]), Q0), W1 = n(d(r(s(ip(Q0, 4), m([4, sq(K1), Q0]))), Q0)),
    X = fun([V, U, Q, K]) -> {V, m(U, Ep), a(1, m(Q, Ep)), m(K, Ep), f(G)} end,
    X(newton(fun(L) -> C = charges(X(L)),
                       [d(element(3, C), Ep), s(element(4, C), P), d(s(element(6, C), Ep), Ep),
                        sum([element(5, C), n(m(G, element(2, C))), n(Phi)])] end, [V0, U1, W1, K1], 14)).
newton(_, _, 0) -> error(no_convergence);
newton(F, X, N) ->
    Y = F(X), H = pq_mp:ldexp({mp, 1, 0}, -110),
    Cols = [begin {A, [B | C]} = lists:split(I, X), Z = F(A ++ [a(B, H) | C]), [d(s(P, Q), H) || {P, Q} <- lists:zip(Z, Y)] end
            || I <- lists:seq(0, length(X) - 1)],
    Rows = [[lists:nth(I, C) || C <- Cols] ++ [lists:nth(I, Y)] || I <- lists:seq(1, length(X))],
    Dx = gauss(Rows), X1 = [s(A, B) || {A, B} <- lists:zip(X, Dx)],
    case lists:max([abs(fl(D)) || D <- Dx]) < 1.0e-60 of true -> X1; false -> newton(F, X1, N - 1) end.
gauss(Rows) -> gauss(Rows, []).
gauss([], Done) -> back(Done, []);
gauss(Rows, Done) ->
    [{_, [P | T]} | Rest] = lists:reverse(lists:keysort(1, [{abs(fl(hd(R))), R} || R <- Rows])),
    T1 = [d(A, P) || A <- T],
    gauss([[s(A, m(H, B)) || {A, B} <- lists:zip(R, T1)] || {_, [H | R]} <- Rest], [T1 | Done]).
%% Done: last row first; each row [coefficients of the later unknowns .., right side]
back([], X) -> X;
back([Row | T], X) ->
    {C, [B]} = lists:split(length(Row) - 1, Row), back(T, [s(B, sum([m(P, Q) || {P, Q} <- lists:zip(C, X)])) | X]).
grad(F, X, I) -> H = pq_mp:ldexp({mp, 1, 0}, -110), {A, [B | C]} = lists:split(I - 1, X), d(s(F(A ++ [a(B, H) | C]), F(A ++ [s(B, H) | C])), m(2, H)).

%%% results: a row is {Eq, What, Printed, Reference, Corrected | none, Tolerance}; exact 1e-30, expansion 1e-6
row(Eq, What, P, R) -> {Eq, What, P, R, none, 1.0e-30}.
row(Eq, What, P, R, C) -> {Eq, What, P, R, C, 1.0e-30}.
erow(Eq, What, P, R) -> {Eq, What, P, R, none, 1.0e-6}.
erow(Eq, What, P, R, C) -> {Eq, What, P, R, C, 1.0e-6}.
rel(X, Y) ->
    D = abs(fl(s(X, Y))), A = abs(fl(Y)),
    if D == 0.0 -> 0.0; A < 1.0e-30 -> D; true -> D / A end.
%% runs the thunks in parallel, prints the table, returns the counts
table(Id, Title, Jobs) ->
    Self = self(),
    Refs = [begin R = make_ref(), spawn_link(fun() -> Self ! {R, J()} end), R end || J <- Jobs],
    Rows = lists:append([receive {R, X} -> rows(X) end || R <- Refs]),
    case get(collect) of true -> {rows, Id, Rows}; _ -> io:format("~n## arXiv:~s  ~ts~n", [Id, Title]), print(Id, Rows) end.
print(Id, Rows) ->
    V = [show(setelement(1, R, number(Id, element(1, R)))) || R <- Rows],
    N = length(V), Ok = length([1 || {true, _} <- V]), C = [X || {_, X} <- V, X =/= none],
    io:format("summary ~s: ~b comparisons; printed form agrees in ~b, differs in ~b; of ~b corrected forms ~b agree~n",
              [Id, N, Ok, N - Ok, length(C), length([1 || true <- C])]),
    {N, Ok, length(C), length([1 || true <- C])}.
%% "(label)" to the printed number of the equation, from labels.config
number(Id, [$( | T] = L) ->
    {ok, All} = file:consult(filename:join(get(dir), "labels.config")),
    case lists:keyfind(lists:droplast(T), 1, proplists:get_value(Id, All, [])) of {_, N} -> "(" ++ N ++ ")"; false -> L end;
number(_, L) -> L.
rows(X) when is_tuple(X) -> [setelement(2, X, unicode:characters_to_list(element(2, X)))];
rows(L) -> lists:append([rows(X) || X <- L]).
show({Eq, What, P, R, C, Tol}) ->
    Ep = rel(P, R), Ok = Ep < Tol,
    io:format("~-12ts ~-56ts ~18s ~18s  ~s", [Eq, What, st(P), st(R), case Ok of true -> "agrees"; false -> "DIFFERS" end]),
    case C of
        none -> io:format("  (~.2e)~n", [Ep + 1.0e-99]), {Ok, none};
        _ -> Ec = rel(C, R), io:format("  corrected ~s ~s  (~.2e)~n", [st(C), case Ec < Tol of true -> "agrees"; false -> "DIFFERS" end, Ec + 1.0e-99]), {Ok, Ec < Tol}
    end.
st(X) -> F = fl(X), A = abs(F), if F == 0.0 -> "0"; A >= 1.0e-4, A < 1.0e8 -> io_lib:format("~.*f", [max(1, 9 - floor(math:log10(A))), F]); true -> io_lib:format("~.9e", [F]) end.
