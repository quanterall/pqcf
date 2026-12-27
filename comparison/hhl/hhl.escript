#!/usr/bin/env escript
%% -*- erlang -*- coding: utf-8
%% arXiv:1712.04816 (Ahn, Bozhilov), every formula that can be checked recomputed with PQCF (pq_mp, pq_quad).
%%   rebar3 compile && escript comparison/hhl/hhl.escript [OUTPUT FILE]
%% "reference" is always the defining worldsheet integral, by tanh-sinh quadrature. "printed" is the closed form in
%% the paper, by another route: 2F1 by its series, Appell F1 by the paper's own double series (3.19), K and E by the
%% arithmetic-geometric mean. c_Delta = 1 and T = 1. The integral over sigma is taken over half a period, as (3.6)
%% displays it. The parameters are B1, B3, Ps and Ep in run/1.
-mode(compile).
-define(P, 150).                       % working precision of results, bits (45 digits)
-define(W, 400).                       % precision inside integrands (pq_quad:bits(150) = 396)

%%% arithmetic at W bits
f(X) -> pq_mp:from(X, ?W).
a(X, Y) -> pq_mp:add(f(X), f(Y), ?W).
s(X, Y) -> pq_mp:sub(f(X), f(Y), ?W).
m(X, Y) -> pq_mp:mul(f(X), f(Y), ?W).
m(L) -> lists:foldl(fun m/2, 1, L).
d(X, Y) -> pq_mp:divide(f(X), f(Y), ?W).
r(X) -> pq_mp:sqrt(f(X), ?W).
pi() -> pq_mp:pi(?W).
lg(X) -> pq_mp:log(f(X), ?W).
ex(X) -> pq_mp:exp(f(X), ?W).
g(X) -> pq_mp:gamma(f(X), ?W).
sum(L) -> lists:foldl(fun a/2, 0, L).
ip(_, 0) -> f(1);
ip(X, N) when N < 0 -> d(1, ip(X, -N));
ip(X, N) -> m(X, ip(X, N - 1)).
hp(X, N) -> ip(r(X), N).               % X^(N/2)
fl(X) -> pq_mp:to_float(X).
binom(N, K) -> lists:foldl(fun(I, B) -> B * (N - I + 1) div I end, 1, lists:seq(1, K)).

%%% special functions
hyp(A, B, C, Z) -> pq_mp:hyp2f1(f(A), f(B), f(C), f(Z), ?W).
f21(Num, X) -> hyp({1, 2}, {Num, 2}, 1, X).                   % 2F1(1/2; Num/2; 1; X)
%% F1(1/2; B1/2, B2/2; 1; X, Y) by (3.19), |Y| < 1
appell(B1, B2, X, Y) -> appell(B1, B2, X, Y, 0, f(1), f(0)).
appell(B1, B2, X, Y, K, C, Acc) ->
    T = m(C, hyp({2 * K + 1, 2}, {B1, 2}, K + 1, X)),
    C1 = m([C, {2 * K + 1, 2}, {B2 + 2 * K, 2}, d(Y, (K + 1) * (K + 1))]),
    Z = fl(C1) == 0.0 orelse abs(fl(C1)) < 1.0e-42,
    case Z of true -> a(Acc, T); false -> appell(B1, B2, X, Y, K + 1, C1, a(Acc, T)) end.
%% K(1 - M1), E(1 - M1) by the AGM
ke(M1) -> agm(f(1), r(M1), d(s(1, M1), 2), 0).
agm(A, B, S, N) ->
    C = d(s(A, B), 2),
    case N > 40 orelse abs(fl(C)) < 1.0e-60 of
        true -> K = d(pi(), a(A, B)), {K, m(K, s(1, S))};
        false -> A1 = d(a(A, B), 2), agm(A1, r(m(A, B)), a(S, m(ip(2, N), m(C, C))), N + 1)
    end.
q(F, Lo, Hi, Br) -> {Re, _} = pq_quad:integrate(F, Lo, Hi, Br, ?P), Re.
%% Pi(N | 1 - M1)
ellpi(N, M1) ->
    q(fun(X) -> Y = s(1, X), d(1, m([2, s(1, m(N, X)), r(m([X, Y, a(M1, m(s(1, M1), Y))]))])) end, 0, 1, br(M1)).
br(M1) -> case fl(M1) < 0.01 of true -> [{1, 2}, s(1, m(4, M1))]; false -> [{1, 2}] end.
%% int_{cm}^{cp} F(c) dc / sqrt(c (cp - c)(c - cm)), c = cp - (cp - cm) x
int(F, Cp, Cm) ->
    D = s(Cp, Cm),
    q(fun(X) -> Y = s(1, X), C = a(Cm, m(D, Y)), d(F(C), r(m([C, X, Y]))) end, 0, 1, br(d(Cm, Cp))).
%% int sech^D(t) dt over the line = int_{-1}^{1} (1 - u^2)^(D/2 - 1) du, by quadrature
sech(D) -> q(fun(U) -> hp(m(s(1, U), a(1, U)), D - 2) end, -1, 1, [0]).
gg(D) -> d(g({D, 2}), g({D + 1, 2})).
gsqrt(D) -> m(r(pi()), gg(D)).
pi32() -> m(pi(), r(pi())).

%%% the backgrounds: {V2, K2, Cp, Cm, U2}
cp1(V, K2) -> V2 = m(V, V), {V2, f(K2), s(1, m(V2, K2)), s(1, K2), f(0)}.
rp3(V, K2, U) ->
    V2 = m(V, V), U2 = m(U, U), W = s(1, U2),
    S = d(s(s(2, m(a(1, V2), K2)), U2), W), Pr = d(m(s(1, K2), s(1, m(V2, K2))), W),
    Cp = d(a(S, r(s(m(S, S), m(4, Pr)))), 2),
    {V2, f(K2), Cp, d(Pr, Cp), U2}.

%%% references: the vertices (3.1), (4.1), (5.1) on the magnon, integrated over the worldsheet
%% L = d+X d-X = pref * (chi - chi0)
lag({V2, K2, _, _, U2}, C) ->
    m(d(2, s(1, V2)), a(s(m(s(1, U2), C), 1), m(a(1, V2), d(K2, 2)))).
jac(cp1, {V2, _, _, _, _}) -> d(s(1, V2), 2);                 % dc/c' = jac dc/sqrt(..)
jac(rp3, {V2, _, _, _, U2}) -> d(s(1, V2), r(s(1, U2))).
za(cp1, J, C) -> hp(s(1, C), J);                              % 2^J (z1 z3)^J
za(rp13, J, C) -> ip(C, J);
za(rp24, J, C) -> ip(s(1, C), J).
bg(cp1) -> cp1; bg(_) -> rp3.
ref(dil, G, J, B = {_, K2, Cp, Cm, _}) ->
    m([sech(4 + J), d(1, r(K2)), jac(bg(G), B), ip({1, 2}, J), int(fun(C) -> m(za(G, J, C), a(K2, lag(B, C))) end, Cp, Cm)]);
ref(pr, G, J, B = {_, K2, Cp, Cm, _}) ->
    A = sech(J), A2 = sech(J + 2),
    m([d(1, r(K2)), jac(bg(G), B), ip({1, 2}, J),
       int(fun(C) -> m(za(G, J, C), s(m([2, K2, A2]), m(A, a(K2, lag(B, C))))) end, Cp, Cm)]);
ref(q, G, {Q, D}, B = {_, K2, Cp, Cm, _}) ->
    m([sech(D), d(1, r(K2)), jac(bg(G), B), int(fun(C) -> ip(lag(B, C), Q) end, Cp, Cm)]).

%%% the printed closed forms
eps({_, _, Cp, Cm, _}) -> d(Cm, Cp).
xy(B = {_, _, Cp, _, _}) -> E = eps(B), {s(1, E), d(m(Cp, s(E, 1)), s(1, Cp))}.
pr('3.7', J, B = {_, K2, Cp, _, _}) ->
    {X, Y} = xy(B),
    m([gg(4 + J), pi32(), ip({1, 2}, J), d(1, r(m(K2, Cp))), hp(s(1, Cp), J),
       s(m(Cp, appell(-1, -J, X, Y)), m(s(1, K2), appell(1, -J, X, Y)))]);
pr('3.16', _, B) -> m(r(pi()), pr('3.16c', 0, B));
pr('3.16c', _, B = {_, K2, Cp, _, _}) ->
    {K, E} = ke(eps(B)), m(d(8, m(3, r(m(K2, Cp)))), s(m(Cp, E), m(s(1, K2), K)));
pr('3.18', _, B = {_, K2, Cp, _, _}) ->
    Ep = eps(B), {K, E} = ke(Ep),
    m([gsqrt(6), d(1, m(6, r(m(K2, Cp)))),
       s(m(K, a(m(3, s(K2, 1)), m([Cp, Cp, Ep]))), m([Cp, E, a(m(3, K2), m(2, s(m(Cp, a(1, Ep)), 3)))]))]);
pr('3.24', J, B = {_, K2, Cp, _, U2}) ->
    {X, _} = xy(B), W = s(1, U2),
    m([pi32(), r(W), ip(2, 1 - J), d(1, r(K2)), gg(4 + J), hp(Cp, 2 * J + 1),
       s(f21(-1 - 2 * J, X), m(d(s(1, K2), m(W, Cp)), f21(1 - 2 * J, X)))]);
pr('3.25', J, B = {_, K2, Cp, _, U2}) ->
    {X, Y} = xy(B), W = s(1, U2),
    m([pi32(), r(W), ip(2, 1 - J), d(1, r(K2)), gg(4 + J), r(Cp), ip(s(1, Cp), J),
       s(appell(-1, -2 * J, X, Y), m(d(s(1, K2), m(W, Cp)), appell(1, -2 * J, X, Y)))]);
pr(P4, J, B) when P4 =:= '4.4'; P4 =:= '4.6'; P4 =:= '4.7' ->
    m(d(g({J, 2}), g({J + 2, 4})), prim(P4, J, B));
pr('4.4c', J, B) -> m(gg(J), prim('4.4', J, B));
pr('4.6c', J, B) -> m(gg(J), prim('4.6', J, B));
pr('4.7c', J, B) -> m(gg(J), prim('4.7', J, B));
pr('5.3', {Q, D}, B) -> m(ip({1, 4}, Q - 1), pr('5.3c', {Q, D}, B));      % 1/2^(q-1) as printed
pr('5.3c', {Q, D}, B = {V2, K2, Cp, _, _}) ->                             % 2^(q-1)
    m([gg(D), pi32(), ip(d(2, s(1, V2)), Q - 1), d(1, r(m(K2, Cp))), qsum(Q, s(m(a(1, V2), d(K2, 2)), 1), B)]);
pr('5.4', {Q, D}, B = {V2, K2, Cp, _, U2}) ->
    W = s(1, U2), V = s(1, V2),
    m([gg(D), pi32(), d(V, r(m(W, K2))), ip(d(m(2, W), V), Q), d(1, r(Cp)),
       qsum(Q, d(s(m(a(1, V2), d(K2, 2)), 1), W), B)]).
prim('4.4', J, B = {V2, K2, Cp, _, _}) ->
    {X, Y} = xy(B),
    m([pi32(), ip({1, 2}, J), d(1, r(m(K2, Cp))), hp(s(1, Cp), J),
       s(m(a(m([K2, {J, J + 1}, s(1, V2)]), s(1, K2)), appell(1, -J, X, Y)), m(Cp, appell(-1, -J, X, Y)))]);
prim('4.6', J, B = {_, K2, Cp, _, U2}) ->
    {X, _} = xy(B),
    m([pi32(), r(s(1, U2)), ip(2, 1 - J), d(1, r(K2)), hp(Cp, 2 * J - 1), s(m(brk(J, B), f21(1 - 2 * J, X)), m(Cp, f21(-1 - 2 * J, X)))]);
prim('4.7', J, B = {_, K2, Cp, _, U2}) ->
    {X, Y} = xy(B),
    m([pi32(), r(s(1, U2)), ip(2, 1 - J), d(1, r(m(K2, Cp))), ip(s(1, Cp), J),
       s(m(brk(J, B), appell(1, -2 * J, X, Y)), m(Cp, appell(-1, -2 * J, X, Y)))]).
brk(J, {V2, K2, _, _, U2}) -> d(a(m([K2, {J, J + 1}, s(1, V2)]), s(1, K2)), s(1, U2)).
qsum(Q, A, B = {_, _, Cp, _, _}) ->
    {X, _} = xy(B), sum([m([binom(Q, K), ip(A, Q - K), ip(Cp, K), f21(1 - 2 * K, X)]) || K <- lists:seq(0, Q)]).

%%% the small-epsilon state at worldsheet momentum p: V solves (3.10) exactly, J/T from (3.9)
state(Pm, Ep) ->
    P0 = d(Pm, 2), S = pq_mp:sin(P0, ?W), C = pq_mp:cos(P0, ?W),
    {K, E} = ke(Ep),
    F = fun(V) -> V2 = m(V, V),
                  s(m([2, V, r(d(s(1, m(V2, Ep)), s(1, V2))), s(d(ellpi(s(1, d(1, V2)), Ep), V2), K)]), Pm) end,
    V0 = a(C, m([Ep, S, S, C, {1, 4}, s(a(1, lg(Ep)), lg(16))])),
    V = secant(F, V0, a(V0, m(Ep, Ep)), 6), V2 = m(V, V),
    Dn = s(1, m(V2, Ep)), Cp = d(s(1, V2), Dn), K2 = d(s(1, Ep), Dn),
    #{b => {V2, K2, Cp, m(Ep, Cp), f(0)}, l => m([2, r(Cp), s(K, E)]), s => S, c => C, v => V, v1 => V0, p => Pm}.
secant(_, _, B, 0) -> B;
secant(F, A, B, N) ->
    Fa = F(A), Fb = F(B), D = s(Fb, Fa),
    case abs(fl(Fb)) < 1.0e-42 orelse abs(fl(D)) == 0.0 of
        true -> B; false -> secant(F, B, s(B, m(Fb, d(s(B, A), D))), N - 1) end.

%% {Leading term, coefficient of exp(-J/(T sin(p/2)) - 2)} as printed and as derived here (c)
ser('3.17', #{s := S, l := L}) -> {m({8, 3}, S), m([{-32, 3}, S, S, a(S, L)])};
ser('3.18', #{s := S, l := L}) ->
    C = s(1, m([2, S, S])), C2 = s(m([2, C, C]), 1), S3 = s(m(3, S), m(4, ip(S, 3))),
    {m([{8, 45}, S, a(2, C)]), m([{8, 45}, S, sum([m(2, C), m(7, C2), -9, m([-18, L, a(S, d(S3, 3))])])])};
ser('4.5', #{s := S, l := L}) ->                      % the normalisation of (4.4c)
    C = s(1, m([2, S, S])), C2 = s(m([2, C, C]), 1), S3 = s(m(3, S), m(4, ip(S, 3))), LL = m(L, L),
    {d(s(m([2, L, S]), s(1, C)), m(6, S)),
     d(sum([C2, m([4, a(1, LL), C]), m(4, LL), -5, m([4, L, a(S, S3)])]), m(6, S))};
ser('4.5c', #{s := S, l := L}) -> {d(s(L, S), 3), m([{4, 3}, S, S, a(L, S)])};
ser('5.5', #{s := S, l := L}) ->
    C = s(1, m([2, S, S])),
    {s(S, d(L, 2)), s(m([2, S, sum([1, C, m(L, L)])]), m(L, a(s(5, C), d(m(2, L), S))))};
ser('5.5c', #{s := S, l := L}) -> {s(S, d(L, 2)), m([-4, S, S, a(m(2, L), S)])};
ser('5.6', #{s := S, l := L}) ->
    C = s(1, m([2, S, S])),
    {d(s(m(3, L), m(2, S)), 24),
     d(s(m(d(L, 2), sum([31, m(13, C), d(m(3, L), S)])), m([2, S, sum([33, m(5, C), m([3, L, L])])])), 12)};
ser('5.6c', #{s := S, l := L}) ->
    {s(d(L, 2), d(S, 3)), sum([m(L, s({32, 3}, m([{8, 3}, S, S]))), m({20, 3}, ip(S, 3)), m({-64, 3}, S)])};
ser('5.7', #{s := S, c := Co, l := L}) ->
    C = s(1, m([2, S, S])),
    Br = s(m(12, s(a(49, m(57, C)), m([5, L, L, ip(d(Co, S), 2)]))), m([2, L, a(187, m(97, C)), d(1, S)])),
    {m({38, 480}, S), m([{-15, 480}, L, Br])};
ser('5.7c', #{s := S, l := L}) ->
    {s(m({19, 15}, S), d(L, 2)), sum([m(L, s(m([{104, 15}, S, S]), {224, 15})), m({-228, 5}, ip(S, 3)), m({192, 5}, S)])};
ser({Kind, J}, #{s := S, c := C, l := L}) ->          % (3.20)-(3.21), odd j
    Z = m(-1, ip(d(S, C), 2)), Se = ip(d(1, C), J), Hj = {-J, 2}, F = hyp({1, 2}, Hj, {3, 2}, Z),
    H = pq_mp:ldexp(f(1), -90),
    Rg = fun(B, G) -> d(hyp({1, 2}, B, G, Z), g(G)) end,
    Dc = d(s(Rg(Hj, a({1, 2}, H)), Rg(Hj, s({1, 2}, H))), m(2, H)),
    Db = d(s(Rg(a(Hj, H), {1, 2}), Rg(s(Hj, H), {1, 2})), m(2, H)),
    Ga = pq_mp:euler_gamma(?W), L4 = lg(4),
    Com = m([{-1, 4}, F, S, a(m(1 + 3 * J, S), m(1 + J, L))]),
    Sg = case J rem 4 of 1 -> 1; 3 -> -1 end,          % csc(pi j/2)
    Cc = case Kind of
             '3.21' -> sum([Se, d(m(-Sg, pi32()), m([2, g({2 - J, 2}), g({1 + J, 2})])),
                            m([{-1, 2}, Se, s(a(Ga, L4), d(L, S))]), Com, m([{1, 4}, r(pi()), a(m(2, Dc), Db)])]);
             '3.21c' -> sum([m([{1, 4}, Se, a(Ga, L4)]), Com, m([{-1, 4}, r(pi()), Dc])])
         end,
    Pre = m([gsqrt(4 + J), ip(2, 1 - J), S, ip(C, J)]),
    {m(Pre, F), m([16, Pre, Cc])}.

%%% the checks: {Equation, Description, Kind, PrintedValue, Reference, CorrectedValue | none}
main([]) -> main(["/dev/null"]);
main([Out]) ->
    Root = filename:join(filename:dirname(filename:absname(escript:script_name())), "../.."),
    true = code:add_patha(filename:join(Root, "_build/default/lib/pq/ebin")),
    run(Out).

run(Out) ->
    T0 = erlang:monotonic_time(millisecond),
    B1 = cp1({4, 5}, {9, 10}), B3 = rp3({4, 5}, {9, 10}, {1, 5}),
    Exact = [fun() -> {"3.7", ["dilaton, CP1, j=", i(J)], exact, pr('3.7', J, B1), ref(dil, cp1, J, B1), none} end || J <- [0, 1, 2, 3, 5]]
        ++ [fun() -> {"3.16", "dilaton, CP1, j=0, elliptic form", exact, pr('3.16', 0, B1), ref(dil, cp1, 0, B1), pr('3.16c', 0, B1)} end,
            fun() -> {"3.18", "dilaton, CP1, j=2, elliptic form", exact, pr('3.18', 2, B1), ref(dil, cp1, 2, B1), none} end]
        ++ [fun() -> {"3.24", ["dilaton 13, RP3, j=", i(J)], exact, pr('3.24', J, B3), ref(dil, rp13, J, B3), none} end || J <- [0, 1, 2, 3]]
        ++ [fun() -> {"3.25", ["dilaton 24, RP3, j=", i(J)], exact, pr('3.25', J, B3), ref(dil, rp24, J, B3), none} end || J <- [1, 2, 3]]
        ++ [fun() -> {"4.4", ["primary scalar 13, CP1, j=", i(J)], exact, pr('4.4', J, B1), ref(pr, cp1, J, B1), pr('4.4c', J, B1)} end || J <- [1, 2, 3, 4]]
        ++ [fun() -> {"4.6", ["primary scalar 13, RP3, j=", i(J)], exact, pr('4.6', J, B3), ref(pr, rp13, J, B3), pr('4.6c', J, B3)} end || J <- [1, 2, 3]]
        ++ [fun() -> {"4.7", ["primary scalar 24, RP3, j=", i(J)], exact, pr('4.7', J, B3), ref(pr, rp24, J, B3), pr('4.7c', J, B3)} end || J <- [1, 2, 3]]
        ++ [fun() -> {"5.3", ["singlet, CP1, q=", i(Q)], exact, pr('5.3', {Q, 5}, B1), ref(q, cp1, {Q, 5}, B1), pr('5.3c', {Q, 5}, B1)} end || Q <- [1, 2, 3, 4]]
        ++ [fun() -> {"5.4", ["singlet, RP3, q=", i(Q)], exact, pr('5.4', {Q, 5}, B3), ref(q, rp3, {Q, 5}, B3), none} end || Q <- [1, 2, 3]]
        ++ charges(B1, B3) ++ appendix(),
    Ps = [{13, 10}, {1, 1}], Ep = d(1, ip(10, 10)),
    States = pmap([fun() -> state(f(P), Ep) end || P <- Ps]),
    Ser = lists:append([series(S) || S <- States]),
    Rows = pmap(Exact ++ Ser),
    {ok, Fd} = file:open(Out, [write]),
    Put = fun(F, A) -> io:format(F, A), io:format(Fd, F, A) end,
    Put("PQCF check of arXiv:1712.04816. CP1: v=4/5 kappa^2=9/10. RP3: also u=1/5. Expansions: eps=1e-10.~n", []),
    Put("exact rows agree when |printed/reference - 1| < 1e-30; series rows when the coefficient agrees to 1e-6.~n~n", []),
    Put("~-7s ~-46s ~-9s ~-24s ~-24s ~s~n", ["eq", "check", "printed", "printed value", "reference value", "corrected"]),
    Vs = [begin
              Tol = case Kind of exact -> 1.0e-30; series -> 1.0e-6 end,
              V = ok(Pv, Rv, Tol), Cv1 = case Cv of none -> "-"; _ -> [ok(Cv, Rv, Tol), " (rel. err. ", io_lib:format("~.2e", [rel(Cv, Rv)]), ")"] end,
              Put("~-7s ~-46s ~-9s ~-24s ~-24s ~s~n", [Eq, lists:flatten(De), V, pq_mp:to_string(Pv, 16), pq_mp:to_string(Rv, 16), lists:flatten(Cv1)]),
              {V, case Cv of none -> none; _ -> ok(Cv, Rv, Tol) end}
          end || {Eq, De, Kind, Pv, Rv, Cv} <- Rows],
    Cnt = fun(P) -> length(lists:filter(P, Vs)) end,
    Put("~nsummary: ~b checks; printed form agrees in ~b, differs in ~b; of ~b proposed corrections ~b agree~n",
        [length(Vs), Cnt(fun({V, _}) -> V =:= "AGREES" end), Cnt(fun({V, _}) -> V =:= "DIFFERS" end),
         Cnt(fun({_, C}) -> C =/= none end), Cnt(fun({_, C}) -> C =:= "AGREES" end)]),
    ok = file:close(Fd),
    io:format("time: ~.1f s~n", [(erlang:monotonic_time(millisecond) - T0) / 1000]).
i(N) -> integer_to_list(N).
rel(A, B) -> case fl(B) == 0.0 of true -> abs(fl(A)); false -> abs(fl(s(d(A, B), 1))) end.
ok(A, B, Tol) -> case rel(A, B) < Tol of true -> "AGREES"; false -> "DIFFERS" end.

charges(B1 = {V2, K2, Cp, Cm, _}, B3 = {W2, L2, Dp, Dm, U2}) ->
    V = r(V2), E1 = eps(B1),
    F2 = fun(C, A2, Q2) -> d(s(d(m(r(A2), Q2), s(1, C)), r(A2)), s(1, A2)) end,     % f' of the C_1 (or C_2) angle
    Jr = jac(rp3, B3), E3 = eps(B3), W = s(1, U2), U = r(U2), F1 = d(m([-1, r(W2), U]), s(1, W2)),
    [fun() -> {K, E} = ke(E1), {"3.9", "J1/T, CP1", exact, m([2, r(d(s(1, V2), s(1, m(V2, E1)))), s(K, E)]),
               m(jac(cp1, B1), m(2, int(fun(C) -> m(s(1, C), s(1, m(V, F2(C, V2, K2)))) end, Cp, Cm))), none} end,
     fun() -> {K, _} = ke(E1), {"3.10", "worldsheet momentum p, CP1", exact,
               m([2, V, r(d(s(1, m(V2, E1)), s(1, V2))), s(d(ellpi(s(1, d(1, V2)), E1), V2), K)]),
               m(jac(cp1, B1), m(2, int(fun(C) -> F2(C, V2, K2) end, Cp, Cm))), none} end,
     fun() -> {K, E} = ke(E3), {"sec.3.2", "'J1' of RP3 = half the charge of phi_2", exact,
               m(d(r(Dp), r(W)), s(m(d(s(1, m(W2, L2)), Dp), K), E)),
               m(d(Jr, 2), int(fun(C) -> m(s(1, C), s(1, m(r(W2), F2(C, W2, L2)))) end, Dp, Dm)), none} end,
     fun() -> {_, E} = ke(E3), {"sec.3.2", "'J2' of RP3 = half the charge of phi_1", exact, m([U, d(r(Dp), r(W)), E]),
               m(d(Jr, 2), int(fun(C) -> m(C, s(U, m(r(W2), F1))) end, Dp, Dm)), none} end,
     fun() -> {K, _} = ke(E3), N = d(m([-1, Dp, s(1, E3)]), s(1, Dp)),
              {"sec.3.2", "worldsheet momentum p, RP3", exact,
               m(d(m(2, r(W2)), r(m(W, Dp))), s(m(d(L2, s(1, Dp)), ellpi(N, E3)), K)),
               m(Jr, int(fun(C) -> F2(C, W2, L2) end, Dp, Dm)), none} end].

appendix() ->
    X = f({7, 10}), Y = f({-2, 5}), XX = m(X, X), YY = m(Y, Y),
    Ref = fun(Sg, J) -> d(q(fun(T) -> m(d(ip(s(1, m(Y, T)), J), r(m(T, s(1, T)))), hp(s(1, m(X, T)), -Sg)) end, 0, 1, [{1, 2}]), pi()) end,
    V = fun(A, B) -> {K, E} = ke(s(1, X)), d(a(m(A, E), m(B, K)), pi()) end,
    E2m = m(d(2, m(15, XX)), sum([m([10, X, Y]), m([-3, X, YY]), m(-2, YY), m(15, XX), m([-20, Y, XX]), m([8, XX, YY])])),
    K2m = m([Y, s(X, 1), sum([Y, m(-5, X), m([2, X, Y])]), d(1, m(15, XX))]),
    K1m = d(m([2, Y, s(X, 1)]), m(3, X)),
    E2p = m([4, Y, s(s(m(3, X), Y), m(X, Y)), d(1, m(3, XX))]),
    K2p = fun(Mid) -> m(d(2, m(3, XX)), sum([m(3, XX), Mid, m(2, YY), m(X, YY)])) end,
    E1m = fun(N) -> m(d(2, m(3, X)), sum([Y, m(3, X), m([-N, X, Y])])) end,
    [fun() -> {"App.", "F1(1/2; 1/2,-1; 1; x,y)", exact, V(d(m(2, Y), X), d(m(2, s(X, Y)), X)), Ref(1, 1), none} end,
     fun() -> {"App.", "F1(1/2;-1/2,-1; 1; x,y)", exact, V(E1m(6), K1m), Ref(-1, 1), V(E1m(2), K1m)} end,
     fun() -> {"App.", "F1(1/2; 1/2,-2; 1; x,y)", exact, V(E2p, K2p(m(-6, X))), Ref(1, 2), V(E2p, K2p(m([-6, X, Y])))} end,
     fun() -> {"App.", "F1(1/2;-1/2,-2; 1; x,y)", exact, V(E2m, m(2, K2m)), Ref(-1, 2), V(E2m, m(-4, K2m))} end].

%% the coefficient of exp(-J/(T sin) - 2): (exact - leading)/exp(..) against the printed one
series(St = #{b := B, l := L, s := S, p := Pm}) ->
    X = ex(m(-1, a(d(L, S), 2))), Tag = [", p=", io_lib:format("~.1f", [fl(Pm)])], Ep = eps(B),
    Row = fun(Eq, De, Pk, Ck, Ref) ->
                  fun() -> R0 = Ref(), Co = fun(K) -> {A, C} = ser(K, St), {A, C, d(s(R0, A), X)} end,
                           {_, Pc, Pr} = Co(Pk),
                           case Ck of
                               none -> {Eq, [De, Tag], series, Pc, Pr, none};
                               _ -> {_, Cc, Cr} = Co(Ck),
                                    % reference: the coefficient over the true leading term
                                    {Eq, [De, Tag], series, Pc, Cr, Cc}
                           end end end,
    Q = fun(N) -> fun() -> d(ref(q, cp1, {N, 5}, B), gsqrt(5)) end end,
    [fun() -> {"3.14", ["(v - v0)/eps", Tag], series, d(s(maps:get(v1, St), maps:get(c, St)), Ep), d(s(maps:get(v, St), maps:get(c, St)), Ep), none} end,
     fun() -> {"3.15", ["eps(J1, p)/eps", Tag], series, d(m(16, X), Ep), f(1), none} end,
     Row("3.17", "dilaton j=0, coefficient", '3.17', none, fun() -> ref(dil, cp1, 0, B) end),
     Row("3.18", "dilaton j=2, coefficient", '3.18', none, fun() -> ref(dil, cp1, 2, B) end),
     Row("3.21", "dilaton j=1, coefficient", {'3.21', 1}, {'3.21c', 1}, fun() -> ref(dil, cp1, 1, B) end),
     Row("3.21", "dilaton j=3, coefficient", {'3.21', 3}, {'3.21c', 3}, fun() -> ref(dil, cp1, 3, B) end),
     Row("4.5", "primary scalar j=2, coefficient", '4.5', '4.5c', fun() -> ref(pr, cp1, 2, B) end),
     Row("5.5", "singlet q=1, coefficient", '5.5', '5.5c', Q(1)),
     Row("5.6", "singlet q=2, coefficient", '5.6', '5.6c', Q(2)),
     Row("5.7", "singlet q=3, coefficient", '5.7', '5.7c', Q(3))].

%% at most 6 at a time; results in order
pmap(Fs) -> pmap(Fs, 6).
pmap(Fs, N) ->
    Self = self(), Ref = make_ref(), Ix = lists:zip(lists:seq(1, length(Fs)), Fs),
    Go = fun({I, F}) -> spawn_link(fun() -> Self ! {Ref, I, F()} end) end,
    {Now, Later} = lists:split(min(N, length(Ix)), Ix),
    lists:foreach(Go, Now),
    Col = fun C(0, _, Acc) -> Acc;
              C(K, L, Acc) -> receive {Ref, I, V} -> L1 = case L of [H | T] -> Go(H), T; [] -> [] end, C(K - 1, L1, [{I, V} | Acc]) end end,
    [V || {_, V} <- lists:keysort(1, Col(length(Fs), Later, []))].
