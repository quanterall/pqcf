%% The subtracted J functions of u dbar -> W gamma (https://arxiv.org/abs/1411.6845): what the infrared divergent boxes with a photon
%% between two lines on their mass shells leave when their divergent and mass-singular triangles are taken away. Massless quarks.
%%
%% In the s channel, S > M = MW^2 and X > 0 for minus the other invariant (T^2 or U^2 of the paper), with l = log:
%%   t2(S, X, M)     = -1/S [l^2(M/X) - l^2(M/(S-M)) + 2 l(M/X) l((X+M)/S) - 2 Li2(-M/(S-M)) + 2 Li2(-M/X) - 2 pi i l((X+M)/S)]
%%   t1(S, X, M)     = [zeta2 - Li2(S/M)]/(M-S) + [l(M/X) A + 2 B A - B l(S/M) - Li2(-(S-M)/M) - Li2((X+M)/M) + zeta2]/(X+M),
%%                     A = l((X+M)/M), B = l((S-M)/M), imaginary part pi [l(S/M)/(S-M) + (l(S/M) - 2 A)/(X+M)]
%%   t6(T, U, M)     = [l^2(M/U)/2 + pi^2/2]/(M+U) + [l^2(M/U)/2 - l^2((M+T)/U) - pi^2/2]/(M+T)       (real)
%% t4, t3 and t6' are t2, t1 with U^2 for T^2 and t6 with both exchanged. Arguments are exact, results {Re, Im} of pq_mp numbers at P bits.
%%
%% boxes/6 is the same from the boxes and triangles themselves, for light quarks of mass squared Mq, by pq_oneloop: the closed forms up
%% to terms of the order Mq log. Its C0 has LoopTools' sign, the opposite of the paper's.
-module(pq_jfun).
-export([t1/4, t2/4, t6/4, li2/2, boxes/6]).

-type num() :: integer() | {integer(), pos_integer()}.
-type value() :: {pq_mp:mp(), pq_mp:mp()}.

-spec t2(num(), num(), num(), pos_integer()) -> value().
t2(S, X, M, P) ->
    W = P + 40, [Ss, Xs, Ms] = [mp(V, W) || V <- [S, X, M]], D = above(Ss, Ms, W), Lx = lg(Ms, Xs, W), Ls = lg(add(Xs, Ms, W), Ss, W), Ld = lg(Ms, D, W),
    Re = sum([mul(Lx, Lx, W), neg(mul(Ld, Ld, W)), dbl(mul(Lx, Ls, W)), neg(dbl(li2(neg(dv(Ms, D, W)), W))), dbl(li2(neg(dv(Ms, Xs, W)), W))], W),
    out({neg(dv(Re, Ss, W)), dv(dbl(mul(pq_mp:pi(W), Ls, W)), Ss, W)}, P).

-spec t1(num(), num(), num(), pos_integer()) -> value().
t1(S, X, M, P) ->
    W = P + 40, [Ss, Xs, Ms] = [mp(V, W) || V <- [S, X, M]], D = above(Ss, Ms, W), Y = add(Xs, Ms, W), Z2 = zeta2(W),
    A = lg(Y, Ms, W), B = lg(D, Ms, W), Ls = lg(Ss, Ms, W),
    U = sub(li2(dv(Ss, Ms, W), W), Z2, W),
    V = sum([mul(lg(Ms, Xs, W), A, W), dbl(mul(A, B, W)), neg(mul(B, Ls, W)), neg(li2(neg(dv(D, Ms, W)), W)), neg(li2(dv(Y, Ms, W), W)), Z2], W),
    out({add(dv(U, D, W), dv(V, Y, W), W), mul(pq_mp:pi(W), add(dv(Ls, D, W), dv(sub(Ls, dbl(A), W), Y, W), W), W)}, P).

-spec t6(num(), num(), num(), pos_integer()) -> value().
t6(T, U, M, P) ->
    W = P + 40, [Ts, Us, Ms] = [mp(V, W) || V <- [T, U, M]], L = lg(Ms, Us, W), K = lg(add(Ms, Ts, W), Us, W), H = pq_mp:ldexp(mul(L, L, W), -1),
    Z = mul({mp, 3, 0}, zeta2(W), W),
    out({add(dv(add(H, Z, W), add(Ms, Us, W), W), dv(sum([H, neg(mul(K, K, W)), neg(Z)], W), add(Ms, Ts, W), W), W), {mp, 0, 0}}, P).

above(S, M, W) -> D = sub(S, M, W), pq_mp:cmp(D, {mp, 0, 0}) > 0 orelse error({pq_jfun, below_threshold}), D.

%% the real part of the dilogarithm of a real number
-spec li2(pq_mp:mp(), pos_integer()) -> pq_mp:mp().
li2(X, W) ->
    One = {mp, 1, 0}, Half = {mp, 1, -1}, C = fun(A, B) -> pq_mp:cmp(A, B) end, Z = {mp, 0, 0}, L = fun(A) -> pq_mp:log(A, W) end, Sq = fun(A) -> mul(A, A, W) end,
    case {C(X, Z), C(X, One), C(X, Half), C(X, {mp, -1, 0})} of
        {0, _, _, _} -> Z;
        {_, 0, _, _} -> zeta2(W);
        {_, 1, _, _} -> sum([dbl(zeta2(W)), neg(pq_mp:ldexp(Sq(L(X)), -1)), neg(li2(dv(One, X, W), W))], W);
        {1, _, 1, _} -> Y = sub(One, X, W), sum([zeta2(W), neg(mul(L(X), L(Y), W)), neg(li2(Y, W))], W);
        {1, _, _, _} -> series(X, X, 1, Z, W);
        {_, _, _, -1} -> sum([neg(zeta2(W)), neg(pq_mp:ldexp(Sq(L(neg(X))), -1)), neg(li2(dv(One, X, W), W))], W);
        _ -> Y = sub(One, X, W), neg(add(li2(dv(neg(X), Y, W), W), pq_mp:ldexp(Sq(L(Y)), -1), W))
    end.
series(_, _, N, S, W) when N > W + 8 -> S;
series(X, Pw, N, S, W) -> series(X, mul(Pw, X, W), N + 1, add(S, dv(Pw, {mp, N * N, 0}, W), W), W).

%% t1 | t2 | t6 from the box and its triangles: S, T and U = S - T - M in the paper's -Q^2, T^2, U^2
-spec boxes(t1 | t2 | t6, num(), num(), num(), num(), pos_integer()) -> value().
boxes(Top, S, T, M, Mq, P) ->
    W = P + 16, U = q('-', q('-', S, M), T), {Nt, Nu} = {q('-', 0, T), q('-', 0, U)}, Tm = q('+', T, M),
    C = fun(A, B, D, E, F, G) -> pq_oneloop:c0(A, B, D, E, F, G, W) end, K = fun(A, B) -> mp(q('/', A, B), W) end,
    L = case Top of
            t2 -> [{K(1, 1), pq_oneloop:soft_box(S, 0, M, Nt, Mq, Mq, Mq, W)}, {K(Nt, S), C(0, Mq, Nt, Mq, Mq, 0)},
                   {K(q('-', 0, Tm), S), C(Mq, M, Nt, 0, Mq, Mq)}, {K(q('-', S, M), S), C(0, M, S, Mq, Mq, Mq)}];
            t1 -> [{K(1, 1), pq_oneloop:soft_box(Nt, Mq, 0, S, Mq, M, M, W)}, {K(-1, 1), C(M, 0, S, 0, M, M)}, {K(q('-', 0, S), Tm), C(Mq, Mq, S, 0, Mq, M)}];
            t6 -> [{K(1, 1), pq_oneloop:soft_box(Nt, 0, Mq, Nu, Mq, M, Mq, W)}, {K(-1, 1), C(M, Mq, Nu, 0, M, Mq)},
                   {K(U, Tm), C(0, Mq, Nu, Mq, Mq, 0)}, {K(T, Tm), C(0, Mq, Nt, Mq, Mq, M)}]
        end,
    out({sum([mul(A, R, W) || {A, {R, _}} <- L], W), sum([mul(A, I, W) || {A, {_, I}} <- L], W)}, P).

q(Op, X, Y) ->
    {A, B} = fr(X), {C, D} = fr(Y), {N, De} = case Op of '+' -> {A * D + C * B, B * D}; '-' -> {A * D - C * B, B * D}; '/' -> {A * D, B * C} end,
    case De < 0 of true -> {-N, -De}; false -> {N, De} end.
fr({A, B}) -> {A, B};
fr(A) -> {A, 1}.

mp(X, W) -> pq_mp:from(X, W).
add(A, B, W) -> pq_mp:add(A, B, W).
sub(A, B, W) -> pq_mp:sub(A, B, W).
mul(A, B, W) -> pq_mp:mul(A, B, W).
dv(A, B, W) -> pq_mp:divide(A, B, W).
neg(A) -> pq_mp:neg(A).
dbl(A) -> pq_mp:ldexp(A, 1).
lg(A, B, W) -> pq_mp:log(dv(A, B, W), W).
sum(L, W) -> lists:foldl(fun(X, Y) -> add(X, Y, W) end, {mp, 0, 0}, L).
zeta2(W) -> X = pq_mp:pi(W), dv(mul(X, X, W), {mp, 6, 0}, W).
out({R, I}, P) -> {pq_mp:from(R, P), pq_mp:from(I, P)}.
