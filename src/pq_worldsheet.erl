%% The string worldsheet and matrix models (plan "brane theory and M-theory", BR7), exactly.
%%
%% Central charges from the mode algebra. For a free system the Virasoro generators are normal-ordered bilinears in
%% the modes, and the c-number in [L_m, L_-m] comes only from double contractions: A(m) = <<L_m L_-m>> - <<L_-m L_m>>,
%% with <<X Y>> the fully contracted part. With normal ordering against the SL(2)-invariant vacuum, A(m) =
%% (c/12)(m^3 - m), and c follows from m = 2 and m = 3 (which must agree):
%%   boson                 L_m = (1/2) sum_k :alpha_(m-k) alpha_k:, [alpha_a, alpha_b] = a delta_(a+b)
%%   {bc, Lambda}          b of weight Lambda, c of weight 1 - Lambda, anticommuting, {b_r, c_s} = delta_(r+s),
%%                         L_m = sum_n (Lambda m - n) :b_n c_(m-n):, modes n in Z - Lambda; b_n kills the vacuum for
%%                         n > -Lambda, c_n for n > Lambda - 1 (Polchinski, String Theory I, 2.7 and 10.4)
%%   {betagamma, Lambda}   the same with commuting beta, gamma, [gamma_r, beta_s] = delta_(r+s)
%% central_charge/1 -> c; critical_dimension/1 solves D c_matter + c_ghosts = 0.
%%
%% The Gaussian matrix model: <tr M^(2k)> for an N x N Hermitian matrix with <M_ij M_kl> = delta_il delta_jk, a
%% polynomial in N whose coefficient of N^(k+1-2g) counts the gluings of a 2k-gon into a surface of genus g:
%%   harer_zagier/1   by the Harer-Zagier recursion (k+1) C_k = (4k - 2) N C_(k-1) + (k-1)(2k-1)(2k-3) C_(k-2)
%%                    (J. Harer, D. Zagier, Invent. Math. 85 (1986) 457)
%%   ribbon_count/1   by enumerating the (2k-1)!! Wick pairings and counting the faces (the cycles of gamma o sigma)
%% Both as #{Power of N => Count}.
-module(pq_worldsheet).
-export([central_charge/1, central_term/2, critical_dimension/1, harer_zagier/1, ribbon_count/1]).

central_charge(System) ->
    C2 = qdiv(central_term(System, 2), {(8 - 2), 12}),        % A(2) = (c/12) * 6
    C3 = qdiv(central_term(System, 3), {(27 - 3), 12}),       % A(3) = (c/12) * 24
    C2 =:= C3 orelse throw({worldsheet, {inconsistent, C2, C3}}),
    cn(C2).

%% the c-number of [L_m, L_-m]
central_term(System, M) -> qsub(dc(System, M, -M), dc(System, -M, M)).

%% matter: D bosons (bosonic string), or D bosons and D Majorana fermions (half a {bc, 1/2} system each)
critical_dimension(bosonic) ->
    Gh = central_charge({bc, {2, 1}}),
    cn(qdiv(qneg(qq(Gh)), qq(central_charge(boson))));
critical_dimension(superstring) ->
    Gh = qadd(qq(central_charge({bc, {2, 1}})), qq(central_charge({betagamma, {3, 2}}))),
    PerDim = qadd(qq(central_charge(boson)), qmul({1, 2}, qq(central_charge({bc, {1, 2}})))),
    cn(qdiv(qneg(Gh), PerDim)).

%% <<L_m L_n>>: the double contractions of the two bilinears
dc(boson, M, N) ->
    % (1/2)(1/2) sum_k sum_l <<:a_(M-k) a_k: :a_(N-l) a_l:>>, a_x a_y contracted to x delta_(x+y) when x > 0
    Ks = lists:seq(-abs(M) - abs(N) - 2, abs(M) + abs(N) + 2),
    Ct = fun(X, Y) -> case X > 0 andalso X + Y =:= 0 of true -> X; false -> 0 end end,
    S = lists:sum([Ct(M - K, N - L) * Ct(K, L) + Ct(M - K, L) * Ct(K, N - L) || K <- Ks, L <- Ks]),
    {S, 4};
dc({Kind, Lam}, M, N) ->
    % L_m = sum_n (Lam m - n) :b_n c_(m-n): ; <<:b_p c_q: :b_r c_s:>> = <b_p c_s><c_q b_r> (sign + for both kinds:
    % for anticommuting fields the two transpositions cancel; for commuting ones there are none)
    Off = qsub({0, 1}, Lam),                         % modes in Z - Lam
    R = abs(M) + abs(N) + 3,
    Modes = [qadd({K, 1}, frac(Off)) || K <- lists:seq(-R, R)],
    Bkill = fun(P) -> qgt(P, qneg(Lam)) end,         % b_p kills the vacuum for p > -Lam
    Ckill = fun(Q) -> qgt(Q, qsub(Lam, {1, 1})) end, % c_q kills it for q > Lam - 1
    % <b_p c_s> = delta(p+s) if b_p is an annihilator; <c_q b_r> = delta(q+r) (times -1 for anticommuting fields,
    % from c b = -:b c: + ..; for commuting ones, gamma beta = :..: + delta) if c_q is an annihilator
    Sign = case Kind of bc -> 1; betagamma -> -1 end,
    BC = fun(P, Sx) -> case qzero(qadd(P, Sx)) andalso Bkill(P) of true -> 1; false -> 0 end end,
    CB = fun(Q, Rx) -> case qzero(qadd(Q, Rx)) andalso Ckill(Q) of true -> 1; false -> 0 end end,
    Coef = fun(Mx, P) -> qsub(qmul(Lam, {Mx, 1}), P) end,
    lists:foldl(fun({P, Rr}, Acc) ->
                        Q = qsub({M, 1}, P), Sx = qsub({N, 1}, Rr),
                        V = BC(P, Sx) * CB(Q, Rr),
                        case V of
                            0 -> Acc;
                            _ -> qadd(Acc, qmul({Sign * V, 1}, qmul(Coef(M, P), Coef(N, Rr))))
                        end
                end, {0, 1}, [{P, Rr} || P <- Modes, Rr <- Modes]).

frac({A, B}) -> qsub({A, B}, {floor_div(A, B), 1}).

%%% Matrix models

harer_zagier(K) ->
    % C_k as a polynomial in N: #{Power => Coef}
    Cs = lists:foldl(fun(J, Acc) ->
                             C1 = maps:get(J - 1, Acc), C2 = maps:get(J - 2, Acc, #{}),
                             T1 = maps:fold(fun(P, C, M) -> M#{P + 1 => maps:get(P + 1, M, 0) + (4 * J - 2) * C} end, #{}, C1),
                             T2 = maps:fold(fun(P, C, M) -> M#{P => maps:get(P, M, 0) + (J - 1) * (2 * J - 1) * (2 * J - 3) * C} end, T1, C2),
                             Acc#{J => maps:map(fun(_, C) -> C div (J + 1) end, T2)}
                     end, #{0 => #{1 => 1}, 1 => #{2 => 1}}, lists:seq(2, max(K, 1))),
    maps:filter(fun(_, C) -> C =/= 0 end, maps:get(K, Cs)).

%% the Wick pairings sigma of 2k half-edges around one vertex (gamma the cyclic successor): N^faces, faces the cycles
%% of gamma o sigma
ribbon_count(K) ->
    lists:foldl(fun(Sigma, Acc) ->
                        F = cycles(fun(I) -> (maps:get(I, Sigma) rem (2 * K)) + 1 end, 2 * K),
                        Acc#{F => maps:get(F, Acc, 0) + 1}
                end, #{}, pairings(lists:seq(1, 2 * K))).

pairings([]) -> [#{}];
pairings([A | Rest]) ->
    [P#{A => B, B => A} || B <- Rest, P <- pairings(Rest -- [B])].

cycles(F, N) -> cycles(F, N, lists:seq(1, N), 0).
cycles(_, _, [], C) -> C;
cycles(F, N, [S | _] = Left, C) ->
    Orbit = orbit(F, S, [S]),
    cycles(F, N, Left -- Orbit, C + 1).
orbit(F, S, Acc) -> case F(hd(Acc)) of S -> Acc; X -> orbit(F, S, [X | Acc]) end.

%%% Rationals

qq(A) when is_integer(A) -> {A, 1};
qq(Q) -> Q.
%% a rational in lowest terms, an integer when its denominator is 1
cn(Q) -> case qn(Q) of {X, 1} -> X; R -> R end.
qn({A, B}) when B < 0 -> qn({-A, -B});
qn({A, B}) -> G = max(1, gcd(abs(A), B)), {A div G, B div G}.
qadd({A, B}, {C, D}) -> qn({A * D + C * B, B * D}).
qsub(X, {C, D}) -> qadd(X, {-C, D}).
qmul({A, B}, {C, D}) -> qn({A * C, B * D}).
qdiv({A, B}, {C, D}) -> qn({A * D, B * C}).
qneg({A, B}) -> {-A, B}.
qzero({A, _}) -> A =:= 0.
qgt({A, B}, {C, D}) -> A * D > C * B.
floor_div(A, B) when A >= 0 -> A div B;
floor_div(A, B) -> -((-A + B - 1) div B).
gcd(A, 0) -> A;
gcd(A, B) -> gcd(B, A rem B).
