%% Mirror symmetry for one-parameter Calabi-Yau threefolds (plan "brane theory and M-theory", BR6), exactly: the
%% periods by Frobenius's method, the Picard-Fuchs operator, the mirror map, the Yukawa coupling and the instanton
%% numbers, as power series with rational coefficients (no floating point anywhere).
%%
%% The quintic in P^4 (P. Candelas, X. C. de la Ossa, P. S. Green, L. Parkes, Nucl. Phys. B 359 (1991) 21; D. R.
%% Morrison, arXiv:alg-geom/9202004, https://arxiv.org/abs/alg-geom/9202004): with z the complex structure parameter of
%% the mirror,
%%   periods      w0 = sum a_n z^n, a_n = (5n)! / (n!)^5;  w1 = w0 log z + sum b_n z^n,
%%                b_n = a_n 5 (H_(5n) - H_n) (the derivative in epsilon of a_(n+epsilon) at 0, H the harmonic numbers)
%%   Picard-Fuchs theta^4 - 5 z (5 theta + 1)(5 theta + 2)(5 theta + 3)(5 theta + 4), theta = z d/dz, kills both
%%   mirror map   q = z exp(sum b_n z^n / w0), t = log q the Kähler parameter
%%   Yukawa       Y_ttt = 5 / (w0^2 (1 - 5^5 z)) (q dz / (z dq))^3 = 5 + sum_d n_d d^3 q^d / (1 - q^d)
%% the n_d being the numbers of rational curves of degree d: 2875, 609250, 317206375, ..
%%
%% A series is a list of coefficients [c_0, c_1, ..] modulo z^N, as in pq_modular (whose arithmetic it uses).
-module(pq_mirror).
-export([quintic_periods/1, picard_fuchs_residual/2, mirror_map/1, inverse_series/2, yukawa/1, instanton_numbers/1,
         series_exp/2]).

%% {w0, B} with w1 = w0 log z + B, both to order N
quintic_periods(N) ->
    A = [fact(5 * K) div ipow(fact(K), 5) || K <- lists:seq(0, N - 1)],
    B = [qmul({X, 1}, qmul({5, 1}, qsub(harmonic(5 * K), harmonic(K)))) || {K, X} <- lists:enumerate(0, A)],
    {A, [cn(Q) || Q <- B]}.

%% the Picard-Fuchs operator applied to w0 (Log = 0) or to w1 = w0 log z + B (Log = 1): the coefficients of the
%% result modulo z^(N-1) (all zero for a solution); for w1, the log z terms cancel because w0 is a solution, and what
%% is left is L(B) + (the derivative of the indicial polynomial terms) acting on w0
picard_fuchs_residual(w0, {A, _}) ->
    N = length(A),
    % theta^4 z^n = n^4 z^n; z (5 theta + j) z^n = (5n + j) z^(n+1)
    [cn(qsub({ipow(K, 4) * at(A, K), 1}, {5 * pf(K - 1) * at(A, K - 1), 1})) || K <- lists:seq(0, N - 1)];
picard_fuchs_residual(w1, {A, B}) ->
    N = length(A),
    % L(w0 log z + B) = log z L(w0) + L'(w0) + L(B), theta(log z f) = log z theta f + f, so
    % L'(f) = 4 theta^3 f - 5 z P'(theta) f with P(theta) = prod_(j=1..4) (5 theta + j), P' = 5 dpf
    [cn(qsub(qadd(qmul({ipow(K, 4), 1}, qq(at(B, K))), {4 * ipow(K, 3) * at(A, K), 1}),
             qadd(qmul({5 * pf(K - 1), 1}, qq(at(B, K - 1))), {25 * dpf(K - 1) * at(A, K - 1), 1})))
     || K <- lists:seq(0, N - 1)].

%% (5n + 1)(5n + 2)(5n + 3)(5n + 4) and its derivative in n divided by 5, for n >= 0 (0 below)
pf(K) when K < 0 -> 0;
pf(K) -> (5 * K + 1) * (5 * K + 2) * (5 * K + 3) * (5 * K + 4).
dpf(K) when K < 0 -> 0;
dpf(K) ->
    % d/dn of prod (5n + j) is 5 sum_j prod_(i /= j) (5n + i); returned divided by 5
    lists:sum([lists:foldl(fun(I, P) -> P * (5 * K + I) end, 1, lists:seq(1, 4) -- [J]) || J <- lists:seq(1, 4)]).

%% q(z) = z exp(B / w0), as the series q / z
mirror_map(N) ->
    {A, B} = quintic_periods(N),
    series_exp(pq_modular:mul(B, pq_modular:inverse(A, N), N), N).

%% exp of a series with zero constant term: E' = F' E, solved term by term
series_exp([C0 | _] = F, N) ->
    0 = C0,
    Fp = [cmul(K, at(F, K)) || K <- lists:seq(1, N - 1)],      % coefficient of z^(K-1) in F' is K f_K
    lists:foldl(fun(M, E) ->
                        % m e_m = sum_(k=1..m) k f_k e_(m-k)
                        S = lists:foldl(fun(K, Acc) -> cadd(Acc, cmul(at(Fp, K - 1), at(E, M - K))) end, 0, lists:seq(1, M)),
                        E ++ [cn(qdiv(qq(S), {M, 1}))]
                end, [1], lists:seq(1, N - 1)).

%% the compositional inverse of x(z) = z G(z), G(0) = 1: z(x) = x H(x), H as a series, by Lagrange inversion:
%% [x^n] z = (1/n) [w^(n-1)] G(w)^(-n)
inverse_series(G, N) ->
    Ginv = pq_modular:inverse(G, N),
    [cn(qdiv(qq(at(pq_modular:pow(Ginv, K, N), K - 1)), {K, 1})) || K <- lists:seq(1, N)].

%% Y_ttt as a series in q to order N
yukawa(N) ->
    {A, _} = quintic_periods(N),
    Qz = mirror_map(N),                       % q / z as a series in z
    Zq = inverse_series(Qz, N),               % z / q as a series in q  (z = q * Zq)
    Comp = fun(S) -> compose(S, [0 | lists:sublist(Zq, N - 1)], N) end,
    W0 = Comp(A),
    % q dz/(z dq) = 1 + q (Zq)'/Zq
    Dlog = pq_modular:add(one(N), pq_modular:mul([0 | [cmul(K, at(Zq, K)) || K <- lists:seq(1, N - 1)]], pq_modular:inverse(Zq, N), N)),
    OneMinus = Comp(pq_modular:sub(one(N), [0, 3125 | lists:duplicate(N - 2, 0)])),
    Den = pq_modular:mul(pq_modular:mul(W0, W0, N), OneMinus, N),
    pq_modular:scale(pq_modular:mul(pq_modular:pow(Dlog, 3, N), pq_modular:inverse(Den, N), N), 5).

%% Y = 5 + sum_d n_d d^3 q^d / (1 - q^d): the n_d, d = 1 .. N-1
instanton_numbers(N) ->
    Y = yukawa(N),
    lists:foldl(fun(D, Ns) ->
                        % the coefficient of q^D: sum over divisors k of D of n_k k^3
                        Known = lists:sum([cmul(at(Ns, K - 1), ipow(K, 3)) || K <- lists:seq(1, D - 1), D rem K =:= 0]),
                        Nd = qdiv(qsub(qq(at(Y, D)), qq(Known)), {ipow(D, 3), 1}),
                        Ns ++ [cn(Nd)]
                end, [], lists:seq(1, N - 1)).

%% S(Z(q)) for a series Z with zero constant term, modulo q^N (Horner)
compose(S, Z, N) ->
    lists:foldl(fun(C, Acc) -> pq_modular:add(pq_modular:mul(Acc, Z, N), [C | lists:duplicate(N - 1, 0)]) end,
                lists:duplicate(N, 0), lists:reverse(S)).

%%% Helpers

one(N) -> [1 | lists:duplicate(N - 1, 0)].
at(L, K) when K >= 0, K < length(L) -> lists:nth(K + 1, L);
at(_, _) -> 0.
harmonic(K) -> lists:foldl(fun(J, S) -> qadd(S, {1, J}) end, {0, 1}, lists:seq(1, K)).
fact(0) -> 1;
fact(N) -> N * fact(N - 1).
ipow(_, 0) -> 1;
ipow(X, K) -> X * ipow(X, K - 1).
cadd(A, B) -> cn(qadd(qq(A), qq(B))).
cmul(A, B) -> cn(qmul(qq(A), qq(B))).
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
gcd(A, 0) -> A;
gcd(A, B) -> gcd(B, A rem B).
