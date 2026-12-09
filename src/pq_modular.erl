%% Modular forms and lattice theta series as exact q-expansions (plan "brane theory and M-theory", BR4): Eisenstein
%% series, the discriminant Delta and Ramanujan's tau, the j-invariant, Jacobi's theta functions, and the theta series
%% of a lattice counted from its Gram matrix. These are the partition functions of strings on lattices (the heterotic
%% strings' E8 x E8 and Spin(32)/Z2 lattices) and the generating functions of BPS counts.
%%
%% A q-series is a list of integer or rational coefficients [a_0, a_1, .., a_(N-1)]: sum a_n q^n modulo q^N.
%%   eisenstein(K, N)  E_K = 1 - (2K / B_K) sum sigma_(K-1)(n) q^n (K even >= 2; E_2 is quasi-modular)
%%   delta(N)          q prod (1 - q^n)^24 = (E_4^3 - E_6^2) / 1728; its coefficients are tau(n)
%%   j(N)              E_4^3 / Delta = q^-1 + 744 + 196884 q + ..: {-1, [1, 744, 196884, ..]} (the exponent of
%%                     the first term, the coefficients)
%%   lattice_theta(Gram, N)  sum over the lattice of q^(|v|^2 / 2) for an even lattice (the Gram matrix of a basis,
%%                     integer, positive definite, even diagonal): the number of vectors of each norm 2n, n < N,
%%                     by Fincke-Pohst enumeration with exact arithmetic
%% Series operations: mul/3, pow/3, scale/2, add/2, inverse/2.
-module(pq_modular).
-export([eisenstein/2, delta/1, tau/1, j/1, sigma/2, bernoulli/1, mul/3, pow/3, add/2, sub/2, scale/2, inverse/2,
         euler_product/2, jacobi_theta/2, lattice_theta/2, d16_plus_theta/1]).

%% sigma_k(n) = sum of d^k over the divisors d of n
sigma(K, N) -> lists:sum([ipow(D, K) || D <- lists:seq(1, N), N rem D =:= 0]).

%% the Bernoulli numbers B_n (B_1 = -1/2) as {Num, Den}, by sum_(j=0..n) C(n+1, j) B_j = 0
bernoulli(N) -> lists:nth(N + 1, bernoullis(N)).
bernoullis(N) ->
    lists:foldl(fun(M, Bs) ->
                        S = lists:foldl(fun({J, B}, Acc) -> qadd(Acc, qmul({binom(M + 1, J), 1}, B)) end, {0, 1},
                                        lists:enumerate(0, Bs)),
                        Bs ++ [qdiv(qneg(S), {M + 1, 1})]
                end, [{1, 1}], lists:seq(1, N)).

eisenstein(K, N) when K >= 2, K rem 2 =:= 0 ->
    C = qdiv({-2 * K, 1}, bernoulli(K)),
    [1 | [cn(qmul(C, {sigma(K - 1, M), 1})) || M <- lists:seq(1, N - 1)]].

%% prod_(n >= 1) (1 - q^n)^E modulo q^N
euler_product(E, N) ->
    lists:foldl(fun(M, Acc) -> mul(Acc, pow(binomial_series(M, N), E, N), N) end, one(N), lists:seq(1, N - 1)).

binomial_series(M, N) -> [case I of 0 -> 1; M -> -1; _ -> 0 end || I <- lists:seq(0, N - 1)].

delta(N) -> [0 | lists:sublist(euler_product(24, N), N - 1)].

tau(N) -> lists:nth(N + 1, delta(N + 1)).

%% j = E_4^3 / Delta: Delta = q D, D = 1 - 24 q + ..; j = q^-1 E_4^3 / D
j(N) ->
    E4 = eisenstein(4, N + 1),
    D = euler_product(24, N + 1),
    {-1, lists:sublist(mul(pow(E4, 3, N + 1), inverse(D, N + 1), N + 1), N + 1)}.

%% Jacobi's theta functions in the variable p (theta3 = sum p^(n^2), theta4 = sum (-1)^n p^(n^2)) modulo p^N; theta2
%% is returned as theta2 / (2 p^(1/4)) = sum_(n >= 0) p^(n(n+1))
jacobi_theta(3, N) -> [length([X || X <- lists:seq(-isqrt(N), isqrt(N)), X * X =:= M]) || M <- lists:seq(0, N - 1)];
jacobi_theta(4, N) -> [lists:sum([sgn(X) || X <- lists:seq(-isqrt(N), isqrt(N)), X * X =:= M]) || M <- lists:seq(0, N - 1)];
jacobi_theta(2, N) -> [length([X || X <- lists:seq(0, N), X * (X + 1) =:= M]) || M <- lists:seq(0, N - 1)].

sgn(X) -> case X rem 2 of 0 -> 1; _ -> -1 end.

%% the theta series of D16+ (Spin(32)/Z2): D16 (integer vectors of even sum) and its spinor class ((Z + 1/2)^16 with
%% an even number of minus signs), sum q^(|v|^2/2) modulo q^N. With p = q^(1/2): theta_D16 = (theta3^16 + theta4^16)/2,
%% the spinor class theta2^16 / 2 = 2^15 p^4 (sum p^(n(n+1)))^16.
d16_plus_theta(N) ->
    P = 2 * N,
    T3 = pow(jacobi_theta(3, P), 16, P), T4 = pow(jacobi_theta(4, P), 16, P),
    S = [0, 0, 0, 0 | lists:sublist(scale(pow(jacobi_theta(2, P), 16, P), 1 bsl 15), P - 4)],
    Sum = add(scale(add(T3, T4), {1, 2}), S),
    % only even powers of p occur (the lattice is even): back to q
    [cn(lists:nth(2 * I + 1, Sum)) || I <- lists:seq(0, N - 1)].

%% vectors of an even lattice by norm: the number with |v|^2 = 2n, n = 0 .. N-1 (Fincke-Pohst on the Gram matrix's
%% Cholesky form, exact rationals)
lattice_theta(Gram, N) ->
    D = length(Gram),
    Bound = 2 * (N - 1),
    {Q, Diag} = cholesky(Gram, D),
    put({?MODULE, bound}, {Bound, 1}),
    Counts = try enumerate(D, D, [], Q, Diag, {Bound, 1}, #{}) after erase({?MODULE, bound}) end,
    [maps:get(2 * I, Counts, 0) || I <- lists:seq(0, N - 1)].

%% the quadratic form x^T G x = sum_i q_ii (x_i + sum_(j>i) q_ij x_j)^2 (Fincke and Pohst's form)
cholesky(G, D) ->
    Q0 = maps:from_list([{{I, J}, {lists:nth(J, lists:nth(I, G)), 1}} || I <- lists:seq(1, D), J <- lists:seq(1, D)]),
    Q = lists:foldl(fun(I, Acc) ->
                            Qii = maps:get({I, I}, Acc),
                            Acc1 = lists:foldl(fun(J, A) -> A#{{J, I} => maps:get({I, J}, A), {I, J} => qdiv(maps:get({I, J}, A), Qii)} end,
                                               Acc, lists:seq(I + 1, D)),
                            lists:foldl(fun({K, L}, A) ->
                                                A#{{K, L} => qsub(maps:get({K, L}, A), qmul(maps:get({K, I}, A), maps:get({I, L}, A)))}
                                        end, Acc1, [{K, L} || K <- lists:seq(I + 1, D), L <- lists:seq(K, D)])
                    end, Q0, lists:seq(1, D)),
    {Q, [maps:get({I, I}, Q) || I <- lists:seq(1, D)]}.

%% depth-first over x_D, .., x_1: at level I, the remaining budget T and the partial vector X (x_(I+1) .. x_D)
enumerate(I, D, X, Q, Diag, Rem, Acc) ->
    % centre c = -sum_(j>I) q_Ij x_j, and q_II (x_I - c)^2 =< Rem
    C = lists:foldl(fun({J, Xj}, S) -> qsub(S, qmul(maps:get({I, J}, Q), {Xj, 1})) end, {0, 1},
                    lists:zip(lists:seq(I + 1, D), X)),
    Qii = lists:nth(I, Diag),
    R = qdiv(Rem, Qii),                         % (x_I - c)^2 =< R
    Lo = ceil_q(qsub(C, qsqrt_up(R))), Hi = floor_q(qadd(C, qsqrt_up(R))),
    lists:foldl(fun(Xi, A) ->
                        Dx = qsub({Xi, 1}, C),
                        Used = qmul(Qii, qmul(Dx, Dx)),
                        Left = qsub(Rem, Used),
                        case qlt(Left, {0, 1}) of
                            true -> A;
                            false when I =:= 1 ->
                                % the full vector: its norm is the bound minus what is left
                                {Bnum, 1} = qsub(top(), Left),
                                A#{Bnum => maps:get(Bnum, A, 0) + 1};
                            false -> enumerate(I - 1, D, [Xi | X], Q, Diag, Left, A)
                        end
                end, Acc, lists:seq(Lo, Hi)).

%% the bound of the current enumeration (lattice_theta/2 keeps it in the process dictionary)
top() -> get({?MODULE, bound}).

%%% Series and rationals

one(N) -> [1 | lists:duplicate(N - 1, 0)].

mul(A, B, N) ->
    [lists:foldl(fun(K, S) -> cadd(S, cmul(at(A, K), at(B, M - K))) end, 0, lists:seq(0, M)) || M <- lists:seq(0, N - 1)].

at(L, K) when K < length(L) -> lists:nth(K + 1, L);
at(_, _) -> 0.

pow(_, 0, N) -> one(N);
pow(A, K, N) when K rem 2 =:= 0 -> H = pow(A, K div 2, N), mul(H, H, N);
pow(A, K, N) -> mul(A, pow(A, K - 1, N), N).

add(A, B) -> [cadd(at(A, K), at(B, K)) || K <- lists:seq(0, max(length(A), length(B)) - 1)].
sub(A, B) -> add(A, scale(B, -1)).
scale(A, C) -> [cmul(X, C) || X <- A].

%% 1 / A modulo q^N, A's constant term 1
inverse(A, N) ->
    1 = hd(A),
    lists:foldl(fun(M, Inv) -> Inv ++ [cneg(lists:foldl(fun(K, S) -> cadd(S, cmul(at(A, K), at(Inv, M - K))) end, 0, lists:seq(1, M)))] end,
                [1], lists:seq(1, N - 1)).

cadd(A, B) -> cn(qadd(qq(A), qq(B))).
cmul(A, B) -> cn(qmul(qq(A), qq(B))).
cneg(A) -> cn(qneg(qq(A))).
qq(A) when is_integer(A) -> {A, 1};
qq(Q) -> Q.
cn(A) when is_integer(A) -> A;
cn(Q) -> case qn(Q) of {X, 1} -> X; R -> R end.
qn({A, B}) when B < 0 -> qn({-A, -B});
qn({A, B}) -> G = max(1, gcd(abs(A), B)), {A div G, B div G}.
qadd({A, B}, {C, D}) -> qn({A * D + C * B, B * D}).
qsub(X, Y) -> qadd(X, qneg(Y)).
qmul({A, B}, {C, D}) -> qn({A * C, B * D}).
qdiv({A, B}, {C, D}) -> qn({A * D, B * C}).
qneg({A, B}) -> {-A, B}.
qlt({A, B}, {C, D}) -> A * D < C * B.
floor_q({A, B}) when A >= 0 -> A div B;
floor_q({A, B}) -> -((-A + B - 1) div B).
ceil_q({A, B}) -> -floor_q({-A, B}).
%% an upper bound for sqrt(R), R >= 0 rational: ceil(sqrt(A*B))/B rounded up
qsqrt_up({A, _}) when A =< 0 -> {0, 1};
qsqrt_up({A, B}) -> S = isqrt(A * B), {case S * S =:= A * B of true -> S; false -> S + 1 end, B}.
isqrt(0) -> 0;
isqrt(N) -> isqrt_(N, N).
isqrt_(X, N) -> Y = (X + N div X) div 2, case Y >= X of true -> X; false -> isqrt_(Y, N) end.
ipow(_, 0) -> 1;
ipow(X, K) -> X * ipow(X, K - 1).
binom(N, K) -> fact(N) div (fact(K) * fact(N - K)).
fact(0) -> 1;
fact(N) -> N * fact(N - 1).
gcd(A, 0) -> A;
gcd(A, B) -> gcd(B, A rem B).
