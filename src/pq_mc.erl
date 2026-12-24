%% Monte Carlo (decision record Q2): the exact part of sampling. A sample's value is never exact, but the error bars
%% and the tests around it are finite rational computations, and PQCF does them in exact arithmetic instead of
%% floating point:
%%
%% - `binomial_pmf/3`, `binomial_cdf/3`, `binomial_sf/3`: Binomial(N, P) with P a rational, exactly (FR-M01);
%% - `binomial_test_half/2`: the two-sided p-value of K successes in N trials against P = 1/2, the test the
%%   comparisons of two samplers use (each count against the other, conditioned on their sum), exactly (FR-M02).
%%
%% `pq_lean:binomial_test/3` certifies a p-value: the tail is a finite sum of rationals, which Lean adds up.
%%
%% Not here, and not exact anywhere: the value of a sample. The generators and the estimators come later in the
%% decision record's order (reproducible counter-based streams, control variates from exact means, rare-event
%% sampling, stopping rules).
-module(pq_mc).
-export([binomial_pmf/3, binomial_cdf/3, binomial_sf/3, binomial_test_half/2, tail_sum/2]).

-type rational() :: pq_sym_exact:rational().

%% FR-M01: C(N, K) P^K (1 - P)^(N - K), exactly
-spec binomial_pmf(non_neg_integer(), non_neg_integer(), rational()) -> rational().
binomial_pmf(N, K, _) when K > N; K < 0 -> pq_sym_exact:rat(0, 1);
binomial_pmf(N, K, P) ->
    Q = pq_sym_exact:rsub(pq_sym_exact:rat(1, 1), P),
    pq_sym_exact:rmul(pq_sym_exact:rat(binomial(N, K), 1),
                      pq_sym_exact:rmul(rpow(P, K), rpow(Q, N - K))).

%% P(X =< K)
-spec binomial_cdf(non_neg_integer(), non_neg_integer(), rational()) -> rational().
binomial_cdf(_, K, _) when K < 0 -> pq_sym_exact:rat(0, 1);
binomial_cdf(N, K, P) -> sum([binomial_pmf(N, J, P) || J <- lists:seq(0, min(K, N))]).

%% P(X >= K)
-spec binomial_sf(non_neg_integer(), non_neg_integer(), rational()) -> rational().
binomial_sf(N, K, _) when K > N -> pq_sym_exact:rat(0, 1);
binomial_sf(N, K, P) -> sum([binomial_pmf(N, J, P) || J <- lists:seq(max(K, 0), N)]).

%% FR-M02: the two-sided p-value of K of N against P = 1/2. The distribution is symmetric, so the value is twice the
%% smaller tail, capped at 1. Every point probability has 2^N under it, so the tail is one sum of binomial
%% coefficients over 2^N: integer arithmetic throughout, which keeps it fast where the rationals would not be (at
%% N = 10,000 the sum is 5,000 additions of 3,000-digit integers, not 5,000 rationals to reduce).
-spec binomial_test_half(non_neg_integer(), non_neg_integer()) -> rational().
binomial_test_half(K, N) when K >= 0, K =< N ->
    {S, _} = tail_sum(min(K, N - K), N),
    pq_sym_exact:rat(min(2 * S, 1 bsl N), 1 bsl N).

%% {sum of C(N, 0..M), the list of the coefficients}, by the multiplicative recurrence
-spec tail_sum(non_neg_integer(), non_neg_integer()) -> {non_neg_integer(), [non_neg_integer()]}.
tail_sum(M, N) ->
    {S, _, Cs} = lists:foldl(fun(J, {Sum, C, Acc}) ->
                                     Next = C * (N - J + 1) div J,
                                     {Sum + Next, Next, [Next | Acc]}
                             end, {1, 1, [1]}, lists:seq(1, M)),
    {S, lists:reverse(Cs)}.

%%% Helpers

sum(Qs) -> lists:foldl(fun(Q, A) -> pq_sym_exact:radd(A, Q) end, pq_sym_exact:rat(0, 1), Qs).

rpow(_, 0) -> pq_sym_exact:rat(1, 1);
rpow(Q, K) when K > 0 -> pq_sym_exact:rmul(Q, rpow(Q, K - 1)).

%% C(N, K) by the multiplicative formula, in integers
binomial(N, K) when K < 0; K > N -> 0;
binomial(N, K) ->
    M = min(K, N - K),
    lists:foldl(fun(I, A) -> A * (N - M + I) div I end, 1, lists:seq(1, M)).
