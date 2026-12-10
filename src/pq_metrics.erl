%% Statistics for metrics (request from satellite-swarm-eagents and eSE, math inventory area 13; phase M3): mean, RMS,
%% percentiles of a sorted list (as ese_metrics:pct/2), quantiles from a log-bucketed histogram (as ese_metrics:hist/1,
%% with the bucket's bounds), the log bucket of a value, and Welford's streaming mean and variance. (pq_stats holds the
%% samplers' statistical tests.)
-module(pq_metrics).
-export([mean/1, rms/1, pct/2, pcts/1, bucket/2, hist_quantile/2, bucket_bounds/1, welford_new/0, welford_add/2,
         welford_result/1]).

mean([]) -> 0.0;
mean(L) -> lists:sum(L) / length(L).

rms([]) -> 0.0;
rms(L) -> math:sqrt(lists:sum([X * X || X <- L]) / length(L)).

%% the P-th percentile of a sorted list: the element at round(n P / 100), within [1, n]
pct(L, P) -> lists:nth(max(1, min(length(L), round(length(L) * P / 100))), L).

pcts([]) -> #{};
pcts(L) -> #{p50 => pct(L, 50), p95 => pct(L, 95), p99 => pct(L, 99), max => lists:last(L)}.

%% the log bucket of a non-negative value: 1 for X < 1, else 1 + bit_length(trunc X), at most Buckets; bucket B holds
%% the values in [2^(B-2), 2^(B-1)) (bucket 1: [0, 1))
bucket(X, _) when X < 1 -> 1;
bucket(X, Buckets) -> min(Buckets, 1 + bit_length(trunc(X))).

bit_length(0) -> 0;
bit_length(N) -> 1 + bit_length(N bsr 1).

%% {Low, High} of bucket B
bucket_bounds(1) -> {0, 1};
bucket_bounds(B) -> {1 bsl (B - 2), 1 bsl (B - 1)}.

%% the quantile P (0..1) of the histogram Counts (per bucket): the bucket where the cumulative count first reaches
%% P x total, as {B, {Low, High}} (the true quantile lies in that bucket)
hist_quantile(Counts, P) ->
    Total = lists:sum(Counts),
    B = quantile(Counts, Total * P, 1, 0),
    {B, bucket_bounds(B)}.

quantile([N | Rest], Target, B, Acc) ->
    case Acc + N >= Target of
        true -> B;
        false -> quantile(Rest, Target, B + 1, Acc + N)
    end;
quantile([], _, B, _) -> B - 1.

%% Welford: {N, Mean, M2}
welford_new() -> {0, 0.0, 0.0}.
welford_add({N, Mean, M2}, X) ->
    N1 = N + 1, D = X - Mean, Mean1 = Mean + D / N1,
    {N1, Mean1, M2 + D * (X - Mean1)}.
%% #{count, mean, variance (sample, n - 1)}
welford_result({N, Mean, M2}) -> #{count => N, mean => Mean, variance => case N > 1 of true -> M2 / (N - 1); false -> 0.0 end}.
