%% Detector statistics of a stabilizer circuit's error model (decision record Q1), exactly over ℚ.
%%
%% The input is a detector error model in Stim's flattened text form: independent error mechanisms, each with a
%% probability and the detectors (and observables) it flips, plus the detectors' coordinates. PQCF reads the
%% probabilities as the decimals they are written as, so the model is exactly the published file, and computes:
%%
%% - `detector_rates/1`: P(detector fires) = (1 - Π(1 - 2p_e))/2 over the mechanisms that flip it (FR-Q01);
%% - `pair_rate/3`: P(both fire) = (1 - A_i - A_j + A_ij)/4, A_S = Π(1 - 2p_e) over the mechanisms flipping an odd
%%   number of the detectors of S (FR-Q02);
%% - `total/1`: the expected number of detection events per shot, the sum of the rates, exact by linearity even
%%   though the detectors are correlated (FR-Q03);
%% - `round_sums/1`: the same per round, from the detectors' third coordinate (FR-Q04);
%% - `total_variance/1`: the variance of that total, exactly (FR-Q07). Two detectors that share no error mechanism
%%   are exactly uncorrelated, so only the pairs inside some mechanism's detector set contribute, and the sum is
%%   over those rather than over all pairs: 6,238 of the 258,840 at d = 9, and exact either way;
%% - `linear_variance/2`: the same for any weighted sum of the detectors, Σ c_i D_i - a round's sum, or the first
%%   round minus the final round (FR-Q08).
%%
%% Code capacity, where the whole failure probability is a polynomial (decision record Q2):
%%
%% - `repetition_failure/1`: the logical failure probability of a distance-d repetition code under majority
%%   decoding, as the sum over the 2^d error patterns that fail (FR-Q05);
%% - `repetition_failure_binomial/1`: the same as the binomial tail, the closed form the published sweep uses
%%   (FR-Q06). The two are the same polynomial in p, which `pq_lean:repetition_failure/2` has Lean prove for every
%%   p, instead of comparing them at a few values.
%%
%% All of it in exact rationals, so a result can be certified: `pq_lean:detector_rate/2` and
%% `pq_lean:detector_total/2` write the Lean statements.
-module(pq_qec).
-export([from_dem/1, rate/1, parity/2, detector_rates/1, pair_rate/3, total/1, total_variance/1,
         covariances/1, moments/1, linear_variance/2, round_sums/1, rounds/1, decimal_string/2, decimal_rational/1, repetition_failure/1,
         repetition_failure_binomial/1]).
-export_type([model/0, moments/0]).

-type rational() :: pq_sym_exact:rational().
-type mechanism() :: {rational(), [non_neg_integer()]}.
-type moments() :: #{rates := #{non_neg_integer() => rational()},
                     covariances := #{{non_neg_integer(), non_neg_integer()} => rational()}}.
-type model() :: #{detectors := non_neg_integer(), mechanisms := [mechanism()],
                   coords := #{non_neg_integer() => [rational()]}}.

%%% Reading

%% Stim's flattened detector error model: "error(P) D1 D2 L0", "detector(x, y, t) D3" and
%% "shift_detectors(dx, dy, dt) n" lines, '^' separators and comments ignored. A shift adds its coordinates to the
%% detectors that follow and n to their indices, as Stim defines it. A line that is none of these is an error: a
%% model with a "repeat" block is not flattened, and dropping it would silently change every rate.
-spec from_dem(binary() | string()) -> {ok, model()} | {error, term()}.
from_dem(Text) ->
    Lines = [strip(L) || L <- binary:split(iolist_to_binary([Text]), <<"\n">>, [global])],
    Start = #{detectors => 0, mechanisms => [], coords => #{}, shift => [], index_shift => 0},
    try lists:foldl(fun line/2, Start, [L || L <- Lines, L =/= <<>>]) of
        #{mechanisms := Ms} = M ->
            {ok, maps:without([shift, index_shift], M#{mechanisms := lists:reverse(Ms)})}
    catch
        throw:Why -> {error, Why}
    end.

strip(L) ->
    case binary:split(L, <<"#">>) of
        [Before | _] -> string:trim(Before)
    end.

line(<<"error(", Rest/binary>>, #{mechanisms := Ms, index_shift := S} = M) ->
    {P, Targets} = split_args(Rest),
    Ds = [D + S || {d, D} <- targets(Targets)],
    M#{mechanisms := [{decimal(P), lists:usort(Ds)} | Ms], detectors := max_detector(Ds, M)};
line(<<"detector(", Rest/binary>>, #{coords := C, shift := Sh, index_shift := S} = M) ->
    {Args, Targets} = split_args(Rest),
    case [D + S || {d, D} <- targets(Targets)] of
        [D] ->
            Xs = shifted([decimal(A) || A <- binary:split(Args, <<",">>, [global])], Sh),
            M#{coords := C#{D => Xs}, detectors := max_detector([D], M)};
        Other -> throw({detector_targets, Other})
    end;
line(<<"shift_detectors(", Rest/binary>>, #{shift := Sh, index_shift := S} = M) ->
    {Args, Targets} = split_args(Rest),
    Ds = [decimal(A) || A <- binary:split(Args, <<",">>, [global])],
    N = case string:trim(Targets) of <<>> -> 0; T -> binary_to_integer(T) end,
    M#{shift := shifted(Ds, Sh), index_shift := S + N};
line(<<"detector ", _/binary>>, M) -> M;                      % a detector without coordinates
line(<<"logical_observable", _/binary>>, M) -> M;
line(Other, _) -> throw({not_a_flattened_dem, Other}).

%% elementwise sum, the shorter list padded with zeros
shifted(Xs, Ys) ->
    N = max(length(Xs), length(Ys)),
    Pad = fun(L) -> L ++ lists:duplicate(N - length(L), {0, 1}) end,
    [pq_sym_exact:radd(X, Y) || {X, Y} <- lists:zip(Pad(Xs), Pad(Ys))].

max_detector(Ds, #{detectors := N}) -> lists:max([N | [D + 1 || D <- Ds]]).

%% "P) D1 D2" -> {"P", "D1 D2"}
split_args(Rest) ->
    case binary:split(Rest, <<")">>) of
        [Args, Targets] -> {string:trim(Args), string:trim(Targets)};
        _ -> throw({unclosed, Rest})
    end.

targets(Bin) ->
    [target(T) || T <- binary:split(Bin, <<" ">>, [global, trim_all]), T =/= <<"^">>].

target(<<"D", N/binary>>) -> {d, binary_to_integer(N)};
target(<<"L", N/binary>>) -> {l, binary_to_integer(N)};
target(Other) -> throw({target, Other}).

%% a decimal as an exact rational: "0.0012", "1e-05", "3" (the number as written, not a float)
-spec decimal_rational(binary() | string()) -> rational().
decimal_rational(Bin) -> decimal(Bin).

-spec decimal(binary() | string()) -> rational().
decimal(Bin) ->
    B = string:trim(iolist_to_binary([Bin])),
    {Mantissa, Exp} = case binary:split(B, [<<"e">>, <<"E">>]) of
                          [M] -> {M, 0};
                          [M, E] -> {M, binary_to_integer(E)}
                      end,
    {Int, Frac} = case binary:split(Mantissa, <<".">>) of
                      [I] -> {I, <<>>};
                      [I, F] -> {I, F}
                  end,
    Digits = <<Int/binary, Frac/binary>>,
    Sign = case Digits of <<"-", _/binary>> -> -1; _ -> 1 end,
    N = binary_to_integer(case Sign of -1 -> binary:part(Digits, 1, byte_size(Digits) - 1); 1 -> Digits end),
    scale(pq_sym_exact:rat(Sign * N, 1), Exp - byte_size(Frac)).

scale(Q, E) when E >= 0 -> pq_sym_exact:rmul(Q, pq_sym_exact:rat(pow10(E), 1));
scale(Q, E) -> pq_sym_exact:rmul(Q, pq_sym_exact:rat(1, pow10(-E))).

pow10(E) -> lists:foldl(fun(_, A) -> A * 10 end, 1, lists:seq(1, E)).

%%% Statistics

%% (1 - Π(1 - 2p))/2 for the probabilities of the mechanisms that flip one detector
-spec rate([rational()]) -> rational().
rate(Ps) ->
    half(pq_sym_exact:rsub(pq_sym_exact:rat(1, 1), product(Ps))).

%% Π(1 - 2p_e) over the mechanisms that flip an odd number of the detectors of S: the expectation of (-1)^(sum of S)
-spec parity(model(), [non_neg_integer()]) -> rational().
parity(#{mechanisms := Ms}, S) ->
    Set = sets:from_list(S, [{version, 2}]),
    product([P || {P, Ds} <- Ms, odd(Ds, Set)]).

odd(Ds, Set) -> length([D || D <- Ds, sets:is_element(D, Set)]) rem 2 =:= 1.

product(Ps) ->
    lists:foldl(fun(P, Acc) ->
                        pq_sym_exact:rmul(Acc, pq_sym_exact:rsub(pq_sym_exact:rat(1, 1),
                                                                 pq_sym_exact:rmul(pq_sym_exact:rat(2, 1), P)))
                end, pq_sym_exact:rat(1, 1), Ps).

half(Q) -> pq_sym_exact:rmul(Q, pq_sym_exact:rat(1, 2)).

%% every detector's firing probability
-spec detector_rates(model()) -> #{non_neg_integer() => rational()}.
detector_rates(#{detectors := N} = M) ->
    maps:from_list([{D, rate(flipping(M, D))} || D <- lists:seq(0, N - 1)]).

%% the probabilities of the mechanisms that flip a detector
flipping(#{mechanisms := Ms}, D) -> [P || {P, Ds} <- Ms, lists:member(D, Ds)].

%% P(both fire) = (1 - A_i - A_j + A_ij)/4
-spec pair_rate(model(), non_neg_integer(), non_neg_integer()) -> rational().
pair_rate(M, I, J) ->
    A = pq_sym_exact:rsub(pq_sym_exact:rat(1, 1), parity(M, [I])),
    B = pq_sym_exact:rsub(A, parity(M, [J])),
    C = pq_sym_exact:radd(B, parity(M, [I, J])),
    pq_sym_exact:rmul(C, pq_sym_exact:rat(1, 4)).

%% the expected number of detection events per shot
-spec total(model()) -> rational().
total(M) ->
    maps:fold(fun(_, Q, Acc) -> pq_sym_exact:radd(Acc, Q) end, pq_sym_exact:rat(0, 1), detector_rates(M)).

%% FR-Q07: the variance of the number of detection events in a shot, exactly.
%%
%% With A_i = Π(1 - 2p_e) over the mechanisms that flip detector i, the covariance of two detectors is
%% (A_ij - A_i A_j)/4, and A_ij = A_i A_j / B_ij^2 where B_ij is the product over the mechanisms that flip both. So
%% a pair inside no common mechanism has covariance exactly zero, and
%%
%%     Var = Σ (1 - A_i^2)/4 + (1/2) Σ_{i < j, sharing} A_i A_j (1/B_ij^2 - 1).
-spec total_variance(model()) -> rational().
total_variance(#{detectors := N} = M) ->
    linear_variance(M, maps:from_list([{D, pq_sym_exact:rat(1, 1)} || D <- lists:seq(0, N - 1)])).

%% FR-Q08: Var(Σ c_i D_i) = Σ c_i^2 p_i (1 - p_i) + 2 Σ_{i < j} c_i c_j Cov(D_i, D_j), the second sum over the
%% pairs that share a mechanism. Coeffs maps a detector to its rational weight; the others weigh zero. M is a model,
%% or its moments/1, which computes the rates and the covariances once for many sums.
-spec linear_variance(model() | moments(), #{non_neg_integer() => rational()}) -> rational().
linear_variance(#{mechanisms := _} = M, Coeffs) -> linear_variance(moments(M), Coeffs);
linear_variance(#{rates := Rates, covariances := Covs}, Coeffs) ->
    C = fun(D) -> maps:get(D, Coeffs, pq_sym_exact:rat(0, 1)) end,
    Diagonal = maps:fold(fun(D, W, Acc) ->
                                 P = maps:get(D, Rates),
                                 Pq = pq_sym_exact:rmul(P, pq_sym_exact:rsub(pq_sym_exact:rat(1, 1), P)),
                                 pq_sym_exact:radd(Acc, pq_sym_exact:rmul(pq_sym_exact:rmul(W, W), Pq))
                         end, pq_sym_exact:rat(0, 1), Coeffs),
    Off = maps:fold(fun({I, J}, Cov, Acc) ->
                            case pq_sym_exact:rmul(C(I), C(J)) of
                                {0, _} -> Acc;
                                W -> pq_sym_exact:radd(Acc, pq_sym_exact:rmul(W, Cov))
                            end
                    end, pq_sym_exact:rat(0, 1), Covs),
    pq_sym_exact:radd(Diagonal, pq_sym_exact:rmul(pq_sym_exact:rat(2, 1), Off)).

%% the rates and the covariances of a model, computed once
-spec moments(model()) -> moments().
moments(M) -> #{rates => detector_rates(M), covariances => covariances(M)}.

%% every pair of detectors that share a mechanism, with its covariance (the others' is exactly zero)
-spec covariances(model()) -> #{{non_neg_integer(), non_neg_integer()} => rational()}.
covariances(#{detectors := N} = M) ->
    As = maps:from_list([{D, parity(M, [D])} || D <- lists:seq(0, N - 1)]),
    maps:map(fun({I, J}, B) ->
                     Factor = pq_sym_exact:rsub(pq_sym_exact:rinv(pq_sym_exact:rmul(B, B)), pq_sym_exact:rat(1, 1)),
                     pq_sym_exact:rmul(pq_sym_exact:rmul(maps:get(I, As), maps:get(J, As)),
                                       pq_sym_exact:rmul(Factor, pq_sym_exact:rat(1, 4)))
             end, shared(M)).

%% {I, J} => the product of (1 - 2p_e) over the mechanisms that flip both, for the pairs where that is not empty
shared(#{mechanisms := Ms}) ->
    lists:foldl(fun({P, Ds}, Acc) ->
                        Factor = pq_sym_exact:rsub(pq_sym_exact:rat(1, 1),
                                                   pq_sym_exact:rmul(pq_sym_exact:rat(2, 1), P)),
                        lists:foldl(fun(Key, Inner) ->
                                            maps:update_with(Key, fun(X) -> pq_sym_exact:rmul(X, Factor) end,
                                                             Factor, Inner)
                                    end, Acc, pairs_of(Ds))
                end, #{}, Ms).

pairs_of(Ds) -> [{I, J} || I <- Ds, J <- Ds, I < J].

%% the expected detection events per round, by the detectors' third coordinate (Stim's convention for a memory)
-spec round_sums(model()) -> #{rational() => rational()}.
round_sums(#{coords := C} = M) ->
    Rates = detector_rates(M),
    maps:fold(fun(D, Q, Acc) ->
                      R = round_of(D, C),
                      maps:update_with(R, fun(A) -> pq_sym_exact:radd(A, Q) end, Q, Acc)
              end, #{}, Rates).

%% the rounds of the model, in order
-spec rounds(model()) -> [rational()].
rounds(#{detectors := N, coords := C}) ->
    lists:usort([round_of(D, C) || D <- lists:seq(0, N - 1), maps:is_key(D, C)]).

round_of(D, C) ->
    case maps:get(D, C, undefined) of
        [_, _, T | _] -> T;
        _ -> undefined
    end.

%%% Code capacity

%% FR-Q05: the logical failure probability of a distance-d repetition code (d physical bits, perfect syndrome
%% extraction, majority decoding), as the sum over the error patterns that fail: one term p^k (1 - p)^(d - k) per
%% failing pattern, so the certificate checks the enumeration itself and not a regrouping of it. The decoder takes
%% the majority value, and a tie (even d) is broken towards no flip, so a pattern fails exactly when 2k > d.
-spec repetition_failure(pos_integer()) -> pq_symbolic:sym_expr().
repetition_failure(D) when D >= 1, D =< 20 ->
    {add, [term(weight(Pattern), D) || Pattern <- patterns(D), fails(Pattern, D)]}.

%% FR-Q06: the same probability as the binomial tail over the failing weights
-spec repetition_failure_binomial(pos_integer()) -> pq_symbolic:sym_expr().
repetition_failure_binomial(D) when D >= 1, D =< 20 ->
    {add, [{mul, [binomial(D, K), term(K, D)]} || K <- lists:seq(0, D), 2 * K > D]}.

%% p^k (1 - p)^(d - k)
term(K, D) -> {mul, [pow({sym, p}, K), pow({add, [1, {mul, [-1, {sym, p}]}]}, D - K)]}.

pow(_, 0) -> 1;
pow(E, 1) -> E;
pow(E, K) -> {pow, E, K}.

patterns(D) -> [[(B bsr I) band 1 || I <- lists:seq(0, D - 1)] || B <- lists:seq(0, (1 bsl D) - 1)].

weight(Pattern) -> lists:sum(Pattern).

%% majority decoding: the decoder flips every bit when more than half of them are flipped, and a tie stays
fails(Pattern, D) -> 2 * weight(Pattern) > D.

binomial(N, K) ->
    M = min(K, N - K),
    lists:foldl(fun(I, A) -> A * (N - M + I) div I end, 1, lists:seq(1, M)).

%%% Reading a result

%% a rational as a decimal with K digits after the point, rounded to nearest, in integers only: the exact values
%% have denominators of thousands of digits (the total is a sum of 120 rationals of about 10^104), which no float
%% conversion survives
-spec decimal_string(rational(), non_neg_integer()) -> binary().
decimal_string({N, D}, K) ->
    Scaled = (2 * abs(N) * pow10(K) + D) div (2 * D),
    {Int, Frac} = {Scaled div pow10(K), Scaled rem pow10(K)},
    Sign = case N < 0 andalso Scaled =/= 0 of true -> <<"-">>; false -> <<>> end,
    Digits = string:pad(integer_to_binary(Frac), K, leading, $0),
    case K of
        0 -> <<Sign/binary, (integer_to_binary(Int))/binary>>;
        _ -> iolist_to_binary([Sign, integer_to_binary(Int), ".", Digits])
    end.
