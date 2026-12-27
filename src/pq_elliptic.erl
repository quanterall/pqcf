%% The complete elliptic integrals and Appell's function F1 at arbitrary precision, on pq_mp numbers. All real.
%%
%% The argument is the parameter m = k^2, as in Mathematica and mpmath, m < 1, negative m included:
%%   ellipk(M, P)       K(m)    = int_0^(pi/2) (1 - m sin^2 t)^(-1/2) dt
%%   ellipe(M, P)       E(m)    = int_0^(pi/2) (1 - m sin^2 t)^(1/2) dt                    (m = 1 too: E = 1)
%%   ellippi(N, M, P)   Pi(n|m) = int_0^(pi/2) (1 - n sin^2 t)^(-1) (1 - m sin^2 t)^(-1/2) dt,   n < 1
%% M may be {co, M1} for m = 1 - M1, M1 > 0: near m = 1, where K is logarithmic, no digits are lost.
%% By the arithmetic-geometric mean (DLMF 19.8.1, 19.8.6, 19.8.7): the digits double at each step.
%%
%%   appell_f1(A, B1, B2, C, X, Y, P)   F1(a; b1, b2; c; x, y) = sum (a)_(m+n) (b1)_m (b2)_n / ((c)_(m+n) m! n!) x^m y^n
%% for x, y < 1 and c not 0, -1, -2, .. The sum over n is taken with 2F1(a+n, b1; c+n; x) inside. When the smaller
%% argument, say y, is below -1/2, the substitution t -> t/(1 - y + y t) in Euler's integral maps both into [0, 1):
%%   F1(a; b1, b2; c; x, y) = (1-y)^(-a) F1(a; b1, c-b1-b2; c; (x-y)/(1-y), y/(y-1)).
%% The number of terms grows as 1/(1 - x) when an argument (after the map) comes near 1. So when one is above 1/2 in size
%% and a, c - a >= 1/2, Euler's integral itself is taken instead, by pq_quad:
%%   F1 = Gamma(c)/(Gamma(a) Gamma(c-a)) int_0^1 t^(a-1) (1-t)^(c-a-1) (1 - x t)^(-b1) (1 - y t)^(-b2) dt.
%% For other a and c the series is used throughout; it is slow (minutes) for an argument within a few per cent of 1. At 54 digits the integral takes 0.2 to 1 s when all
%% exponents are integers or half-integers, and some seconds when they need logarithms.
%%
%% Arguments are what pq_mp:from/2 takes (integers, {N, D}, floats, pq_mp numbers); the result is a pq_mp number at
%% P bits. A fraction near 1 is subtracted from 1 exactly. Outside the domain: error(badarg). F1(1/2; +-1/2, -j; 1; x, y), j = 1, 2, in terms of E and K, with proofs:
%% examples/lean/certificates/elliptic.lean.
-module(pq_elliptic).
-export([ellipk/2, ellipe/2, ellippi/3, appell_f1/7]).

-spec ellipk(term(), pos_integer()) -> pq_mp:mp().
ellipk(M, P) ->
    W = P + 32,
    {A, _} = agm(positive(co(M, W)), W),
    pq_mp:divide(pq_mp:pi(W), pq_mp:ldexp(A, 1), P).

-spec ellipe(term(), pos_integer()) -> pq_mp:mp().
ellipe(M, P) ->
    W = P + 32,
    M1 = co(M, W),
    case pq_mp:cmp(M1, zero()) of
        0 -> one();
        _ ->
            % E = K (1 - sum_n 2^(n-1) c_n^2), c_0^2 = m
            {A, S} = agm(positive(M1), W),
            K = pq_mp:divide(pq_mp:pi(W), pq_mp:ldexp(A, 1), W),
            pq_mp:mul(K, pq_mp:sub(one(), S, W), P)
    end.

-spec ellippi(term(), term(), pos_integer()) -> pq_mp:mp().
ellippi(N0, M, P) ->
    W = P + 32 + 2 * max(0, mag(pq_mp:from(N0, 64))),        % for n far below 0 the two terms cancel
    N = pq_mp:from(N0, W),
    N1 = positive(co(N0, W)),
    {A, Q} = agm_pi(one(), pq_mp:sqrt(positive(co(M, W)), W), pq_mp:sqrt(N1, W), one(), zero(), W),
    T = pq_mp:add({mp, 2, 0}, pq_mp:mul(pq_mp:divide(N, N1, W), Q, W), W),
    pq_mp:divide(pq_mp:mul(pq_mp:pi(W), T, W), pq_mp:ldexp(A, 2), P).

-spec appell_f1(term(), term(), term(), term(), term(), term(), pos_integer()) -> pq_mp:mp().
appell_f1(A0, B10, B20, C0, X0, Y0, P) ->
    W = P + 64,
    [A, B1, B2, C, X, Y] = [pq_mp:from(V, W) || V <- [A0, B10, B20, C0, X0, Y0]],
    _ = [positive(co(V, W)) || V <- [X0, Y0]],
    pole(C) andalso error(badarg),
    Half = {mp, 1, -1}, CA = pq_mp:sub(C, A, W),
    Series = is_zero(B1) orelse is_zero(B2) orelse pq_mp:cmp(A, Half) < 0 orelse pq_mp:cmp(CA, Half) < 0
        orelse lists:all(fun(V) -> pq_mp:cmp(pq_mp:mul(V, V, W), {mp, 1, -2}) =< 0 end, [X, Y]),
    R = case Series of
            false -> f1_euler(A, B1, B2, C, CA, X0, Y0, W);
            true ->
                case pq_mp:cmp(X, Y) of
                    -1 -> f1(A, B2, B1, C, Y, X, W);
                    _ -> f1(A, B1, B2, C, X, Y, W)
                end
        end,
    pq_mp:from(R, P).

%% Euler's integral, a, c - a >= 1/2 (pq_quad's limit for the ends). Breaks where 1 - x t begins to change: at 1/|x| for x
%% far below 0, at a distance 1 - x from t = 1 for x near 1.
f1_euler(A, B1, B2, C, CA, X0, Y0, P) ->
    W = pq_quad:bits(P) + 32,
    M1 = {mp, -1, 0}, Ea = strip(pq_mp:add(A, M1, W)), Eb = strip(pq_mp:add(CA, M1, W)),
    Fs = [{pq_mp:from(V, W), co(V, W), strip(pq_mp:neg(B))} || {V, B} <- [{X0, B1}, {Y0, B2}]],
    F = fun(T) ->
                S = pq_mp:sub(one(), T, W),
                % 1 - x t = (1 - x) + x (1 - t)
                L = [power(T, Ea, W), power(S, Eb, W) |
                     [power(pq_mp:add(X1, pq_mp:mul(X, S, W), W), E, W) || {X, X1, E} <- Fs]],
                lists:foldl(fun(U, Acc) -> pq_mp:mul(U, Acc, W) end, one(), L)
        end,
    Breaks = [{mp, 1, -1} | [case pq_mp:cmp(X, zero()) of
                                 -1 -> pq_mp:divide(one(), pq_mp:neg(X), W);
                                 _ -> X                       % 1 - (1 - x)
                             end || {X, _, _} <- Fs]],
    {I, _} = pq_quad:integrate(F, 0, 1, Breaks, P),
    Beta = pq_mp:divide(pq_mp:mul(pq_mp:gamma(A, P), pq_mp:gamma(CA, P), P), pq_mp:gamma(C, P), P),
    pq_mp:divide(I, Beta, P).

%% U^E, U > 0, E stripped: an integer or half-integer E without logarithms
power(_, {mp, 0, _}, _) -> one();
power(U, {mp, M, E}, W) when E >= -1, abs(M) < 1 bsl 16, E < 16 ->
    N = M bsl (E + 1),                                         % twice the exponent
    V = ipow(case N band 1 of 0 -> U; 1 -> pq_mp:sqrt(U, W) end, case N band 1 of 0 -> abs(N) div 2; 1 -> abs(N) end, one(), W),
    case N < 0 of true -> pq_mp:divide(one(), V, W); false -> V end;
power(U, E, W) -> pq_mp:exp(pq_mp:mul(E, pq_mp:log(U, W), W), W).

%% the same number with an odd mantissa
strip({mp, 0, _}) -> zero();
strip({mp, M, E}) when M band 1 =:= 0 -> strip({mp, M bsr 1, E + 1});
strip(X) -> X.

ipow(_, 0, Acc, _) -> Acc;
ipow(U, N, Acc, W) ->
    Acc1 = case N band 1 of 1 -> pq_mp:mul(Acc, U, W); 0 -> Acc end,
    ipow(pq_mp:mul(U, U, W), N bsr 1, Acc1, W).

%% X >= Y
f1(A, B1, B2, C, X, Y, W) ->
    case pq_mp:cmp(Y, {mp, -1, -1}) of
        -1 ->
            Y1 = pq_mp:sub(one(), Y, W),
            B = pq_mp:sub(C, pq_mp:add(B1, B2, W), W),
            Pre = power(Y1, strip(pq_mp:neg(A)), W),
            U = pq_mp:divide(pq_mp:sub(X, Y, W), Y1, W), V = pq_mp:divide(pq_mp:neg(Y), Y1, W),
            pq_mp:mul(Pre, f1_sum(A, B1, B, C, U, V, W), W);
        _ -> f1_sum(A, B1, B2, C, X, Y, W)
    end.

%% the smaller argument outside
f1_sum(A, B1, B2, C, X, Y, W) ->
    case pq_mp:cmp(pq_mp:mul(X, X, W), pq_mp:mul(Y, Y, W)) of
        -1 -> f1_terms(A, B2, B1, C, Y, X, 0, one(), zero(), W);
        _ -> f1_terms(A, B1, B2, C, X, Y, 0, one(), zero(), W)
    end.

%% Co = (a)_n (b2)_n y^n / ((c)_n n!)
f1_terms(A, B1, B2, C, X, Y, N, Co, Acc, W) ->
    An = plus(A, N, W), Cn = plus(C, N, W),
    T = pq_mp:mul(Co, pq_mp:hyp2f1(An, B1, Cn, X, W), W),
    Acc1 = pq_mp:add(Acc, T, W),
    Co1 = pq_mp:divide(pq_mp:mul(pq_mp:mul(pq_mp:mul(Co, An, W), plus(B2, N, W), W), Y, W),
                       pq_mp:mul(Cn, {mp, N + 1, 0}, W), W),
    Small = mag(T) < mag(Acc1) - W - 8 andalso mag(Co1) =< mag(Co),
    case is_zero(Co1) orelse Small of
        true -> Acc1;
        false -> f1_terms(A, B1, B2, C, X, Y, N + 1, Co1, Acc1, W)
    end.

%%% The means

%% from a = 1, b = sqrt(m1): {limit, sum_(n >= 0) 2^(n-1) c_n^2}, c_0^2 = 1 - m1, c_(n+1) = (a_n - b_n)/2
agm(M1, W) -> agm(one(), pq_mp:sqrt(M1, W), pq_mp:ldexp(pq_mp:sub(one(), M1, W), -1), 0, W).
agm(A, B, S, N, W) ->
    C = pq_mp:ldexp(pq_mp:sub(A, B, W), -1),
    A1 = pq_mp:ldexp(pq_mp:add(A, B, W), -1),
    S1 = pq_mp:add(S, pq_mp:ldexp(pq_mp:mul(C, C, W), N), W),
    case is_zero(C) orelse mag(C) < mag(A1) - W div 2 - 8 of
        true -> {A1, S1};                      % the next c is c^2/(4 a): below the last bit
        false -> agm(A1, pq_mp:sqrt(pq_mp:mul(A, B, W), W), S1, N + 1, W)
    end.

%% {limit, sum_(n >= 0) Q_n}: Q_0 = 1, Q_(n+1) = Q_n e_n / 2, e_n = (p^2 - a g)/(p^2 + a g), p -> (p^2 + a g)/(2 p)
agm_pi(A, G, Pn, Q, S, W) ->
    S1 = pq_mp:add(S, Q, W),
    AG = pq_mp:mul(A, G, W), P2 = pq_mp:mul(Pn, Pn, W), Sum = pq_mp:add(P2, AG, W),
    Q1 = pq_mp:ldexp(pq_mp:mul(Q, pq_mp:divide(pq_mp:sub(P2, AG, W), Sum, W), W), -1),
    D = pq_mp:sub(A, G, W),
    case (is_zero(Q1) orelse mag(Q1) < -W - 8) andalso (is_zero(D) orelse mag(D) < mag(A) - W + 8) of
        true -> {A, S1};
        false -> agm_pi(pq_mp:ldexp(pq_mp:add(A, G, W), -1), pq_mp:sqrt(AG, W),
                        pq_mp:divide(Sum, pq_mp:ldexp(Pn, 1), W), Q1, S1, W)
    end.

%%% Small

%% 1 - M, rounded once
co({co, M1}, W) -> pq_mp:from(M1, W);
co({rat, N, D}, W) -> co({N, D}, W);
co({N, D}, W) -> pq_mp:from({D - N, D}, W);
co(M, W) ->
    case pq_mp:from(M, W + 64) of                              % integers, floats and pq_mp numbers of at most W + 64 bits are exact
        {mp, A, E} when E < 0, E > -8 * W -> pq_mp:from({mp, (1 bsl -E) - A, E}, W);
        X -> pq_mp:sub(one(), X, W)
    end.

positive(X) -> case pq_mp:cmp(X, zero()) of 1 -> X; _ -> error(badarg) end.
plus(X, N, W) -> pq_mp:add(X, {mp, N, 0}, W).
one() -> {mp, 1, 0}.
zero() -> {mp, 0, 0}.
is_zero({mp, M, _}) -> M =:= 0.
%% 2^(mag - 1) =< |x| < 2^mag
mag({mp, 0, _}) -> -(1 bsl 60);
mag({mp, M, E}) -> bits(abs(M)) + E.
bits(N) -> B = binary:encode_unsigned(N), <<H, _/binary>> = B, 8 * (byte_size(B) - 1) + length(integer_to_list(H, 2)).
%% c = 0, -1, -2, ..
pole({mp, 0, _}) -> true;
pole({mp, M, _}) when M > 0 -> false;
pole({mp, _, E}) when E >= 0 -> true;
pole({mp, M, E}) -> (-M) band ((1 bsl -E) - 1) =:= 0.
