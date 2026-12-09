%% pq_mzv (plan "brane theory and M-theory", BR4): multiple zeta values at arbitrary precision, against their known
%% evaluations, and their relations found by PSLQ (pq_mp:pslq/3) and confirmed at twice the precision
%% (D. J. Broadhurst, D. Kreimer, Phys. Lett. B 393 (1997) 403, arXiv:hep-th/9609128,
%% https://arxiv.org/abs/hep-th/9609128; J. Blümlein, D. J. Broadhurst, J. A. M. Vermaseren, The multiple zeta value
%% data mine, Comput. Phys. Commun. 181 (2010) 582, arXiv:0907.2557, https://arxiv.org/abs/0907.2557).
-module(pq_mzv_tests).
-include_lib("eunit/include/eunit.hrl").

-define(P, 340).    % about 100 digits

z(S, P) -> pq_mzv:zeta(S, P).
pw(X, K, P) -> lists:foldl(fun(_, A) -> pq_mp:mul(A, X, P) end, pq_mp:from(1, P), lists:seq(1, K)).
close(X, Y, P) -> D = pq_mp:sub(X, Y, P), pq_mp:to_float(D) == 0.0 orelse abs(pq_mp:to_float(D)) < math:pow(2, -(P - 12)).

evaluations_test_() ->
    {timeout, 120, fun() ->
        P = ?P,
        Pi = pq_mp:pi(P),
        Q = fun(A, B) -> pq_mp:from({A, B}, P) end,
        ?assert(close(z([2], P), pq_mp:mul(pw(Pi, 2, P), Q(1, 6), P), P)),
        [?assert(close(z([K], P), pq_mp:zeta(K, P), P)) || K <- [3, 5, 7]],
        % Euler: zeta(2,1) = zeta(3); zeta(3,1) = pi^4/360; duality zeta(2,1,1) = zeta(4); zeta({2}^n) = pi^(2n)/(2n+1)!
        ?assert(close(z([2, 1], P), pq_mp:zeta(3, P), P)),
        ?assert(close(z([3, 1], P), pq_mp:mul(pw(Pi, 4, P), Q(1, 360), P), P)),
        ?assert(close(z([2, 1, 1], P), pq_mp:zeta(4, P), P)),
        ?assert(close(z([2, 2, 2], P), pq_mp:mul(pw(Pi, 6, P), Q(1, 5040), P), P)),
        % sum theorem: the MZVs of weight 4 and depth 2 add up to zeta(4)
        ?assert(close(pq_mp:add(z([3, 1], P), z([2, 2], P), P), pq_mp:zeta(4, P), P))
    end}.

%% a relation found at about 100 digits must hold at about 200
relation(Xs, Bound) ->
    {ok, Rel} = pq_mp:pslq([X(?P) || X <- Xs], ?P, Bound),
    P2 = 2 * ?P,
    S = lists:foldl(fun({C, X}, A) -> pq_mp:add(A, pq_mp:mul(pq_mp:from(C, P2), X(P2), P2), P2) end, pq_mp:from(0, P2), lists:zip(Rel, Xs)),
    ?assert(pq_mp:to_float(S) == 0.0 orelse abs(pq_mp:to_float(S)) < math:pow(2, -(P2 - 40))),
    Rel.

relations_test_() ->
    {timeout, 300, fun() ->
        Z3 = fun(P) -> pq_mp:zeta(3, P) end, Z5 = fun(P) -> pq_mp:zeta(5, P) end,
        Pi = fun(K) -> fun(P) -> pw(pq_mp:pi(P), K, P) end end,
        % zeta(4,2) = zeta(3)^2 - 4 pi^6 / 2835
        ?assertEqual([2835, -2835, 4], relation([fun(P) -> z([4, 2], P) end, fun(P) -> pq_mp:mul(Z3(P), Z3(P), P) end, Pi(6)], 1000000)),
        % zeta(6,2) = 2 zeta(3) zeta(5) - (2/5) zeta(5,3) - 7 pi^8 / 27000
        ?assertEqual([27000, 10800, -54000, 7],
                     relation([fun(P) -> z([6, 2], P) end, fun(P) -> z([5, 3], P) end, fun(P) -> pq_mp:mul(Z3(P), Z5(P), P) end, Pi(8)], 1000000000)),
        % zeta(5,3) has no relation with zeta(3) zeta(5) and pi^8 with coefficients below 10^9: the first depth-two MZV
        % that is not a polynomial in single zeta values
        P = ?P,
        ?assertEqual(none, pq_mp:pslq([z([5, 3], P), pq_mp:mul(Z3(P), Z5(P), P), (Pi(8))(P)], P, 1000000000))
    end}.
