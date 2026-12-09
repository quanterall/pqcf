%% pq_radfun (plan "brane theory and M-theory", BR1): rational functions with radicals, exact.
-module(pq_radfun_tests).
-include_lib("eunit/include/eunit.hrl").

-define(V, [k, r, x]).
-define(K, {sym, k}).
-define(R, {sym, r}).
-define(X, {sym, x}).

rd(E) -> {ok, C} = pq_symbolic:canonicalise(E), pq_radfun:from_ast(C, ?V).
same(A, B) -> pq_radfun:equal(A, B).
h() -> rd({add, [1, {mul, [?K, {pow, ?R, -6}]}]}).
sx() -> rd({pow, {add, [1, {mul, [-1, {pow, ?X, 2}]}]}, {rat, 1, 2}}).

powers_test() ->
    H = h(),
    ?assert(same(pq_radfun:mul(pq_radfun:pow(H, {-2, 3}), pq_radfun:pow(H, {2, 3})), pq_radfun:one(3))),
    ?assert(same(pq_radfun:pow(pq_radfun:mul(H, H), {1, 3}), pq_radfun:pow(H, {2, 3}))),
    ?assert(same(pq_radfun:pow(pq_radfun:pow(H, {1, 3}), {3, 1}), H)),
    ?assert(same(pq_radfun:mul(pq_radfun:pow(H, {1, 2}), pq_radfun:pow(H, {1, 3})), pq_radfun:pow(H, {5, 6}))),
    ?assert(same(rd({pow, {mul, [4, {pow, ?R, 2}]}, {rat, 1, 2}}), rd({mul, [2, ?R]}))),
    ?assertNot(pq_radfun:is_rational(pq_radfun:pow(H, {1, 3}))),
    ?assert(pq_radfun:is_rational(pq_radfun:pow(H, {3, 1}))).

%% x = cos(theta): sqrt(1 - x^2) taken positive (1 - x and 1 + x, not x - 1), squared back exactly
sphere_test() ->
    S = sx(),
    ?assert(same(pq_radfun:mul(S, S), rd({add, [1, {mul, [-1, {pow, ?X, 2}]}]}))),
    % d/dx sqrt(1 - x^2) = -x / sqrt(1 - x^2)
    ?assert(same(pq_radfun:deriv(S, 3), pq_radfun:neg(pq_radfun:mul(rd(?X), pq_radfun:inv(S))))).

%% d/dr (r^4 (k + r^6)^(-2/3)) = 4 k r^3 (k + r^6)^(-5/3), with H^(-2/3) = r^4 (k + r^6)^(-2/3)
derivative_test() ->
    D = pq_radfun:deriv(pq_radfun:pow(h(), {-2, 3}), 2),
    Want = pq_radfun:mul(rd({mul, [4, ?K, {pow, ?R, 3}]}), pq_radfun:pow(rd({add, [?K, {pow, ?R, 6}]}), {-5, 3})),
    ?assert(same(D, Want)).

%% the normal form is canonical: a sum of independent radicals is not zero, and a sum cannot be divided by
independence_test() ->
    H = h(),
    A = pq_radfun:add(pq_radfun:pow(H, {1, 2}), pq_radfun:pow(H, {1, 3})),
    ?assertNot(pq_radfun:is_zero(A)),
    ?assertEqual({radfun, division_by_radical_sum}, catch pq_radfun:inv(A)),
    ?assertEqual({radfun, irrational_constant}, catch rd({pow, 2, {rat, 1, 2}})).

%% a reference point decides the sign of a radicand: sqrt(x - 1) at x = 3 is real
point_test() ->
    pq_radfun:set_point(#{x => 3}, ?V),
    try
        S = rd({pow, {add, [?X, -1]}, {rat, 1, 2}}),
        ?assert(same(pq_radfun:mul(S, S), rd({add, [?X, -1]})))
    after
        erase({pq_radfun, point})
    end,
    ?assertEqual({radfun, root_of_a_negative_constant}, catch rd({pow, {add, [?X, -1]}, {rat, 1, 2}})).

to_ast_test() ->
    A = pq_radfun:pow(h(), {-2, 3}),
    ?assert(same(rd(pq_radfun:to_ast(A, ?V)), A)).
