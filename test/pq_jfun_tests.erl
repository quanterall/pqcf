%% pq_jfun and pq_oneloop:soft_box: LoopTools' numbers of https://arxiv.org/abs/1411.6845, the boxes against the closed forms, the soft box
%% against the generic four-point function
-module(pq_jfun_tests).
-include_lib("eunit/include/eunit.hrl").

near(A, B, Eps) -> ?assert(abs(A / B - 1) < Eps).
fl({R, I}) -> {pq_mp:to_float(R), pq_mp:to_float(I)}.

li2_test() ->
    P = 100, L = fun(X) -> pq_mp:to_float(pq_jfun:li2(pq_mp:from(X, P), P)) end, Z = math:pi() * math:pi() / 6,
    near(L(1), Z, 1.0e-14), near(L(-1), -Z / 2, 1.0e-14), near(L({1, 2}), Z / 2 - math:pow(math:log(2), 2) / 2, 1.0e-14), near(L(2), math:pi() * math:pi() / 4, 1.0e-14),
    % the golden ratio: Li2(1/g^2) = pi^2/15 - log^2 g
    G = (1 + math:sqrt(5)) / 2, near(L(1 / G / G), 2 * Z / 5 - math:pow(math:log(G), 2), 1.0e-14), near(L(-3), -1.9393754207667089, 1.0e-13).

published_test() ->
    {R2, I2} = fl(pq_jfun:t2(10000, 1800, 6400, 80)), near(R2, 9.73334338213e-5, 1.0e-11), near(I2, -1.24690402239e-4, 1.0e-11),
    {R1, I1} = fl(pq_jfun:t1(10000, {176792, 100}, {646416, 100}, 80)), near(R1, 2.36366656601e-4, 1.0e-11), near(I1, 3.69642886168e-4, 1.0e-11),
    {R6, I6} = fl(pq_jfun:t6(1800, 1800, 6400, 80)), near(R6, -8.41693567907e-5, 1.0e-11), ?assert(I6 == 0),
    ?assertError({pq_jfun, below_threshold}, pq_jfun:t2(100, 10, 6400, 60)).

boxes_test_() ->
    [{timeout, 60, fun() ->
         {R, I} = fl(pq_jfun:boxes(Top, 10000, T, 6400, {1, 1000000}, 30)), {A, B} = fl(F),
         near(R, A, 1.0e-6), case B == 0 of true -> ?assert(abs(I) < 1.0e-12); false -> near(I, B, 1.0e-6) end
     end} || {Top, T, F} <- [{t2, 1000, pq_jfun:t2(10000, 1000, 6400, 60)}, {t1, 1000, pq_jfun:t1(10000, 1000, 6400, 60)},
                             {t6, 1000, pq_jfun:t6(1000, 2600, 6400, 60)}]].

%% with a photon of mass squared 1.0e-6, whose effect is of the order of its mass; and a value above threshold that was also found on a
%% path through complex Feynman parameters
soft_box_test_() ->
    {timeout, 120, fun() ->
        {J, _} = fl(pq_oneloop:soft_box(-3, -1, -2, -5, 1, 2, 3, 50)), L = {1, 1000000},
        {D, _} = fl(pq_oneloop:d0(1, 2, -2, -1, -3, -5, 1, L, 2, 3, 20)), {C, _} = fl(pq_oneloop:c0(1, 2, -3, 1, L, 2, 40)), near(8 * D + C, J, 1.0e-2),
        {R, I} = fl(pq_oneloop:soft_box(40, -1, 1, -5, 1, 2, 3, 40)), near(R, -0.1193368870299429, 1.0e-11), near(I, -0.05509497853116148, 1.0e-11),
        ?assertError({pq_oneloop, infrared_divergent}, pq_oneloop:soft_box(-3, -1, -2, 3, 1, 2, 3, 40))
    end}.
