%% pq_anomaly (plan "brane theory and M-theory", BR3): the anomaly polynomial of ten-dimensional N = 1 supergravity
%% with super-Yang-Mills, and the Green-Schwarz factorisation (M. B. Green, J. H. Schwarz, Phys. Lett. B 149 (1984)
%% 117; L. Alvarez-Gaumé, E. Witten, Nucl. Phys. B 234 (1984) 269): the pure gravitational part cancels exactly for
%% dim G = 496, and the polynomial factorises as (tr R^2 - (1/30) Tr F^2) X_8 for SO(32) and E8 x E8 and not for a
%% group without their trace relations. The relations used are those pq_liealg_tests proves from the root systems.
-module(pq_anomaly_tests).
-include_lib("eunit/include/eunit.hrl").

z(N) -> lists:duplicate(N, 0).
m(Es, C) -> #{Es => C}.

%% the coefficient of r3 alone (tr R^6): 31/11340 - n/181440, zero exactly at n = 496
gravitational_test() ->
    I = pq_anomaly:ten_d(),
    ?assertEqual([3], pq_anomaly:weight(I)),
    ?assertEqual({31, 11340}, maps:get([0, 0, 0, 1, 0, 0, 0], I)),
    ?assertEqual({-1, 181440}, maps:get([1, 0, 0, 1, 0, 0, 0], I)),
    ?assertEqual(496, 31 * 181440 div 11340),
    ?assertEqual(0, 31 * 181440 rem 11340).

factorisation_test_() ->
    {timeout, 300, fun() ->
        I = pq_anomaly:ten_d(),
        % a generic group of dimension 496: irreducible
        G = [r1, r2, r3, t1, t2, t3],
        {_, [{_, 1}]} = pq_anomaly:factor(pq_anomaly:substitute(I, #{n => m(z(6), 496)}, G), G),
        % SO(32): t1 = 30 v2, t2 = 24 v4 + 3 v2^2, t3 = 15 v2 v4
        S = [r1, r2, r3, v2, v4],
        Sso = #{n => m(z(5), 496), t1 => m([0, 0, 0, 1, 0], 30), t2 => #{[0, 0, 0, 0, 1] => 24, [0, 0, 0, 2, 0] => 3},
                t3 => m([0, 0, 0, 1, 1], 15)},
        {_, Fso} = pq_anomaly:factor(pq_anomaly:substitute(I, Sso, S), S),
        ?assertEqual(2, length(Fso)),
        % the quartic factor 2 r1 - v2 = tr R^2 - tr F^2 = tr R^2 - (1/30) Tr F^2 (up to normalisation)
        ?assert(lists:member({{add, [{mul, [2, {sym, r1}]}, {mul, [-1, {sym, v2}]}]}, 1}, Fso)),
        % E8 x E8: t_k = a_k + b_k, t2 = (a^2 + b^2)/100, t3 = (a^3 + b^3)/7200 with a, b = Tr F^2 of each E8
        E = [r1, r2, r3, a, b],
        Se = #{n => m(z(5), 496), t1 => #{[0, 0, 0, 1, 0] => 1, [0, 0, 0, 0, 1] => 1},
               t2 => #{[0, 0, 0, 2, 0] => {1, 100}, [0, 0, 0, 0, 2] => {1, 100}},
               t3 => #{[0, 0, 0, 3, 0] => {1, 7200}, [0, 0, 0, 0, 3] => {1, 7200}}},
        {_, Fe} = pq_anomaly:factor(pq_anomaly:substitute(I, Se, E), E),
        ?assertEqual(2, length(Fe)),
        % 60 r1 - a - b = 30 (2 r1 - (1/30) Tr F^2): the same quartic factor
        ?assert(lists:member({{add, [{mul, [-1, {sym, a}]}, {mul, [-1, {sym, b}]}, {mul, [60, {sym, r1}]}]}, 1}, Fe)),
        % E8 x E8 with the wrong sextic relation (1/3600): no factorisation
        Bad = Se#{t3 => #{[0, 0, 0, 3, 0] => {1, 3600}, [0, 0, 0, 0, 3] => {1, 3600}}},
        {_, [{_, 1}]} = pq_anomaly:factor(pq_anomaly:substitute(I, Bad, E), E)
    end}.
