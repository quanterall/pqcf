%% pq_icgem (request from satellite-swarm-eagents, phase G1): the ICGEM .gfc format, static and time-variable.
-module(pq_icgem_tests).
-include_lib("eunit/include/eunit.hrl").

v1() -> <<"product_type gravity_field\nmodelname TEST-1\nearth_gravity_constant 0.3986004415E+15\n"
          "radius 0.6378136460E+07\nmax_degree 3\nerrors formal\nnorm fully_normalized\ntide_system tide_free\n"
          "end_of_head\n"
          "gfc 0 0 1.0D+00 0.0 0.0 0.0\n"
          "gfct 2 0 -0.484165D-03 0.0 1.0E-12 0.0 20050101.0000\n"
          "trnd 2 0 1.0D-11 0.0 0.0 0.0\n"
          "acos 2 0 2.0D-11 0.0 0.0 0.0 1.0\n"
          "asin 2 0 3.0D-11 0.0 0.0 0.0 0.5\n"
          "gfc 3 1 1.0D-06 2.0D-07 0.0 0.0\n">>.

v2() -> <<"modelname TEST-2\nearth_gravity_constant 3.986004415e14\nradius 6378136.3\nmax_degree 2\n"
          "format icgem2.0\nend_of_head\n"
          "gfct 2 0 -0.484165e-3 0.0 0 0 20050101.0000 20500101.0000\n"
          "trnd 2 0 1.0e-11 0.0 0 0 20050101.0000 20500101.0000\n"
          "acos 2 0 2.0e-11 0.0 0 0 20050101.0000 20500101.0000 1.0\n">>.

v1_test() ->
    {ok, P} = pq_icgem:parse(v1()),
    #{gm := GM, r := R, n := 3} = P,
    ?assertEqual(3.986004415e14, GM),
    ?assertEqual(6378136.46, R),
    % one and a quarter years after the epoch: trend 1.25e-11, acos(2 pi 1.25) = 0, asin(2 pi 2.5) = 0
    T = pq_icgem:decimal_year("20050101") + 1.25,
    #{c := C, s := S} = pq_icgem:model(P, T, #{}),
    ?assert(abs(maps:get({2, 0}, C) - (-0.484165e-3 + 1.25e-11)) < 1.0e-18),
    ?assertEqual(2.0e-7, maps:get({3, 1}, S)),
    % truncation
    #{n := 2, c := C2} = pq_icgem:model(P, T, #{n => 2}),
    ?assertNot(maps:is_key({3, 1}, C2)).

v2_test() ->
    {ok, P} = pq_icgem:parse(v2()),
    #{c := C} = pq_icgem:model(P, pq_icgem:decimal_year("20050101") + 2.0, #{}),
    ?assert(abs(maps:get({2, 0}, C) - (-0.484165e-3 + 2.0e-11 + 2.0e-11)) < 1.0e-18).

errors_test() ->
    ?assertEqual({error, no_end_of_head}, pq_icgem:parse(<<"radius 1\n">>)),
    ?assertMatch({error, {missing_header, _}}, pq_icgem:parse(<<"radius 1\nend_of_head\n">>)).
