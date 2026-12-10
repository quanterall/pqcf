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

%% EIGEN-6S, degrees 2 .. 8 without the annual terms, against the reference points of satellite-swarm-eagents'
%% swarm_geopotential (Montenbruck and Gill's recursion, its own code): the field alone, Earth-fixed, at 2005.0 and
%% 2025-06-01T00:00 UTC, the epoch in seconds after J2000 as their years from 2005.0 (T / 365.25 d - 5)
eigen6s_reference_points_test() ->
    {ok, P} = pq_icgem:read(filename:join([code:lib_dir(pq), "..", "..", "..", "..", "test", "fixtures", "eigen6s_deg8.gfc"])),
    Static = P#{terms := maps:map(fun(_, Ls) -> [L || L <- Ls, not lists:member(element(1, L), [acos, asin])] end,
                                  maps:get(terms, P))},
    Field = fun(T, X) ->
                M = pq_icgem:model(Static, 2005.0 + (T / (365.25 * 86400) - 5.0), #{n => 8}),
                Deg2 = fun(Cs) -> maps:filter(fun({N, _}, _) -> N >= 2 end, Cs) end,
                pq_geopotential:field(M#{c := Deg2(maps:get(c, M)), s := Deg2(maps:get(s, M))}, X, #{central => false})
            end,
    Pts = [{6928137.0, 0.0, 0.0}, {3.0e6, 4.0e6, 4.5e6}, {-2.0e6, 1.0e6, -6.5e6}, {1.5e6, -6.6e6, 1.2e6}, {0.0, 0.0, 7178137.0}],
    Theirs = [{1.57788e8, [{-0.011494614762253148, -3.1928513398800906e-5, 2.1995169068513664e-5},
                           {0.007225593577845513, 0.009394152560513376, -0.006540559989858058},
                           {-0.011901580986572421, 0.00604967585153064, -0.016603833039032113},
                           {-0.002238826714605101, 0.009598762692877835, -0.0059964688876862505},
                           {5.9836604689452306e-5, -5.453090927546581e-6, 0.019736617190807396}]},
              {8.02008e8, [{-0.011494621446621936, -3.192910284620685e-5, 2.199373367044216e-5},
                           {0.007225610942996842, 0.009394168108333037, -0.00654049876945335},
                           {-0.01190157593955649, 0.006049686396754605, -0.016603861144288478},
                           {-0.0022388100054629126, 0.00959878462205987, -0.005996523181889672},
                           {5.980990851006537e-5, -5.393690275763189e-6, 0.019736670369470403}]}],
    [begin
         {A, B, C} = Field(T, X),
         Scale = math:sqrt(Ea * Ea + Eb * Eb + Ec * Ec),
         ?assert(lists:max([abs(A - Ea), abs(B - Eb), abs(C - Ec)]) =< 1.0e-14 * Scale)
     end || {T, Expected} <- Theirs, {X, {Ea, Eb, Ec}} <- lists:zip(Pts, Expected)].
