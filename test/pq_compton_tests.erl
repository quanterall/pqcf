%% pq_compton: the back-scattered photon beam. The norm, the endpoint and the physical Stokes parameters are theorems
%% in examples/lean/certificates/light_by_light.lean; here the floating-point code is held to them.
-module(pq_compton_tests).
-include_lib("eunit/include/eunit.hrl").

simpson(F, A, B, N) ->
    H = (B - A) / N,
    H / 3 * lists:sum([case K of 0 -> 1; N -> 1; _ when K rem 2 =:= 1 -> 4; _ -> 2 end * F(A + K * H) || K <- lists:seq(0, N)]).

beams() ->
    [pq_compton:beam(P#{x0 => X0}) || X0 <- [0.01, 0.0499, 0.0501, 0.5, 4.83, 19.32],
                                      P <- [#{}, #{pe => 0.8, pg => -1}, #{pe => 0.8, pg => 1}, #{pt => 1}]].

norm_test() ->
    [?assert(abs(simpson(fun(X) -> element(1, pq_compton:spectrum(B, X)) end, 0.0, pq_compton:x_max(B), 4000) - 1) < 1.0e-8)
     || B <- beams()].

x0_test() ->
    % the laser of arXiv:2507.06791 on a 250 GeV beam: x0 = 4.83, just above the pair threshold 2 + 2 sqrt 2
    B = #{x0 := X0} = pq_compton:beam(#{energy => 250, laser => 1.26120984, electron_mass => 0.51099907}),
    ?assert(abs(X0 - 4.83) < 1.0e-8),
    ?assert(pq_compton:pair_threshold(B)),
    ?assertNot(pq_compton:pair_threshold(pq_compton:beam(#{x0 => 4.8}))).

physical_test() ->
    [begin
         Xm = pq_compton:x_max(B),
         [begin
              {N, C, L} = pq_compton:spectrum(B, Xm * K / 200),
              ?assert(N > 0),
              ?assert(C * C + L * L =< N * N * (1 + 1.0e-12))
          end || K <- lists:seq(0, 200)]
     end || B <- beams()].

endpoint_test() ->
    % the hardest photon has the opposite helicity to the laser's, whatever the electrons' polarisation
    [begin
         B = pq_compton:beam(#{x0 => 4.83, pe => Pe, pg => Pg}),
         {N, C, _} = pq_compton:spectrum(B, pq_compton:x_max(B) * (1 - 1.0e-13)),
         ?assert(abs(C / N + Pg) < 1.0e-9)
     end || Pg <- [1, -1], Pe <- [0, 0.8]].

outside_test() ->
    B = pq_compton:beam(#{x0 => 4.83}),
    ?assertEqual({0.0, 0.0, 0.0}, pq_compton:spectrum(B, 0.83)),
    ?assertEqual({0.0, 0.0, 0.0}, pq_compton:spectrum(B, -0.1)).

refused_test() ->
    ?assertError({pq_compton, {x0, _}}, pq_compton:beam(#{x0 => 0})),
    ?assertError({pq_compton, {polarisation, _, _, _}}, pq_compton:beam(#{x0 => 1, pg => 1, pt => 0.5})).

tabulated_test() ->
    T = pq_compton:tabulated([{1.0, 0.5, 0.0}, {3.0, -1.0, 1.0}, {2.0, 2.0, 0.0}, {0, 0, 0}], #{phi => 1}),
    ?assertEqual(0.75, pq_compton:x_max(T)),
    ?assertEqual({1.0, 0.5, 0.0}, pq_compton:spectrum(T, 0.05)),
    ?assertEqual({3.0, -1.0, 1.0}, pq_compton:spectrum(T, 0.375)),
    ?assertEqual({2.0, -0.25, 0.5}, pq_compton:spectrum(T, 0.25)),
    ?assertEqual({0.0, 0.0, 0.0}, pq_compton:spectrum(T, 0.76)),
    ?assertError({pq_compton, table}, pq_compton:tabulated([{1.0, 1.1, 0.0}, {1.0, 0.0, 0.0}], #{})),
    ?assertError({pq_compton, table}, pq_compton:tabulated([{0, 0, 0}, {0, 0, 0}], #{})).
