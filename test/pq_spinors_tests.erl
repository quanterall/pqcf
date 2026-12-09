%% pq_spinors (plan "brane theory and M-theory", BR2): frames, the spin connection, and the supersymmetry of
%% eleven-dimensional backgrounds.
%%   - [nabla_mu, nabla_nu] = (1/4) R_(mu nu ab) Γ^ab exactly (frames and spin connection against pq_geometry's Riemann);
%%   - AdS4 x S7 and AdS7 x S4: the supercovariant connection is flat, 32 supersymmetries (Freund-Rubin);
%%   - the M2-brane: eps = H^(-1/6) eta, Γ^(t y1 y2) eta = -eta, eta parallel in flat space: 16; the M5-brane:
%%     H^(-1/12), Γ^(t y1 .. y5): 16 (Duff, Stelle; Güven; K. S. Stelle, arXiv:hep-th/9803116,
%%     https://arxiv.org/abs/hep-th/9803116, section 2). The other sign, or another power of H, is not Killing.
%%   - type IIB: AdS5 x S5 is maximally supersymmetric only for negative chirality and |c| = 1/1920 = 1/(16 5!) in
%%     D_mu = nabla_mu + c i F̸ Γ_mu (this fixes c for pq_sugra's normalisation); then the D3-brane, independently:
%%     eps = H^(-1/8) eta, (1 - i Γ^(t x1 x2 x3)) eta = 0 up to the sign: 16 (Horowitz, Strominger; Stelle);
%%   - an M2-brane inside an M5-brane, sharing a string (H2 and H5 harmonic in the four overall transverse
%%     directions, the harmonic function rule: G. Papadopoulos, P. K. Townsend, Phys. Lett. B 380 (1996) 273,
%%     arXiv:hep-th/9603087, https://arxiv.org/abs/hep-th/9603087; A. A. Tseytlin, Nucl. Phys. B 475 (1996) 149,
%%     arXiv:hep-th/9604035, https://arxiv.org/abs/hep-th/9604035) solves the equations, and with both projectors
%%     preserves 8 (1/4), for one choice of their signs per sign of the fluxes.
-module(pq_spinors_tests).
-include_lib("eunit/include/eunit.hrl").

-define(K, {sym, k}).
-define(R, {sym, r}).
-define(L, {sym, l}).
-define(Z, {sym, z}).

q(A, B) -> {rat, A, B}.
s(X) -> {add, [1, {mul, [-1, {pow, {sym, X}, 2}]}]}.

nabla_test_() ->
    {timeout, 600, fun() ->
        {X4, E4, _} = pq_sugra:sphere(4, {pow, ?L, 2}, "a"),
        ?assertEqual({ok, []}, pq_spinors:nabla_curvature(pq_sugra:diag(E4), X4, #{})),
        {M5, C5, _, _} = m5(),
        ?assertEqual({ok, []}, pq_spinors:nabla_curvature(M5, C5, #{}))
    end}.

m2() ->
    H = {add, [1, {mul, [?K, {pow, ?R, -6}]}]},
    {X7, E7, _} = pq_sugra:sphere(7, {mul, [{pow, ?R, 2}, {pow, H, q(1, 3)}]}, "a"),
    {_, F7, _} = pq_sugra:sphere(7, {pow, ?R, 2}, "a"),
    B = {pow, H, q(-2, 3)},
    {pq_sugra:diag([{mul, [-1, B]}, B, B, {pow, H, q(1, 3)} | E7]), [t, y1, y2, r | X7],
     #{g4 => #{[t, y1, y2, r] => {mul, [6, ?K, {pow, ?R, -7}, {pow, H, -2}]}}}, pq_sugra:diag([-1, 1, 1, 1 | F7]), H}.

m5() ->
    H = {add, [1, {mul, [?K, {pow, ?R, -3}]}]},
    {X4, E4, _} = pq_sugra:sphere(4, {mul, [{pow, ?R, 2}, {pow, H, q(2, 3)}]}, "a"),
    {_, F4, _} = pq_sugra:sphere(4, {pow, ?R, 2}, "a"),
    A = {pow, H, q(-1, 3)},
    {pq_sugra:diag([{mul, [-1, A]}, A, A, A, A, A, {pow, H, q(2, 3)} | E4]), [t, y1, y2, y3, y4, y5, r | X4],
     #{g4 => #{X4 => {mul, [3, ?K, s(a1), {pow, s(a2), q(1, 2)}]}}}, {pq_sugra:diag([-1, 1, 1, 1, 1, 1, 1 | F4]), H}}.

m2_test_() ->
    {timeout, 600, fun() ->
        {G, C, F, Flat, H} = m2(),
        Run = fun(Sign, Power) ->
                      {ok, R} = pq_spinors:killing(eleven, G, C, F, #{f => {pow, H, Power}, projectors => [{Sign, [t, y1, y2]}],
                                                                       parallel_in => Flat}),
                      R
              end,
        ?assertMatch(#{residual := [], supersymmetries := 16}, Run(-1, q(-1, 6))),
        ?assertMatch(#{residual := [_ | _]}, Run(1, q(-1, 6))),
        ?assertMatch(#{residual := [{r, _}]}, Run(-1, q(-1, 4))),
        % half-BPS, not maximal: the supercovariant curvature does not vanish
        {ok, I} = pq_spinors:integrability(eleven, G, C, F),
        ?assert(length(I) > 0)
    end}.

m5_test_() ->
    {timeout, 600, fun() ->
        {G, C, F, {Flat, H}} = m5(),
        Run = fun(Sign) ->
                      {ok, R} = pq_spinors:killing(eleven, G, C, F, #{f => {pow, H, q(-1, 12)},
                                                                       projectors => [{Sign, [t, y1, y2, y3, y4, y5]}], parallel_in => Flat}),
                      R
              end,
        ?assertMatch(#{residual := [], supersymmetries := 16}, Run(-1)),
        ?assertMatch(#{residual := [_ | _]}, Run(1))
    end}.

maximal_test_() ->
    {timeout, 600, fun() ->
        {X7, E7, _} = pq_sugra:sphere(7, {pow, ?L, 2}, "a"),
        A = {mul, [q(1, 4), {pow, ?L, 2}, {pow, ?Z, -2}]},
        Ads4 = fun(Coef) -> pq_spinors:integrability(eleven, pq_sugra:diag([{mul, [-1, A]}, A, A, A | E7]), [t, x, y, z | X7],
                                                     #{g4 => #{[t, x, y, z] => {mul, [Coef, {pow, ?L, 3}, {pow, ?Z, -4}]}}}) end,
        ?assertEqual({ok, []}, Ads4(q(3, 8))),
        {ok, Bad} = Ads4(q(1, 2)),
        ?assert(length(Bad) > 0),
        {X4, E4, _} = pq_sugra:sphere(4, {pow, ?L, 2}, "a"),
        A7 = {mul, [4, {pow, ?L, 2}, {pow, ?Z, -2}]},
        ?assertEqual({ok, []}, pq_spinors:integrability(eleven, pq_sugra:diag([{mul, [-1, A7]}, A7, A7, A7, A7, A7, A7 | E4]),
                                                        [t, y1, y2, y3, y4, y5, z | X4],
                                                        #{g4 => #{X4 => {mul, [3, {pow, ?L, 3}, s(a1), {pow, s(a2), q(1, 2)}]}}}))
    end}.

ads5_s5() ->
    {Xs, Es, D} = pq_sugra:sphere(5, {pow, ?L, 2}, "a"),
    A = {mul, [{pow, ?L, 2}, {pow, ?Z, -2}]},
    {pq_sugra:diag([{mul, [-1, A]}, A, A, A, A | Es]), [t, x1, x2, x3, z | Xs],
     #{f5 => #{[t, x1, x2, x3, z] => {mul, [4, {pow, ?L, 4}, {pow, ?Z, -5}]}, Xs => {mul, [-1, 4, {pow, ?L, -1}, D]}}}}.

iib_test_() ->
    {timeout, 600, fun() ->
        {G, C, F} = ads5_s5(),
        Run = fun(Ch, Cf) -> {ok, R} = pq_spinors:integrability(iib_f5, G, C, F, #{chirality => Ch, f5_coefficient => Cf}), length(R) end,
        ?assertEqual(0, Run(-1, {1, 1920})),
        ?assertEqual(0, Run(-1, {-1, 1920})),
        [?assert(Run(Ch, Cf) > 0) || {Ch, Cf} <- [{1, {1, 1920}}, {-1, {1, 960}}, {-1, {1, 480}}]],
        % the D3-brane
        H = {add, [1, {mul, [?K, {pow, ?R, -4}]}]},
        {Xs, Es, _} = pq_sugra:sphere(5, {mul, [{pow, ?R, 2}, {pow, H, q(1, 2)}]}, "a"),
        {_, Fs, _} = pq_sugra:sphere(5, {pow, ?R, 2}, "a"),
        {_, _, U} = pq_sugra:sphere(5, 1, "a"),
        B = {pow, H, q(-1, 2)},
        D3 = pq_sugra:diag([{mul, [-1, B]}, B, B, B, {pow, H, q(1, 2)} | Es]), C3 = [t, x1, x2, x3, r | Xs],
        F3 = #{f5 => #{[t, x1, x2, x3, r] => {mul, [4, ?K, {pow, ?R, -5}, {pow, H, -2}]}, Xs => {mul, [-4, ?K, U]}}},
        K = fun(Power, Sign) ->
                    {ok, R} = pq_spinors:killing(iib_f5, D3, C3, F3, #{f => {pow, H, Power}, chirality => -1,
                                                                        projectors => [{i, Sign, [t, x1, x2, x3]}],
                                                                        parallel_in => pq_sugra:diag([-1, 1, 1, 1, 1 | Fs])}),
                    R
            end,
        ?assertMatch(#{residual := [], supersymmetries := 16}, K(q(-1, 8), -1)),
        ?assertMatch(#{residual := [_ | _]}, K(q(-1, 8), 1)),
        ?assertMatch(#{residual := [{r, _}]}, K(q(-1, 4), -1))
    end}.

intersection_test_() ->
    {timeout, 600, fun() ->
        H2 = {add, [1, {mul, [{sym, k2}, {pow, ?R, -2}]}]},
        H5 = {add, [1, {mul, [{sym, k5}, {pow, ?R, -2}]}]},
        P = fun(Ea, Eb) -> {mul, [{pow, H2, Ea}, {pow, H5, Eb}]} end,
        W = P(q(-2, 3), q(-1, 3)), V = P(q(1, 3), q(-1, 3)),
        {X3, E3, _} = pq_sugra:sphere(3, {mul, [{pow, ?R, 2}, P(q(1, 3), q(2, 3))]}, "a"),
        {_, F3, _} = pq_sugra:sphere(3, {pow, ?R, 2}, "a"),
        {_, _, U3} = pq_sugra:sphere(3, 1, "a"),
        G = pq_sugra:diag([{mul, [-1, W]}, W, P(q(-2, 3), q(2, 3)), V, V, V, V, P(q(1, 3), q(2, 3)) | E3]),
        C = [t, x1, x2, x3, x4, x5, x6, r | X3],
        % G4 = d(H2^-1) ^ dt ^ dx1 ^ dx2 + dx2 ^ *_4 dH5
        Flux = fun(S5) -> #{g4 => #{[t, x1, x2, r] => {mul, [2, {sym, k2}, {pow, ?R, -3}, {pow, H2, -2}]},
                                    [x2 | X3] => {mul, [S5, 2, {sym, k5}, U3]}}} end,
        {ok, Eqs} = pq_sugra:check(eleven, G, C, Flux(1), #{}),
        ?assert(lists:all(fun(L) -> L =:= [] end, maps:values(Eqs))),
        K = fun(S5, A2, A5) ->
                    {ok, R} = pq_spinors:killing(eleven, G, C, Flux(S5), #{f => P(q(-1, 6), q(-1, 12)),
                                                                           projectors => [{A2, [t, x1, x2]}, {A5, [t, x1, x3, x4, x5, x6]}],
                                                                           parallel_in => pq_sugra:diag([-1, 1, 1, 1, 1, 1, 1, 1 | F3])}),
                    R
            end,
        Good = [{S5, A2, A5} || S5 <- [1, -1], A2 <- [1, -1], A5 <- [1, -1], maps:get(residual, K(S5, A2, A5)) =:= []],
        ?assertEqual([{1, -1, 1}, {-1, -1, -1}], Good),
        ?assertMatch(#{supersymmetries := 8}, K(1, -1, 1))
    end}.
