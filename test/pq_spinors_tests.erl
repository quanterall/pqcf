%% pq_spinors (plan "brane theory and M-theory", BR2): frames, the spin connection, and the supersymmetry of
%% eleven-dimensional backgrounds.
%%   - [nabla_mu, nabla_nu] = (1/4) R_(mu nu ab) Γ^ab exactly (frames and spin connection against pq_geometry's Riemann);
%%   - AdS4 x S7 and AdS7 x S4: the supercovariant connection is flat, 32 supersymmetries (Freund-Rubin);
%%   - the M2-brane: eps = H^(-1/6) eta, Γ^(t y1 y2) eta = -eta, eta parallel in flat space: 16; the M5-brane:
%%     H^(-1/12), Γ^(t y1 .. y5): 16 (Duff, Stelle; Güven; K. S. Stelle, arXiv:hep-th/9803116,
%%     https://arxiv.org/abs/hep-th/9803116, section 2). The other sign, or another power of H, is not Killing.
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
