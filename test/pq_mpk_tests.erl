%% pq_mpk: the Rust kernel against pq_mp and pq_quad (kernel => erlang), and against known values.
-module(pq_mpk_tests).
-include_lib("eunit/include/eunit.hrl").

rel(A, B) -> case pq_mp:sub(A, B, 200) of {mp, 0, _} -> 0.0; D -> abs(pq_mp:to_float(pq_mp:divide(D, B, 64))) end.
both(T, Env, P) -> {pq_mpk:eval(T, Env, P, #{kernel => rust}), pq_mpk:eval(T, Env, P, #{kernel => erlang})}.
f(F, A) -> {f, F, A}.

%% every operation, at arguments small, large and near singular points, at three precisions
functions_test_() ->
    X = {v, x},
    Ts = [{T, V} || {T, Vs} <- [{f(exp, [X]), [{1, 3}, -20, {1, 1 bsl 80}, 300]}, {f(log, [X]), [{1, 3}, 7, 1.0e-200]},
                                {f(sin, [X]), [{1, 3}, 22, -1000000, {1, 1 bsl 70}]}, {f(cos, [X]), [{1, 3}, 11, -1000000]},
                                {f(atan, [X]), [{1, 3}, -1, 1, {-19, 10}, 1000000, {1, 1 bsl 70}, {-1, 1 bsl 600}]},
                                {f(tan, [X]), [{4, 3}, -9]}, {f(cot, [X]), [2]}, {f(sec, [X]), [2]}, {f(csc, [X]), [2]},
                                {f(sqrt, [X]), [2, {1, 7}, 0]}, {{'^', X, {-5, 2}}, [2, {1, 7}]}, {{'^', X, 7}, [-3, {1, 7}]}, {{'^', X, {1, 3}}, [2, {1, 7}, 0]},
                                {f('K', [X]), [{1, 3}, -5, {999, 1000}]}, {f('E', [X]), [{1, 3}, -5, 1]}, {f('Kc', [X]), [{1, 1 bsl 200}]}, {f('Ec', [X]), [{1, 1 bsl 200}]},
                                {f('Pi', [X, {2, 5}]), [{1, 3}, -100]}, {f('Pic', [X, {1, 1 bsl 60}]), [{1, 3}, -7]},
                                {f(hyp2f1, [{1, 2}, {-3, 2}, 1, X]), [{1, 3}, {-3, 4}, {19, 20}]},
                                {{'-', {'/', pi, X}, {neg, {'*', X, 0.375}}}, [3]}, {{'let', y, {'+', X, 1}, {'*', {v, y}, {v, y}}}, [{2, 3}]}], V <- Vs],
    [{timeout, 60, fun() ->
         {A, B} = both(T, #{x => V}, P),
         case B of {mp, 0, _} -> ?assertMatch({mp, 0, _}, A); _ -> ?assert(rel(A, B) < math:pow(2, 12 - P), {T, V, P, rel(A, B)}) end
     end} || {T, V} <- Ts, P <- [64, 200, 700]].

%% next to log's zero the kernel keeps P correct bits; pq_mp:log only the absolute accuracy, so it gets more bits here
log_near_one_test() ->
    X = {mp, (1 bsl 90) + 1, -90},
    ?assert(rel(pq_mpk:eval(f(log, [X]), #{}, 200, #{kernel => rust}), pq_mp:log(X, 500)) < math:pow(2, -196)).

%% known: int_0^1 dx/sqrt(x(1-x)) = pi; int_0^1 log x dx = -1; K(m) from its integral, m near 1, with a breakpoint; limits reversed
integrals_test_() ->
    X = {v, x}, Y = {'-', 1, X}, P = 150,
    Cases = [{{'/', 1, f(sqrt, [{'*', X, Y}])}, 0, 1, [{1, 3}], pq_mp:pi(P)}, {f(log, [X]), 0, 1, [], {mp, -1, 0}}, {f(log, [X]), 1, 0, [], {mp, 1, 0}},
             {{'/', 1, f(sqrt, [{'*', {'*', {'*', 4, X}, Y}, {'-', 1, {'*', {v, m}, X}}}])}, 0, 1, [{999, 1000}], pq_elliptic:ellipk({9999, 10000}, P)}],
    [{timeout, 60, fun() ->
         [?assert(rel(pq_mpk:integrate(T, x, #{m => {9999, 10000}}, Lo, Hi, Br, P, O), V) < 1.0e-44, {T, O})
          || O <- [#{kernel => rust}, #{kernel => rust, threads => 3}, #{kernel => erlang}]]
     end} || {T, Lo, Hi, Br, V} <- Cases].

threads_test() ->
    T = f(exp, [f(sin, [{v, x}])]),
    ?assertEqual(pq_mpk:integrate(T, x, #{}, 0, 3, [], 200, #{kernel => rust}), pq_mpk:integrate(T, x, #{}, 0, 3, [], 200, #{kernel => rust, threads => 4})).

errors_test() ->
    [begin
         ?assertError({pq_mpk, {domain, "log"}}, pq_mpk:eval(f(log, [-1]), #{}, 64, O)),
         ?assertError({pq_mpk, {domain, "sqrt"}}, pq_mpk:eval(f(sqrt, [-1]), #{}, 64, O)),
         ?assertError({pq_mpk, {domain, "divide"}}, pq_mpk:eval({'/', 1, 0}, #{}, 64, O)),
         ?assertError({pq_mpk, {domain, "elliptic"}}, pq_mpk:eval(f('K', [2]), #{}, 64, O)),
         ?assertError({pq_mpk, {domain, "hyp2f1"}}, pq_mpk:eval(f(hyp2f1, [1, 1, 2, 1]), #{}, 64, O)),
         ?assertError({pq_mpk, {unbound, y}}, pq_mpk:eval({v, y}, #{}, 64, O)),
         ?assertError({pq_mpk, no_convergence}, pq_mpk:integrate(f(sin, [{'*', 1000, {v, x}}]), x, #{}, 0, 1, [], 100, O#{max_level => 3}))
     end || O <- [#{kernel => rust}, #{kernel => erlang}]],
    C = pq_nif:cancel_token_new(), ok = pq_nif:cancel_token_set(C),
    ?assertError({pq_mpk, cancelled}, pq_mpk:integrate({v, x}, x, #{}, 0, 1, [], 100, #{kernel => rust, cancel => C})).
