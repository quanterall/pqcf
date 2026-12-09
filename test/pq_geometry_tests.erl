%% pq_geometry (decision record SY2, phase 4): curvature of the backgrounds of holographic QCD and of Schwarzschild.
-module(pq_geometry_tests).
-include_lib("eunit/include/eunit.hrl").

-define(L, {sym, l}).

eq(A, B) -> pq_symbolic:equiv(A, B, #{}) =:= {ok, true}.

diag(Ds) ->
    N = length(Ds),
    [[case I of J -> lists:nth(I, Ds); _ -> 0 end || J <- lists:seq(1, N)] || I <- lists:seq(1, N)].

%% AdS_5 in Poincare coordinates: ds^2 = (L^2/z^2)(-dt^2 + dx^2 + dy^2 + dw^2 + dz^2): R = -20/L^2,
%% R_ab = -(4/L^2) g_ab, Weyl = 0, Kretschmann = 40/L^4
ads5_test_() ->
    {timeout, 300, fun() ->
        Z = {sym, z},
        F = {mul, [{pow, ?L, 2}, {pow, Z, -2}]},
        G = diag([{mul, [-1, F]}, F, F, F, F]),
        {ok, #{scalar := R, ricci := Ric, weyl_zero := W, kretschmann := K}} = pq_geometry:curvature(G, [t, x, y, w, z]),
        ?assert(eq(R, {mul, [-20, {pow, ?L, -2}]})),
        [?assert(eq(lists:nth(J, lists:nth(I, Ric)), {mul, [-4, {pow, ?L, -2}, lists:nth(J, lists:nth(I, G))]}))
         || I <- lists:seq(1, 5), J <- lists:seq(1, 5)],
        ?assert(W),
        ?assert(eq(K, {mul, [40, {pow, ?L, -4}]}))
    end}.

%% the AdS_5 black brane, f = 1 - z^4/z_h^4: G_ab + Lambda g_ab = 0 with Lambda = -6/L^2; R = -20/L^2 still; the
%% Hawking temperature |f'(z_h)| / (4 pi) = 1 / (pi z_h)
black_brane_test_() ->
    {timeout, 300, fun() ->
        Z = {sym, z}, Zh = {sym, zh},
        Fz = {add, [1, {mul, [-1, {pow, Z, 4}, {pow, Zh, -4}]}]},
        A = {mul, [{pow, ?L, 2}, {pow, Z, -2}]},
        G = diag([{mul, [-1, A, Fz]}, A, A, A, {mul, [A, {pow, Fz, -1}]}]),
        {ok, #{einstein := Ein, scalar := R, weyl_zero := W}} = pq_geometry:curvature(G, [t, x, y, w, z]),
        Lambda = {mul, [-6, {pow, ?L, -2}]},
        [?assert(eq({add, [lists:nth(J, lists:nth(I, Ein)), {mul, [Lambda, lists:nth(J, lists:nth(I, G))]}]}, 0))
         || I <- lists:seq(1, 5), J <- lists:seq(1, 5)],
        ?assert(eq(R, {mul, [-20, {pow, ?L, -2}]})),
        ?assertNot(W),
        {ok, Df} = pq_symbolic:differentiate(Fz, z),
        {ok, DfH} = pq_symbolic:subs(Df, #{z => Zh}),
        T = {mul, [-1, DfH, {rat, 1, 4}, {pow, {const, pi}, -1}]},
        ?assert(eq(T, {mul, [{pow, {const, pi}, -1}, {pow, Zh, -1}]}))
    end}.

%% Schwarzschild with x = cos theta: Ricci flat, Kretschmann = 48 M^2 / r^6
schwarzschild_test_() ->
    {timeout, 300, fun() ->
        R = {sym, r}, X = {sym, x}, M = {sym, m},
        F = {add, [1, {mul, [-2, M, {pow, R, -1}]}]},
        G = diag([{mul, [-1, F]}, {pow, F, -1},
                  {mul, [{pow, R, 2}, {pow, {add, [1, {mul, [-1, {pow, X, 2}]}]}, -1}]},
                  {mul, [{pow, R, 2}, {add, [1, {mul, [-1, {pow, X, 2}]}]}]}]),
        {ok, #{ricci := Ric, kretschmann := K}} = pq_geometry:curvature(G, [t, r, x, phi]),
        ?assert(lists:all(fun(E) -> eq(E, 0) end, lists:append(Ric))),
        ?assert(eq(K, {mul, [48, {pow, M, 2}, {pow, R, -6}]}))
    end}.

%%% Metrics with radicals (plan "brane theory and M-theory", BR1) against SymPy 1.14 (test/oracle/gt_radical_geometry.py,
%%% test/fixtures/gt_radical_geometry.json): every Ricci component and the scalar at the fixture's point, 30 digits

radical_fixture() ->
    Dir = filename:dirname(code:which(?MODULE)),
    Paths = [filename:join([Dir, "..", "test", "fixtures", "gt_radical_geometry.json"]),
             filename:join([Dir, "..", "..", "..", "..", "test", "fixtures", "gt_radical_geometry.json"]),
             "test/fixtures/gt_radical_geometry.json"],
    [P | _] = [P || P <- Paths, filelib:is_regular(P)],
    {ok, B} = file:read_file(P),
    json:decode(B).

radical_metric(<<"brane4">>) ->
    H = {add, [1, {mul, [{sym, k}, {pow, {sym, r}, -2}]}]},
    Hp = {pow, H, {rat, 1, 2}}, S = {add, [1, {mul, [-1, {pow, {sym, x}, 2}]}]},
    {diag([{mul, [-1, {pow, H, {rat, -1, 2}}]}, Hp, {mul, [Hp, {pow, {sym, r}, 2}, {pow, S, -1}]}, {mul, [Hp, {pow, {sym, r}, 2}, S]}]),
     [t, r, x, ph]};
radical_metric(<<"cube_roots">>) ->
    H = {add, [1, {mul, [{sym, k}, {pow, {sym, r}, -6}]}]},
    A = {pow, H, {rat, -2, 3}}, B = {pow, H, {rat, 1, 3}},
    {diag([{mul, [-1, A]}, A, B, {mul, [B, {pow, {sym, r}, 2}]}]), [t, y, r, ph]};
radical_metric(<<"sqrt_sphere">>) ->
    S = {add, [1, {mul, [-1, {pow, {sym, x}, 2}]}]},
    {diag([1, {mul, [{pow, {sym, r}, 2}, {pow, S, {rat, 1, 2}}]}, {mul, [{pow, {sym, r}, 2}, {pow, S, {rat, 3, 2}}]}]), [r, x, ph]};
radical_metric(<<"off_diagonal">>) ->
    H = {add, [1, {mul, [{sym, k}, {pow, {sym, r}, -2}]}]},
    B = {pow, H, {rat, 1, 3}},
    W = {mul, [{sym, a}, {sym, r}, B]},
    {[[{mul, [-1, B]}, 0, W], [0, {pow, H, {rat, -2, 3}}, 0], [W, 0, {mul, [{pow, {sym, r}, 2}, B]}]], [t, r, ph]}.

radical_sympy_test_() ->
    #{<<"point">> := Pt, <<"cases">> := Cases} = radical_fixture(),
    Bind = maps:from_list([{binary_to_atom(K), {P, Q}} || K := [P, Q] <- Pt]),
    [{binary_to_list(Name), {timeout, 300, fun() ->
         {G, Coords} = radical_metric(Name),
         {ok, #{ricci := Ric, scalar := S}} = pq_geometry:curvature(G, Coords, #{what => [ricci, scalar]}),
         N = length(Coords),
         [close(lists:nth(J, lists:nth(I, Ric)), lists:nth(J, lists:nth(I, Want)), Bind) || I <- lists:seq(1, N), J <- lists:seq(1, N)],
         close(S, Scal, Bind)
     end}} || #{<<"name">> := Name, <<"ricci">> := Want, <<"scalar">> := Scal} <- Cases].

close(E, WantBin, Bind) ->
    {ok, Got} = pq_mp:evaluate(E, Bind, 30),
    P = 120,
    D = pq_mp:to_float(pq_mp:sub(pq_mp:from_string(Got, P), pq_mp:from_string(binary_to_list(WantBin), P), P)),
    ?assert(abs(D) < 1.0e-25).
