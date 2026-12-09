%% Curvature of a metric given in components (decision record SY2, phase 4): the inverse metric, Christoffel
%% symbols, Riemann, Ricci, the scalar curvature, Einstein, Weyl and the Kretschmann scalar, in any dimension.
%%
%% The components are rational functions of the coordinates and the parameters with rational powers of polynomials
%% (H^(-2/3), sqrt(1 - x^2)), held in pq_radfun's normal form so that every cancellation is exact and every zero is
%% recognised; sin theta and cos theta are written in x = cos theta (sin theta = sqrt(1 - x^2)). Results come back as
%% canonical expressions. A radicand is taken positive at the point given (curvature/3) or by pq_radfun's default.
%%
%% Conventions: Gamma^a_bc = (1/2) g^ad (d_b g_dc + d_c g_db - d_d g_bc); R^a_bcd = d_c Gamma^a_db - d_d Gamma^a_cb
%% + Gamma^a_ce Gamma^e_db - Gamma^a_de Gamma^e_cb; R_bd = R^a_bad; R = g^bd R_bd (Misner, Thorne, Wheeler).
-module(pq_geometry).
-export([curvature/2, curvature/3, tensors/3]).

%% Metric: a list of rows of expressions; Coords: the coordinate symbols, in the metric's order. A map of canonical
%% expressions:
%%   inverse => rows; christoffel => #{{A, B, C} => Gamma^A_BC} (nonzero ones);
%%   riemann => #{{A, B, C, D} => R^A_BCD} (nonzero); ricci => rows; scalar => R; einstein => rows;
%%   weyl_zero => boolean() (all components of C^a_bcd vanish); kretschmann => R_abcd R^abcd
%% Indices count from 1.
-spec curvature([[term()]], [atom()]) -> {ok, map()} | {error, term()}.
curvature(Metric, Coords) -> curvature(Metric, Coords, #{}).

%% Opts: point => #{Var => rational} (where every radicand is positive, pq_radfun:set_point/2), what => [Key] (the
%% results wanted, default all: kretschmann and weyl_zero cost O(n^7) and O(n^4) checks, slow in eleven dimensions)
-spec curvature([[term()]], [atom()], map()) -> {ok, map()} | {error, term()}.
curvature(Metric, Coords, Opts) ->
    try
        T = tensors(Metric, Coords, Opts),
        #{g := G, inverse := Gi, christoffel := Gam, riemann := Riem, ricci := Ric, scalar := Scal, vars := Vars, n := N} = T,
        Ix = lists:seq(1, N),
        What = maps:get(what, Opts, [inverse, christoffel, riemann, ricci, scalar, einstein, weyl_zero, kretschmann]),
        W = fun(K) -> lists:member(K, What) end,
        R = fun(A, B, C, D) -> riemann(Riem, A, B, C, D) end,
        Out = fun(F) -> pq_radfun:to_ast(F, Vars) end,
        Rows = fun(M) -> [[Out(maps:get({I, J}, M)) || J <- Ix] || I <- Ix] end,
        Lows = fun() -> maps:from_list([{{A, B, C, D}, sum([mul(maps:get({A, E}, G), R(E, B, C, D)) || E <- Ix], one())}
                                        || A <- Ix, B <- Ix, C <- Ix, D <- Ix]) end,
        Res = [{inverse, fun() -> Rows(Gi) end},
               {christoffel, fun() -> maps:from_list([{K, Out(V)} || K := V <- Gam, not is_zero(V)]) end},
               {riemann, fun() -> maps:from_list([{K, Out(V)} || K := V <- Riem, not is_zero(V)]) end},
               {ricci, fun() -> Rows(Ric) end},
               {scalar, fun() -> Out(Scal) end},
               {einstein, fun() -> Rows(maps:from_list([{{B, D}, add(maps:get({B, D}, Ric), neg(mul(half(), mul(Scal, maps:get({B, D}, G)))))}
                                                        || B <- Ix, D <- Ix])) end},
               {weyl_zero, fun() -> weyl_zero(Lows(), G, Ric, Scal, N) end},
               % R_abcd = g_ae R^e_bcd, and R^abcd = g^bf g^cg g^dh R^a_fgh
               {kretschmann, fun() ->
                    Ls = Lows(),
                    Up = fun(A, B, C, D) ->
                                 sum([mul(mul(maps:get({B, F}, Gi), mul(maps:get({C, Gg}, Gi), maps:get({D, H}, Gi))), R(A, F, Gg, H))
                                      || F <- Ix, Gg <- Ix, H <- Ix], one())
                         end,
                    Out(sum([mul(maps:get({A, B, C, D}, Ls), Up(A, B, C, D)) || A <- Ix, B <- Ix, C <- Ix, D <- Ix], one()))
                end}],
        {ok, maps:from_list([{K, F()} || {K, F} <- Res, W(K)])}
    catch
        throw:{geometry, Why} -> {error, {symbolic_unsupported, #{geometry => Why}}};
        throw:{radfun, Why} -> {error, {symbolic_unsupported, #{geometry => Why}}};
        throw:{symbolic_unsupported, _} -> {error, {symbolic_unsupported, #{geometry => not_algebraic}}}
    after
        erase({?MODULE, vars}), erase({pq_radfun, point})
    end.

%% the curvature as pq_radfun elements, for other modules (pq_sugra): #{g, inverse, christoffel => #{{A,B,C} => ..},
%% riemann => #{{A,B,C,D} => R^A_BCD, C < D}, ricci, scalar, vars, coords, n}; the variables stay set for this
%% process until clear/0. Throws {geometry, Why} or {radfun, Why}.
-spec tensors([[term()]], [atom()], map()) -> map().
tensors(Metric, Coords, Opts) ->
    N = length(Coords),
    length(Metric) =:= N andalso lists:all(fun(R) -> length(R) =:= N end, Metric)
        orelse throw({geometry, bad_shape}),
    Vars = lists:usort(Coords ++ lists:append([pq_symbolic:free_symbols(E) || R <- Metric, E <- R]) ++ maps:get(extra_vars, Opts, [])),
    put({?MODULE, vars}, Vars),
    pq_radfun:set_point(maps:get(point, Opts, #{}), Vars),
    G = maps:from_list([{{I, J}, rf(E, Vars)} || {I, Row} <- lists:enumerate(Metric), {J, E} <- lists:enumerate(Row)]),
    Gi = inverse(G, N),
    Ix = lists:seq(1, N),
    Pos = maps:from_list([{C, index(C, Vars)} || C <- Coords]),
    Dx = fun(F, K) -> deriv(F, maps:get(lists:nth(K, Coords), Pos)) end,
    % d_c g_ab, once
    Dg = maps:from_list([{{A, B, C}, Dx(maps:get({A, B}, G), C)} || A <- Ix, B <- Ix, C <- Ix]),
    Gam = maps:from_list([{{A, B, C}, sum([mul(maps:get({A, D}, Gi),
                                               add(add(maps:get({D, C, B}, Dg), maps:get({D, B, C}, Dg)), neg(maps:get({B, C, D}, Dg))))
                                           || D <- Ix, not is_zero(maps:get({A, D}, Gi))], half())}
                          || A <- Ix, B <- Ix, C <- Ix]),
    Dgam = maps:from_list([{{A, B, C, D}, Dx(maps:get({A, B, C}, Gam), D)} || A <- Ix, B <- Ix, C <- Ix, D <- Ix]),
    Riem = maps:from_list([{{A, B, C, D},
                            add(add(maps:get({A, D, B, C}, Dgam), neg(maps:get({A, C, B, D}, Dgam))),
                                sum([add(mul(maps:get({A, C, E}, Gam), maps:get({E, D, B}, Gam)),
                                         neg(mul(maps:get({A, D, E}, Gam), maps:get({E, C, B}, Gam)))) || E <- Ix], one()))}
                           || A <- Ix, B <- Ix, C <- Ix, D <- Ix, C < D]),
    Ric = maps:from_list([{{B, D}, sum([riemann(Riem, A, B, A, D) || A <- Ix], one())} || B <- Ix, D <- Ix]),
    Scal = sum([mul(maps:get({B, D}, Gi), maps:get({B, D}, Ric)) || B <- Ix, D <- Ix], one()),
    #{g => G, inverse => Gi, christoffel => Gam, riemann => Riem, ricci => Ric, scalar => Scal, vars => Vars,
      coords => Coords, n => N, pos => Pos}.

riemann(Riem, A, B, C, D) when C < D -> maps:get({A, B, C, D}, Riem);
riemann(Riem, A, B, C, D) when C > D -> neg(maps:get({A, B, D, C}, Riem));
riemann(_, _, _, _, _) -> zero().

%% C_abcd = R_abcd - (g_ac R_bd - g_ad R_bc - g_bc R_ad + g_bd R_ac)/(n-2) + R (g_ac g_bd - g_ad g_bc)/((n-1)(n-2))
weyl_zero(_, _, _, _, N) when N < 4 -> true;
weyl_zero(Lows, G, Ric, Scal, N) ->
    Ix = lists:seq(1, N),
    K1 = q({1, N - 2}), K2 = q({1, (N - 1) * (N - 2)}),
    lists:all(fun({A, B, C, D}) ->
                      T1 = add(add(mul(g(G, {A, C}), g(Ric, {B, D})), neg(mul(g(G, {A, D}), g(Ric, {B, C})))),
                               add(neg(mul(g(G, {B, C}), g(Ric, {A, D}))), mul(g(G, {B, D}), g(Ric, {A, C})))),
                      T2 = add(mul(g(G, {A, C}), g(G, {B, D})), neg(mul(g(G, {A, D}), g(G, {B, C})))),
                      Cw = add(add(maps:get({A, B, C, D}, Lows), neg(mul(K1, T1))), mul(K2, mul(Scal, T2))),
                      is_zero(Cw)
              end, [{A, B, C, D} || A <- Ix, B <- Ix, C <- Ix, D <- Ix, A < B, C < D]).

g(M, K) -> maps:get(K, M).

%% the inverse by Gauss-Jordan elimination on exact rational functions
inverse(G, N) ->
    Ix = lists:seq(1, N),
    Aug = [[maps:get({I, J}, G) || J <- Ix] ++ [case I of J -> one(); _ -> zero() end || J <- Ix] || I <- Ix],
    Rows = gj(Aug, 1, N),
    maps:from_list([{{I, J}, lists:nth(N + J, lists:nth(I, Rows))} || I <- Ix, J <- Ix]).

gj(Rows, K, N) when K > N -> Rows;
gj(Rows, K, N) ->
    {Before, After} = lists:split(K - 1, Rows),
    % a pivot that can be divided by: a single radical monomial if there is one
    Single = fun(R) -> map_size(lists:nth(K, R)) =:= 1 end,
    After1 = case lists:splitwith(fun(R) -> not Single(R) end, After) of
                 {Pre, [P1 | Post]} -> [P1 | Pre ++ Post];
                 {_, []} -> After
             end,
    case lists:splitwith(fun(R) -> is_zero(lists:nth(K, R)) end, After1) of
        {_, []} -> throw({geometry, singular_metric});
        {Zs, [Piv | Rest]} ->
            Inv = inv(lists:nth(K, Piv)),
            PivN = [mul(Inv, E) || E <- Piv],
            Others = Before ++ Zs ++ Rest,
            Red = [begin F = lists:nth(K, R), [add(E, neg(mul(F, P))) || {E, P} <- lists:zip(R, PivN)] end || R <- Others],
            {B2, A2} = lists:split(K - 1, Red),
            gj(B2 ++ [PivN] ++ A2, K + 1, N)
    end.

%%% Arithmetic: pq_radfun elements over the fixed variable list (rational functions with radicals)

nv() -> length(get({?MODULE, vars})).
zero() -> #{}.
one() -> q({1, 1}).
half() -> q({1, 2}).
q(C) -> pq_radfun:const(C, nv()).

rf(E, Vars) ->
    {ok, C} = pq_symbolic:canonicalise(E),
    pq_radfun:from_ast(C, Vars).

add(A, B) -> pq_radfun:add(A, B).
mul(A, B) -> pq_radfun:mul(A, B).
neg(A) -> pq_radfun:neg(A).
inv(A) -> pq_radfun:inv(A).
is_zero(A) -> map_size(A) =:= 0.

sum(L, Factor) ->
    S = lists:foldl(fun(X, Acc) -> add(Acc, X) end, zero(), L),
    case Factor =:= one() of true -> S; false -> mul(Factor, S) end.

deriv(F, I) -> pq_radfun:deriv(F, I).

index(X, L) -> length(lists:takewhile(fun(Y) -> Y =/= X end, L)) + 1.
