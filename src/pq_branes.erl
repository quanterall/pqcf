%% Brane actions and probes (plan "brane theory and M-theory", BR5): the pullback of a background to a worldvolume,
%% the Nambu-Goto / Dirac-Born-Infeld Lagrangian sqrt|det(P[g])|, and its equations for profiles of one worldvolume
%% coordinate, exactly over pq_radfun.
%%
%% An embedding is a map from the background's coordinates to expressions in the worldvolume coordinates, the profile
%% fields (symbols) and the parameters; a field's derivative with respect to the profile coordinate is a symbol of its
%% own (a jet variable: z and zp for z(x), z'(x)).
%%   induced/5      h_ab = g_mn(X) d_a X^m d_b X^n, d_a = the partial derivative plus, for the profile coordinate,
%%                  the chain rule through the fields (d_x = partial_x + sum_f f' partial_f)
%%   lagrangian/5   sqrt|det h| (the Nambu-Goto or DBI density without the tension)
%%   euler_lagrange/5, first_integral/3, quadratic/5  for a Lagrangian L(x, f, f'): the equation
%%                  dL/df - D_x dL/df' (D_x = d_x + f' d_f + f'' d_f'), the conserved f' dL/df' - L when L has no x,
%%                  and the second-order expansion about a background f = f0(x)
%% Expressions in and out are pq_symbolic's (canonical); internally pq_radfun over the variables they contain. A
%% Lorentzian worldvolume makes |det h| = -det h, whose radicand's sign no rule can guess from the polynomial alone:
%% set a physical point first, pq_radfun:set_point(#{Var => Value}), where every radicand is positive.
-module(pq_branes).
-export([induced/5, lagrangian/5, euler_lagrange/5, first_integral/3, quadratic/5]).

%% Embedding: #{Coord => Expr}; World: the worldvolume coordinates; Profile: {X, [{Field, Derivative}]} (the profile
%% coordinate and its fields' derivative symbols), or a list of them, one per worldvolume coordinate the fields depend
%% on (z_x along x, z_t along t)
induced(Metric, Coords, Embedding, World, Profile) ->
    {Vars, Rd, _} = ctx([Metric, maps:values(Embedding)], World, Profile),
    Xs = [maps:get(C, Embedding) || C <- Coords],
    % g_mn at the embedding
    Subs = maps:from_list([{C, E} || {C, E} <- lists:zip(Coords, Xs)]),
    G = [[Rd(subs(E, Subs)) || E <- Row] || Row <- Metric],
    Dx = fun(F, W) -> total(F, W, Vars, Profile) end,
    J = [[Dx(Rd(X), W) || X <- Xs] || W <- World],          % J_a^m = d_a X^m
    N = length(Coords),
    H = [[lists:foldl(fun({M, Nn}, Acc) ->
                              pq_radfun:add(Acc, pq_radfun:mul(lists:nth(Nn, lists:nth(M, G)),
                                                               pq_radfun:mul(lists:nth(M, Ja), lists:nth(Nn, Jb))))
                      end, #{}, [{M, Nn} || M <- lists:seq(1, N), Nn <- lists:seq(1, N)])
          || Jb <- J] || Ja <- J],
    [[pq_radfun:to_ast(E, Vars) || E <- Row] || Row <- H].

lagrangian(Metric, Coords, Embedding, World, Profile) ->
    H = induced(Metric, Coords, Embedding, World, Profile),
    {Vars, Rd, _} = ctx([H], World, Profile),
    Det = det([[Rd(E) || E <- Row] || Row <- H]),
    Abs = case catch pq_radfun:pow(Det, {1, 2}) of
              {radfun, root_of_a_negative_constant} -> pq_radfun:neg(Det);
              _ -> Det
          end,
    pq_radfun:to_ast(pq_radfun:pow(Abs, {1, 2}), Vars).

%% dL/df - D_x (dL/df'), D_x = d_x + f' d_f + f'' d_f'
euler_lagrange(L, X, F, Fp, Fpp) ->
    Vars = lists:usort([X, F, Fp, Fpp | pq_symbolic:free_symbols(L)]),
    Rd = rd(Vars),
    Ix = fun(V) -> index(V, Vars) end,
    Lr = Rd(L),
    P = pq_radfun:deriv(Lr, Ix(Fp)),
    Dp = lists:foldl(fun(A, Acc) -> pq_radfun:add(Acc, A) end, pq_radfun:deriv(P, Ix(X)),
                     [pq_radfun:mul(Rd({sym, Fp}), pq_radfun:deriv(P, Ix(F))),
                      pq_radfun:mul(Rd({sym, Fpp}), pq_radfun:deriv(P, Ix(Fp)))]),
    pq_radfun:to_ast(pq_radfun:sub(pq_radfun:deriv(Lr, Ix(F)), Dp), Vars).

%% f' dL/df' - L
first_integral(L, F, Fp) ->
    Vars = lists:usort([F, Fp | pq_symbolic:free_symbols(L)]),
    Rd = rd(Vars),
    Lr = Rd(L),
    pq_radfun:to_ast(pq_radfun:sub(pq_radfun:mul(Rd({sym, Fp}), pq_radfun:deriv(Lr, index(Fp, Vars))), Lr), Vars).

%% the second-order expansion of L(x, f, f', g') about f = F0 (an expression of x), f' = F0': the coefficients of
%% (1/2) [A d^2 + 2 B d d' + C d'^2] for d = delta f, as #{ff => A, ffp => B, fpfp => C}, plus any extra jet
%% variables of the fluctuation (Others: [{Sym, Value at the background}]), e.g. the derivative along another
%% worldvolume direction, whose second derivatives are returned as #{{Sym, Sym} => ..}
quadratic(L, X, {F, Fp}, F0, Others) ->
    Vars = lists:usort([X, F, Fp | [S || {S, _} <- Others] ++ pq_symbolic:free_symbols(L) ++ pq_symbolic:free_symbols(F0)]),
    Rd = rd(Vars),
    Ix = fun(V) -> index(V, Vars) end,
    Lr = Rd(L),
    D2 = fun(A, B) -> pq_radfun:deriv(pq_radfun:deriv(Lr, Ix(A)), Ix(B)) end,
    % the background: f -> F0(x), f' -> F0'(x), the other jets at their values
    F0p = pq_radfun:to_ast(pq_radfun:deriv(Rd(F0), Ix(X)), Vars),
    Bg = maps:from_list([{F, F0}, {Fp, F0p} | Others]),
    % at the background, renormalised (sqrt((rho^2 + m^2)^2) = rho^2 + m^2)
    At = fun(R) ->
                 {ok, E} = pq_symbolic:subs(pq_radfun:to_ast(R, Vars), Bg),
                 V2 = lists:usort(pq_symbolic:free_symbols(E)),
                 pq_radfun:to_ast((rd(V2))(E), V2)
         end,
    Jets = [F, Fp | [S || {S, _} <- Others]],
    maps:from_list([{{A, B}, At(D2(A, B))} || A <- Jets, B <- Jets, index(A, Jets) =< index(B, Jets)]).

%%% Helpers

ctx(Exprs, World, {_, _} = Profile) -> ctx(Exprs, World, [Profile]);
ctx(Exprs, World, Profiles) ->
    Syms = lists:usort(lists:append([pq_symbolic:free_symbols(E) || E <- flat(Exprs)]) ++ World ++
                       lists:append([[X | lists:append([[F, Fp] || {F, Fp} <- Fields])] || {X, Fields} <- Profiles])),
    {Syms, rd(Syms), Profiles}.

flat(L) when is_list(L) -> lists:append([flat(X) || X <- L]);
flat(X) -> [X].

rd(Vars) -> fun(E) -> {ok, C} = pq_symbolic:canonicalise(E), pq_radfun:from_ast(C, Vars) end.

subs(E, Map) -> {ok, S} = pq_symbolic:subs(E, Map), S.

%% d_W: the partial derivative, plus the chain rule through the fields' derivatives along W
total(F, W, Vars, {_, _} = Profile) -> total(F, W, Vars, [Profile]);
total(F, W, Vars, Profiles) ->
    Base = pq_radfun:deriv(F, index(W, Vars)),
    case lists:keyfind(W, 1, Profiles) of
        false -> Base;
        {W, Fields} ->
            lists:foldl(fun({Fd, Fdp}, Acc) ->
                                {ok, Cp} = pq_symbolic:canonicalise({sym, Fdp}),
                                pq_radfun:add(Acc, pq_radfun:mul(pq_radfun:from_ast(Cp, Vars), pq_radfun:deriv(F, index(Fd, Vars))))
                        end, Base, Fields)
    end.

index(X, L) -> length(lists:takewhile(fun(Y) -> Y =/= X end, L)) + 1.

%% the determinant by elimination on single-radical pivots (pq_radfun divides only by those)
det(Rows) ->
    case lists:splitwith(fun(R) -> map_size(hd(R)) =/= 1 end, Rows) of
        {_, []} ->
            lists:all(fun(R) -> map_size(hd(R)) =:= 0 end, Rows) andalso throw({branes, degenerate_induced_metric}),
            throw({radfun, division_by_radical_sum});
        {Pre, [[P | PivRest] | Post]} ->
            Sign = case length(Pre) rem 2 of 0 -> 1; 1 -> -1 end,
            Inv = pq_radfun:inv(P),
            Red = [begin [F | Rest] = R, F2 = pq_radfun:mul(F, Inv), [pq_radfun:sub(X, pq_radfun:mul(F2, Y)) || {X, Y} <- lists:zip(Rest, PivRest)] end
                   || R <- Pre ++ Post],
            Pd = pq_radfun:mul(P, case Red of [] -> one_like(P); _ -> det(Red) end),
            case Sign of 1 -> Pd; -1 -> pq_radfun:neg(Pd) end
    end.

one_like(P) -> [{_, {_, D}} | _] = maps:to_list(P), pq_radfun:one(length(hd(maps:keys(D)))).
