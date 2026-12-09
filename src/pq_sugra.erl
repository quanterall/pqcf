%% Supergravity field equations as exact checks (plan "brane theory and M-theory", BR1): given a metric and its fluxes
%% in components, the residual of every equation, each component exactly zero for a solution. Over pq_radfun, so
%% brane metrics with H^(-2/3) and spheres in x = cos(theta) are exact.
%%
%% check(Theory, Metric, Coords, Fluxes, Opts) -> {ok, #{Equation => [{Indices, Residual}]}} (the nonzero residual
%% components, as expressions; all lists empty means the background solves the equations), or {error, Why}.
%%
%% eleven: eleven-dimensional supergravity, the bosonic fields g and G4 = dC3, Fluxes = #{g4 => Components}. With the
%%   action (1/2 kappa^2) int (R *1 - 1/2 G ^ *G - 1/6 C ^ G ^ G):
%%     einstein   R_MN - 1/12 (G_MPQR G_N^PQR - 1/12 g_MN G^2) = 0
%%     form       d*G + (s/2) G ^ G = 0, s = Opts cs_sign (default 1: the sign depends on the orientation convention)
%%     bianchi    dG = 0
%%   (E. Cremmer, B. Julia, J. Scherk, Phys. Lett. B 76 (1978) 409; K. S. Stelle, BPS branes in supergravity,
%%   arXiv:hep-th/9803116, https://arxiv.org/abs/hep-th/9803116, eqs. (2.1)-(2.4).)
%% iib_f5: type IIB with only the metric and the self-dual five-form (constant dilaton and axion, no three-forms),
%%   Fluxes = #{f5 => Components}:
%%     einstein   R_MN - 1/96 F_MPQRS F_N^PQRS = 0;  self_dual  F - *F = 0;  bianchi  dF = 0
%%   (J. H. Schwarz, Nucl. Phys. B 226 (1983) 269; the normalisation of J. Polchinski, String Theory II, (12.1.26)
%%   with F5 = (1 + *) F, as used for AdS5 x S5: F = (4/L) (vol(AdS5) + vol(S5)).)
%%
%% dilatonic: gravity, a dilaton and field strengths F_n each with its coupling e^(a phi), in D dimensions, Einstein
%%   frame, I = int sqrt(-g) (R - 1/2 (d phi)^2 - sum 1/(2 n!) e^(a phi) F_n^2) (no Chern-Simons terms: the
%%   single-charge branes). Fluxes = #{exp_phi => e^phi (an algebraic expression; default 1), forms => [{A, Components}]}:
%%     einstein   R_MN - 1/2 d_M phi d_N phi - sum 1/(2 (n-1)!) e^(a phi) (F_M.. F_N^.. - (n-1)/(n (D-2)) F^2 g_MN) = 0
%%     dilaton    box phi - sum a/(2 n!) e^(a phi) F^2 = 0
%%     form       d(e^(a phi) *F) = 0, for each form;  bianchi  dF = 0
%%   (Stelle, arXiv:hep-th/9803116, eqs. (2.1)-(2.4).) In ten dimensions the Ramond-Ramond F_n has a = (5 - n)/2 and
%%   the Neveu-Schwarz H_3 a = -1; in eleven, a = 0 and no dilaton give eleven-dimensional supergravity without its
%%   Chern-Simons term.
%%
%% Opts: point (pq_geometry:curvature/3). Components: #{[Coord] => expression}, the coordinates by name.
%%
%% Helpers for backgrounds: sphere/3, the round sphere S^n of radius^2 R2 in the coordinates x1 = cos(theta1), ..,
%% x(n-1) = cos(theta(n-1)) and an angle phi, every component rational; diag/1.
-module(pq_sugra).
-export([check/5, kk_reduce/4, sphere/3, diag/1, block_diag/1]).

check(Theory, Metric, Coords, Fluxes, Opts) ->
    try
        T = pq_geometry:tensors(Metric, Coords, Opts),
        Idx = maps:from_list(lists:zip(Coords, lists:seq(1, length(Coords)))),
        Form = fun(Comps) ->
                       pq_forms:from_components(maps:from_list([{[maps:get(C, Idx) || C <- K], E} || K := E <- Comps]), T)
               end,
        Res = equations(Theory, T, Fluxes, Form, Opts),
        Vars = maps:get(vars, T),
        Names = fun(Ix) -> [lists:nth(I, Coords) || I <- Ix] end,
        {ok, maps:map(fun(_, Cs) -> [{Names(K), pq_radfun:to_ast(C, Vars)} || {K, C} <- lists:sort(Cs), not pq_radfun:is_zero(C)] end, Res)}
    catch
        throw:{geometry, Why} -> {error, Why};
        throw:{radfun, Why} -> {error, Why};
        throw:{forms, Why} -> {error, Why};
        throw:{symbolic_unsupported, _} -> {error, not_algebraic}
    after
        erase({pq_geometry, vars}), erase({pq_radfun, point}), erase({pq_forms, sqrt_det})
    end.

equations(eleven, T, Fluxes, Form, Opts) ->
    G4 = Form(maps:get(g4, Fluxes, #{})),
    Up = pq_forms:raise(G4, T),
    NV = length(maps:get(vars, T)),
    Q = fun(C) -> pq_radfun:const(C, NV) end,
    FF = pq_forms:contract(G4, Up, T),
    G2 = pq_forms:square(G4, Up),
    #{ricci := Ric, g := G} = T,
    Ein = [{[M, N], pq_radfun:sub(maps:get({M, N}, Ric),
                                  pq_radfun:mul(Q({1, 12}), pq_radfun:sub(maps:get({M, N}, FF),
                                                                          pq_radfun:mul(Q({1, 12}), pq_radfun:mul(maps:get({M, N}, G), G2)))))}
           || {M, N} <- maps:keys(FF)],
    S = maps:get(cs_sign, Opts, 1),
    FormEq = pq_forms:add(pq_forms:d(pq_forms:hodge(G4, T), T), pq_forms:scale(pq_forms:wedge(G4, G4), Q({S, 2}))),
    #{einstein => Ein, form => maps:to_list(FormEq), bianchi => maps:to_list(pq_forms:d(G4, T))};
equations(iib_f5, T, Fluxes, Form, _Opts) ->
    F5 = Form(maps:get(f5, Fluxes, #{})),
    Up = pq_forms:raise(F5, T),
    NV = length(maps:get(vars, T)),
    FF = pq_forms:contract(F5, Up, T),
    #{ricci := Ric} = T,
    Ein = [{[M, N], pq_radfun:sub(maps:get({M, N}, Ric), pq_radfun:mul(pq_radfun:const({1, 96}, NV), maps:get({M, N}, FF)))}
           || {M, N} <- maps:keys(FF)],
    Sd = pq_forms:add(F5, pq_forms:scale(pq_forms:hodge(F5, T), pq_radfun:const(-1, NV))),
    #{einstein => Ein, self_dual => maps:to_list(Sd), bianchi => maps:to_list(pq_forms:d(F5, T))};
equations(dilatonic, T, Fluxes, Form, _Opts) ->
    #{ricci := Ric, g := G, inverse := Gi, n := D, coords := Coords, pos := Pos, vars := Vars} = T,
    NV = length(Vars),
    Q = fun(C) -> pq_radfun:const(C, NV) end,
    Ix = lists:seq(1, D),
    {ok, Ec} = pq_symbolic:canonicalise(maps:get(exp_phi, Fluxes, 1)),
    E = pq_radfun:from_ast(Ec, Vars),
    % d_M phi = d_M e^phi / e^phi
    Dphi = maps:from_list([{M, pq_radfun:divide(pq_radfun:deriv(E, maps:get(lists:nth(M, Coords), Pos)), E)} || M <- Ix]),
    Forms = [{A, Form(C)} || {A, C} <- maps:get(forms, Fluxes, [])],
    Data = [begin
                N = case maps:keys(F) of [K | _] -> length(K); [] -> 1 end,
                Up = pq_forms:raise(F, T),
                Ea = pq_radfun:pow(E, qq(A)),
                {qq(A), N, F, Ea, pq_forms:contract(F, Up, T), pq_forms:square(F, Up)}
            end || {A, F} <- Forms],
    Stress = fun(M, Nn) ->
                     lists:foldl(fun({_, N, _, Ea, FF, F2}, Acc) ->
                                         Inner = pq_radfun:sub(maps:get({M, Nn}, FF),
                                                               pq_radfun:mul(Q({N - 1, N * (D - 2)}), pq_radfun:mul(F2, maps:get({M, Nn}, G)))),
                                         pq_radfun:add(Acc, pq_radfun:mul(Q({1, 2 * fact(N - 1)}), pq_radfun:mul(Ea, Inner)))
                                 end, #{}, Data)
             end,
    Ein = [{[M, Nn], pq_radfun:sub(pq_radfun:sub(maps:get({M, Nn}, Ric),
                                                 pq_radfun:mul(Q({1, 2}), pq_radfun:mul(maps:get(M, Dphi), maps:get(Nn, Dphi)))),
                                   Stress(M, Nn))}
           || M <- Ix, Nn <- lists:seq(M, D)],
    % box phi = (1/sqrt g) d_M (sqrt g g^MN d_N phi)
    Sg = pq_forms:sqrt_det(T),
    Box = pq_radfun:divide(
            lists:foldl(fun(M, Acc) ->
                                V = lists:foldl(fun(Nn, A2) -> pq_radfun:add(A2, pq_radfun:mul(maps:get({M, Nn}, Gi), maps:get(Nn, Dphi))) end, #{}, Ix),
                                pq_radfun:add(Acc, pq_radfun:deriv(pq_radfun:mul(Sg, V), maps:get(lists:nth(M, Coords), Pos)))
                        end, #{}, Ix), Sg),
    Dil = lists:foldl(fun({{A1, A2}, N, _, Ea, _, F2}, Acc) ->
                              pq_radfun:sub(Acc, pq_radfun:mul(Q({A1, A2 * 2 * fact(N)}), pq_radfun:mul(Ea, F2)))
                      end, Box, Data),
    FormEqs = lists:append([[{K, C} || {K, C} <- maps:to_list(pq_forms:d(pq_forms:scale(pq_forms:hodge(F, T), Ea), T))]
                            || {_, _, F, Ea, _, _} <- Data]),
    Bianchi = lists:append([maps:to_list(pq_forms:d(F, T)) || {_, _, F, _, _, _} <- Data]),
    #{einstein => Ein, dilaton => [{[], Dil}], form => FormEqs, bianchi => Bianchi}.

qq(A) when is_integer(A) -> {A, 1};
qq({rat, A, B}) -> {A, B};
qq({A, B}) -> {A, B}.

fact(0) -> 1;
fact(N) -> N * fact(N - 1).

%% Kaluza-Klein reduction of eleven-dimensional supergravity on a circle, the coordinate Z an isometry with g_(Z M) = 0
%% for M /= Z (no Kaluza-Klein vector): ds_11^2 = e^(-2 phi/3) ds_s^2 + e^(4 phi/3) dz^2 gives e^phi = g_zz^(3/4), the
%% string frame g_s = g_zz^(1/2) g and the Einstein frame g_E = e^(-phi/2) g_s = g_zz^(1/8) g. G4 with a leg on Z
%% becomes the Neveu-Schwarz H3 = G4(.., Z) (coupling a = -1), without one the Ramond-Ramond F4 (a = 1/2).
%% Returns {MetricE, Coords10, Fluxes} for check(dilatonic, ...).
kk_reduce(Metric, Coords, Z, G4) ->
    Iz = length(lists:takewhile(fun(C) -> C =/= Z end, Coords)) + 1,
    Gzz = lists:nth(Iz, lists:nth(Iz, Metric)),
    Keep = [I || I <- lists:seq(1, length(Coords)), I =/= Iz],
    Me = [[{mul, [{pow, Gzz, {rat, 1, 8}}, lists:nth(J, lists:nth(I, Metric))]} || J <- Keep] || I <- Keep],
    H3 = maps:from_list([{K -- [Z], move_last(K, Z, E)} || K := E <- G4, lists:member(Z, K)]),
    F4 = maps:filter(fun(K, _) -> not lists:member(Z, K) end, G4),
    Forms = [{{rat, -1, 1}, H3} || map_size(H3) > 0] ++ [{{rat, 1, 2}, F4} || map_size(F4) > 0],
    {Me, [lists:nth(I, Coords) || I <- Keep], #{exp_phi => {pow, Gzz, {rat, 3, 4}}, forms => Forms}}.

%% G_(.. Z ..) as H_(..) with Z moved to the last slot: the sign of that move
move_last(K, Z, E) ->
    After = length(K) - length(lists:takewhile(fun(C) -> C =/= Z end, K)) - 1,
    case After rem 2 of 0 -> E; 1 -> {mul, [-1, E]} end.

%% the round S^n of radius^2 R2: {Coords, DiagonalEntries, VolumeDensity}, coordinates [Prefix1, .., Prefix(n-1),
%% Prefix_phi] with Prefix_i = cos(theta_i); ds^2 = R2 (dtheta1^2 + sin^2 theta1 (dtheta2^2 + ..)) becomes
%% g_(x1 x1) = R2 / (1 - x1^2), g_(xi xi) = R2 prod_(j<i) (1 - xj^2) / (1 - xi^2), g_(phi phi) = R2 prod_j (1 - xj^2);
%% the volume density sqrt(det g) = R2^(n/2) prod_i (1 - xi^2)^((n - i - 1)/2) (positive orientation in this order)
sphere(N, R2, Prefix) when N >= 1 ->
    Xs = [list_to_atom(Prefix ++ integer_to_list(I)) || I <- lists:seq(1, N - 1)],
    Phi = list_to_atom(Prefix ++ "_phi"),
    S = fun(X) -> {add, [1, {mul, [-1, {pow, {sym, X}, 2}]}]} end,
    Before = fun(I) -> [S(X) || X <- lists:sublist(Xs, I - 1)] end,
    Entries = [{mul, [R2, {pow, S(X), -1} | Before(I)]} || {I, X} <- lists:enumerate(Xs)] ++
              [{mul, [R2 | [S(X) || X <- Xs]]}],
    Density = {mul, [{pow, R2, {rat, N, 2}} | [{pow, S(X), {rat, N - I - 1, 2}} || {I, X} <- lists:enumerate(Xs)]]},
    {Xs ++ [Phi], Entries, Density}.

%% a diagonal metric from its entries
diag(Ds) ->
    N = length(Ds),
    [[case I of J -> lists:nth(I, Ds); _ -> 0 end || J <- lists:seq(1, N)] || I <- lists:seq(1, N)].

%% a block-diagonal metric from square blocks (lists of rows)
block_diag(Blocks) ->
    N = lists:sum([length(B) || B <- Blocks]),
    {Rows, _} = lists:foldl(fun(B, {Acc, Off}) ->
                                    K = length(B),
                                    New = [lists:duplicate(Off, 0) ++ Row ++ lists:duplicate(N - Off - K, 0) || Row <- B],
                                    {Acc ++ New, Off + K}
                            end, {[], 0}, Blocks),
    Rows.
