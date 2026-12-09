%% Spinors on supergravity backgrounds (plan "brane theory and M-theory", BR2): frames, the spin connection, the
%% supercovariant derivative of eleven-dimensional supergravity, and the supersymmetry a background preserves. Exact,
%% over pq_radfun and pq_clifford (no matrices).
%%
%% Frames are for diagonal metrics: e^a_mu = sqrt|g_mumu| delta^a_mu, frame index a = the coordinate's position,
%% η_aa = the sign of g_aa. The spin connection is omega_mu^a_b = e^a_nu (d_mu E_b^nu + Gamma^nu_mu_lambda E_b^lambda)
%% (E the inverse frame), and the spinor covariant derivative nabla_mu = d_mu + (1/2) sum_(a<b) omega_(mu ab) Γ^ab.
%%
%% Eleven-dimensional supergravity's gravitino variation (Cremmer, Julia, Scherk; the conventions of pq_sugra):
%%   D_mu = nabla_mu + (1/288) (Γ_mu^(nu rho sigma tau) - 8 delta_mu^nu Γ^(rho sigma tau)) G_(nu rho sigma tau)
%%        = nabla_mu + (1/288) ([Γ_mu Ĝ]_5 - 8 Γ^(rho sigma tau) G_(mu rho sigma tau)),  Ĝ = G_(abcd) Γ^abcd,
%% [.]_5 the grade-5 part. A Killing spinor solves D_mu eps = 0 for every mu.
%%
%% killing/5: eps = f(x) P eps0 for a constant spinor eps0, P a product of commuting projectors (1 + s Γ^I)/2:
%% D_mu eps = f X_mu P eps0 with X_mu = d_mu log f + (D_mu - d_mu), so eps is Killing for every eps0 exactly when
%% X_mu P = 0 in the algebra; the number of supersymmetries is then the rank of P, its trace. integrability/4: the
%% curvature [D_mu, D_nu] of the supercovariant connection; zero means 32 Killing spinors (locally).
-module(pq_spinors).
-export([killing/5, integrability/4, nabla_curvature/3]).

%% background data: the tensors, the algebra, the frame factors, the connection X_mu = D_mu - d_mu per coordinate
setup(Metric, Coords, Fluxes, Opts) ->
    T = pq_geometry:tensors(Metric, Coords, Opts),
    #{g := G, n := N, vars := Vars, christoffel := Gam, pos := Pos} = T,
    NV = length(Vars),
    Ix = lists:seq(1, N),
    [lists:all(fun(J) -> I =:= J orelse pq_radfun:is_zero(maps:get({I, J}, G)) end, Ix) orelse throw({spinors, not_diagonal})
     || I <- Ix],
    % |g_aa| and its sign
    Abs = fun(X) -> case catch pq_radfun:pow(X, {1, 2}) of
                        {radfun, root_of_a_negative_constant} -> {-1, pq_radfun:neg(X)};
                        _ -> {1, X}
                    end end,
    Diag = [Abs(maps:get({I, I}, G)) || I <- Ix],
    Sig = [S || {S, _} <- Diag],
    E = maps:from_list([{I, pq_radfun:pow(A, {1, 2})} || {I, {_, A}} <- lists:enumerate(Diag)]),      % e^a_a
    Einv = maps:map(fun(_, X) -> pq_radfun:inv(X) end, E),                                          % E_a^a
    Alg = pq_clifford:new(Sig, NV, #{odd => identify}),
    Dx = fun(F, M) -> pq_radfun:deriv(F, maps:get(lists:nth(M, Coords), Pos)) end,
    % omega_(mu a b) = η_aa e^a_a (d_mu E_b^a δ_ab + Gamma^a_(mu b) E_b^b)
    Omega = fun(Mu, A, B) ->
                    Inner = pq_radfun:add(case A =:= B of true -> Dx(maps:get(B, Einv), Mu); false -> #{} end,
                                          pq_radfun:mul(maps:get({A, Mu, B}, Gam), maps:get(B, Einv))),
                    pq_radfun:mul(pq_radfun:const(lists:nth(A, Sig), NV), pq_radfun:mul(maps:get(A, E), Inner))
            end,
    Spin = fun(Mu) ->
                   lists:foldl(fun({A, B}, Acc) ->
                                       C = pq_radfun:mul(pq_radfun:const({1, 2}, NV), Omega(Mu, A, B)),
                                       pq_clifford:add(Acc, pq_clifford:scale(C, pq_clifford:gamma(Alg, [A, B])))
                               end, #{}, [{A, B} || A <- Ix, B <- Ix, A < B])
           end,
    % G with frame indices down: G_(abcd) = G_(mu nu rho sigma) E_a^mu .. (diagonal frames)
    Idx = maps:from_list(lists:zip(Coords, Ix)),
    G4 = maps:fold(fun(K, Ex, Acc) ->
                           {ok, C} = pq_symbolic:canonicalise(Ex),
                           V = pq_radfun:from_ast(C, Vars),
                           Is = [maps:get(Cc, Idx) || Cc <- K],
                           Fr = lists:foldl(fun(I, P) -> pq_radfun:mul(P, maps:get(I, Einv)) end, V, Is),
                           {S, Sorted} = sort_sign(Is),
                           Acc#{Sorted => pq_radfun:add(maps:get(Sorted, Acc, #{}), case S of 1 -> Fr; -1 -> pq_radfun:neg(Fr) end)}
                   end, #{}, maps:get(g4, Fluxes, #{})),
    % Ĝ = G_(abcd) Γ^abcd over all orderings: 24 times the sorted sum
    Ghat = maps:fold(fun(K, C, Acc) -> pq_clifford:add(Acc, pq_clifford:scale(pq_radfun:mul(pq_radfun:const(24, NV), C), pq_clifford:gamma(Alg, K))) end,
                     #{}, G4),
    % Γ^(rho sigma tau) G_(a rho sigma tau): 6 times the sorted sum over the components containing a
    Gmu = fun(A) ->
                  maps:fold(fun(K, C, Acc) ->
                                    case lists:member(A, K) of
                                        false -> Acc;
                                        true ->
                                            Rest = K -- [A],
                                            {S, _} = sort_sign([A | Rest]),   % G_(a Rest) = S G_K
                                            Cs = pq_radfun:mul(pq_radfun:const(6 * S, NV), C),
                                            pq_clifford:add(Acc, pq_clifford:scale(Cs, pq_clifford:gamma(Alg, Rest)))
                                    end
                            end, #{}, G4)
          end,
    Flux = fun(Mu) ->
                   % Γ_mu = e_mu^a Γ_a = e^a_a η_aa Γ^a, a = mu
                   GammaMu = pq_clifford:scale(pq_radfun:mul(pq_radfun:const(lists:nth(Mu, Sig), NV), maps:get(Mu, E)),
                                               pq_clifford:gamma(Alg, [Mu])),
                   Five = pq_clifford:part(pq_clifford:mul(Alg, GammaMu, Ghat), 5),
                   % 8 Γ^(rho sigma tau) G_(mu rho sigma tau), G_(mu ...) with a coordinate index: e^a_a G_(a ...)
                   Three = pq_clifford:scale(pq_radfun:mul(pq_radfun:const(8, NV), maps:get(Mu, E)), Gmu(Mu)),
                   pq_clifford:scale(pq_radfun:const({1, 288}, NV), pq_clifford:sub(Five, Three))
           end,
    X = maps:from_list([{Mu, pq_clifford:add(Spin(Mu), Flux(Mu))} || Mu <- Ix]),
    #{t => T, alg => Alg, x => X, spin => maps:from_list([{Mu, Spin(Mu)} || Mu <- Ix]), dx => Dx, n => N, nv => NV,
      coords => Coords, vars => Vars, idx => Idx}.

%% Killing spinors eps = f P eps0. Opts: f => expression (default 1), projectors => [{Sign, [Coord]}] (frame
%% directions named by their coordinates), parallel_in => Metric (eps0 not constant but parallel for this reference
%% metric in the same coordinates, e.g. flat space in spherical coordinates, where a constant spinor of Cartesian
%% coordinates is not constant; the frames must be aligned, as for a brane and its flat limit), plus pq_geometry's
%% options. {ok, #{residual => [{Coord, Blades}],
%% supersymmetries => N}}: N is the rank of P when every residual is empty.
killing(eleven, Metric, Coords, Fluxes, Opts) ->
    run(fun() ->
                S = setup(Metric, Coords, Fluxes, Opts),
                #{alg := Alg, x := X, dx := Dx, n := N, nv := NV, vars := Vars, idx := Idx} = S,
                {ok, Fc} = pq_symbolic:canonicalise(maps:get(f, Opts, 1)),
                F = pq_radfun:from_ast(Fc, Vars),
                P = lists:foldl(fun({Sg, Cs}, Acc) -> pq_clifford:mul(Alg, Acc, pq_clifford:projector(Alg, {Sg, [maps:get(C, Idx) || C <- Cs]})) end,
                                pq_clifford:one(Alg), maps:get(projectors, Opts, [])),
                % eps0 constant, or parallel for a reference metric in the same coordinates (parallel_in): then
                % d_mu eta = -Omega_ref_mu eta, and the reference's spin connection is subtracted
                Ref = case maps:find(parallel_in, Opts) of
                          {ok, RefMetric} ->
                              erase({pq_geometry, vars}),
                              Sr = setup(RefMetric, Coords, #{}, Opts#{extra_vars => Vars}),
                              maps:get(vars, Sr) =:= Vars orelse throw({spinors, reference_variables_differ}),
                              maps:get(spin, Sr);
                          error -> #{}
                      end,
                Res = [{lists:nth(Mu, Coords),
                        pq_clifford:mul(Alg, pq_clifford:sub(pq_clifford:add(pq_clifford:scalar(Alg, pq_radfun:divide(Dx(F, Mu), F)), maps:get(Mu, X)),
                                                             maps:get(Mu, Ref, #{})), P)}
                       || Mu <- lists:seq(1, N)],
                Bad = [{C, blades(R, Vars)} || {C, R} <- Res, not pq_clifford:is_zero(R)],
                Rank = pq_clifford:trace(Alg, P),
                {ok, #{residual => Bad, supersymmetries => count(Rank, NV)}}
        end).

%% the components [D_mu, D_nu] = d_mu X_nu - d_nu X_mu + [X_mu, X_nu] that are not zero
integrability(eleven, Metric, Coords, Fluxes) ->
    run(fun() ->
                S = setup(Metric, Coords, Fluxes, #{}),
                #{x := X} = S,
                {ok, curvature_of(S, X)}
        end).

%% the same for the Levi-Civita spin connection alone, with (1/4) R_(mu nu ab) Γ^ab subtracted: zero for any metric
%% when the frames and the spin connection are right
nabla_curvature(Metric, Coords, Opts) ->
    run(fun() ->
                S = setup(Metric, Coords, #{}, Opts),
                #{spin := Spin, alg := Alg, t := T, n := N, nv := NV} = S,
                #{riemann := Riem, g := G} = T,
                Ix = lists:seq(1, N),
                E = fun(A) -> pq_radfun:pow(sign_abs(maps:get({A, A}, G)), {1, 2}) end,
                % R_(ab mu nu) with frame indices down: g_AA R^A_(B mu nu) / (e_A e_B) = η_A e_A R^A_(B mu nu) / e_B
                Rf = fun(Mu, Nu, A, B) ->
                             pq_radfun:divide(pq_radfun:mul(pq_radfun:mul(pq_radfun:const(sign_of(maps:get({A, A}, G)), NV), E(A)),
                                                            rie(Riem, A, B, Mu, Nu)), E(B))
                     end,
                % (1/4) R_(mu nu ab) Γ^ab over all a, b = (1/2) over a < b
                Want = fun(Mu, Nu) ->
                               lists:foldl(fun({A, B}, Acc) ->
                                                   C = pq_radfun:mul(pq_radfun:const({1, 2}, NV), Rf(Mu, Nu, A, B)),
                                                   pq_clifford:add(Acc, pq_clifford:scale(C, pq_clifford:gamma(Alg, [A, B])))
                                           end, #{}, [{A, B} || A <- Ix, B <- Ix, A < B])
                       end,
                {ok, [K || {{Mu, Nu} = K, C} <- full_curvature(S, Spin), not pq_clifford:is_zero(pq_clifford:sub(C, Want(Mu, Nu)))]}
        end).

curvature_of(S, X) ->
    [{{lists:nth(Mu, maps:get(coords, S)), lists:nth(Nu, maps:get(coords, S))}, blades(C, maps:get(vars, S))}
     || {{Mu, Nu}, C} <- full_curvature(S, X), not pq_clifford:is_zero(C)].

full_curvature(S, X) ->
    #{alg := Alg, dx := Dx, n := N} = S,
    % the derivative coefficient by coefficient, zeros dropped (an element never stores a zero coefficient)
    D = fun(A, Mu) -> maps:filter(fun(_, C) -> not pq_radfun:is_zero(C) end, maps:map(fun(_, C) -> Dx(C, Mu) end, A)) end,
    [{{Mu, Nu}, pq_clifford:add(pq_clifford:sub(D(maps:get(Nu, X), Mu), D(maps:get(Mu, X), Nu)),
                                pq_clifford:sub(pq_clifford:mul(Alg, maps:get(Mu, X), maps:get(Nu, X)),
                                                pq_clifford:mul(Alg, maps:get(Nu, X), maps:get(Mu, X))))}
     || Mu <- lists:seq(1, N), Nu <- lists:seq(1, N), Mu < Nu].

rie(Riem, A, B, C, D) when C < D -> maps:get({A, B, C, D}, Riem);
rie(Riem, A, B, C, D) when C > D -> pq_radfun:neg(maps:get({A, B, D, C}, Riem));
rie(_, _, _, _, _) -> #{}.

sign_of(X) -> case catch pq_radfun:pow(X, {1, 2}) of {radfun, root_of_a_negative_constant} -> -1; _ -> 1 end.
sign_abs(X) -> case sign_of(X) of 1 -> X; -1 -> pq_radfun:neg(X) end.

blades(C, Vars) -> maps:map(fun(_, V) -> pq_radfun:to_ast(V, Vars) end, C).

count(Rank, _NV) ->
    case maps:to_list(Rank) of
        [] -> 0;
        [{[], {Num, _}}] -> maps:get(hd(maps:keys(Num)), Num)
    end.

run(F) ->
    try F()
    catch
        throw:{geometry, Why} -> {error, Why};
        throw:{radfun, Why} -> {error, Why};
        throw:{spinors, Why} -> {error, Why};
        throw:{clifford, Why} -> {error, Why}
    after
        erase({pq_geometry, vars}), erase({pq_radfun, point})
    end.

sort_sign(Ix) -> {inversions(Ix, 1), lists:sort(Ix)}.
inversions([], S) -> S;
inversions([X | Rest], S) -> inversions(Rest, S * case length([Y || Y <- Rest, Y < X]) rem 2 of 0 -> 1; 1 -> -1 end).
