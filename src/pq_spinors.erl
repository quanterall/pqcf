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
-export([killing/5, integrability/4, integrability/5, nabla_curvature/3]).

%% background data: the tensors, the algebra, the frame factors, the connection X_mu = D_mu - d_mu per coordinate
setup(Metric, Coords, Fluxes, Opts) -> setup(eleven, Metric, Coords, Fluxes, Opts).

setup(Theory, Metric, Coords, Fluxes, Opts) ->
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
    % a form with frame indices down: F_(ab..) = F_(mu nu ..) E_a^mu .. (diagonal frames), sorted
    Idx = maps:from_list(lists:zip(Coords, Ix)),
    FrameForm = fun(Comps) -> maps:fold(fun(K, Ex, Acc) ->
                           {ok, C} = pq_symbolic:canonicalise(Ex),
                           V = pq_radfun:from_ast(C, Vars),
                           Is = [maps:get(Cc, Idx) || Cc <- K],
                           Fr = lists:foldl(fun(I, P) -> pq_radfun:mul(P, maps:get(I, Einv)) end, V, Is),
                           {S, Sorted} = sort_sign(Is),
                           Acc#{Sorted => pq_radfun:add(maps:get(Sorted, Acc, #{}), case S of 1 -> Fr; -1 -> pq_radfun:neg(Fr) end)}
                   end, #{}, Comps) end,
    G4 = FrameForm(maps:get(g4, Fluxes, #{})),
    % Γ_mu = e_mu^a Γ_a = e^a_a η_aa Γ^a, a = mu
    GammaLow = fun(Mu) -> pq_clifford:scale(pq_radfun:mul(pq_radfun:const(lists:nth(Mu, Sig), NV), maps:get(Mu, E)),
                                            pq_clifford:gamma(Alg, [Mu])) end,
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
                   GammaMu = GammaLow(Mu),
                   Five = pq_clifford:part(pq_clifford:mul(Alg, GammaMu, Ghat), 5),
                   % 8 Γ^(rho sigma tau) G_(mu rho sigma tau), G_(mu ...) with a coordinate index: e^a_a G_(a ...)
                   Three = pq_clifford:scale(pq_radfun:mul(pq_radfun:const(8, NV), maps:get(Mu, E)), Gmu(Mu)),
                   pq_clifford:scale(pq_radfun:const({1, 288}, NV), pq_clifford:sub(Five, Three))
           end,
    % the connection X_mu = D_mu - d_mu as a complex pair {Re, Im} of Clifford elements
    X = case Theory of
            eleven -> maps:from_list([{Mu, {pq_clifford:add(Spin(Mu), Flux(Mu)), #{}}} || Mu <- Ix]);
            iib_f5 ->
                % D_mu = nabla_mu + c i F̸ Γ_mu, F̸ = F_(abcde) Γ^abcde over all orderings (120 times the sorted
                % sum); c = Opts f5_coefficient (default 1/1920 = 1/(16 5!), fixed by AdS5 x S5, see the tests)
                F5 = FrameForm(maps:get(f5, Fluxes, #{})),
                Fslash = maps:fold(fun(K, C, Acc) -> pq_clifford:add(Acc, pq_clifford:scale(pq_radfun:mul(pq_radfun:const(120, NV), C), pq_clifford:gamma(Alg, K))) end,
                                   #{}, F5),
                Cf = pq_radfun:const(maps:get(f5_coefficient, Opts, {1, 1920}), NV),
                maps:from_list([{Mu, {Spin(Mu), pq_clifford:scale(Cf, pq_clifford:mul(Alg, Fslash, GammaLow(Mu)))}} || Mu <- Ix])
        end,
    #{t => T, alg => Alg, x => X, spin => maps:from_list([{Mu, Spin(Mu)} || Mu <- Ix]), dx => Dx, n => N, nv => NV,
      coords => Coords, vars => Vars, idx => Idx}.

%% Killing spinors eps = f P eps0. Opts: f => expression (default 1), projectors => [{Sign, [Coord]}] (frame
%% directions named by their coordinates), parallel_in => Metric (eps0 not constant but parallel for this reference
%% metric in the same coordinates, e.g. flat space in spherical coordinates, where a constant spinor of Cartesian
%% coordinates is not constant; the frames must be aligned, as for a brane and its flat limit), plus pq_geometry's
%% options. {ok, #{residual => [{Coord, Blades}],
%% supersymmetries => N}}: N is the rank of P when every residual is empty.
killing(Theory, Metric, Coords, Fluxes, Opts) ->
    run(fun() ->
                S = setup(Theory, Metric, Coords, Fluxes, Opts),
                #{alg := Alg, x := X, dx := Dx, n := N, nv := NV, vars := Vars, idx := Idx} = S,
                {ok, Fc} = pq_symbolic:canonicalise(maps:get(f, Opts, 1)),
                F = pq_radfun:from_ast(Fc, Vars),
                Half = pq_radfun:const({1, 2}, NV),
                Proj = fun({i, Sg, Cs}) ->
                               % (1 + s i Γ^I) / 2, (Γ^I)^2 = -1
                               G = pq_clifford:gamma(Alg, [maps:get(C, Idx) || C <- Cs]),
                               pq_clifford:equal(pq_clifford:mul(Alg, G, G), pq_clifford:neg(pq_clifford:one(Alg)))
                                   orelse throw({spinors, {not_a_complex_involution, Cs}}),
                               {pq_clifford:scale(Half, pq_clifford:one(Alg)), pq_clifford:scale(pq_radfun:const({Sg, 2}, NV), G)};
                          ({Sg, Cs}) -> {pq_clifford:projector(Alg, {Sg, [maps:get(C, Idx) || C <- Cs]}), #{}}
                       end,
                Chiral = case maps:find(chirality, Opts) of
                             {ok, Ch} -> [{pq_clifford:projector(Alg, {Ch, lists:seq(1, N)}), #{}}];
                             error -> []
                         end,
                P = lists:foldl(fun(Q, Acc) -> cmul(Alg, Acc, Q) end, {pq_clifford:one(Alg), #{}},
                                Chiral ++ [Proj(Q) || Q <- maps:get(projectors, Opts, [])]),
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
                        cmul(Alg, csub(cadd({pq_clifford:scalar(Alg, pq_radfun:divide(Dx(F, Mu), F)), #{}}, maps:get(Mu, X)),
                                       {maps:get(Mu, Ref, #{}), #{}}), P)}
                       || Mu <- lists:seq(1, N)],
                Bad = [{C, {blades(Re, Vars), blades(Im, Vars)}} || {C, {Re, Im}} <- Res, not cis_zero({Re, Im})],
                % the complex rank of P: its trace (the imaginary part is zero for a projector)
                {PRe, _} = P,
                Rank = count(pq_clifford:trace(Alg, PRe), NV),
                % eleven: Majorana spinors, the rank is the number of real supersymmetries; IIB: complex Weyl
                % spinors, twice it
                Susy = case Theory of eleven -> Rank; iib_f5 -> 2 * Rank end,
                {ok, #{residual => Bad, supersymmetries => Susy}}
        end).

%% the components [D_mu, D_nu] = d_mu X_nu - d_nu X_mu + [X_mu, X_nu] that are not zero
integrability(Theory, Metric, Coords, Fluxes) -> integrability(Theory, Metric, Coords, Fluxes, #{}).

%% Opts: chirality => 1 | -1 (the curvature acting on spinors of that chirality: [D_mu, D_nu] P_chiral), and the
%% options of setup (f5_coefficient)
integrability(Theory, Metric, Coords, Fluxes, Opts) ->
    run(fun() ->
                S = setup(Theory, Metric, Coords, Fluxes, Opts),
                #{x := X, alg := Alg, n := N} = S,
                Curv = full_curvature(S, X),
                Curv2 = case maps:find(chirality, Opts) of
                            {ok, Ch} ->
                                P = {pq_clifford:projector(Alg, {Ch, lists:seq(1, N)}), #{}},
                                [{K, cmul(Alg, C, P)} || {K, C} <- Curv];
                            error -> Curv
                        end,
                Vars = maps:get(vars, S),
                {ok, [{{lists:nth(Mu, Coords), lists:nth(Nu, Coords)}, {blades(Re, Vars), blades(Im, Vars)}}
                      || {{Mu, Nu}, {Re, Im}} <- Curv2, not cis_zero({Re, Im})]}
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
                Pairs = maps:map(fun(_, V) -> {V, #{}} end, Spin),
                {ok, [K || {{Mu, Nu} = K, {C, _}} <- full_curvature(S, Pairs), not pq_clifford:is_zero(pq_clifford:sub(C, Want(Mu, Nu)))]}
        end).

%% [D_mu, D_nu] = d_mu X_nu - d_nu X_mu + [X_mu, X_nu], X complex pairs
full_curvature(S, X) ->
    #{alg := Alg, dx := Dx, n := N} = S,
    % the derivative coefficient by coefficient, zeros dropped (an element never stores a zero coefficient)
    D1 = fun(A, Mu) -> maps:filter(fun(_, C) -> not pq_radfun:is_zero(C) end, maps:map(fun(_, C) -> Dx(C, Mu) end, A)) end,
    D = fun({Re, Im}, Mu) -> {D1(Re, Mu), D1(Im, Mu)} end,
    [{{Mu, Nu}, cadd(csub(D(maps:get(Nu, X), Mu), D(maps:get(Mu, X), Nu)),
                     csub(cmul(Alg, maps:get(Mu, X), maps:get(Nu, X)), cmul(Alg, maps:get(Nu, X), maps:get(Mu, X))))}
     || Mu <- lists:seq(1, N), Nu <- lists:seq(1, N), Mu < Nu].

%% complex Clifford elements {Re, Im}
cadd({A, B}, {C, D}) -> {pq_clifford:add(A, C), pq_clifford:add(B, D)}.
csub({A, B}, {C, D}) -> {pq_clifford:sub(A, C), pq_clifford:sub(B, D)}.
cmul(Alg, {A, B}, {C, D}) ->
    {pq_clifford:sub(pq_clifford:mul(Alg, A, C), pq_clifford:mul(Alg, B, D)),
     pq_clifford:add(pq_clifford:mul(Alg, A, D), pq_clifford:mul(Alg, B, C))}.
cis_zero({A, B}) -> pq_clifford:is_zero(A) andalso pq_clifford:is_zero(B).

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
