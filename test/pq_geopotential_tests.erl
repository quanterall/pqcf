%% pq_geopotential (request from satellite-swarm-eagents, phase G1): the field against closed forms, a numerical
%% gradient, and its own three paths (map, prepared, pq_mp).
-module(pq_geopotential_tests).
-include_lib("eunit/include/eunit.hrl").

-define(GM, 3.986004415e14).
-define(R, 6378136.3).

close(A, B, Tol) -> abs(A - B) =< Tol * max(1.0, abs(B)).
close3({A, B, C}, {X, Y, Z}, Tol) -> close(A, X, Tol) andalso close(B, Y, Tol) andalso close(C, Z, Tol).

random_model(N, Seed) ->
    rand:seed(exsss, Seed),
    #{gm => ?GM, r => ?R, n => N,
      c => maps:from_list([{{Nn, M}, (rand:uniform() - 0.5) * 1.0e-6} || Nn <- lists:seq(2, N), M <- lists:seq(0, Nn)]),
      s => maps:from_list([{{Nn, M}, (rand:uniform() - 0.5) * 1.0e-6} || Nn <- lists:seq(2, N), M <- lists:seq(1, Nn)])}.

%% J2 alone: a = -(3/2) J2 GM R^2 / r^5 (x (1 - 5z²/r²), y (1 - 5z²/r²), z (3 - 5z²/r²)), with C̄20 = -J2/sqrt 5
j2_test() ->
    J2 = 1.0826e-3,
    M = #{gm => ?GM, r => ?R, n => 2, c => #{{2, 0} => -J2 / math:sqrt(5.0)}},
    [begin
         {X, Y, Z} = P, R2 = X * X + Y * Y + Z * Z, K = 1.5 * J2 * ?GM * ?R * ?R / math:pow(math:sqrt(R2), 5), Q = 5 * Z * Z / R2,
         ?assert(close3(pq_geopotential:field(M, P, #{central => false}), {-K * X * (1 - Q), -K * Y * (1 - Q), -K * Z * (3 - Q)}, 1.0e-13))
     end || P <- [{7.0e6, 1.2e6, 2.3e6}, {0.0, 0.0, 7.1e6}, {-4.0e6, 5.0e6, -1.0e6}]].

%% the acceleration is the gradient of the potential (central differences), degree and order 8, including over a pole
gradient_test() ->
    M = random_model(8, {1, 2, 3}),
    U = fun(Q) -> pq_geopotential:potential(M, Q, #{central => false}) end,
    H = 1.0,
    [begin
         {X, Y, Z} = P,
         Num = {(U({X + H, Y, Z}) - U({X - H, Y, Z})) / (2 * H), (U({X, Y + H, Z}) - U({X, Y - H, Z})) / (2 * H),
                (U({X, Y, Z + H}) - U({X, Y, Z - H})) / (2 * H)},
         ?assert(close3(pq_geopotential:field(M, P, #{central => false}), Num, 1.0e-6))
     end || P <- [{7.0e6, 1.2e6, 2.3e6}, {1.0, 2.0, 7.0e6}, {-6.9e6, 0.5e6, -1.5e6}]].

%% the prepared path equals the map path; the pq_mp path agrees to float precision (N = 8 and 70)
paths_test_() ->
    {timeout, 120, fun() ->
        [begin
             M = random_model(N, {4, 5, 6}),
             P = {7.0e6, 1.2e6, 2.3e6},
             A = pq_geopotential:field(M, P, #{}),
             ?assertEqual(A, pq_geopotential:accel(pq_geopotential:prepare(M, #{}), P)),
             {Xm, Ym, Zm} = pq_geopotential:accel_mp(M, P, #{}, 120),
             ?assert(close3(A, {pq_mp:to_float(Xm), pq_mp:to_float(Ym), pq_mp:to_float(Zm)}, 1.0e-13))
         end || N <- [8, 70]]
    end}.

%% P̄_nm against closed forms: P̄20 = sqrt5 (3t²-1)/2, P̄22 = sqrt15/2 u², P̄31 = sqrt(7/6) (3/2)(5t²-1) u, P̄33 =
%% sqrt(35/8)/... and the derivative against a central difference in phi
legendre_test() ->
    T = 0.3, U = math:sqrt(1 - T * T),
    L = pq_geopotential:legendre(8, T, U),
    ?assert(close(maps:get({2, 0}, L), math:sqrt(5.0) * (3 * T * T - 1) / 2, 1.0e-15)),
    ?assert(close(maps:get({2, 2}, L), math:sqrt(15.0) / 2 * U * U, 1.0e-15)),
    ?assert(close(maps:get({3, 1}, L), math:sqrt(7.0 / 6.0) * 1.5 * (5 * T * T - 1) * U, 1.0e-15)),
    ?assertEqual(45, map_size(L)),
    Phi = math:asin(T), H = 1.0e-6,
    Lp = pq_geopotential:legendre(8, math:sin(Phi + H), math:cos(Phi + H)),
    Lm = pq_geopotential:legendre(8, math:sin(Phi - H), math:cos(Phi - H)),
    D = pq_geopotential:legendre_derivative(8, T, U, L),
    [?assert(close(maps:get(K, D), (maps:get(K, Lp) - maps:get(K, Lm)) / (2 * H), 1.0e-8)) || K <- maps:keys(L)].

normalisation_test() ->
    ?assertEqual({1, 1}, pq_geopotential:normalisation(0, 0)),
    ?assertEqual({5, 1}, pq_geopotential:normalisation(2, 0)),
    ?assertEqual({5, 12}, pq_geopotential:normalisation(2, 2)),
    ?assertEqual({7, 6}, pq_geopotential:normalisation(3, 1)).

%% the polynomial form: V_nm = R^(n+1) h_nm / r^(2n+1); h_nm is harmonic (its Laplacian vanishes)
harmonic_test() ->
    H = pq_geopotential:harmonic_polys(6),
    Lap = fun(P) -> lists:foldl(fun(I, Acc) -> add(Acc, pq_sym_gcd:derivative(pq_sym_gcd:derivative(P, I), I)) end, #{}, [1, 2, 3]) end,
    [?assertEqual(#{}, Lap(Hp)) || {_, {Hp, _}} <- maps:to_list(H)],
    [?assertEqual(#{}, Lap(Gp)) || {_, {_, Gp}} <- maps:to_list(H)].

add(A, B) -> maps:filter(fun(_, C) -> C =/= 0 end,
                         maps:fold(fun(K, V, Acc) -> Acc#{K => qa(maps:get(K, Acc, 0), V)} end, A, B)).
qa(A, B) when is_integer(A), is_integer(B) -> A + B;
qa(A, B) -> {P, Q} = q(A), {R, S} = q(B), N = P * S + R * Q, D = Q * S, G = gcd(abs(N), D),
            case D div G of 1 -> N div G; D2 -> {N div G, D2} end.
q(A) when is_integer(A) -> {A, 1};
q(X) -> X.
gcd(A, 0) -> A;
gcd(A, B) -> gcd(B, A rem B).

%%% Phase G2: the motion in the turning Earth-fixed frame as a Taylor system (pq_jet with lets), and its Jacobi integral

turning_frame_test_() ->
    {timeout, 300, fun() ->
        Om = 7.292115e-5,
        M0 = random_model(8, {7, 8, 9}),
        M = M0#{c => (maps:get(c, M0))#{{2, 0} => -4.84165e-4}},
        {Lets, Rhs, Ys} = pq_geopotential:jet_system(M, Om, #{}),
        P0 = {7.0e6, 0.0, 0.0},
        V0 = {0.0, 6.0e3 - Om * 7.0e6, 4.5e3},
        Y0 = tuple_to_list(P0) ++ tuple_to_list(V0),
        Tend = 120,
        {ok, Yj} = pq_jet:integrate(Rhs, t, Ys, 0, Y0, Tend, #{lets => Lets, digits => 25}),
        % the Jacobi integral is conserved, to the jet's precision
        C0 = pq_geopotential:jacobi_mp(M, Om, {P0, V0}, 120),
        [X, Y, Z, Vx, Vy, Vz] = Yj,
        C1 = pq_geopotential:jacobi_mp(M, Om, {{X, Y, Z}, {Vx, Vy, Vz}}, 120),
        Drift = abs(pq_mp:to_float(pq_mp:sub(C1, C0, 120)) / pq_mp:to_float(C0)),
        % 25-digit jets: the drift over 120 s is about 1e-20, far below double precision
        ?assert(Drift < 1.0e-18),
        ?assert(close(pq_geopotential:jacobi(M, Om, {P0, V0}), pq_mp:to_float(C0), 1.0e-14)),
        % the same motion by a float RK4 with the fast field (dt = 0.25 s), to a few nanometres
        Pr = pq_geopotential:prepare(M, #{}),
        F = fun({Px, Py, Pz, Ux, Uy, Uz}) ->
                {Ax, Ay, Az} = pq_geopotential:accel(Pr, {Px, Py, Pz}),
                {Ux, Uy, Uz, Ax + 2 * Om * Uy + Om * Om * Px, Ay - 2 * Om * Ux + Om * Om * Py, Az} end,
        Add = fun(A, B, H) -> list_to_tuple([element(I, A) + H * element(I, B) || I <- lists:seq(1, 6)]) end,
        Step = fun(S0, H) -> K1 = F(S0), K2 = F(Add(S0, K1, H / 2)), K3 = F(Add(S0, K2, H / 2)), K4 = F(Add(S0, K3, H)),
                             list_to_tuple([element(I, S0) + H / 6 * (element(I, K1) + 2 * element(I, K2) + 2 * element(I, K3) + element(I, K4))
                                            || I <- lists:seq(1, 6)]) end,
        Sf = lists:foldl(fun(_, S0) -> Step(S0, 0.25) end, list_to_tuple(Y0), lists:seq(1, Tend * 4)),
        [?assert(abs(element(I, Sf) - pq_mp:to_float(lists:nth(I, Yj))) < 1.0e-6) || I <- [1, 2, 3]]
    end}.

%% the straight-line code (pq_geopotential_unrolled) equals the general path for every unrolled degree, with and
%% without the central term, at points in every octant and over both poles
unrolled_test() ->
    Coef = fun(N, M) -> 1.0e-6 * math:sin(7.3 * N + 1.9 * M + 0.4) / (N * N) end,
    Pts = [{6.9e6, 0.0, 0.0}, {3.0e6, -4.0e6, 4.5e6}, {-2.0e6, 1.0e6, -6.5e6}, {0.0, 0.0, 7.1e6}, {0.0, 0.0, -6.8e6},
           {1.0, -2.0, 7.0e6}, {-5.1e6, -4.2e6, 1.3e6}],
    [begin
         C = maps:from_list([{{0, 0}, 1.0} | [{{N, M}, Coef(N, M)} || N <- lists:seq(2, Nmax), M <- lists:seq(0, N)]]),
         S = maps:from_list([{{N, M}, Coef(M, N)} || N <- lists:seq(2, Nmax), M <- lists:seq(1, N)]),
         Model = #{gm => 3.986004415e14, r => 6378136.46, n => Nmax, c => C, s => S},
         [begin
              Fast = pq_geopotential:prepare(Model, #{central => Central}),
              Gen = pq_geopotential:prepare(Model, #{central => Central, unrolled => false}),
              ?assertEqual(geo_unrolled, element(1, Fast)),
              ?assertEqual(geo, element(1, Gen)),
              [begin
                   {A, B, Cc} = pq_geopotential:accel(Fast, X), {Ea, Eb, Ec} = pq_geopotential:accel(Gen, X),
                   Scale = math:sqrt(Ea * Ea + Eb * Eb + Ec * Ec),
                   ?assert(lists:max([abs(A - Ea), abs(B - Eb), abs(Cc - Ec)]) =< 1.0e-14 * Scale)
               end || X <- Pts],
              ?assertEqual([pq_geopotential:accel(Fast, X) || X <- Pts], pq_geopotential:accel_many(Fast, Pts))
          end || Central <- [true, false]]
     end || Nmax <- lists:seq(2, pq_geopotential_unrolled:max_degree())],
    % beyond the unrolled degrees, prepare/2 takes the general path
    M11 = #{gm => 1.0, r => 1.0, n => 11, c => #{{2, 0} => -1.0e-3}, s => #{}},
    ?assertEqual(geo, element(1, pq_geopotential:prepare(M11, #{}))).

%% src/pq_geopotential_unrolled.erl is what tools/gen_geopotential_unrolled.erl writes
unrolled_generated_test() ->
    Root = filename:join([code:lib_dir(pq), "..", "..", "..", ".."]),
    Tmp = filename:join(Root, "_build/gen_unrolled_check"),
    ok = filelib:ensure_path(Tmp),
    {ok, gen_geopotential_unrolled, Bin} = compile:file(filename:join(Root, "tools/gen_geopotential_unrolled.erl"), [binary]),
    {module, _} = code:load_binary(gen_geopotential_unrolled, "gen_geopotential_unrolled.erl", Bin),
    ok = gen_geopotential_unrolled:write(Tmp),
    {ok, New} = file:read_file(filename:join(Tmp, "pq_geopotential_unrolled.erl")),
    {ok, Old} = file:read_file(filename:join(Root, "src/pq_geopotential_unrolled.erl")),
    ?assert(New =:= Old).
