%% Phase M1 of satellite-swarm-eagents' math inventory: pq_vec3, pq_kepler, pq_zonal, pq_timescales, pq_integrators.
%% Against published worked examples (H. D. Curtis, Orbital Mechanics for Engineering Students, Example 3.7), an
%% independent integration (pq_jet's Taylor method), their own closed forms, and the formulas of swarm_orbit and
%% swarm_perturb.
-module(pq_astro_m1_tests).
-include_lib("eunit/include/eunit.hrl").

-define(MU, 3.986004418e14).
-define(RE, 6378137.0).

close(A, B, Tol) -> abs(A - B) =< Tol * max(1.0, abs(B)).
close3(A, B, Tol) -> lists:all(fun(I) -> close(element(I, A), element(I, B), Tol) end, [1, 2, 3]).
f3(T) -> list_to_tuple([pq_mp:to_float(X) || X <- tuple_to_list(T)]).

%%% vectors

vec3_test() ->
    A = {1.5, -2.0, 0.25}, B = {0.3, 4.0, -1.0},
    ?assert(abs(pq_vec3:dot(pq_vec3:cross(A, B), A)) < 1.0e-14),
    ?assert(close(pq_vec3:norm(pq_vec3:unit(A)), 1.0, 1.0e-15)),
    % the angle stays accurate near 0 and pi (acos would not)
    ?assert(close(pq_vec3:angle({1.0, 0.0, 0.0}, {1.0, 1.0e-9, 0.0}), 1.0e-9, 1.0e-12)),
    ?assert(close(pq_vec3:angle({1.0, 0.0, 0.0}, {-1.0, 1.0e-9, 0.0}), math:pi() - 1.0e-9, 1.0e-15)),
    [?assert(pq_vec3:mod2pi(X) >= 0 andalso pq_vec3:mod2pi(X) < 2 * math:pi()) || X <- [-7.0, -1.0e-17, 0.0, 6.283185307179586, 100.0]],
    ?assert(close3(f3(pq_vec3:cross_mp(A, B, 100)), pq_vec3:cross(A, B), 1.0e-15)).

%%% two-body motion

%% Curtis, Example 3.7 (mu = 398600 km^3/s^2, r0 = (7000, -12124, 0) km, v0 = (2.6679, 4.6210, 0) km/s): 60 minutes
%% later r = (-3297.8, 7413.4, 0) km and v_x = -8.2977 km/s, the book's figures (from inputs given to five; the full
%% check of the propagation is the comparison with the Taylor integration below)
curtis_test() ->
    {ok, R, V, _} = pq_kepler:propagate(398600.0, {7000.0, -12124.0, 0.0}, {2.6679, 4.6210, 0.0}, 3600.0),
    ?assert(abs(element(1, R) + 3297.8) < 0.1), ?assert(abs(element(2, R) - 7413.4) < 0.1),
    ?assert(abs(element(1, V) + 8.2977) < 2.0e-4).

%% against pq_jet's Taylor integration of r'' = -mu r / r^3 (30 digits): an ellipse and a hyperbola
against_taylor_test_() ->
    {timeout, 300, fun() ->
        Rhs = [{sym, vx}, {sym, vy}, {sym, vz} |
               [{mul, [-?MU, {sym, C}, {pow, {add, [{pow, {sym, x}, 2}, {pow, {sym, y}, 2}, {pow, {sym, z}, 2}]}, {rat, -3, 2}}]} || C <- [x, y, z]]],
        [begin
             {ok, Yj} = pq_jet:integrate(Rhs, t, [x, y, z, vx, vy, vz], 0, tuple_to_list(R0) ++ tuple_to_list(V0), Dt, #{digits => 30}),
             [X, Y, Z, Vx, Vy, Vz] = [pq_mp:to_float(Q) || Q <- Yj],
             {ok, R, V, _} = pq_kepler:propagate(?MU, R0, V0, Dt),
             ?assert(close3(R, {X, Y, Z}, 1.0e-10)), ?assert(close3(V, {Vx, Vy, Vz}, 1.0e-10)),
             {ok, Rm, Vm, _} = pq_kepler:propagate_mp(?MU, R0, V0, Dt, 120),
             ?assert(close3(f3(Rm), {X, Y, Z}, 1.0e-14)), ?assert(close3(f3(Vm), {Vx, Vy, Vz}, 1.0e-14))
         end || {R0, V0, Dt} <- [{{7.0e6, 1.0e5, 2.0e5}, {-100.0, 6500.0, 3500.0}, 4000.0},       % ellipse
                                 {{7.0e6, 0.0, 0.0}, {0.0, 11500.0, 1000.0}, 3000.0}]]                % hyperbola
    end}.

elements_test() ->
    [begin
         {R, V} = pq_kepler:from_keplerian(?MU, El),
         {ok, El2} = pq_kepler:keplerian(?MU, R, V),
         [?assert(close(maps:get(K, El2), maps:get(K, El), 1.0e-9)) || K <- [a_m, e, i_rad, raan_rad, argp_rad, m_rad]]
     end || El <- [#{a_m => 7.2e6, e => 0.01, i_rad => 0.9, raan_rad => 1.2, argp_rad => 2.0, m_rad => 0.5},
                   #{a_m => 2.6e7, e => 0.7, i_rad => 1.1, raan_rad => 4.0, argp_rad => 5.0, m_rad => 3.0}]],
    {ok, #{e := Ec}} = pq_kepler:keplerian(?MU, {7.0e6, 0.0, 0.0}, {0.0, math:sqrt(?MU / 7.0e6), 0.0}),
    ?assert(Ec < 1.0e-12),
    ?assertEqual({error, not_bound}, pq_kepler:keplerian(?MU, {7.0e6, 0.0, 0.0}, {0.0, 12000.0, 0.0})).

%% swarm_orbit:circular/4's closed form
circular_test() ->
    {A, Inc, Raan, U} = {7.0e6, 0.9, 1.3, 2.2},
    Vc = math:sqrt(?MU / A),
    {Cu, Su} = {math:cos(U), math:sin(U)}, {Ci, Si} = {math:cos(Inc), math:sin(Inc)}, {Co, So} = {math:cos(Raan), math:sin(Raan)},
    Rw = {A * (Co * Cu - So * Su * Ci), A * (So * Cu + Co * Su * Ci), A * Su * Si},
    Vw = {Vc * (-Co * Su - So * Cu * Ci), Vc * (-So * Su + Co * Cu * Ci), Vc * Cu * Si},
    {R, V} = pq_kepler:circular(?MU, A, Inc, Raan, U),
    ?assert(close3(R, Rw, 1.0e-14)), ?assert(close3(V, Vw, 1.0e-14)).

%% the series near zero against the closed forms, and the pq_mp series against both
stumpff_test() ->
    [begin
         {S, C} = pq_kepler:stumpff(Z),
         {Sm, Cm} = pq_kepler:stumpff_mp(Z, 120),
         ?assert(close(pq_mp:to_float(Sm), S, 1.0e-13)), ?assert(close(pq_mp:to_float(Cm), C, 1.0e-13))
     end || Z <- [-30.0, -1.0, -1.0e-7, 0.0, 1.0e-7, 2.0, 35.0]].

%%% zonal terms

zonal_test() ->
    J2 = 1.08263e-3,
    R = {7.0e6, 1.2e6, 2.3e6}, {X, Y, Z} = R,
    R2 = X * X + Y * Y + Z * Z, K = -?MU / (R2 * math:sqrt(R2)) * 1.5 * J2 * ?RE * ?RE / R2, Z2 = Z * Z / R2,
    ?assert(close3(pq_zonal:accel(?MU, ?RE, #{2 => J2}, {0.0, 0.0, 1.0}, R), {K * X * (1 - 5 * Z2), K * Y * (1 - 5 * Z2), K * Z * (3 - 5 * Z2)}, 1.0e-13)),
    % degrees 2..8 about a tilted axis: the acceleration is the gradient of the potential
    Ax = pq_vec3:unit({0.1, -0.2, 1.0}),
    Js = #{2 => J2, 3 => -2.53e-6, 4 => -1.62e-6, 5 => -2.3e-7, 6 => 5.4e-7, 7 => -3.5e-7, 8 => -2.0e-7},
    U = fun(Q) -> pq_zonal:potential(?MU, ?RE, Js, Ax, Q) end,
    H = 1.0,
    Num = {(U({X + H, Y, Z}) - U({X - H, Y, Z})) / 2, (U({X, Y + H, Z}) - U({X, Y - H, Z})) / 2, (U({X, Y, Z + H}) - U({X, Y, Z - H})) / 2},
    ?assert(close3(pq_zonal:accel(?MU, ?RE, Js, Ax, R), Num, 1.0e-6)),
    ?assert(close3(f3(pq_zonal:accel_mp(?MU, ?RE, Js, Ax, R, 120)), pq_zonal:accel(?MU, ?RE, Js, Ax, R), 1.0e-14)),
    % swarm_perturb's P2..P4 and derivatives
    Uu = 0.37,
    {P, D} = pq_zonal:legendre(4, Uu),
    ?assert(close(lists:nth(3, P), (3 * Uu * Uu - 1) / 2, 1.0e-15)),
    ?assert(close(lists:nth(5, P), (35 * math:pow(Uu, 4) - 30 * Uu * Uu + 3) / 8, 1.0e-15)),
    ?assert(close(lists:nth(4, D), (15 * Uu * Uu - 3) / 2, 1.0e-15)),
    ?assert(close(lists:nth(5, D), (140 * math:pow(Uu, 3) - 60 * Uu) / 8, 1.0e-15)),
    % u_rate without J2 is the mean motion
    {Rc, Vc} = pq_kepler:circular(?MU, 7.0e6, 0.9, 0.0, 0.0),
    ?assert(close(pq_zonal:u_rate(?MU, ?RE, 0.0, Rc, Vc), math:sqrt(?MU / math:pow(7.0e6, 3)), 1.0e-14)).

%%% time scales

timescales_test() ->
    ?assertEqual(37, pq_timescales:tai_minus_utc(60000)),
    ?assertEqual(32, pq_timescales:tai_minus_utc(51179)),
    ?assertEqual(10, pq_timescales:tai_minus_utc(41317)),
    ?assertThrow({timescales, {before_1972, _}}, pq_timescales:tai_minus_utc(41000)),
    % J2000 (TT) is 2000-01-01T11:58:55.816 UTC (TAI - UTC = 32 s, TT - TAI = 32.184 s)
    ?assert(abs(pq_timescales:seconds_since_j2000_tt({2000, 1, 1, 11, 58, 55.816})) < 1.0e-5),
    % round trips, including the leap second at the end of 2016
    [begin
         Utc = pq_timescales:utc_from_calendar(Y, Mo, D, H, Mi, S),
         {Y2, Mo2, D2, H2, Mi2, S2} = pq_timescales:utc_to_calendar(Utc),
         ?assertEqual({Y, Mo, D, H, Mi}, {Y2, Mo2, D2, H2, Mi2}),
         ?assert(abs(S2 - S) < 1.0e-5),
         {_, Back} = pq_timescales:tt_to_utc(pq_timescales:utc_to_tt(Utc)),
         ?assert(abs(Back - element(2, Utc)) < 1.0e-10)
     end || {Y, Mo, D, H, Mi, S} <- [{2026, 12, 10, 3, 4, 5.25}, {2016, 12, 31, 23, 59, 60.5}, {2017, 1, 1, 0, 0, 0.5}, {1999, 12, 31, 23, 59, 59.0}]],
    % across the leap second: 2016-12-31T23:59:60 and 2017-01-01T00:00:00 UTC are one TAI second apart
    {_, A} = pq_timescales:utc_to_tai(pq_timescales:utc_from_calendar(2016, 12, 31, 23, 59, 60)),
    {_, B} = pq_timescales:utc_to_tai(pq_timescales:utc_from_calendar(2017, 1, 1, 0, 0, 0)),
    ?assert(abs((B - A) * 86400 - 1.0) < 1.0e-5).

%%% integrators

integrators_test_() ->
    {timeout, 120, fun() ->
        % RK4 on y' = y: the error falls 16 times when the step halves
        F = fun(_, [Y]) -> [Y] end,
        Err = fun(N) -> [Y] = lists:foldl(fun(I, Yy) -> pq_integrators:rk4(F, (I - 1) / N, Yy, 1 / N) end, [1.0], lists:seq(1, N)),
                        abs(Y - math:exp(1.0)) end,
        Ratio = Err(20) / Err(40),
        ?assert(Ratio > 15 andalso Ratio < 17),
        % RK4 at P bits on the same problem
        [Ym] = pq_integrators:rk4_mp(fun(_, Yy) -> Yy end, 0, [1], {1, 10}, 120),
        ?assert(close(pq_mp:to_float(Ym), 1 + 0.1 + 0.005 + 0.1 * 0.1 * 0.1 / 6 + 0.0001 / 24, 1.0e-15)),
        % Dormand-Prince on the harmonic oscillator, ten periods
        Osc = fun(_, [X, V]) -> [V, -X] end,
        {ok, [X1, V1], _} = pq_integrators:dopri5(Osc, 0.0, [1.0, 0.0], 20 * math:pi(), #{rtol => 1.0e-12, atol => 1.0e-14}),
        ?assert(abs(X1 - 1.0) < 1.0e-9), ?assert(abs(V1) < 1.0e-9),
        % Yoshida's composition is of order 4 on the oscillator split into drift x += v h and kick v -= x h
        Drift = fun([X, V], H, _) -> [X + V * H, V] end, Kick = fun([X, V], H, _) -> [X, V - X * H] end,
        YErr = fun(N) -> [X, _] = lists:foldl(fun(I, S) -> pq_integrators:yoshida4(Drift, Kick, S, 1 / N, (I - 1) / N) end, [1.0, 0.0], lists:seq(1, N)),
                         abs(X - math:cos(1.0)) end,
        Yr = YErr(10) / YErr(20),
        ?assert(Yr > 14 andalso Yr < 18),
        {W0, W1} = pq_integrators:yoshida_weights(),
        ?assert(abs(W0 + 2 * W1 - 1) < 1.0e-15), ?assert(abs(math:pow(W0, 3) + 2 * math:pow(W1, 3)) < 1.0e-14)
    end}.

%% the prepared zonal path (the J2 closed form, and the flat recursion) equals accel/5
zonal_prepared_test() ->
    Mu = 3.986004418e14, Re = 6378137.0,
    Axes = [{0.0, 0.0, 1.0}, {0.002472042844974808, -7.032171205638982e-6, 0.9999969444726925}, pq_vec3:unit({0.3, -0.5, 0.8})],
    Pts = [{6928137.0, 0.0, 0.0}, {3.0e6, 4.0e6, 4.5e6}, {-2.0e6, 1.0e6, -6.5e6}, {0.0, 0.0, 7.0e6}, {1.0, 2.0, -6.9e6}],
    Sets = [#{2 => 1.08262668e-3}, #{2 => 1.08262668e-3, 3 => -2.53265649e-6, 4 => -1.61962159e-6},
            maps:from_list([{N, 1.0e-6 / N} || N <- lists:seq(2, 9)]), #{3 => -2.53265649e-6}],
    [begin
         P = pq_zonal:prepare(Mu, Re, Js, K),
         {A, B, C} = pq_zonal:accel(P, X), {Ea, Eb, Ec} = pq_zonal:accel(Mu, Re, Js, K, X),
         Scale = math:sqrt(Ea * Ea + Eb * Eb + Ec * Ec),
         ?assert(lists:max([abs(A - Ea), abs(B - Eb), abs(C - Ec)]) =< 1.0e-14 * Scale)
     end || Js <- Sets, K <- Axes, X <- Pts],
    ?assertEqual(zonal_j2, element(1, pq_zonal:prepare(Mu, Re, #{2 => 1.0e-3}, {0.0, 0.0, 1.0}))),
    ?assertEqual(zonal, element(1, pq_zonal:prepare(Mu, Re, #{2 => 1.0e-3, 3 => 1.0e-6}, {0.0, 0.0, 1.0}))).
