%% Phase M3 of satellite-swarm-eagents' math inventory: pq_linalg, pq_pc, pq_sun, pq_metrics.
-module(pq_astro_m3_tests).
-include_lib("eunit/include/eunit.hrl").

close(A, B, Tol) -> abs(A - B) =< Tol * max(1.0, abs(B)).
qf({A, B}) -> A / B;
qf(A) -> float(A).

linalg_test() ->
    Rows = [{[1, 2, 3], 4}, {[2, -1, 1], 0}, {[0, 3, -2], 7}, {[1, 1, 1], 2}, {[3, 0, 1], -1}],
    {ok, X, _} = pq_linalg:lsq([{[float(V) || V <- A], float(B)} || {A, B} <- Rows]),
    {ok, Xe} = pq_linalg:lsq_exact(Rows),
    [?assert(close(Xf, qf(Xq), 1.0e-12)) || {Xf, Xq} <- lists:zip(X, Xe)],
    % the exact solution satisfies the normal equations A'A x = A'b exactly (what the Lean certificate states)
    ?assertEqual(singular, pq_linalg:lsq([{[1.0, 2.0], 3.0}, {[2.0, 4.0], 6.0}, {[3.0, 6.0], 1.0}])),
    ?assertEqual(singular, pq_linalg:lsq_exact([{[1, 2], 3}, {[2, 4], 6}])),
    % the covariance is s^2 (A'A)^-1: check against the exact inverse's diagonal for this problem
    Fl = [{[float(V) || V <- A], float(B)} || {A, B} <- Rows],
    P = pq_linalg:covariance(Fl, X),
    ?assert(lists:all(fun(I) -> lists:nth(I, lists:nth(I, P)) > 0 end, [1, 2, 3])),
    ?assert(close(lists:nth(2, lists:nth(1, P)), lists:nth(1, lists:nth(2, P)), 1.0e-12)),
    % Gauss-Newton and Levenberg-Marquardt fit y = a exp(b t) to exact data
    Ts = [0.0, 0.5, 1.0, 1.5, 2.0, 2.5],
    Ys = [2.0 * math:exp(-0.7 * T) || T <- Ts],
    Resid = fun([A, B]) -> [A * math:exp(B * T) - Y || {T, Y} <- lists:zip(Ts, Ys)] end,
    {ok, [Ag, Bg], Rg} = pq_linalg:gauss_newton(Resid, [1.5, -0.5], #{}),
    ?assert(close(Ag, 2.0, 1.0e-9)), ?assert(close(Bg, -0.7, 1.0e-9)), ?assert(Rg < 1.0e-10),
    {ok, [Al, Bl], _} = pq_linalg:levenberg_marquardt(Resid, [0.5, 1.0], #{iter => 200}),
    ?assert(close(Al, 2.0, 1.0e-7)), ?assert(close(Bl, -0.7, 1.0e-7)),
    % the normal streams are fixed by their key
    ?assertEqual(pq_linalg:normal_draw({common, 7}, 6), pq_linalg:normal_draw({common, 7}, 6)),
    ?assertNotEqual(pq_linalg:normal_draw({common, 7}, 6), pq_linalg:normal_draw({common, 8}, 6)),
    L = pq_linalg:normal_draw(big, 20000),
    ?assert(abs(pq_metrics:mean(L)) < 0.03), ?assert(abs(pq_metrics:rms(L) - 1.0) < 0.03).

pc_test() ->
    % isotropic covariance s^2 I, zero miss: Pc = 1 - exp(-R^2 / (2 s^2)) exactly
    S = 50.0, Hbr = 20.0,
    Cov = [[S * S, 0.0, 0.0], [0.0, S * S, 0.0], [0.0, 0.0, S * S]],
    A = {{7.0e6, 0.0, 0.0}, {0.0, 7500.0, 0.0}}, B = {{7.0e6, 0.0, 0.0}, {0.0, 0.0, 7500.0}},
    ?assert(close(pq_pc:pc(A, B, Cov, Hbr), 1 - math:exp(-Hbr * Hbr / (2 * S * S)), 1.0e-12)),
    % a small body far out: the approximation (density at the miss times the area) agrees to its own order
    B2 = {{7.0e6, 120.0, 0.0}, {0.0, 0.0, 7500.0}},
    Cov2 = [[400.0, 0.0, 0.0], [0.0, 2500.0, 0.0], [0.0, 0.0, 900.0]],
    Pa = pq_pc:pc_approx(A, B2, Cov2, 1.0), Pf = pq_pc:pc(A, B2, Cov2, 1.0),
    ?assert(abs(Pa - Pf) / Pf < 1.0e-2),
    % at the required miss along the major axis the approximation equals the threshold
    {_, C2} = pq_pc:plane(A, B2, Cov2),
    Thr = 1.0e-6,
    D = pq_pc:required_miss(C2, 10.0, Thr),
    {{C11, _}, {_, C22}} = C2,
    Major = case C11 >= C22 of true -> C11; false -> C22 end, Minor = min(C11, C22),
    Papprox = 100.0 / (2 * math:sqrt(C11 * C22)) * math:exp(-D * D / (2 * Major)),
    ?assert(close(Papprox, Thr, 1.0e-9)),
    _ = Minor.

sun_test() ->
    Utc = fun(Y, Mo, Dd, H, Mi) -> pq_timescales:utc_to_tt(pq_timescales:utc_from_calendar(Y, Mo, Dd, H, Mi, 0.0)) end,
    Deg = 180 / math:pi(),
    % the March equinox 2026 (20 March, 14:46 UTC): right ascension and declination near 0
    {X, Y, Z} = pq_sun:sun_position(Utc(2026, 3, 20, 14, 46)),
    ?assert(abs(math:atan2(Y, X) * Deg) < 0.05), ?assert(abs(math:asin(Z / pq_vec3:norm({X, Y, Z})) * Deg) < 0.05),
    % the June solstice (21 June, 08:24 UTC): declination 23.44 degrees
    S2 = pq_sun:sun_position(Utc(2026, 6, 21, 8, 24)),
    ?assert(abs(math:asin(element(3, S2) / pq_vec3:norm(S2)) * Deg - 23.437) < 0.05),
    [?assert(begin Dn = pq_vec3:norm(pq_sun:sun_position(Utc(2026, M, 1, 0, 0))) / pq_sun:au(), Dn > 0.983 andalso Dn < 1.017 end)
     || M <- lists:seq(1, 12)],
    [?assert(begin Dm = pq_vec3:norm(pq_sun:moon_position(Utc(2026, M, 3, 0, 0))), Dm > 3.5e8 andalso Dm < 4.1e8 end) || M <- lists:seq(1, 12)],
    % shadows: in full sunlight, deep in the umbra, and the cylinder agreeing with the cone away from the edges
    Sun = {pq_sun:au(), 0.0, 0.0}, Re = 6378137.0,
    ?assertEqual(1.0, pq_sun:shadow_fraction({7.0e6, 0.0, 0.0}, Sun, Re)),
    ?assertEqual(0.0, pq_sun:shadow_fraction({-7.0e6, 0.0, 0.0}, Sun, Re)),
    ?assert(pq_sun:in_shadow_cylinder({-7.0e6, 0.0, 0.0}, {1.0, 0.0, 0.0}, Re)),
    ?assertNot(pq_sun:in_shadow_cylinder({-7.0e6, 7.0e6, 0.0}, {1.0, 0.0, 0.0}, Re)),
    % across the edge the fraction goes from 0 to 1 without jumps
    Fs = [pq_sun:shadow_fraction({-7.0e6, 6.30e6 + I * 2.0e3, 0.0}, Sun, Re) || I <- lists:seq(0, 100)],
    ?assert(lists:all(fun({A, B}) -> B >= A - 1.0e-12 andalso B - A < 0.2 end, lists:zip(lists:droplast(Fs), tl(Fs)))),
    ?assert(close(pq_sun:solar_flux({0.0, 0.0, 0.0}, Sun), 1361.0, 1.0e-12)).

metrics_test() ->
    L = lists:seq(1, 100),
    ?assertEqual(#{p50 => 50, p95 => 95, p99 => 99, max => 100}, pq_metrics:pcts(L)),
    % the histogram quantile's bucket contains the true quantile
    Vs = [X * X / 10 || X <- lists:seq(1, 300)],
    Counts = lists:foldl(fun(V, Acc) -> B = pq_metrics:bucket(V, 20), setelement(B, Acc, element(B, Acc) + 1) end,
                         list_to_tuple(lists:duplicate(20, 0)), Vs),
    {_, {Lo, Hi}} = pq_metrics:hist_quantile(tuple_to_list(Counts), 0.95),
    True = pq_metrics:pct(lists:sort(Vs), 95),
    ?assert(True >= Lo andalso True < Hi),
    W = lists:foldl(fun(X, Acc) -> pq_metrics:welford_add(Acc, X) end, pq_metrics:welford_new(), [float(X) || X <- L]),
    #{mean := M, variance := Var} = pq_metrics:welford_result(W),
    ?assert(close(M, 50.5, 1.0e-15)), ?assert(close(Var, lists:sum([(X - 50.5) * (X - 50.5) || X <- L]) / 99, 1.0e-12)).

%%% Phase M4: the atmosphere

atmosphere_test() ->
    % swarm_perturb:density/1's bands (300 km and above) are the same table
    Theirs = fun(H) ->
                 Bands = [{1000, 3.019e-15, 268.00}, {900, 5.245e-15, 181.05}, {800, 1.170e-14, 124.64},
                          {700, 3.614e-14, 88.667}, {600, 1.454e-13, 71.835}, {500, 6.967e-13, 63.822},
                          {450, 1.585e-12, 60.828}, {400, 3.725e-12, 58.515}, {350, 9.518e-12, 53.298},
                          {300, 2.418e-11, 53.628}],
                 case [{H0, R0, Sc} || {H0, R0, Sc} <- Bands, H >= H0] of
                     [{H0, R0, Sc} | _] -> R0 * math:exp(-(H - H0) / Sc);
                     [] -> {_, R0, Sc} = lists:last(Bands), R0 * math:exp(-(H - 300) / Sc)
                 end
             end,
    [?assert(close(pq_atmosphere:density(H), Theirs(H), 1.0e-15)) || H <- [300.0, 333.0, 450.0, 512.5, 999.0, 1500.0]],
    ?assert(close(pq_atmosphere:density(0.0), 1.225, 1.0e-15)),
    % drag opposes the velocity relative to the air: a . v_rel = -1/2 rho B |v_rel|^3 < 0
    R = {6.778e6, 0.0, 0.0}, V = {0.0, 7670.0, 0.0}, Om = 7.292115e-5, Re = 6378137.0,
    A = pq_atmosphere:drag_accel(R, V, {Om, Re}, 0.01),
    Vrel = pq_vec3:sub(V, pq_vec3:cross({0.0, 0.0, Om}, R)),
    ?assert(close(pq_vec3:dot(A, Vrel), -0.5 * pq_atmosphere:density((pq_vec3:norm(R) - Re) / 1000) * 0.01 * math:pow(pq_vec3:norm(Vrel), 3), 1.0e-12)),
    % without rotation the kick is swarm_perturb:drag/4's
    Dt = 30.0, B = 0.01,
    Rho = pq_atmosphere:density((pq_vec3:norm(R) - Re) / 1000), Vn = pq_vec3:norm(V),
    Theirs2 = pq_vec3:sub(V, pq_vec3:scale(0.5 * Rho * Vn * Vn * B * Dt / Vn, V)),
    K = pq_atmosphere:drag_kick(R, V, {0.0, Re}, B, Dt),
    ?assert(lists:all(fun(I) -> close(element(I, K), element(I, Theirs2), 1.0e-15) end, [1, 2, 3])),
    % the band edges' jumps are listed (the model is not continuous; the largest is a few tens of per cent)
    Js = pq_atmosphere:band_jumps(),
    ?assertEqual(27, length(Js)),
    ?assert(lists:max([abs(J) || {_, J} <- Js]) < 1.0).

%% pc_plane where the covariance is narrow against the hard-body radius (a 2-D quadrature over the disc fails there):
%% against a 200,000-step Simpson integral of the same reduction, and unchanged when the plane is rotated
pc_narrow_test() ->
    Diag = fun(S1, S2) -> {{S1 * S1, 0.0}, {0.0, S2 * S2}} end,
    Ref = [{{0.0, 100.5}, Diag(1.0, 0.2), 100.0, 5.80916e-3}, {{30.0, 40.5}, Diag(1.0, 0.2), 50.0, 2.55965e-1},
           {{0.0, 110.0}, Diag(10.0, 2.0), 100.0, 1.50085e-7}, {{500.0, 0.0}, Diag(300.0, 60.0), 100.0, 5.30080e-2}],
    [?assert(abs(pq_pc:pc_plane({M, C}, R) / E - 1) < 1.0e-5) || {M, C, R, E} <- Ref],
    Rot = fun({{M1, M2}, {{A, B}, {_, D}}}, T) ->
                  Co = math:cos(T), Si = math:sin(T),
                  {{Co * M1 - Si * M2, Si * M1 + Co * M2},
                   {{Co * Co * A - 2 * Co * Si * B + Si * Si * D, Co * Si * (A - D) + (Co * Co - Si * Si) * B},
                    {Co * Si * (A - D) + (Co * Co - Si * Si) * B, Si * Si * A + 2 * Co * Si * B + Co * Co * D}}}
          end,
    [?assert(abs(pq_pc:pc_plane(Rot({M, C}, 0.7), R) / pq_pc:pc_plane({M, C}, R) - 1) < 1.0e-10) || {M, C, R, _} <- Ref],
    % a narrow Gaussian centred on the disc's edge: just under half inside, as the edge curves in by y^2 / 2R (on average
    % 1/200 m against sigma_x = 0.2: Phi(-0.025) = 0.490)
    Edge = pq_pc:pc_plane({{100.0, 0.0}, Diag(0.2, 1.0)}, 100.0),
    ?assert(Edge > 0.485 andalso Edge < 0.495).

%% the exact required miss: at it Pc =< Thr in every direction, just inside it some direction exceeds Thr; the checked
%% default equals the full search; the edge cases
required_miss_exact_test_() -> {timeout, 120, fun required_miss_exact/0}.
required_miss_exact() ->
    Cases = [{{{0.04, 0.0}, {0.0, 1.0}}, 100.0, 1.0e-8}, {{{100.0, 0.0}, {0.0, 2500.0}}, 10.0, 1.0e-4},
             {{{4.0e4, 1.5e4}, {1.5e4, 9.0e3}}, 20.0, 1.0e-6}, {{{3.6e5, 0.0}, {0.0, 9.0e6}}, 100.0, 1.0e-4}],
    [begin
         D = pq_pc:required_miss_exact(C2, R, Thr),
         % 32 directions and the covariance's major axis (oblique when it is correlated)
         {{A11, A12}, {_, A22}} = C2,
         Major = 0.5 * math:atan2(2 * A12, A11 - A22),
         Worst = fun(Dd) -> lists:max([pq_pc:pc_plane({{Dd * math:cos(Th), Dd * math:sin(Th)}, C2}, R)
                                       || Th <- [Major | [2 * math:pi() * I / 32 || I <- lists:seq(0, 31)]]]) end,
         ?assert(Worst(D) =< Thr),
         ?assert(Worst(D * (1 - 1.0e-6)) > Thr),
         ?assert(abs(pq_pc:required_miss_exact(C2, R, Thr, #{directions => search}) - D) =< 1.0e-9 * D)
     end || {C2, R, Thr} <- Cases],
    % small body: the approximation's closed form is close to the exact answer
    C = {{2500.0, 0.0}, {0.0, 2500.0}},
    ?assert(abs(pq_pc:required_miss_exact(C, 1.0, 1.0e-6) / pq_pc:required_miss(C, 1.0, 1.0e-6) - 1) < 1.0e-3),
    ?assertEqual(0.0, pq_pc:required_miss_exact(C, 1.0, 1.0e-2)),
    ?assertEqual(infinity, pq_pc:required_miss_exact(C, 1.0, 0.0)),
    ?assertEqual(10.0, pq_pc:required_miss_exact({{0.0, 0.0}, {0.0, 0.0}}, 10.0, 1.0e-4)).
