%% Phase M2 of satellite-swarm-eagents' math inventory: pq_relative, pq_approach, pq_roots, pq_rocket.
-module(pq_astro_m2_tests).
-include_lib("eunit/include/eunit.hrl").

-define(MU, 3.986004418e14).

close(A, B, Tol) -> abs(A - B) =< Tol * max(1.0, abs(B)).
close3(A, B, Tol) -> lists:all(fun(I) -> close(element(I, A), element(I, B), Tol) end, [1, 2, 3]).

chief() -> pq_kepler:circular(?MU, 7.0e6, 0.9, 0.3, 0.0).

relative_test_() ->
    {timeout, 120, fun() ->
        {Rc, Vc} = Chief = chief(),
        N = pq_relative:mean_motion(?MU, Chief),
        % the round trip RTN -> inertial -> RTN
        Rel = {{120.0, -350.0, 80.0}, {0.05, -0.1, 0.02}},
        Dep = pq_relative:from_rtn(Chief, element(1, Rel), element(2, Rel)),
        {P, V} = pq_relative:to_rtn(Chief, Dep),
        ?assert(close3(P, element(1, Rel), 1.0e-9)), ?assert(close3(V, element(2, Rel), 1.0e-9)),
        % HCW against the full two-body relative motion over a quarter orbit: linear motion, metres apart at most
        T = math:pi() / (2 * N),
        {ok, Rc1, Vc1, _} = pq_kepler:propagate(?MU, Rc, Vc, T),
        {ok, Rd1, Vd1, _} = pq_kepler:propagate(?MU, element(1, Dep), element(2, Dep), T),
        {Pt, _} = pq_relative:to_rtn({Rc1, Vc1}, {Rd1, Vd1}),
        {Ph, _} = pq_relative:hcw(N, Rel, T),
        ?assert(pq_vec3:norm(pq_vec3:sub(Pt, Ph)) < 0.1),
        % HCW in closed form = the exponential of its equations' matrix
        A = {{0.0, 0.0, 0.0, 1.0, 0.0, 0.0}, {0.0, 0.0, 0.0, 0.0, 1.0, 0.0}, {0.0, 0.0, 0.0, 0.0, 0.0, 1.0},
             {3 * N * N, 0.0, 0.0, 0.0, 2 * N, 0.0}, {0.0, 0.0, 0.0, -2 * N, 0.0, 0.0}, {0.0, 0.0, -N * N, 0.0, 0.0, 0.0}},
        {Pe, Ve} = pq_relative:propagate_linear(A, Rel, 2000.0),
        {Pc, Vcf} = pq_relative:hcw(N, Rel, 2000.0),
        ?assert(close3(Pe, Pc, 1.0e-10)), ?assert(close3(Ve, Vcf, 1.0e-10)),
        % Schweighart-Sedwick without J2 is HCW
        Co = pq_relative:ss_coefficients(?MU, 6378137.0, 0.0, 7.0e6, 0.9),
        {Ps, _} = pq_relative:propagate_linear(pq_relative:ss_matrix(Co, none), Rel, 2000.0),
        ?assert(close3(Ps, Pc, 1.0e-10)),
        % the along-track drift over one orbit is -3 pi x_c
        {Xc, _} = pq_relative:centres(N, Rel),
        {{_, Y1, _}, _} = pq_relative:hcw(N, Rel, 2 * math:pi() / N),
        ?assert(close(Y1 - element(2, element(1, Rel)), -3 * math:pi() * Xc, 1.0e-9)),
        % a helix with beta = alpha is the projected circular orbit
        M = #{yc => 30.0, rho => 200.0, alpha => 0.4},
        ?assertEqual(pq_relative:pco(N, 30.0, 200.0, 0.4, 900.0), pq_relative:target(N, M, 900.0))
    end}.

approach_test() ->
    A0 = {0.0, 0.0, 0.0}, A1 = {10.0, 0.0, 0.0}, B0 = {5.0, 3.0, -1.0}, B1 = {5.0, -3.0, 1.0},
    D = pq_approach:segments_min(A0, A1, B0, B1),
    Brute = lists:min([pq_vec3:norm(pq_vec3:sub(pq_vec3:add(A0, pq_vec3:scale(T, pq_vec3:sub(A1, A0))),
                                                pq_vec3:add(B0, pq_vec3:scale(T, pq_vec3:sub(B1, B0))))) || I <- lists:seq(0, 100000), T <- [I / 100000]]),
    ?assert(abs(D - Brute) < 1.0e-6),
    % the closest approach of two orbits against a fine scan
    {Ra, Va} = pq_kepler:circular(?MU, 7.0e6, 0.9, 0.3, 0.0),
    {Rb, Vb} = pq_kepler:circular(?MU, 7.0005e6, 1.0, 0.3, 0.01),
    Dist = fun(T) -> {ok, R1, _, _} = pq_kepler:propagate(?MU, Ra, Va, T), {ok, R2, _, _} = pq_kepler:propagate(?MU, Rb, Vb, T),
                     pq_vec3:norm(pq_vec3:sub(R1, R2)) end,
    #{miss := Miss} = pq_approach:closest(Dist, 0.0, 6000.0, 60.0, #{}),
    Fine = lists:min([Dist(T * 0.5) || T <- lists:seq(0, 12000)]),
    ?assert(Miss =< Fine + 1.0e-3),
    % the radial band contains every radius of the orbit
    {Re, Ve} = pq_kepler:from_keplerian(?MU, #{a_m => 8.0e6, e => 0.1, i_rad => 0.5, raan_rad => 1.0, argp_rad => 2.0, m_rad => 0.3}),
    {Peri, Apo} = pq_approach:radial_band(?MU, Re, Ve),
    ?assert(close(Peri, 7.2e6, 1.0e-12)), ?assert(close(Apo, 8.8e6, 1.0e-12)),
    Rs = [begin {ok, R, _, _} = pq_kepler:propagate(?MU, Re, Ve, T * 60.0), pq_vec3:norm(R) end || T <- lists:seq(0, 120)],
    ?assert(lists:min(Rs) >= Peri - 1.0e-3), ?assert(lists:max(Rs) =< Apo + 1.0e-3).

roots_test() ->
    % the least x with x^2 >= 2: sqrt 2 from above
    {ok, X} = pq_roots:search(fun(V) -> V * V end, 2.0, 10.0, #{x0 => 0.01, bisections => 50}),
    ?assert(X >= math:sqrt(2.0)), ?assert(X - math:sqrt(2.0) < 1.0e-12),
    ?assertEqual(error, pq_roots:search(fun(V) -> V end, 20.0, 10.0, #{x0 => 1.0})),
    {ok, R} = pq_roots:brent(fun(V) -> math:cos(V) - V end, 0.0, 1.0, #{}),
    ?assert(abs(R - 0.7390851332151607) < 1.0e-12),
    ?assertEqual({error, not_bracketed}, pq_roots:brent(fun(V) -> V * V + 1 end, -1.0, 1.0, #{})),
    {Xm, _} = pq_roots:golden_min(fun(V) -> (V - 0.3) * (V - 0.3) end, -1.0, 2.0, #{iter => 60}),
    ?assert(abs(Xm - 0.3) < 1.0e-9).

rocket_test() ->
    Isp = 220.0, M0 = 500.0,
    Dv = pq_rocket:delta_v(M0, 480.0, Isp),
    ?assert(close(pq_rocket:propellant(M0, Isp, Dv), 20.0, 1.0e-12)),
    % the burn's duration against an RK4 integration of m' = -mdot, v' = T/m
    T = 1.0, Mdot = pq_rocket:mass_flow(T, Isp),
    Dur = pq_rocket:burn_duration(M0, T, Isp, 2.0),
    H = Dur / 10000,
    [_, Vend] = lists:foldl(fun(_, Y) -> pq_integrators:rk4(fun(_, [M, _]) -> [-Mdot, T / M] end, 0.0, Y, H) end, [M0, 0.0], lists:seq(1, 10000)),
    ?assert(close(Vend, 2.0, 1.0e-10)),
    ?assert(close(pq_rocket:burn_duration_first_order(M0, T, 2.0), Dur, 1.0e-2)),
    % vis-viva: the exact dv for a small change of a is the first-order one to second order
    V = math:sqrt(?MU / 7.0e6),
    ?assert(close(pq_rocket:dv_for_sma(?MU, 7.0e6, 7.0e6, 7.001e6), pq_rocket:dv_for_sma_first_order(V, {7.0e6, 1000.0}), 1.0e-3)),
    % Gauss's da/dt equals the energy identity 2 a^2 (v . F) / mu (F inertial)
    {R, Vv} = pq_kepler:from_keplerian(?MU, #{a_m => 7.5e6, e => 0.05, i_rad => 0.7, raan_rad => 1.0, argp_rad => 0.5, m_rad => 1.1}),
    {Ur, Ut, Un} = pq_relative:frame(R, Vv),
    F = {1.0e-4, 2.0e-4, -5.0e-5},
    Fi = pq_vec3:add(pq_vec3:add(pq_vec3:scale(element(1, F), Ur), pq_vec3:scale(element(2, F), Ut)), pq_vec3:scale(element(3, F), Un)),
    #{a := Da} = pq_rocket:gauss_rates(?MU, {R, Vv}, F),
    ?assert(close(Da, 2 * 7.5e6 * 7.5e6 * pq_vec3:dot(Vv, Fi) / ?MU, 1.0e-9)).
