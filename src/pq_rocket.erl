%% Burns and orbit changes (request from satellite-swarm-eagents, math inventory area 12; phase M2): the rocket
%% equation, burn durations, jet power, vis-viva and the station-keeping burn, Gauss's variational equations.
%%
%%   Tsiolkovsky: dv = Isp g0 ln(m0 / m1); the propellant for dv: m0 (1 - exp(-dv / (Isp g0)))
%%   constant thrust T, mass flow mdot = T / (Isp g0): the duration for dv is (m0 / mdot)(1 - exp(-dv / (Isp g0)));
%%   the first-order duration m0 dv / T (swarm_avoid:burn_s/2) is its limit for small dv
%%   jet power T Isp g0 / (2 eta) (eta the efficiency), energy = power x duration
%%   vis-viva v^2 = mu (2/r - 1/a): changing a from a0 to a1 at radius r takes v(a1) - v(a0) along the velocity; for
%%   a circular orbit and small da the first-order dv = v da / (2a) (sat_entity:sk_decision/3)
%%   Gauss's variational equations (D. A. Vallado, Fundamentals of Astrodynamics and Applications, 9.3): the rates of
%%   a, e, i, Omega, omega, M under a perturbing acceleration {R, T, N} in the RTN frame.
-module(pq_rocket).
-export([g0/0, delta_v/3, propellant/3, mass_flow/2, burn_duration/4, burn_duration_first_order/3, jet_power/3,
         vis_viva_speed/3, dv_for_sma/4, dv_for_sma_first_order/2, gauss_rates/3]).

g0() -> 9.80665.

delta_v(M0, M1, Isp) when M1 > 0, M1 =< M0 -> Isp * g0() * math:log(M0 / M1).
propellant(M0, Isp, Dv) -> M0 * (1 - math:exp(-Dv / (Isp * g0()))).
mass_flow(Thrust, Isp) -> Thrust / (Isp * g0()).
burn_duration(M0, Thrust, Isp, Dv) -> propellant(M0, Isp, Dv) / mass_flow(Thrust, Isp).
burn_duration_first_order(M0, Thrust, Dv) -> M0 * Dv / Thrust.
jet_power(Thrust, Isp, Eta) -> Thrust * Isp * g0() / (2 * Eta).

vis_viva_speed(Mu, R, A) -> math:sqrt(Mu * (2 / R - 1 / A)).
dv_for_sma(Mu, R, A0, A1) -> vis_viva_speed(Mu, R, A1) - vis_viva_speed(Mu, R, A0).
%% {V, A, Da}: the first-order relation dv = v da / (2a) (circular orbit)
dv_for_sma_first_order(V, {A, Da}) -> V * Da / (2 * A).

%% the rates of the classical elements under the acceleration {Fr, Ft, Fn} (RTN) at the state {R, V}:
%% #{a, e, i, raan, argp, m} per second (bound, non-circular, non-equatorial orbits)
gauss_rates(Mu, {R, V}, {Fr, Ft, Fn}) ->
    {ok, #{a_m := A, e := E, i_rad := I, argp_rad := W, m_rad := _M}} = pq_kepler:keplerian(Mu, R, V),
    H = pq_vec3:norm(pq_vec3:cross(R, V)),
    P = H * H / Mu,
    Rn = pq_vec3:norm(R),
    N = math:sqrt(Mu / (A * A * A)),
    % true anomaly from the position and the eccentricity vector
    Ev = pq_vec3:scale(1 / Mu, pq_vec3:sub(pq_vec3:scale(pq_vec3:dot(V, V) - Mu / Rn, R), pq_vec3:scale(pq_vec3:dot(R, V), V))),
    Up = pq_vec3:unit(pq_vec3:cross(R, V)),
    Nu = math:atan2(pq_vec3:dot(pq_vec3:cross(Ev, R), Up) / E, pq_vec3:dot(Ev, R) / E),
    U = W + Nu,
    Sn = math:sin(Nu), Cn = math:cos(Nu),
    Da = 2 * A * A / H * (E * Sn * Fr + P / Rn * Ft),
    De = (P * Sn * Fr + ((P + Rn) * Cn + Rn * E) * Ft) / H,
    Di = Rn * math:cos(U) / H * Fn,
    Draan = Rn * math:sin(U) / (H * math:sin(I)) * Fn,
    Dargp = (-P * Cn * Fr + (P + Rn) * Sn * Ft) / (H * E) - Rn * math:sin(U) * math:cos(I) / (H * math:sin(I)) * Fn,
    B = A * math:sqrt(1 - E * E),
    Dm = N + B / (A * H * E) * ((P * Cn - 2 * Rn * E) * Fr - (P + Rn) * Sn * Ft),
    #{a => Da, e => De, i => Di, raan => Draan, argp => Dargp, m => Dm}.
