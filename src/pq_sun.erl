%% The Sun and the Moon, shadows and solar flux (request from satellite-swarm-eagents, math inventory area 7; phase M3).
%%
%%   sun_position(Tt) and moon_position(Tt): geocentric, mean equator and equinox of date, metres; the low-precision
%%   formulas of the Astronomical Almanac (D. A. Vallado, Fundamentals of Astrodynamics and Applications, algorithms 29
%%   and 31: the Sun to about 0.01 degree, the Moon to about 0.3 degree)
%%   in_shadow_cylinder(R, SunUnit, Re): the cylinder model (swarm_power:in_sun/2's complement)
%%   shadow_fraction(R, SunPos, Re): the fraction of the Sun's disc visible, with umbra and penumbra (conical model:
%%   O. Montenbruck, E. Gill, Satellite Orbits, 3.4.2), 1 in sunlight, 0 in the umbra
%%   solar_flux(R, SunPos): 1361 W/m^2 times (1 au / distance)^2
-module(pq_sun).
-export([sun_position/1, moon_position/1, in_shadow_cylinder/3, shadow_fraction/3, solar_flux/2, au/0]).

-define(AU, 149597870700.0).
-define(DEG, 0.017453292519943295).
-define(RSUN, 6.957e8).

au() -> ?AU.

%% Tt: a two-part TT Julian date {D1, D2}
sun_position({D1, D2}) ->
    T = ((D1 - 2451545.0) + D2) / 36525.0,
    L = 280.460 + 36000.771 * T,
    M = (357.5291092 + 35999.05034 * T) * ?DEG,
    Lam = (L + 1.914666471 * math:sin(M) + 0.019994643 * math:sin(2 * M)) * ?DEG,
    R = (1.000140612 - 0.016708617 * math:cos(M) - 0.000139589 * math:cos(2 * M)) * ?AU,
    Eps = (23.439291 - 0.0130042 * T) * ?DEG,
    {R * math:cos(Lam), R * math:cos(Eps) * math:sin(Lam), R * math:sin(Eps) * math:sin(Lam)}.

moon_position({D1, D2}) ->
    T = ((D1 - 2451545.0) + D2) / 36525.0,
    S = fun(A, B) -> math:sin((A + B * T) * ?DEG) end, C = fun(A, B) -> math:cos((A + B * T) * ?DEG) end,
    Lam = (218.32 + 481267.8813 * T + 6.29 * S(134.9, 477198.85) - 1.27 * S(259.2, -413335.38)
           + 0.66 * S(235.7, 890534.23) + 0.21 * S(269.9, 954397.70) - 0.19 * S(357.5, 35999.05) - 0.11 * S(186.6, 966404.05)) * ?DEG,
    Phi = (5.13 * S(93.3, 483202.03) + 0.28 * S(228.2, 960400.87) - 0.28 * S(318.3, 6003.18) - 0.17 * S(217.6, -407332.20)) * ?DEG,
    Par = (0.9508 + 0.0518 * C(134.9, 477198.85) + 0.0095 * C(259.2, -413335.38) + 0.0078 * C(235.7, 890534.23)
           + 0.0028 * C(269.9, 954397.70)) * ?DEG,
    Dist = 6378137.0 / math:sin(Par),
    Eps = (23.439291 - 0.0130042 * T) * ?DEG,
    L = math:cos(Phi) * math:cos(Lam),
    Mm = math:cos(Eps) * math:cos(Phi) * math:sin(Lam) - math:sin(Eps) * math:sin(Phi),
    N = math:sin(Eps) * math:cos(Phi) * math:sin(Lam) + math:cos(Eps) * math:sin(Phi),
    {Dist * L, Dist * Mm, Dist * N}.

%% the cylinder: behind the Earth (r . s < 0) and within Re of the Sun line through the Earth's centre
in_shadow_cylinder(R, S, Re) ->
    D = pq_vec3:dot(R, S),
    D < 0.0 andalso pq_vec3:norm(pq_vec3:sub(R, pq_vec3:scale(D, S))) =< Re.

%% the visible fraction of the Sun's disc seen from R (Earth a sphere of radius Re): the overlap of the two discs
shadow_fraction(R, SunPos, Re) ->
    Rs = pq_vec3:sub(SunPos, R),
    A = math:asin(min(1.0, ?RSUN / pq_vec3:norm(Rs))),          % the Sun's apparent radius
    B = math:asin(min(1.0, Re / pq_vec3:norm(R))),               % the Earth's
    C = math:acos(max(-1.0, min(1.0, -pq_vec3:dot(R, Rs) / (pq_vec3:norm(R) * pq_vec3:norm(Rs))))),   % their separation
    if
        A + B =< C -> 1.0;
        C =< B - A -> 0.0;                                       % total eclipse
        C =< A - B -> 1.0 - B * B / (A * A);                     % annular: the Earth inside the Sun's disc
        true ->
            X = (C * C + A * A - B * B) / (2 * C),
            Y = math:sqrt(max(0.0, A * A - X * X)),
            Area = A * A * math:acos(X / A) + B * B * math:acos((C - X) / B) - C * Y,
            1.0 - Area / (math:pi() * A * A)
    end.

solar_flux(R, SunPos) ->
    D = pq_vec3:norm(pq_vec3:sub(SunPos, R)),
    1361.0 * (?AU / D) * (?AU / D).
