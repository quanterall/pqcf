%% The atmosphere and drag (request from satellite-swarm-eagents, math inventory area 5; phase M4): the exponential
%% atmosphere by altitude bands (D. A. Vallado, Fundamentals of Astrodynamics and Applications, table 8-4: base
%% altitude, base density, scale height; swarm_perturb:density/1 uses its bands from 300 km), drag with the
%% atmosphere's rotation, and the band model's discontinuities.
%%
%%   rho(h) = rho0 exp(-(h - h0) / H) in the band [h0, next h0)
%%   a_drag = -1/2 rho B |v_rel| v_rel,  v_rel = v - w x r (the atmosphere turning with the Earth), B = Cd A / m
%% The bands are fitted independently, so rho jumps at their edges (band_jumps/0 lists the relative jumps); a smooth
%% empirical model (NRLMSISE-00, JB2008) is a later phase.
-module(pq_atmosphere).
-export([bands/0, density/1, drag_accel/4, drag_kick/5, band_jumps/0]).

%% [{h0 km, rho0 kg/m^3, H km}], ascending
bands() ->
    [{0, 1.225, 7.249}, {25, 3.899e-2, 6.349}, {30, 1.774e-2, 6.682}, {40, 3.972e-3, 7.554}, {50, 1.057e-3, 8.382},
     {60, 3.206e-4, 7.714}, {70, 8.770e-5, 6.549}, {80, 1.905e-5, 5.799}, {90, 3.396e-6, 5.382}, {100, 5.297e-7, 5.877},
     {110, 9.661e-8, 7.263}, {120, 2.438e-8, 9.473}, {130, 8.484e-9, 12.636}, {140, 3.845e-9, 16.149},
     {150, 2.070e-9, 22.523}, {180, 5.464e-10, 29.740}, {200, 2.789e-10, 37.105}, {250, 7.248e-11, 45.546},
     {300, 2.418e-11, 53.628}, {350, 9.518e-12, 53.298}, {400, 3.725e-12, 58.515}, {450, 1.585e-12, 60.828},
     {500, 6.967e-13, 63.822}, {600, 1.454e-13, 71.835}, {700, 3.614e-14, 88.667}, {800, 1.170e-14, 124.64},
     {900, 5.245e-15, 181.05}, {1000, 3.019e-15, 268.00}].

%% kg/m^3 at altitude H km (below 0: the sea-level band)
density(H) ->
    {H0, R0, Sc} = case [B || {H0, _, _} = B <- bands(), H >= H0] of
                       [] -> hd(bands());
                       L -> lists:last(L)
                   end,
    R0 * math:exp(-(H - H0) / Sc).

%% the drag acceleration at R (m) with velocity V (m/s, inertial), the Earth turning at Omega (rad/s) about z, radius
%% Re (m), ballistic coefficient B = Cd A / m (m^2/kg)
drag_accel(R, V, {Omega, Re}, B) ->
    Vrel = pq_vec3:sub(V, pq_vec3:cross({0.0, 0.0, Omega}, R)),
    Rho = density((pq_vec3:norm(R) - Re) / 1000),
    pq_vec3:scale(-0.5 * Rho * B * pq_vec3:norm(Vrel), Vrel).

%% the velocity after a drag kick of Dt seconds (swarm_perturb:drag/4, Omega = 0 there): V + Dt a_drag
drag_kick(R, V, {Omega, Re}, B, Dt) -> pq_vec3:add(V, pq_vec3:scale(Dt, drag_accel(R, V, {Omega, Re}, B))).

%% the relative jump at each band edge: [{h km, rho from above / rho from below - 1}]
band_jumps() ->
    Bs = bands(),
    [{H1, R1 / (R0 * math:exp(-(H1 - H0) / S0)) - 1} || {{H0, R0, S0}, {H1, R1, _}} <- lists:zip(lists:droplast(Bs), tl(Bs))].
