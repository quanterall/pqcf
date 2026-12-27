%% The electron-to-photon conversion of a photon collider, event by event: a bunch of electrons crosses a focused laser pulse and every
%% electron may scatter several times. pq_compton has the photon spectrum of one scattering in closed form; here are repeated
%% scattering, the absorption of several laser photons at once, and the shapes of the bunch and of the pulse.
%%
%% With x the photon's share of the electron's energy, v = x/(1 - x), lambda = 4 E w0/me^2 and xi^2 the laser's strength
%% (xi = e <A^2>^(1/2)/me), the rate for the absorption of n photons of helicity hL by an electron of helicity he is, over that of
%% one classical scattering length, C_n = 4 (F1 + he hL F2) for v < v_n = n lambda/(1 + xi^2), with w = r (1 - r), r = v/v_n,
%%   F1 = -J_n^2/xi^2 + (1 + v^2/(2 (1 + v))) K/2,       K = J_(n-1)^2 + J_(n+1)^2 - 2 J_n^2,   J_n = J_n(2 n xi sqrt(w/(1 + xi^2))),
%%   F2 = (1/2 - r) v (1 + v/2)/(1 + v) M,               M = J_(n-1)^2 - J_(n+1)^2,
%%   F3 = (1/2 - r) (1 + v^2/(2 (1 + v))) M,             F4 = -v/(1 + v) J_n^2/xi^2 + v (1 + v/2)/(2 (1 + v)) K,
%%   F5 = -v^2/(1 + v) J_n^2/xi^2,
%% the photon's mean helicity (hL F3 + he F4)/(F1 + he hL F2) and the electron's after it (he (F1 + F5) + hL F2)/(F1 + he hL F2)
%% (Y. S. Tsai, Phys. Rev. D 48, 96 (1993), https://doi.org/10.1103/PhysRevD.48.96, as written in the manual of CAIN 2.44).
%% For xi -> 0 only n = 1 is left, J_1^2/xi^2 -> w, K -> 1, M -> 1, and C_1 is the numerator of pq_compton's spectrum (Lean 4).
%%
%% An electron's flights are drawn with an upper bound of the rate, at the pulse's peak; one rejection then decides whether it
%% scatters and at which photon energy, so there are no time steps and no tables. The electrons' helicities are +1 or -1, drawn
%% from their mean after every scattering.
%%   Not modelled: pairs from photons on the laser beam or on each other, the bunches' fields, transverse electron spin. The laser's
%% linear polarisation (pt) is for the linear regime, nph = 0; the photon then has the azimuthal mean of xi3.
-module(pq_photon_collider).
-export([convert/1, spectrum/3, functions/4, cross_section/2, strength/2, bessel/2]).
-export_type([photon/0, electron/0]).

-type photon() :: #{energy := float(), generation := pos_integer(), xi2 := float(), xi3 := float(), position := {float(), float(), float()},
                    slope := {float(), float()}, harmonic := pos_integer()}.
-type electron() :: #{energy := float(), generation := pos_integer(), helicity := 1 | -1, position := {float(), float(), float()}, slope := {float(), float()}}.

-define(PI, 3.141592653589793).
-define(RE2, 7.940787682e-30).                                          % classical electron radius squared, m^2
-define(HBARC, 1.973269804e-7).                                         % eV m
-define(EV, 1.602176634e-19).
-define(C, 299792458.0).
-define(MU0, 1.25663706212e-6).

%% options: energy (GeV), laser (photon energy, eV), electrons (their number), pe, pg, pt (as pq_compton), nph (0: linear Compton
%% scattering; n: up to n laser photons, |pg| = 1), intensity (W/m^2 at the peak) or pulse (energy, J), sigma_t (the pulse's rms length,
%% m), rayleigh (m), crossing (rad), sigma_z, emittance {x, y} (normalised, m rad), beta {x, y} (m), distance (from the laser's focus to
%% the bunch's, m, default 0), cut (of all Gaussians, default 2.5), seed, copies (processes), electron_mass (MeV).
%%   The bunch moves along +s; positions are where a photon was made, relative to the bunch's focus
-spec convert(map()) -> #{photons := [photon()], electrons := [electron()]}.
convert(Opts) ->
    L = setup(Opts), N = maps:get(electrons, Opts), Copies = maps:get(copies, Opts, 8), Seed = maps:get(seed, Opts, 1), Me = self(),
    Ps = [spawn_link(fun() -> Me ! {self(), run(N div Copies + (if I =< N rem Copies -> 1; true -> 0 end), pq_sde:stream({Seed, I, 1}), L, [], [])} end)
          || I <- lists:seq(1, Copies)],
    Rs = [receive {P, R} -> R end || P <- Ps],
    #{photons => lists:append([A || {A, _} <- Rs]), electrons => lists:append([B || {_, B} <- Rs])}.

setup(#{energy := E, laser := W} = O) ->
    Get = fun(K, D) -> maps:get(K, O, D) end,
    Me = Get(electron_mass, 0.51099895), Pg = float(Get(pg, 0)), Pt = float(Get(pt, 0)), Pe = float(Get(pe, 0)), Nph = Get(nph, 0),
    abs(Pe) =< 1 andalso Pg * Pg + Pt * Pt =< 1 + 1.0e-12 orelse error({pq_photon_collider, {polarisation, Pe, Pg, Pt}}),
    Nph =:= 0 orelse abs(Pg) == 1 orelse error({pq_photon_collider, {nonlinear_needs_circular, Pg}}),
    Lam = 2 * ?PI * ?HBARC / W, Zr = maps:get(rayleigh, O), St = maps:get(sigma_t, O), Var = Lam * Zr / (4 * ?PI),
    I0 = case O of #{intensity := I} -> float(I); #{pulse := U} -> U * ?C / (math:pow(2 * ?PI, 1.5) * Var * St) end,
    Gamma = E * 1.0e3 / Me, {Ex, Ey} = Get(emittance, {0.0, 0.0}), {Bx, By} = Get(beta, {1.0, 1.0}),
    #{e => float(E), me => Me * 1.0e-3, w => float(W), pe => Pe, pg => Pg, pt => Pt, nph => Nph, i0 => I0, var => Var, zr => Zr, st => St,
      angle => float(Get(crossing, 0)), cut => float(Get(cut, 2.5)), sz => float(Get(sigma_z, 0)), focus => -float(Get(distance, 0)),
      size => {math:sqrt(Ex / Gamma * Bx), math:sqrt(Ey / Gamma * By)}, div_ => {math:sqrt(Ex / Gamma / Bx), math:sqrt(Ey / Gamma / By)}}.

%% the photons' spectrum in N bins of x = energy / E over 0 =< x =< 1, norm 1, for pq_compton:tabulated/2. Photons may carry a weight,
%% such as the density of the other beam where they arrive
-spec spectrum([photon() | {number(), photon()}], number(), pos_integer()) -> [{float(), float(), float()}].
spectrum(Photons, E, N) ->
    {M, T} = lists:foldl(fun(P, {M0, T0}) ->
                                 {W, #{energy := En, xi2 := A, xi3 := B}} = case P of {_, _} -> P; _ -> {1, P} end,
                                 {maps:update_with(min(N - 1, trunc(N * En / E)), fun({D, S2, S3}) -> {D + W, S2 + W * A, S3 + W * B} end, {W, W * A, W * B}, M0), T0 + W}
                         end, {#{}, 0}, Photons),
    T > 0 orelse error({pq_photon_collider, no_photons}),
    [begin {D, A, B} = maps:get(I, M, {0, 0, 0}), {D * N / T, A * N / T, B * N / T} end || I <- lists:seq(0, N - 1)].

%% xi^2 of a laser of the given intensity (W/m^2) and photon energy (eV)
-spec strength(number(), number()) -> float().
strength(I, W) -> A = ?HBARC / W / 510998.95, I * ?MU0 * ?C * A * A.

run(0, _, _, Ph, El) -> {Ph, El};
run(N, S0, #{size := {Sx, Sy}, div_ := {Dx, Dy}, sz := Sz, pe := Pe, cut := Cut} = L, Ph, El) ->
    {[X, Y, Xp, Yp, Z], S1} = normals(5, Cut, S0, []), {U, S2} = rand:uniform_s(S1),
    % at the time t the electron is at s = t + z, x = x0 + x' s; it meets the pulse's centre, which is at the laser's focus at t = focus
    Er = {maps:get(e, L), if U < (1 + Pe) / 2 -> 1; true -> -1 end, {X * Sx, Y * Sy, Z * Sz}, {Xp * Dx, Yp * Dy}, 1},
    {Last, New, S3} = fly(start(L, Z * Sz), Er, L, S2, []),
    {E, He, {X0, Y0, _}, Sl, G} = Last, run(N - 1, S3, L, New ++ Ph, [#{energy => E, generation => G, helicity => He, position => {X0, Y0, 0.0}, slope => Sl} | El]).

normals(0, _, S, Acc) -> {Acc, S};
normals(N, Cut, S, Acc) -> {X, S1} = rand:normal_s(S), if abs(X) > Cut -> normals(N, Cut, S1, Acc); true -> normals(N - 1, Cut, S1, [X | Acc]) end.

%% the times between which an electron at t + z can be inside the pulse
start(#{focus := F, st := St, cut := Cut, angle := A}, Z) -> F - Z / 2 - 1.02 * Cut * St / (1 + math:cos(A)) - 0.001 * abs(Z).
stop(#{focus := F, st := St, cut := Cut, angle := A}, Z) -> F - Z / 2 + 1.02 * Cut * St / (1 + math:cos(A)) + 0.001 * abs(Z).

%% the intensity over the peak's seen at (x, y, s) at the time t
pulse({X, Y, S}, T, #{focus := F, var := V, zr := Zr, st := St, cut := Cut, angle := A}) ->
    % the laser moves along (0, -sin a, -cos a); the coordinate zeta along it from the focus
    Ds = S - F, Sa = math:sin(A), Ca = math:cos(A), Zeta = -Y * Sa - Ds * Ca, Eta = Y * Ca - Ds * Sa, R = V * (1 + Zeta * Zeta / (Zr * Zr)),
    Q = (X * X + Eta * Eta) / R, D = (Zeta - (T - F)) / St,
    if Q > Cut * Cut; abs(D) > Cut -> 0.0; true -> V / R * math:exp(-(Q + D * D) / 2) end.

fly(T, {E, He, {X, Y, Z}, {Xp, Yp}, G} = El, #{me := Me, w := W, i0 := I0, angle := A, nph := Nph, pg := Pg} = L, S0, Acc) ->
    Lam = 4.0e-9 * E * W / (Me * Me), Lz = math:log(1 + max(1, Nph) * Lam), Bound = if Nph =:= 0 -> 2.0; true -> 2.5 end,
    Flux = I0 / (W * ?EV * ?C) * (1 + math:cos(A)), K = 2 * ?PI * ?RE2 / Lam * Lz, {U, S1} = rand:uniform_s(S0),
    T1 = T - math:log(U) / (Flux * K * Bound), S = T1 + Z, Pos = {X + Xp * S, Y + Yp * S, S},
    case T1 > stop(L, Z) of
        true -> {El, Acc, S1};
        false ->
            I = pulse(Pos, T1, L), {R, S2} = rand:uniform_s(S1), V = math:exp(R * Lz) - 1,
            Xi2 = if Nph =:= 0 -> 0.0; true -> I * strength(I0, W) end,
            Ws = if I > 0 -> [{N, F, F1 + He * Pg * F2} || N <- lists:seq(1, max(1, Nph)), {F1, F2, _, _, _} = F <- [functions(N, V, Lam, Xi2)]]; true -> [] end,
            P = I * 4 * lists:sum([F || {_, _, F} <- Ws]) / (1 + V) / Bound, P =< 1 orelse error({pq_photon_collider, {bound, P, Xi2, V}}),
            {R2, S3} = rand:uniform_s(S2),
            if R2 >= P -> fly(T1, El, L, S3, Acc);
               true ->
                    {N, {F1, F2, F3, F4, F5}, F} = choose(R2 / P * lists:sum([F0 || {_, _, F0} <- Ws]), Ws),
                    X1 = V / (1 + V), H2 = (He * (F1 + F5) + Pg * F2) / F, {R3, S4} = rand:uniform_s(S3), {Ph, S5} = rand:uniform_s(S4),
                    Vn = N * Lam / (1 + Xi2), Th = Me / E * math:sqrt(max(0.0, (1 + Xi2) * (Vn / V - 1))), Phi = 2 * ?PI * Ph,
                    {Tx, Ty} = {Th * math:cos(Phi), Th * math:sin(Phi)}, Rr = V / Lam,
                    Photon = #{energy => X1 * E, generation => G + 1, harmonic => N, xi2 => (Pg * F3 + He * F4) / F, xi3 => maps:get(pt, L) * Rr * Rr / (2 * F),
                               position => Pos, slope => {Xp + Tx, Yp + Ty}},
                    {Nx, Ny} = {Xp - V * Tx, Yp - V * Ty},
                    fly(T1, {E * (1 - X1), if R3 < (1 + H2) / 2 -> 1; true -> -1 end, {element(1, Pos) - Nx * S, element(2, Pos) - Ny * S, Z}, {Nx, Ny}, G + 1},
                        L, S5, [Photon | Acc])
            end
    end.

choose(_, [Last]) -> Last;
choose(R, [{_, _, F} = A | L]) -> if R < F -> A; true -> choose(R - F, L) end.

%% {F1, F2, F3, F4, F5} for the absorption of n laser photons; zeros above the kinematic limit
-spec functions(pos_integer(), float(), float(), float()) -> {float(), float(), float(), float(), float()}.
functions(N, V, Lam, Xi2) ->
    R = V * (1 + Xi2) / (N * Lam), W = R * (1 - R),
    {J, K, M} =
        if W < 0; N > 1, Xi2 == 0 -> {0.0, 0.0, 0.0};
           Xi2 == 0 -> {W, 1.0, 1.0};
           true ->
                Z = 2 * N * math:sqrt(Xi2 * W / (1 + Xi2)), [A, B, C] = [X * X || X <- [bessel(N - 1, Z), bessel(N, Z), bessel(N + 1, Z)]],
                {B / Xi2, A + C - 2 * B, A - C}
        end,
    Q = 1 + V * V / (2 * (1 + V)), H = V * (1 + V / 2) / (1 + V), O = V / (1 + V),
    {Q * K / 2 - J, (0.5 - R) * H * M, (0.5 - R) * Q * M, H * K / 2 - O * J, -V * O * J}.

%% J_n(z) for z =< n + 2 by its power series
-spec bessel(non_neg_integer(), float()) -> float().
bessel(N, Z) -> H = Z / 2, series(1, N, -H * H, lists:foldl(fun(K, A) -> A * H / K end, 1.0, lists:seq(1, N)), 0.0).

series(_, _, _, T, Acc) when abs(T) =< 1.0e-17 * abs(Acc) -> Acc;
series(K, N, Q, T, Acc) -> series(K + 1, N, Q, T * Q / (K * (K + N)), Acc + T).

%% the total cross section of linear Compton scattering in m^2, for lambda = x0 and the product of the two helicities
-spec cross_section(float(), float()) -> float().
cross_section(Lam, P) -> #{norm := D} = pq_compton:beam(#{x0 => Lam, pe => P, pg => 1}), 2 * ?PI * ?RE2 / Lam * D.
