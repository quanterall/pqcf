%% One-loop renormalisation of the electroweak theory in the on-shell scheme with alpha(0): transverse self-energies of the gauge
%% bosons, counterterms and Delta r. Feynman gauge; formulas and conventions of A. Denner, https://arxiv.org/abs/0709.1075
%% (couplings: photon -Q, Z g- = (I3 - sw^2 Q)/(sw cw) and g+ = -sw/cw Q).
%%   Everything is in units of mW, {pole, finite part} at the scale mW and without the factor alpha/(4 pi). Real parts only. The quark
%% masses are effective parameters: they set the hadronic part of the vacuum polarisation, so results with alpha(0) depend on them.
-module(pq_ew).
-export([parameters/0, model/1, fermions/1, couplings/3, self_energy/3, vacuum_polarisation/1, counterterms/1, delta_r/1, delta_alpha/2, b0/3, c0/1, triangle/3]).
-export_type([model/0]).

-type pair() :: {float(), float()}.
%% squared masses in units of mW^2; fermions {colours, Q, I3, m^2}
-type model() :: #{sw := float(), cw := float(), z := float(), h := float(), fermions := [{1 | 3, number(), float(), float()}]}.

-define(PI, 3.141592653589793).

%% GeV; the fermion masses are SANC's (https://arxiv.org/abs/2111.11490)
-spec parameters() -> map().
parameters() ->
    maps:merge(#{me => 0.5109990e-3, mmu => 0.105658, mtau => 1.77705, mu => 0.062, md => 0.083, mc => 1.5, ms => 0.215, mt => 173.8, mb => 4.7},
               pq_ee_born:parameters()).

-spec model(map()) -> model().
model(P0) ->
    #{mw := Mw, mz := Mz, mh := Mh} = P = maps:merge(parameters(), P0), C = Mw / Mz, C < 1 orelse error({pq_ew, {masses, Mw, Mz}}),
    #{sw => math:sqrt(1 - C * C), cw => C, z => 1 / (C * C), h => Mh * Mh / (Mw * Mw), fermions => fermions(P)}.

-spec fermions(map()) -> [{1 | 3, number(), float(), float()}].
fermions(#{mw := Mw} = P) ->
    M = fun(K) -> X = maps:get(K, P) / Mw, X * X end,
    [{1, 0, 0.5, 0.0} || _ <- [e, mu, tau]] ++ [{1, -1, -0.5, M(K)} || K <- [me, mmu, mtau]]
        ++ [{3, 2 / 3, 0.5, M(K)} || K <- [mu, mc, mt]] ++ [{3, -1 / 3, -0.5, M(K)} || K <- [md, ms, mb]].

%% {g-, g+}: the Z's coupling to a left- and a right-handed fermion
-spec couplings(number(), number(), model()) -> {float(), float()}.
couplings(Q, I3, #{sw := S, cw := C}) -> {(I3 - S * S * Q) / (S * C), -S / C * Q}.

%% Sigma_T(k2)
-spec self_energy(aa | az | zz | ww, float(), model()) -> pair().
self_energy(az, K, #{sw := S, cw := C, fermions := Fs} = Mo) ->
    C2 = C * C,
    scale(-1, sum([scale(-2 / 3 * N * Q * (Gm + Gp), vector(K, M)) || {N, Q, I, M} <- Fs, Q /= 0, K /= 0, {Gm, Gp} <- [couplings(Q, I, Mo)]] ++
                  [scale(-1 / (3 * S * C), sum([scale((9 * C2 + 0.5) * K + 12 * C2 + 4, b(K, 1.0, 1.0)), scale(2 - 12 * C2, b(0, 1.0, 1.0)), {0.0, K / 3}]))]));
self_energy(aa, K, #{fermions := Fs}) ->
    scale(-1, sum([scale(4 / 3 * N * Q * Q, vector(K, M)) || {N, Q, _, M} <- Fs, Q /= 0, K /= 0] ++ [scale(3 * K + 4, b(K, 1.0, 1.0)), scale(-4, b(0, 1.0, 1.0))]));
self_energy(zz, K, #{sw := S, cw := C, z := Z, h := H, fermions := Fs} = Mo) ->
    C2 = C * C, S2 = S * S,
    scale(-1, sum([sum([scale(2 / 3 * N * (Gm * Gm + Gp * Gp), vector(K, M)), scale(N * M / (2 * S2 * C2), b(K, M, M))])
                   || {N, Q, I, M} <- Fs, {Gm, Gp} <- [couplings(Q, I, Mo)]] ++
                  [scale(1 / (6 * S2 * C2), sum([scale((18 * C2 * C2 + 2 * C2 - 0.5) * K + 24 * C2 * C2 + 16 * C2 - 10, b(K, 1.0, 1.0)),
                                                 scale(-(24 * C2 * C2 - 8 * C2 + 2), b(0, 1.0, 1.0)), {0.0, (4 * C2 - 1) * K / 3}])),
                   scale(1 / (12 * S2 * C2), higgs(K, Z, H))]));
self_energy(ww, K, #{sw := S, cw := C, z := Z, h := H, fermions := Fs}) ->
    C2 = C * C, S2 = S * S, Up = [M || {3, _, 0.5, M} <- Fs], Down = [M || {3, _, -0.5, M} <- Fs],
    Doublet = fun(N, U, D) ->
                      scale(N / (3 * S2), sum([scale((U + D) / 2 - K, b(K, U, D)), {0.0, K / 3}, mass(U), mass(D), difference(K, U, D, (U - D) * (U - D) / 2)]))
              end,
    scale(-1, sum([Doublet(1, 0.0, M) || {1, -1, _, M} <- Fs] ++ [Doublet(3, U, D) || {U, D} <- lists:zip(Up, Down)] ++
                  [scale(2 / 3, sum([scale(2 + 5 * K, b(K, 1.0, 0.0)), scale(-2, b(0, 1.0, 1.0)), difference(K, 1.0, 0.0, -1), {0.0, K / 3}])),
                   scale(1 / (12 * S2), sum([scale((40 * C2 - 1) * K + 16 * C2 + 54 - 10 * Z, b(K, 1.0, Z)), scale(-(16 * C2 + 2), sum([mass(1.0), mass(Z)])),
                                             {0.0, (4 * C2 - 1) * 2 / 3 * K}, difference(K, 1.0, Z, -(8 * C2 + 1) * (1 - Z) * (1 - Z))])),
                   scale(1 / (12 * S2), higgs(K, 1.0, H))])).

%% a fermion pair with vector couplings; it vanishes at k2 = 0
vector(K, M) -> sum([scale(-(K + 2 * M), b(K, M, M)), scale(2, mass(M)), {0.0, K / 3}]).

%% a boson of mass squared M and the Higgs boson
higgs(K, M, H) ->
    sum([scale(2 * H - 10 * M - K, b(K, M, H)), scale(-2, mass(M)), scale(-2, mass(H)), difference(K, M, H, -(M - H) * (M - H)), {0.0, -2 / 3 * K}]).

mass(M) when M == 0 -> {0.0, 0.0};
mass(M) -> scale(M, b(0, M, M)).

%% F (B0(k2) - B0(0)) / k2
difference(K, A, B, F) -> scale(F / K, sum([b(K, A, B), scale(-1, b(0, A, B))])).

%% d Sigma_AA / d k2 at 0
-spec vacuum_polarisation(model()) -> pair().
vacuum_polarisation(#{fermions := Fs}) ->
    scale(-1, sum([scale(-4 / 3 * N * Q * Q, b(0, M, M)) || {N, Q, _, M} <- Fs, Q /= 0] ++ [scale(3, b(0, 1.0, 1.0)), {0.0, 2 / 3}])).

%% charge ze; field renormalisation aa, az, za, zz; masses squared relative to mW^2 and mZ^2; s = delta sw / sw;
%% gm, gp = the electron's counterterms delta g-, delta g+ without the charge's
-spec counterterms(model()) -> #{atom() => pair()}.
counterterms(#{sw := S, cw := C, z := Z} = Mo) ->
    Az0 = self_energy(az, 0.0, Mo), Aa = vacuum_polarisation(Mo), E = 1.0e-4 * Z,
    Dw = self_energy(ww, 1.0, Mo), Dz = scale(1 / Z, self_energy(zz, Z, Mo)),
    Ds = scale(C * C / (2 * S * S), sum([Dz, scale(-1, Dw)])), Gp = scale(S / C / (C * C), Ds),
    #{ze => sum([scale(0.5, Aa), scale(-S / C / Z, Az0)]), aa => scale(-1, Aa), za => scale(2 / Z, Az0), az => scale(-2 / Z, self_energy(az, Z, Mo)),
      zz => scale(-1 / (2 * E), sum([self_energy(zz, Z + E, Mo), scale(-1, self_energy(zz, Z - E, Mo))])),
      mw => Dw, mz => Dz, s => Ds, gp => Gp, gm => sum([Gp, scale(-0.5 / (S * C) * (S * S - C * C) / (C * C), Ds)])}.

%% the correction to muon decay without the QED part of the Fermi theory; finite. Times alpha/(4 pi) it is Delta r, and a correction
%% relative to a Born cross section with n factors alpha(G_mu) is n Delta r below the one with alpha(0)
-spec delta_r(model()) -> pair().
delta_r(#{sw := S, cw := C, z := Z, fermions := Fs} = Mo) ->
    S2 = S * S, C2 = C * C, #{mw := Dw, mz := Dz} = counterterms(Mo),
    % Sigma_W(0): the limit of B0' in closed form
    Ferm = sum([scale(N / (3 * S2), at_zero(U, D)) || {N, U, D} <- [{1, 0.0, M} || {1, -1, _, M} <- Fs] ++
                                                                   [{3, U, D} || {U, D} <- lists:zip([M || {3, _, 0.5, M} <- Fs], [M || {3, _, -0.5, M} <- Fs])]]),
    H = maps:get(h, Mo),
    Bos = sum([scale(2 / 3, sum([scale(2, b(0, 1.0, 0.0)), scale(-2, b(0, 1.0, 1.0)), {0.0, -slope(1.0, 0.0)}])),
               scale(1 / (12 * S2), sum([scale(16 * C2 + 54 - 10 * Z, b(0, 1.0, Z)), scale(-(16 * C2 + 2), sum([mass(1.0), mass(Z)])),
                                         {0.0, -(8 * C2 + 1) * (1 - Z) * (1 - Z) * slope(1.0, Z)}])),
               scale(1 / (12 * S2), sum([scale(2 * H - 10, b(0, 1.0, H)), scale(-2, mass(1.0)), scale(-2, mass(H)), {0.0, -(1 - H) * (1 - H) * slope(1.0, H)}]))]),
    sum([vacuum_polarisation(Mo), scale(-C2 / S2, sum([Dz, scale(-1, Dw)])), scale(-1, sum([Ferm, Bos])), scale(-1, Dw),
         scale(2 * C / S / Z, self_energy(az, 0.0, Mo)), {0.0, (6 + (7 - 4 * S2) / (2 * S2) * math:log(C2)) / S2}]).

at_zero(U, D) -> sum([scale((U + D) / 2, b(0, U, D)), mass(U), mass(D), {0.0, (U - D) * (U - D) / 2 * slope(U, D)}]).

%% d B0 / d k2 at 0
slope(A, B) when A == B -> 1 / (6 * A);
slope(A, B) when A == 0 -> 1 / (2 * B);
slope(A, B) when B == 0 -> 1 / (2 * A);
slope(A, B) -> D = A - B, (A + B) / (2 * D * D) - A * B / (D * D * D) * math:log(A / B).

b(K, A, B) -> {1.0, b0(K, A, B)}.

%% the finite part of Re B0(k2; A, B), squared masses, scale 1
-spec b0(number(), number(), number()) -> float().
b0(K, A, B) when A == 0, B == 0 -> 2 - math:log(abs(K));
b0(K, A, B) when K == 0, A == B -> -math:log(A);
b0(K, A, B) when A == 0 -> b0(K, B, A);
b0(K, A, B) when K == 0, B == 0 -> 1 - math:log(A);
b0(K, A, B) when K == 0 -> 1 - (A * math:log(A) - B * math:log(B)) / (A - B);
b0(K, A, B) when B == 0, K == A -> 2 - math:log(A);
b0(K, A, B) when B == 0 -> 2 - math:log(A) + (A / K - 1) * math:log(abs(1 - K / A));
b0(K, A, B) ->
    M = math:sqrt(A * B), X = A + B - K, L = X * X - 4 * A * B, C = 2 - math:log(M) + (A - B) / K * math:log(math:sqrt(B / A)),
    % |X| + root, not X + root: for light masses the two cancel and the logarithm would be noise
    if L >= 0 -> R = math:sqrt(L), C + (if X > 0 -> R; true -> -R end) / K * math:log((abs(X) + R) / (2 * M));
       true -> R = math:sqrt(-L), C - R / K * math:acos(X / (2 * M)) end.

%% s Re C0(0, 0, s) with three equal masses 1
-spec c0(float()) -> float().
c0(S) when S > 4 -> A = 2 * math:acosh(math:sqrt(S) / 2), (A * A - ?PI * ?PI) / 2;
c0(S) when S >= 0 -> A = 2 * math:asin(math:sqrt(S) / 2), -A * A / 2.

%% the fermion triangle with a real photon, a boson of virtuality K2 with a vector and one of virtuality Q2 with an axial coupling:
%%   int_0^1 dx int_0^(1-x) dy x y / (x (1 - x) K2 + x y (Q2 - K2) - m^2),
%% the only integral left when the vector currents are conserved
-spec triangle(float(), float(), float()) -> float().
triangle(K2, Q2, M) when M > 0 ->
    D = Q2 - K2, 1 / (2 * D) - (K2 / 2 * (b0(K2, M, M) - b0(Q2, M, M)) - M * (c0(Q2 / M) - c0(K2 / M))) / (D * D);
triangle(K2, Q2, _) -> D = Q2 - K2, 1 / (2 * D) - K2 / 2 * math:log(Q2 / K2) / (D * D).

scale(C, {P, F}) -> {C * P, C * F}.

sum(L) -> {lists:sum([P || {P, _} <- L]), lists:sum([F || {_, F} <- L])}.

%% Delta alpha(Q2), GeV^2, one loop, real part: leptons and quarks with the masses of parameters(); positive in Q2 < 0,
%%   alpha/(3 pi) sum_f N Q^2 (-5/3 - x + (1 + x/2) b log|(b + 1)/(b - 1)|), x = 4 m^2/Q2, b = (1 - x)^(1/2);
%% between 0 and the threshold b is imaginary and b log becomes 2 b' atan(1/b')
-spec delta_alpha(float(), map()) -> float().
delta_alpha(Q2, P0) when Q2 =/= 0 ->
    #{alpha := Al} = P = maps:merge(parameters(), P0),
    Al / (3 * ?PI) * lists:sum(
        [begin
             X = 4 * M * M / Q2, D = 1 - X,
             BL = if D > 0 -> B = math:sqrt(D), B * math:log(abs((B + 1) / (B - 1))); D == 0 -> 0.0; true -> B = math:sqrt(-D), 2 * B * math:atan(1 / B) end,
             N * (-5 / 3 - X + (1 + X / 2) * BL)
         end || {N, K} <- [{1, me}, {1, mmu}, {1, mtau}, {4 / 3, mu}, {1 / 3, md}, {4 / 3, mc}, {1 / 3, ms}, {4 / 3, mt}, {1 / 3, mb}], M <- [maps:get(K, P)]]).
