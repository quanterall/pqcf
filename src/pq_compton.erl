%% The photon beam of a photon collider: laser photons scattered back from a high-energy electron beam, in the linear
%% Compton approximation (one laser photon, head-on, at the conversion point).
%%
%% An electron beam of energy E (longitudinal polarisation Pe) meets laser photons of energy w0 (helicity Pg, linear
%% polarisation Pt at the azimuth phi). With x = w / E the energy fraction of the scattered photon,
%% x0 = 4 E w0 / me^2 and r = x / (x0 (1 - x)), for 0 =< x =< xm = x0 / (1 + x0) (Ginzburg, Kotkin, Panfil, Serbo and
%% Telnov, Nucl. Instrum. Meth. A 219, 5 (1984), https://doi.org/10.1016/0167-5087(84)90128-5; in the notation of
%% Gounaris, Porfyriadis and Renard, https://arxiv.org/abs/hep-ph/9902230, appendix B):
%%   dN/dx = C(x) / D(x0),                C = f0 + Pe Pg f1,   D = D0 + Pe Pg D1,
%%   xi2   = (Pe f2 + Pg f3) / C          the mean helicity,
%%   xi3   = 2 r^2 Pt / C                 the linear polarisation, at the laser's azimuth,
%%   f0 = 1/(1 - x) + 1 - x - 4 r (1 - r),          f1 = x0 r (1 - 2 r)(2 - x),
%%   f2 = x0 r (1 + (1 - x)(1 - 2 r)^2),            f3 = (1 - 2 r)(1/(1 - x) + 1 - x),
%%   D0 = (1 - 4/x0 - 8/x0^2) log(1 + x0) + 1/2 + 8/x0 - 1/(2 (1 + x0)^2),
%%   D1 = (1 + 2/x0) log(1 + x0) - 5/2 + 1/(1 + x0) - 1/(2 (1 + x0)^2).
%% D is the integral of C, so the spectrum has norm 1 for every x0 and polarisation; Lean 4 proves that, the sign of
%% f0 and the endpoint's helicity xi2 = -Pg (examples/lean/certificates/light_by_light.lean).
%%
%% Not modelled: several laser photons absorbed at once, repeated scattering, the beams' geometry, and for
%% x0 > 2 + 2 sqrt 2 = 4.83 the loss of hard photons to e+ e- pairs on the laser beam (pair_threshold/1 tells).
-module(pq_compton).
-export([beam/1, tabulated/2, x_max/1, spectrum/2, pair_threshold/1]).
-export_type([beam/0]).

-type beam() :: #{x0 := float(), x_max := float(), pe := float(), pg := float(), pt := float(), phi := float(),
                  norm := float()}
              | #{table := tuple(), x_max := float(), phi := float()}.

%% #{energy => E in GeV, laser => w0 in eV} (or x0 directly), pe, pg, pt, phi (default 0), electron_mass in MeV
-spec beam(map()) -> beam().
beam(Opts) ->
    X0 = case Opts of
             #{x0 := X} -> float(X);
             #{energy := E, laser := W} ->
                 Me = maps:get(electron_mass, Opts, 0.51099895),
                 4.0e-3 * E * W / (Me * Me)                % GeV eV / MeV^2 = 1e-3
         end,
    X0 > 0 orelse error({pq_compton, {x0, X0}}),
    [Pe, Pg, Pt, Phi] = [float(maps:get(K, Opts, 0)) || K <- [pe, pg, pt, phi]],
    abs(Pe) =< 1 andalso Pt >= 0 andalso Pg * Pg + Pt * Pt =< 1 + 1.0e-12
        orelse error({pq_compton, {polarisation, Pe, Pg, Pt}}),
    #{x0 => X0, x_max => X0 / (1 + X0), pe => Pe, pg => Pg, pt => Pt, phi => Phi,
      norm => d0(X0) + Pe * Pg * d1(X0)}.

%% A beam given by numbers instead of the closed form, for a simulated spectrum (pq_photon_collider, CAIN): N equal bins over
%% 0 =< x =< 1, each with {dN/dx, dN/dx xi2, dN/dx xi3}; between the bins' centres the values are interpolated linearly. phi (default
%% 0) is the azimuth of the linear polarisation. The norm is the table's, so it need not be 1
-spec tabulated([{number(), number(), number()}], map()) -> beam().
tabulated(Bins, Opts) when length(Bins) >= 2 ->
    N = length(Bins), Last = lists:max([0 | [I || {I, {D, _, _}} <- lists:zip(lists:seq(1, N), Bins), D > 0]]),
    Last > 0 andalso lists:all(fun({D, C, L}) -> D >= 0 andalso C * C + L * L =< D * D * (1 + 1.0e-9) end, Bins)
        orelse error({pq_compton, table}),
    #{table => list_to_tuple(Bins), x_max => Last / N, phi => float(maps:get(phi, Opts, 0))}.

-spec x_max(beam()) -> float().
x_max(#{x_max := Xm}) -> Xm.

%% {dN/dx, dN/dx xi2, dN/dx xi3}: the density and the density times each Stokes parameter, which is what is averaged
%% over a beam. 0 outside [0, x_max].
-spec spectrum(beam(), number()) -> {float(), float(), float()}.
spectrum(#{x_max := Xm}, X) when X < 0; X > Xm -> {0.0, 0.0, 0.0};
spectrum(#{table := T}, X) ->
    N = tuple_size(T), P = X * N + 0.5, I = max(1, min(N - 1, trunc(P))), W = max(0.0, min(1.0, P - I)),
    {A1, B1, C1} = element(I, T), {A2, B2, C2} = element(I + 1, T), V = 1 - W,
    {V * A1 + W * A2, V * B1 + W * B2, V * C1 + W * C2};
spectrum(#{x0 := X0, pe := Pe, pg := Pg, pt := Pt, norm := D}, X) ->
    Y = 1 - X,
    R = X / (X0 * Y),
    U = 1 - 2 * R,
    S = 1 / Y + Y,
    C = S - 4 * R * (1 - R) + Pe * Pg * X0 * R * U * (2 - X),
    {C / D, (Pe * X0 * R * (1 + Y * U * U) + Pg * U * S) / D, 2 * R * R * Pt / D}.

%% true when the hardest photons can make e+ e- pairs with the laser: x0 > 2 + 2 sqrt 2
-spec pair_threshold(beam()) -> boolean().
pair_threshold(#{x0 := X0}) -> X0 > 2 + 2 * math:sqrt(2).

%% Below x0 = 0.05 the closed forms lose digits (D0 is of order x0, D1 of order x0^2), so their Taylor series: the
%% coefficients of x^n, n >= 1, are (-1)^n (-1/n - 4/(n + 1) + 8/(n + 2) - (n + 1)/2) for D0 and
%% (-1)^n (-1/n + 2/(n + 1) + 1 - (n + 1)/2) for D1.
d0(X) when X < 0.05 -> taylor(fun(N) -> -1 / N - 4 / (N + 1) + 8 / (N + 2) - (N + 1) / 2 end, X);
d0(X) -> (1 - 4 / X - 8 / (X * X)) * math:log(1 + X) + 0.5 + 8 / X - 0.5 / ((1 + X) * (1 + X)).

d1(X) when X < 0.05 -> taylor(fun(N) -> -1 / N + 2 / (N + 1) + 1 - (N + 1) / 2 end, X);
d1(X) -> (1 + 2 / X) * math:log(1 + X) - 2.5 + 1 / (1 + X) - 0.5 / ((1 + X) * (1 + X)).

taylor(Coef, X) -> lists:sum([(1 - 2 * (N rem 2)) * Coef(N) * math:pow(X, N) || N <- lists:seq(1, 14)]).
