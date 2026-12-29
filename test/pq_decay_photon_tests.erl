-module(pq_decay_photon_tests).
-include_lib("eunit/include/eunit.hrl").

-define(ALPHA, 1 / 137.035999).
-define(W, #{mass => 80.45, fermion => 0.10566, grid => {200, 200}}).

near(A, B, Eps) -> ?assert(abs(A / B - 1) < Eps).

%% nearly massless fermions: the hard rate in a bin of photon energy against the closed form of the W decay, integrated over y
massless_test() ->
    M = 80.0, F = 1.0e-3,
    #{photon := Bins} = pq_decay_photon:spectra(w, #{mass => M, fermion => F, bins => 40, grid => {16000, 100}}),
    {K, Row} = lists:nth(20, Bins), Z = 2 * K / M,
    % limits of y from the mass, then the midpoint rule in ln y
    R = F * F / (M * M * (1 - Z)), N = 2000, L = math:log(1 / R),
    Sum = fun(G) -> lists:sum([begin Y = math:exp(-L * (I - 0.5) / N), Y * G(?ALPHA, Y, Z) end || I <- lists:seq(1, N)]) * L / N end,
    Rate = Sum(fun pq_decay_photon:massless_rate/3),
    % the mass term of the collinear region, -(alpha/pi) (1 - z)/z, is not in the massless form
    near(element(1, Row), (Rate - ?ALPHA / math:pi() * (1 - Z) / Z) / 40, 2.0e-3),
    near((element(2, Row) - element(1, Row)) * 40, Sum(fun pq_decay_photon:massless_truncated/3) - Rate, 5.0e-3).

%% the bins add up to the total, for each boson
bins_test() ->
    [begin
         R = #{hard := T} = pq_decay_photon:spectra(B, O#{grid => {100, 100}}),
         [near(lists:sum([element(C, Row) || {_, Row} <- maps:get(H, R)]), element(C, T), 1.0e-10) || H <- [photon, fermion, photon_angle, pair_angle], C <- lists:seq(1, 5)]
     end || {B, O} <- [{w, ?W}, {z, #{mass => 91.1867, fermion => 0.10566}}, {h, #{mass => 120.0, fermion => 1.777}}]].

%% soft photons: all forms agree
soft_test() ->
    [begin
         #{photon := [{_, {A, T, C, P, Q}} | _]} = pq_decay_photon:spectra(B, O#{cut => 1.0e-5, energy_max => 1.0, bins => 100}),
         [near(X, A, 1.0e-3) || X <- [T, C, P, Q]]
     end || {B, O} <- [{w, ?W}, {z, #{mass => 91.1867, fermion => 0.10566, grid => {400, 200}}}, {h, #{mass => 120.0, fermion => 0.10566, grid => {400, 200}}}]].

%% Z -> f f: photons above the limit and the known soft and virtual part add up to 1 + 3 alpha/(4 pi)
total_test() ->
    M = 91.1867, D = 1.0e-4, L = 2 * math:log(M / 0.10566), Pi = math:pi(),
    #{hard := {H, _, _, _, _}} = pq_decay_photon:spectra(z, #{mass => M, fermion => 0.10566, cut => D / 2, grid => {1500, 600}}),
    V = 2 * ?ALPHA / Pi * ((L - 1) * math:log(D) + 0.75 * L - 1 + Pi * Pi / 6),
    ?assert(abs(H + V - 0.75 * ?ALPHA / Pi) < 2.0e-5).
