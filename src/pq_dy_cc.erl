%% The charged-current Drell-Yan process u antid -> nu l+ of free quarks with the complete one-loop electroweak correction,
%% https://arxiv.org/abs/hep-ph/0506110 and https://arxiv.org/abs/hep-ph/0109062. Fixed width of the W.
%%
%% correction/1: diagrams of pq_cc_oneloop at the virtuality s > 0 and photons below an energy cut, over the angle; harder photons by hard/1, the
%% integral over the pair's mass^2 of spectrum/2, the closed formula of the first paper; both for one small mass of all fermions. Changing to the
%% quarks' masses, or subtracting their logarithms in the MS-bar scheme at the scale mu_f:
%%   delta(m) - delta(m0) = alpha / (2 pi) sum Q^2 log(m0^2 / m^2) int dz [(1 + z^2) / (1 - z)]_+ sigma(z s) / sigma(s),
%%   delta(MS-bar) = delta(m) - alpha / (2 pi) sum Q^2 int dz [(1 + z^2) / (1 - z) (log(mu_f^2 / m^2) - 1 - 2 log(1 - z))]_+ sigma(z s) / sigma(s).
%% The lepton's mass drops out of the total. photons/1 is the hard part without that formula: a Monte Carlo loop in Rust
%% (native/pq_nif/src/dycc.rs) with all masses, also in bins of the lepton's energy and angle.
%%
%% The diagrams have log|s - M^2|, which the W's width cuts off: log|s - M^2 + i M G|. Its factor in units of alpha / (4 pi) is
%%   - 8 [1 + Qd log(- s / t) - Qu log(- s / u)], and - 4 / 3 over the angle with the lowest order's weight u^2.
%%
%% Internally the W's mass is the unit, and corrections are in units of alpha / (4 pi).
-module(pq_dy_cc).
-export([correction/1, born/1, coupling/1, scheme_shift/1, virtual/1, log_factor/0, soft/1, hard/1, spectrum/2, collinear/2, photons/1, angle/2, photons_at/2, input/1]).

-define(PI, 3.141592653589793).
-define(GEV2_PB, 3.8937937e8).
-define(LA, {1, 10000000000000000000}).      % photon mass^2 in the diagrams and the soft part; drops out
-type estimate() :: {float(), float()}.

%% rs: energy in GeV; mu, md: the quarks' masses in the correction, ml: the lepton's in photons/1; mass: the regulating mass over the W's;
%% cut: photon energy over rs / 2; nodes: angles; alpha: the coupling of the photon in the correction; light: masses of u and d in the vacuum
%% polarisation
-spec input(map()) -> map().
input(O) ->
    P = maps:merge(#{rs => 200.0, gf => 1.16637e-5, alpha0 => 1 / 137.0359895, mw => 80.35, gw => 2.08699, mz => 91.1867, mh => 150.0, mt => 174.17, mb => 4.5, mc => 1.55, ms => 0.15, mu => 0.00485,
                     md => 0.00485, light => 0.00485, me => 0.51099907e-3, mmu => 0.105658389, mtau => 1.77705, ml => 0.105658389, mass => {1, 10000}, cut => 1.0e-4, nodes => 12, points => 400000, copies => 8, seed => 1, bins => 0}, O),
    #{mw := W, rs := Rs, light := Li, gw := G} = P,
    maps:merge(#{alpha => maps:get(alpha0, P), mu_f => W, top => 1.0e9, e_min => maps:get(cut, P) * Rs / 2}, P#{s => Rs * Rs / W / W, g => G / W, ew => pq_ew:model(P#{mu => Li, md => Li})}).

%% born: the lowest order in pb with the Fermi constant; the correction in units of alpha / (4 pi) by parts, and in parts of the lowest order:
%% delta: with the quarks' masses, msbar: subtracted; alpha0: what the scheme with alpha(0) adds to both
-spec correction(map()) -> #{atom() => float()}.
correction(O) ->
    I = input(O), {V, So, H, Sh} = {virtual(O), soft(O), hard(O), scheme_shift(O)}, T = V + So + H - Sh, U = maps:get(alpha, I) / 4 / ?PI,
    #{born => born(O), virtual => V, soft => So, hard => H, delta => U * (T + collinear(masses, O)), msbar => U * (T + collinear(msbar, O)), alpha0 => U * Sh}.

%% G^2 M^4 s / (18 pi |s - M^2 + i M G|^2)
-spec born(map()) -> float().
born(O) -> #{gf := F, mw := W, s := S} = I = input(O), ?GEV2_PB * F * F * W * W / 18 / ?PI * weight(S, I).
weight(S, #{g := G}) -> S / ((S - 1) * (S - 1) + G * G).

%% alpha that belongs to the Fermi constant
-spec coupling(map()) -> float().
coupling(O) -> #{gf := F, mw := W, mz := Z} = input(O), math:sqrt(2) * F * W * W * (1 - W * W / Z / Z) / ?PI.

%% 2 Delta r
-spec scheme_shift(map()) -> float().
scheme_shift(O) -> #{ew := Ew} = input(O), 2 * element(2, pq_ew:delta_r(Ew)).

%%% Diagrams

%% all diagrams over the angle, in the alpha(0) scheme, with the W's width in the logarithm
-spec virtual(map()) -> float().
virtual(O) ->
    #{s := S, g := G, nodes := N, mass := {A, B}, ew := Ew} = input(O), M2 = {A * A, B * B}, X = fun pq_top_weak:exact/1,
    D = #{t => M2, mb => M2, ml => M2, la => ?LA, qt => 0, qb => -1, qu => 2 / 3, qd => -1 / 3, model => Ew}, As = angles(N),
    [C | R] = pq_top_weak:spread(fun(common) -> element(2, pq_cc_oneloop:two_light_pairs(X(S), D));
                                    ({photon, Y}) -> element(2, pq_cc_oneloop:photon_boxes(X(S), X(-Y * S), D));
                                    ({z, Y}) -> element(2, pq_cc_oneloop:z_boxes(X(S), X(-Y * S), D))
                                 end, [common | [{K, Y} || K <- [photon, z], {Y, _} <- As]]),
    C + lists:sum([W * V || {{_, W}, V} <- lists:zip(As ++ As, R)]) + log_factor() * math:log(1 + G * G / (S - 1) / (S - 1)) / 2.

%% of log|s - M^2|: with - log(y) = 11 / 6 and - log(1 - y) = 1 / 3 on average
-spec log_factor() -> float().
log_factor() -> -8 * (1 - 1 / 3 * 11 / 6 - 2 / 3 * 1 / 3).

%% y = - t / s = (1 - cos) / 2 for the lepton's angle to the up quark, reversed: u^2 = (1 - y)^2 s^2, weights with sum 1
angles(N) -> [{Y, W * 18 * V * (1 - V) * (1 - Y) * (1 - Y)} || {V, W} <- gauss(N), Y <- [V * V * (3 - 2 * V)]].

%% photons below the cut in the centre of mass
-spec soft(map()) -> float().
soft(O) ->
    #{s := S, cut := Cut, mass := {A, B}} = input(O), M = A * A / B / B, E = math:sqrt(S) / 2,
    lists:sum([W * pq_top_weak:soft({[{-2 / 3, E, M}, {-1 / 3, E, M}, {1, E, M}], [{1, 2, S / 2}, {1, 3, (1 - Y) * S / 2}, {2, 3, Y * S / 2}]}, Cut * E, ?LA) || {Y, W} <- angles(32)]).

%%% Hard photons

-spec hard(map()) -> float().
hard(O) -> #{s := S, cut := Cut, mass := {A, B}} = I = input(O), M = A / B, integral(fun(P) -> spectrum(P, I#{masses => {M, M, M}}) end, I, S * Cut).

%% d sigma / d s' over the lowest order at s, s' the mass^2 of neutrino and lepton, for small masses {mu, md, ml} over the W's. The formula's charge Q_l is
%% the particle's, - 1, not that of the l+ in the final state
-spec spectrum(float(), map()) -> float().
spectrum(P, #{s := S, g := G, masses := {Mu, Md, Ml}} = I) ->
    R = weight(P, I) / weight(S, I), L = fun(X, M) -> math:log(X) - 2 * math:log(M) - 1 end, {Qu, Qd, Ql} = {2 / 3, -1 / 3, -1},
    2 / (S * S * (S - P)) * ((S * S + P * P) * (Ql * Ql * L(P, Ml) + R * (Qu * Qu * L(S, Mu) + Qd * Qd * L(S, Md))) - 2 / 3 * (S * S + S * P + P * P) * (Ql * Ql + R)
                             - P * (S + P) / 3 * Ql * (4 * Qu + 5 * Qd) * ((1 - S) * (1 - P) + G * G) / ((P - 1) * (P - 1) + G * G)).

%% over s' from 0 to s - d0: panels denser at both ends and around the resonance
integral(F, #{s := S, g := G}, D0) ->
    Xs = [X || X <- [S * math:exp(-J) || J <- lists:seq(1, 24)] ++ [S - S * math:exp(J / 20 * math:log(D0 / S)) || J <- lists:seq(1, 20)] ++ [1.0 | [1 + Sg * G * math:pow(2, J) || Sg <- [1, -1], J <- lists:seq(-1, 7)]], X > S * 1.0e-10, X < S - D0],
    [_ | T] = Bs = lists:usort([S - D0 | Xs]), lists:sum([(B - A) * W * F(A + (B - A) * V) || {A, B} <- lists:zip(lists:droplast(Bs), T), {V, W} <- gauss(12)]).

%%% The quarks' masses

-spec collinear(masses | msbar, map()) -> float().
collinear(What, O) ->
    #{mass := {A, B}, mw := W, mu_f := F, mu := Mu, md := Md, s := S} = I = input(O), L0 = 2 * math:log(A / B),
    K = fun(G) -> integral(fun(P) -> Z = P / S, ((1 + Z * Z) * weight(P, I) / weight(S, I) - 2) / (1 - Z) * G(Z) / S end, I, 1.0e-9 * S) end,
    % the subtracted 2 / (1 - z) and the plus distribution's own integral
    P0 = K(fun(_) -> 1.0 end) + 1.5, Lm = fun(M) -> 2 * math:log(M / W) end,
    case What of
        masses -> lists:sum([2 * Q * Q * (L0 - Lm(M)) * P0 || {Q, M} <- [{2 / 3, Mu}, {1 / 3, Md}]]);
        msbar -> P1 = K(fun(Z) -> math:log(1 - Z) end) - 1.75, 10 / 9 * (2 * P1 - (Lm(F) - L0 - 1) * P0)
    end.

%%% Photons with all masses

%% photons above e_min GeV in the centre of mass, leptons below top GeV, over the lowest order in units of alpha / (4 pi):
%% {total, bins of the lepton's energy from 0 to rs / 2, bins of the cosine of its angle to the up quark from - 1 to 1}
-spec photons(map()) -> {estimate(), [estimate()], [estimate()]}.
photons(O) ->
    #{rs := Rs, mu := Mu, md := Md, ml := Ml, mw := W, gw := G, e_min := E, top := T, bins := B, points := N, copies := C, seed := Seed} = input(O), Self = self(),
    Par = [float(X) || X <- [Rs * Rs, Mu, Md, 1.0e-3 * Ml, Ml, W, G, 2 / 3, -1 / 3, 0, -1, E, T]],
    Pids = [spawn_link(fun() -> _ = rand:seed(exsss, {Seed, J, 7919}), {ok, {{X, Y, Z}, _}} = pq_nif:dy_photon_sum(Par, B, [rand:uniform() || _ <- lists:seq(1, 5)], N), Self ! {self(), [V / N || V <- [X | Y ++ Z]]} end) || J <- lists:seq(1, C)],
    [X | R] = [pq_top_gluon:stat(L) || L <- transpose([receive {P, L} -> L end || P <- Pids])], {Y, Z} = lists:split(B, R), {X, Y, Z}.

%%% One angle of the lepton

%% d sigma / d cos in pb at a fixed cosine of the angle between the lepton and the up quark; the lowest order is as (1 - cos)^2:
%% {lowest order, correction in parts of it}, alpha(G_mu) scheme, with the masses mu, md, ml. The loops have one small mass; from it to the others
%% virtual and soft part change by - Q^2 (3 + 4 log(cut)) log(m^2 / m0^2) for each particle
-spec angle(float(), map()) -> #{atom() => float()}.
angle(C, O0) ->
    O = maps:merge(#{cut => 1.0e-5}, O0), #{s := S, g := G, ew := Ew, mass := {A, B}, cut := Cut, mw := W, mu := Mu, md := Md, ml := Ml, alpha := Al} = input(O),
    M2 = {A * A, B * B}, X = fun pq_top_weak:exact/1, D = #{t => M2, mb => M2, ml => M2, la => ?LA, qt => 0, qb => -1, qu => 2 / 3, qd => -1 / 3, model => Ew}, Y = (1 + C) / 2, E = math:sqrt(S) / 2, M = A / B,
    V = element(2, pq_cc_oneloop:two_light_pairs(X(S), D)) + element(2, pq_cc_oneloop:photon_boxes(X(S), X(-Y * S), D)) + element(2, pq_cc_oneloop:z_boxes(X(S), X(-Y * S), D))
        - 4 * (1 + math:log(Y) / 3 + 2 / 3 * math:log(1 - Y)) * math:log(1 + G * G / (S - 1) / (S - 1)),
    So = pq_top_weak:soft({[{-2 / 3, E, M * M}, {-1 / 3, E, M * M}, {1, E, M * M}], [{1, 2, S / 2}, {1, 3, (1 - Y) * S / 2}, {2, 3, Y * S / 2}]}, Cut * E, ?LA),
    Ma = -(3 + 4 * math:log(Cut)) * lists:sum([Q * Q * 2 * math:log(Mi / W / M) || {Q, Mi} <- [{2 / 3, Mu}, {1 / 3, Md}, {1, Ml}]]),
    Wt = 3 / 8 * (1 - C) * (1 - C), H = photons_at(C, O) / Wt, Sh = scheme_shift(O),
    #{born => born(O) * Wt, loops => V + So + Ma - Sh, hard => H, delta => Al / 4 / ?PI * (V + So + Ma - Sh + H)}.

%% photons above the cut at this angle over the lowest order of all angles, in units of alpha / (4 pi): integral over s - s' with panels around the resonance;
%% fine: a factor for all nodes
-spec photons_at(float(), map()) -> float().
photons_at(C, O) ->
    #{rs := Rs, mu := Mu, md := Md, ml := Ml, mw := W, gw := G, e_min := E} = input(O), F = maps:get(fine, O, 1), S = Rs * Rs, Lo = 2 * E * Rs, Hi = S - 4 * Ml * Ml, P = S - W * W,
    Par = [float(X) || X <- [S, Mu, Md, 1.0e-3 * Ml, Ml, W, G, 2 / 3, -1 / 3, 0, -1, E, 1.0e9]], L = math:log(Hi / Lo), N = ceil(L / 1.2),
    Cuts = lists:usort([Lo, Hi] ++ [X || X <- [Lo * math:exp(L * J / N) || J <- lists:seq(1, N - 1)] ++ [Hi - (Hi - Lo) * math:pow(4, -J) || J <- lists:seq(1, 5)]
                                               ++ [P + Sg * W * G * K || P + W * G > Lo, K <- [0, 1, 3, 9, 27], Sg <- [1, -1]], X > Lo, X < Hi]),
    Xs = gauss(8 * F), Ds = [{A + (B - A) * V, (B - A) * Wt} || {A, B} <- lists:zip(lists:droplast(Cuts), tl(Cuts)), {V, Wt} <- gauss(6 * F)],
    Self = self(), Part = [spawn_link(fun() -> {ok, V} = pq_nif:dy_photon_angle(Par, float(C), Q, Xs, 8, 32 * F), Self ! {self(), V} end) || Q <- share(Ds, 8)],
    lists:sum([receive {Pid, V} -> V end || Pid <- Part]).
%% every N-th element
share(L, N) -> I = lists:enumerate(0, L), [Q || J <- lists:seq(0, N - 1), Q <- [[X || {K, X} <- I, K rem N =:= J]], Q =/= []].

transpose([[] | _]) -> [];
transpose(L) -> [[hd(X) || X <- L] | transpose([tl(X) || X <- L])].

%% Gauss-Legendre on (0, 1)
gauss(N) ->
    [begin X = lists:foldl(fun(_, X) -> {P, D} = legendre(N, X), X - P / D end, math:cos(?PI * (I - 0.25) / (N + 0.5)), lists:seq(1, 12)), {_, D} = legendre(N, X), {(1 + X) / 2, 1 / ((1 - X * X) * D * D)} end || I <- lists:seq(1, N)].
legendre(N, X) -> {P, Q} = lists:foldl(fun(K, {A, B}) -> {((2 * K - 1) * X * A - (K - 1) * B) / K, A} end, {X, 1.0}, lists:seq(2, N)), {P, N * (X * P - Q) / (X * X - 1)}.
