%% Two-body cross sections of e+ e- and e- e- at lowest order in the electroweak model, for longitudinally polarised beams.
%%
%%   {pair, F}    e- e+ -> f fbar by photon and Z, F = #{q, t3, colours, mass} or muon | tau
%%   bhabha       e- e+ -> e- e+ (also the exchange in t)          moller       e- e- -> e- e-
%%   higgs_z      e- e+ -> H Z                                    gamma_gamma  e- e+ -> gamma gamma
%%   gamma_z      e- e+ -> gamma Z                                z_z          e- e+ -> Z Z
%%   {exchange, muon | antimuon}   e- mu- and e- mu+ scattering, photon and Z in t only, massless
%%
%% The electron is massless, so only its chiral couplings appear: to the photon -1, to the Z (in units of e)
%%   gL = (-1/2 + sw2) / (sw cw),   gR = sw2 / (sw cw),   sw2 = 1 - mw^2 / mz^2,
%% and every process is a sum over the beams' helicities, with the polarisations P1 of the electron and P2 of the other beam:
%%   sigma(P1, P2) = 1/4 sum_(a, b = -1, 1) (1 + a P1)(1 + b P2) sigma_ab.
%% With G_ab(q) = 1/q + g_a g_b / (q - mz^2 + i mz gz [q > 0]), t = -s (1 - c)/2 and u = -s (1 + c)/2, in d sigma / d c:
%%   higgs_z  (-+)  pi alpha^2 s gL^2 lambda^(1/2) (lambda (1 - c^2) + 8 mz^2 / s) / (8 sw2 cw2 |s - mz^2 + i mz gz|^2)
%%   pair     (-+)  pi alpha^2 s beta / 2 ((1 + beta c)^2 |G_LL|^2 + (1 - beta c)^2 |G_LR|^2 + 2 (1 - beta^2) Re G_LL G_LR*)
%%   bhabha   (-+)  2 pi alpha^2 / s (u^2 |G_LL(s) + G_LL(t)|^2 + t^2 |G_LR(s)|^2),    (--)  2 pi alpha^2 / s s^2 |G_LR(t)|^2
%%   moller   (--)  pi alpha^2 / s s^2 |G_LL(t) + G_LL(u)|^2,    (-+)  pi alpha^2 / s (u^2 |G_LR(t)|^2 + t^2 |G_LR(u)|^2)
%%   exchange, e- mu-  (--)  2 pi alpha^2 / s s^2 |G_LL(t)|^2,   (-+)  2 pi alpha^2 / s u^2 |G_LR(t)|^2; for mu+ the helicity of mu is reversed
%%   V V'     (-+)  S 4 pi alpha^2 / s^2 gL^2 gL'^2 (t/u + u/t + 2 s (m^2 + m'^2)/(t u) - m^2 m'^2 (1/t^2 + 1/u^2)) d t / d c
%% (S = 1/2 for two equal bosons, (+-) with R for L); the first three are the textbook photon and Z exchange, the last is
%% R. W. Brown and K. O. Mikaelian, Phys. Rev. D 19, 922 (1979), https://doi.org/10.1103/PhysRevD.19.922; H Z is
%% J. Ellis, M. K. Gaillard and D. V. Nanopoulos, Nucl. Phys. B 106, 292 (1976), https://doi.org/10.1016/0550-3213(76)90382-5.
%% Compared with the Born columns of seven SANC papers in comparison/ee; the algebra is checked by Lean 4 in
%% examples/lean/certificates/ee_born.lean. No photon radiation, no loops.
-module(pq_ee_born).
-export([total/3, total/4, helicity_totals/3, distribution/4, polarised/2, couplings/1, parameters/0, alpha_gmu/2]).

-type fermion() :: muon | tau | #{q := number(), t3 := number(), colours := pos_integer(), mass := number()}.
-type process() :: {pair, fermion()} | {exchange, muon | antimuon} | bhabha | moller | higgs_z | gamma_gamma | gamma_z | z_z.
-type helicities() :: #{'--' := float(), '-+' := float(), '+-' := float(), '++' := float()}.
%% masses and widths in GeV
-type parameters() :: #{alpha := float(), mw := float(), mz := float(), gz := float(), mh := float()}.
-export_type([process/0, helicities/0, parameters/0]).

-define(GEV2_PB, 3.8937937e8).
-define(PI, 3.141592653589793).

%% alpha(0) and the masses of the SANC papers from 2021 on
-spec parameters() -> parameters().
parameters() -> #{alpha => 1 / 137.035999084, mw => 80.379, mz => 91.1876, gz => 2.4952, mh => 125.0}.

%% alpha of the G_mu scheme: sqrt 2 G_mu mw^2 sw2 / pi
-spec alpha_gmu(float(), parameters()) -> float().
alpha_gmu(Gmu, #{mw := Mw, mz := Mz}) -> math:sqrt(2) * Gmu * Mw * Mw * (1 - Mw * Mw / (Mz * Mz)) / ?PI.

%% {gL, gR, sw2} of the electron
-spec couplings(parameters()) -> {float(), float(), float()}.
couplings(P) -> {L, R} = z(-1, -0.5, P), {L, R, sw2(P)}.

sw2(#{mw := Mw, mz := Mz}) -> 1 - Mw * Mw / (Mz * Mz).

z(Q, T3, P) -> S = sw2(P), N = math:sqrt(S * (1 - S)), {(T3 - Q * S) / N, -Q * S / N}.

%% the cross section in pb at the energy E (GeV) for the polarisations {P1, P2}; options: cos_max (the cut |cos theta| =< cos_max
%% in the centre of mass, default 1), parameters
-spec total(process(), number(), {number(), number()}) -> float().
total(Proc, E, Pol) -> total(Proc, E, Pol, #{}).

-spec total(process(), number(), {number(), number()}, map()) -> float().
total(Proc, E, Pol, Opts) -> polarised(helicity_totals(Proc, E, Opts), Pol).

-spec polarised(helicities(), {number(), number()}) -> float().
polarised(#{'--' := MM, '-+' := MP, '+-' := PM, '++' := PP}, {P1, P2}) when abs(P1) =< 1, abs(P2) =< 1 ->
    ((1 - P1) * (1 - P2) * MM + (1 - P1) * (1 + P2) * MP + (1 + P1) * (1 - P2) * PM + (1 + P1) * (1 + P2) * PP) / 4;
polarised(_, Pol) -> error({pq_ee_born, {polarisation, Pol}}).

%% the integrals over cos theta; the poles at cos theta = +-1/B just outside the range are flattened by cos theta = tanh(y) / B
-spec helicity_totals(process(), number(), map()) -> helicities().
helicity_totals(Proc, E, Opts) ->
    P = maps:get(parameters, Opts, parameters()), C = maps:get(cos_max, Opts, 1), S = float(E * E),
    is_number(C) andalso C > 0 andalso C =< 1 orelse error({pq_ee_born, {cos_max, C}}),
    above(Proc, E, P) orelse error({pq_ee_born, {below_threshold, Proc, E}}),
    case beta(Proc, S, P) * C of
        B when B >= 1 -> error({pq_ee_born, {divergent_without_cut, Proc}});
        B when B == 0 -> simpson(fun(X) -> distribution(Proc, S, X, P) end, C, 2, C);      % exact for a quadratic
        B ->
            B0 = B / C, Y = math:atanh(B), N = 2 * max(50, ceil(20 * Y)),
            simpson(fun(V) -> T = math:tanh(V), scale((1 - T * T) / B0, distribution(Proc, S, T / B0, P)) end, Y, N, 2 * Y / N)
    end.

simpson(F, Y, N, H) ->
    scale(H / 3, lists:foldl(fun(J, A) ->
                                     W = if J =:= 0; J =:= N -> 1; true -> 2 + 2 * (J rem 2) end,
                                     maps:merge_with(fun(_, U, V) -> U + W * V end, A, F(-Y + J * H))
                             end, chirals(0.0, 0.0), lists:seq(0, N))).

%% 1 / |cos theta| of the nearest pole; 0 for a polynomial in cos theta
beta({pair, _}, _, _) -> 0.0;
beta(higgs_z, _, _) -> 0.0;
beta(z_z, S, #{mz := M}) -> R = 2 * M * M / S, math:sqrt(1 - 2 * R) / (1 - R);
beta(_, _, _) -> 1.0.

above({pair, F}, E, _) -> #{mass := M} = fermion(F), E > 2 * M;
above(higgs_z, E, #{mh := H, mz := M}) -> E > H + M;
above(gamma_z, E, #{mz := M}) -> E > M;
above(z_z, E, #{mz := M}) -> E > 2 * M;
above(_, E, _) -> E > 0.

%% d sigma / d cos theta in pb for each pair of helicities (the first beam is the electron), S in GeV^2
-spec distribution(process(), number(), number(), parameters()) -> helicities().
distribution(Proc, S, C, P) -> scale(?GEV2_PB, d(Proc, S, C, P)).

d({pair, F}, S, C, #{alpha := Al} = P) ->
    #{q := Q, t3 := T3, colours := N, mass := M} = fermion(F),
    {L, R, _} = couplings(P), {Lf, Rf} = z(Q, T3, P), B = math:sqrt(1 - 4 * M * M / S), K = N * ?PI * Al * Al * S * B / 2,
    A = fun(G, Same, Other) ->
                X = {X1, X2} = g(S, -Q, G * Same, P), Y = {Y1, Y2} = g(S, -Q, G * Other, P),
                K * (sq(1 + B * C) * abs2(X) + sq(1 - B * C) * abs2(Y) + 2 * (1 - B * B) * (X1 * Y1 + X2 * Y2))
        end,
    chirals(A(L, Lf, Rf), A(R, Rf, Lf));
d(bhabha, S, C, #{alpha := Al} = P) ->
    {L, R, _} = couplings(P), T = -S * (1 - C) / 2, U = -S * (1 + C) / 2, K = 2 * ?PI * Al * Al / S,
    A = fun(G) -> {X1, X2} = g(S, 1, G * G, P), {Y1, Y2} = g(T, 1, G * G, P),
                  K * (U * U * abs2({X1 + Y1, X2 + Y2}) + T * T * abs2(g(S, 1, L * R, P))) end,
    E = K * S * S * abs2(g(T, 1, L * R, P)), (chirals(A(L), A(R)))#{'--' := E, '++' := E};
d(moller, S, C, #{alpha := Al} = P) ->
    {L, R, _} = couplings(P), T = -S * (1 - C) / 2, U = -S * (1 + C) / 2, K = ?PI * Al * Al / S,
    A = fun(G) -> {X, _} = g(T, 1, G * G, P), {Y, _} = g(U, 1, G * G, P), K * sq(S * (X + Y)) end,
    D = K * (U * U * abs2(g(T, 1, L * R, P)) + T * T * abs2(g(U, 1, L * R, P))),
    (chirals(D, D))#{'--' := A(L), '++' := A(R)};
d({exchange, Mu}, S, C, #{alpha := Al} = P) ->
    {L, R, _} = couplings(P), T = -S * (1 - C) / 2, U = -S * (1 + C) / 2, K = 2 * ?PI * Al * Al / S,
    % the muon line crossed, as in the exchange of Bhabha scattering: s and u change places
    {X, Y} = case Mu of muon -> {S * S, U * U}; antimuon -> {U * U, S * S} end,
    [A, B, D] = [K * abs2(g(T, 1, G, P)) || G <- [L * L, L * R, R * R]],
    case Mu of
        muon -> #{'--' => X * A, '-+' => Y * B, '+-' => Y * B, '++' => X * D};
        antimuon -> #{'--' => Y * B, '-+' => X * A, '+-' => X * D, '++' => Y * B}
    end;
d(higgs_z, S, C, #{alpha := Al, mz := M, mh := H, gz := W} = P) ->
    % d sigma / d c of e-L e+R is proportional to lambda (1 - c^2) + 8 mz^2 / s
    {L, R, Sw} = couplings(P), M2 = M * M, La = (1 - sq(H + M) / S) * (1 - sq(H - M) / S),
    K = ?PI * Al * Al * S / (8 * Sw * (1 - Sw)) * math:sqrt(La) * (La * (1 - C * C) + 8 * M2 / S) / (sq(S - M2) + M2 * W * W),
    chirals(K * L * L, K * R * R);
d(gamma_gamma, S, C, P) -> K = bosons(S, C, 0.0, 0.0, P) / 2, chirals(K, K);
d(gamma_z, S, C, #{mz := M} = P) -> {L, R, _} = couplings(P), K = bosons(S, C, 0.0, M * M, P), chirals(K * L * L, K * R * R);
d(z_z, S, C, #{mz := M} = P) ->
    {L, R, _} = couplings(P), K = bosons(S, C, M * M, M * M, P) / 2, chirals(K * L * L * L * L, K * R * R * R * R).

bosons(S, C, M1, M2, #{alpha := Al}) ->
    J = math:sqrt(sq(S - M1 - M2) - 4 * M1 * M2) / 2, T = (M1 + M2 - S) / 2 + J * C, U = (M1 + M2 - S) / 2 - J * C,
    4 * ?PI * Al * Al / (S * S) * J * (T / U + U / T + 2 * S * (M1 + M2) / (T * U) - M1 * M2 * (1 / (T * T) + 1 / (U * U))).

%% QQ' / q + g g' / (q - mz^2 + i mz gz), the width only in the s channel
g(Q, QQ, GG, #{mz := M, gz := W}) when Q > 0 ->
    A = Q - M * M, B = M * W, D = A * A + B * B, {QQ / Q + GG * A / D, -GG * B / D};
g(Q, QQ, GG, #{mz := M}) -> {QQ / Q + GG / (Q - M * M), 0.0}.

fermion(muon) -> #{q => -1, t3 => -0.5, colours => 1, mass => 0.1056583745};
fermion(tau) -> #{q => -1, t3 => -0.5, colours => 1, mass => 1.77686};
fermion(#{} = F) -> F.

chirals(MP, PM) -> #{'--' => 0.0, '-+' => MP, '+-' => PM, '++' => 0.0}.
scale(K, M) -> maps:map(fun(_, V) -> K * V end, M).
sq(X) -> X * X.
abs2({X, Y}) -> X * X + Y * Y.
