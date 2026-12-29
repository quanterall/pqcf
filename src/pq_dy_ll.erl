%% p p -> W -> l nu with a least transverse momentum of the charged lepton: the lowest order without random points, and photons of the lepton in
%% leading logarithms, the first and the second order, for https://arxiv.org/abs/1310.5994.
%%
%% A photon along the lepton leaves it the part z of its momentum. The lowest order B(p) as a function of the cut p then changes by
%%   (K B)(p) = alpha / (2 pi) (log(Q^2 / m^2) - 1) int_0^1 dz (1 + z^2) / (1 - z) (B(p / z) - B(p)),
%% and two photons give K (K B) / 2. The densities have the mass of the pair with its photons as scale. Q is the greater of MW and 2 p.
-module(pq_dy_ll).
-export([lowest/2, table/1, photons/2, operator/3]).

-define(PI, 3.141592653589793).
-define(GEV2_PB, 3.8937937e8).

%% pdf: a loaded grid; charge: 1 or -1; scale: pair or mw; eta: greatest pseudorapidity of the charged lepton; energy: of both protons, GeV
parameters(O) -> maps:merge(#{charge => 1, scale => pair, eta => 2.5, energy => 14000.0, mw => 80.385, gw => 2.085, gf => 1.16637e-5, alpha0 => 1 / 137.035999, ml => 0.105658372, vud => 0.97427, vus => 0.22534, top => 6500.0}, O).

%% cross section in pb with both transverse momenta above Pt
-spec lowest(float(), map()) -> float().
lowest(Pt, O) ->
    #{mw := M, gw := G, gf := Gf, energy := E} = P = parameters(O), {M2, Mg, S0} = {M * M, M * G, E * E}, Lo = max(4 * Pt * Pt, 1.0), A = fun(X) -> math:atan((X - M2) / Mg) end,
    Es = lists:usort([A(X) || X <- [Lo, S0] ++ [Y || Y <- [6000.0, 6400.0, 6530.0, 7000.0, 9000.0, 2.0e4] ++ [Lo * F || F <- [1.02, 1.1, 1.4, 2.0, 4.0, 10.0, 40.0]], Y > Lo, Y < S0]]),
    ?GEV2_PB * Gf * Gf * M2 * M2 / 18 / ?PI / Mg
        * lists:sum([(V - U) / 2 * W * angles(M2 + Mg * math:tan(U + (V - U) * (1 + T) / 2), Pt, P) || {U, V} <- lists:zip(lists:droplast(Es), tl(Es)), {T, W} <- pq_top_gluon:legendre(12)]).

%% integral over the pair's rapidity and the lepton's angle, with (1 - c)^2 for the angle to the up quark
angles(X, Pt, #{pdf := Set, charge := Ch, scale := Sc, eta := Eta, energy := E, mw := M, vud := C, vus := D}) ->
    Cm = math:sqrt(max(0.0, 1 - 4 * Pt * Pt / X)), Rt = math:sqrt(X) / E, L = -math:log(Rt), N = 10, Mu = case Sc of pair -> math:sqrt(X); mw -> M end,
    F = fun(I, Z) -> pq_pdf:xf(Ch * I, min(Z, 1.0), Mu, Set) end, Cube = fun(Y) -> Y * Y * Y / 8 end,
    lists:sum([begin
                   Y = L * ((2 * K + 1 + T) / N - 1), {X1, X2} = {Rt * math:exp(Y), Rt * math:exp(-Y)}, {C1, C2} = {max(-Cm, math:tanh(-Eta - Y)), min(Cm, math:tanh(Eta - Y))},
                   case C2 > C1 of
                       true -> [{U1, D1, Sb1, Ch1}, {U2, D2, Sb2, Ch2}] = [{F(2, Z), F(-1, Z), F(-3, Z), F(4, Z)} || Z <- [X1, X2]], Q = fun(Ua, Ca, Db, Sb) -> C * C * (Ua * Db + Ca * Sb) + D * D * (Ua * Sb + Ca * Db) end,
                               W * L / N * (Q(U1, Ch1, D2, Sb2) * (Cube(1 - C1) - Cube(1 - C2)) + Q(U2, Ch2, D1, Sb1) * (Cube(1 + C2) - Cube(1 + C1)));
                       false -> 0.0
                   end
               end || K <- lists:seq(0, N - 1), {T, W} <- pq_top_gluon:legendre(12)]).

%% {log Pt, log of the lowest order}, dense where the W boson at rest gives its greatest transverse momentum
-spec table(map()) -> tuple().
table(O) ->
    #{top := Top, mw := M} = parameters(O), Ps = lists:usort([25 * math:pow(Top / 25, K / 150) || K <- lists:seq(0, 150)] ++ [M / 2 - 4 + 0.4 * K || K <- lists:seq(0, 20)]),
    list_to_tuple(pq_top_weak:spread(fun(P) -> {math:log(P), math:log(lowest(P, O))} end, Ps)).

%% what one and two photons of the lepton add at the cut Pt >= 25 GeV, in parts of the lowest order; the option table keeps table/1 from an earlier call
-spec photons(float(), map()) -> #{first | second => float()}.
photons(Pt, O) ->
    #{alpha0 := Al, ml := Ml, mw := M, top := Top} = parameters(O), T = case O of #{table := T0} -> T0; _ -> table(O) end,
    K = Al / 2 / ?PI * (2 * math:log(max(M, 2 * Pt) / Ml) - 1), B = fun(P) when P < Top -> math:exp(between(T, math:log(P))); (_) -> 0.0 end,
    One = fun(P) -> K * operator(B, P, Top) end, #{first => One(Pt) / B(Pt), second => K * operator(One, Pt, Top) / 2 / B(Pt)}.

%% int_0^1 dz (1 + z^2) / (1 - z) (F(P / z) - F(P)); F is zero from Top on
-spec operator(fun((float()) -> float()), float(), float()) -> float().
operator(F, P, Top) ->
    F1 = F(P), Bs = [0.0, 1.0e-4, 1.0e-3, 0.01, 0.03, 0.06, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.5, 0.6, 0.8, 1.0],
    lists:sum([(B - A) / 2 * W * (1 + Z * Z) / (1 - Z) * (case P / Z >= Top of true -> 0.0; false -> F(P / Z) end - F1)
               || {A, B} <- lists:zip(lists:droplast(Bs), tl(Bs)), {X, W} <- pq_top_gluon:legendre(12), Z <- [1 - A - (B - A) * (1 + X) / 2]]).

between(T, X) -> I = find(T, X, 1, size(T)), {{A, U}, {B, V}} = {element(I, T), element(I + 1, T)}, U + (V - U) * (X - A) / (B - A).
find(_, _, A, B) when B - A =< 1 -> A;
find(T, X, A, B) -> M = (A + B) div 2, case element(1, element(M, T)) =< X of true -> find(T, X, M, B); false -> find(T, X, A, M) end.
