%% Shift of the W boson's mass in a fit to the transverse mass by photons from the lepton: leading logarithms to any order, as in
%% https://arxiv.org/abs/hep-ph/0303102, without a detector except for a resolution.
%%
%% The W boson has no transverse momentum, so the transverse mass is M sin(theta), and a photon along the lepton that leaves it the share x of its
%% energy multiplies it by sqrt(x). N(m), the number of events above the transverse mass m, is kept at equal steps of log m. One order is
%%   (K N)(m) = L int dx (1 + x^2) / (1 - x) (N(m / sqrt(x)) - N(m)),  L = alpha / (2 pi) (log(M^2 / m_l^2) - 1),
%% and all orders are exp(K). A resolution proportional to the transverse mass is one more convolution.
-module(pq_w_shift).
-export([parameters/1, spectrum/2, share/2, shift/3, strength/1]).

-define(PI, 3.141592653589793).

%% mw, gw, ml, alpha: masses, width, coupling; power: the partons' luminosity falls like M^-power, a float; resolution: relative; window, bins: of the fit;
%% range, steps: of the grid in the transverse mass, which also ends the mass of the pair
-spec parameters(map()) -> map().
parameters(O) ->
    maps:merge(#{mw => 80.423, gw => 2.12, ml => 0.10565836, alpha => 1 / 137.03599976, power => 3.0, resolution => 0.0, window => {65.0, 100.0}, bins => 100, range => {55.0, 300.0}, steps => 2400}, O).

%% L above
-spec strength(map()) -> float().
strength(O) -> #{mw := W, ml := Ml, alpha := A} = parameters(O), A / 2 / ?PI * (2 * math:log(W / Ml) - 1).

%% events above each transverse mass of the grid with photons of the order lowest, first, second ... as a number, or all
-spec spectrum(non_neg_integer() | all, map()) -> [{float(), float()}].
spectrum(Order, O) ->
    #{mw := W, gw := G, power := Pw, range := {A, B}, steps := N, resolution := R} = P = parameters(O),
    {ok, Ns} = pq_nif:w_shift_spectrum({W, G, Pw}, {A, B, N}, strength(P), case Order of all -> 5; _ -> Order end, R), lists:zip([A * math:pow(B / A, I / N) || I <- lists:seq(0, N)], Ns).

%% shares of the events of the window in its bins
-spec share(non_neg_integer() | all, map()) -> [float()].
share(Order, O) ->
    #{window := {A, B}, bins := N, range := {R0, R1}, steps := K} = P = parameters(O), T = list_to_tuple([V || {_, V} <- spectrum(Order, P)]), H = math:log(R1 / R0) / K,
    At = fun(M) -> U = math:log(M / R0) / H, I = trunc(U), F = U - I, [Y0, Y1, Y2, Y3] = [element(I + J, T) || J <- [0, 1, 2, 3]],
                   -F * (F - 1) * (F - 2) / 6 * Y0 + (F + 1) * (F - 1) * (F - 2) / 2 * Y1 - (F + 1) * F * (F - 2) / 2 * Y2 + (F + 1) * F * (F - 1) / 6 * Y3 end,
    Vs = [At(A + J * (B - A) / N) || J <- lists:seq(0, N)], Tot = hd(Vs) - lists:last(Vs), [(X - Y) / Tot || {X, Y} <- lists:zip(lists:droplast(Vs), tl(Vs))].

%% GeV to add to the mass so that the spectrum of the order Model fits that of the order Data best (least squares over the number of events)
-spec shift(non_neg_integer() | all, non_neg_integer() | all, map()) -> float().
shift(Data, Model, O) ->
    #{mw := W} = P = parameters(O), D = share(Data, P), E = 0.02,
    Step = fun(X) -> [M, U] = [share(Model, P#{mw => W + X + Y}) || Y <- [0.0, E]], Z = lists:zip3(D, M, [(B - A) / E || {A, B} <- lists:zip(M, U)]),
                     X + lists:sum([(V - A) * S / V || {V, A, S} <- Z]) / lists:sum([S * S / V || {V, _, S} <- Z]) end,
    Step(Step(0.0)).
