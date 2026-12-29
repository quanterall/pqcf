%% One photon in the decays W -> l nu, Z -> f f and H -> f f at rest, summed over spins, with all masses: rates and distributions over the lowest order.
%% For the W boson the amplitude also comes without the part that belongs to the W's own charge and is not singular (the "truncated" one of
%% https://arxiv.org/abs/hep-ph/0303260), and with that paper's correction weight. The distributions are those of
%% https://arxiv.org/abs/hep-ph/0212209: the photon's energy, the fermion's energy, cos of the angle between photon and fermion, and between the fermions.
%%
%% The fourth and fifth column are the weight of the PHOTOS program as published in https://arxiv.org/abs/hep-ph/0607019 (with the changes noted in decays.rs),
%% without and with the correction.
%%
%% The loop over the photon's energy k and y = k.p1/(M k) is in Rust (decays.rs): a grid even in ln(y/(1 - y)), or in ln y for a massless partner,
%% and in a like variable of k, which takes out the soft and the collinear peak and is fine near the greatest energy. Energies in GeV.
-module(pq_decay_photon).
-export([spectra/2, massless_rate/3, massless_truncated/3]).

-define(TASKS, 32).

%% boson: w, z or h. Options: mass, fermion (mass), partner (mass; default 0 for w, else the fermion's), couplings {gL, gR} (z only), alpha, cut (least
%% photon energy over the boson's mass), grid {photon energies, angles}, bins.
%% Result: hard, the rate with a photon above the cut over the rate without; each histogram as [{centre, row}], per bin.
-type row() :: {Complete :: float(), Truncated :: float(), Corrected :: float(), Photos :: float(), CorrectedPhotos :: float()}.
-spec spectra(w | z | h, map()) -> #{hard := row(), photon | fermion | photon_angle | pair_angle => [{float(), row()}]}.
spectra(Boson, Opts) ->
    #{mass := M, fermion := F} = Opts, W = Boson =:= w,
    P = maps:get(partner, Opts, case W of true -> 0.0; false -> F end),
    {L, R} = case Boson of w -> {1.0, 0.0}; h -> {1.0, 1.0}; z -> maps:get(couplings, Opts, {-0.27, 0.23}) end,
    {NK, NL} = maps:get(grid, Opts, {800, 600}), Bins = maps:get(bins, Opts, 10), Emax = maps:get(energy_max, Opts, M / 2),
    Range = [0.0, Emax, 0.0, Emax, -1.0, 1.0, -1.0, 1.0],
    Par = [float(X) || X <- [M, F, P, L, R, maps:get(alpha, Opts, 1 / 137.035999), maps:get(cut, Opts, 0.005) | Range]],
    Kind = case Boson of w -> 0; z -> 1; h -> 2 end,
    Edges = [NK * I div ?TASKS || I <- lists:seq(0, ?TASKS)],
    Sums = pmap(fun({Lo, Hi}) -> {ok, S} = pq_nif:decay_photon_sum(Kind, Par, [NK, NL, Bins], Lo, Hi), S end, lists:zip(lists:droplast(Edges), tl(Edges))),
    [Total | Hs] = rows(lists:foldl(fun(A, B) -> lists:zipwith(fun(X, Y) -> X + Y end, A, B) end, hd(Sums), tl(Sums))),
    Hist = fun(I, Lo, Hi) -> D = (Hi - Lo) / Bins, [{Lo + (K - 0.5) * D, Row} || {K, Row} <- lists:enumerate(lists:sublist(Hs, I * Bins + 1, Bins))] end,
    #{hard => Total, photon => Hist(0, 0.0, Emax), fermion => Hist(1, 0.0, Emax), photon_angle => Hist(2, -1.0, 1.0), pair_angle => Hist(3, -1.0, 1.0)}.

rows([]) -> [];
rows([A, B, C, D, E | T]) -> [{A, B, C, D, E} | rows(T)].

%% at most the number of schedulers at a time
pmap(F, L) ->
    Self = self(), N = erlang:system_info(schedulers_online), {Now, Later} = lists:split(min(N, length(L)), L),
    Start = fun(X) -> element(2, spawn_opt(fun() -> exit({done, F(X)}) end, [{monitor, [{tag, {down, Self}}]}])) end,
    collect([Start(X) || X <- Now], Later, Start).

collect([], [], _) -> [];
collect([Ref | Refs], Later, Start) ->
    receive
        {{down, _}, Ref, process, _, {done, V}} ->
            {More, Rest} = lists:split(min(1, length(Later)), Later), [V | collect(Refs ++ [Start(X) || X <- More], Rest, Start)];
        {{down, _}, Ref, process, _, Why} -> error({pq_decay_photon, Why})
    end.

%% W -> l nu photon for massless fermions in closed form: the rate over the lowest order's, per dz dy at y = k.pl/(M k) and z = 2 k/M,
%%   alpha/(2 pi) (1 - y)/y (xl^2 + xn^2)/z   with the energies xl, xn of lepton and neutrino over M/2
-spec massless_rate(float(), float(), float()) -> float().
massless_rate(Alpha, Y, Z) ->
    Xn = 1 - Y * Z, Xl = 2 - Z - Xn,
    Alpha / (2 * math:pi()) * (1 - Y) / Y * (Xl * Xl + Xn * Xn) / Z.

%% the same for the truncated amplitude: larger by alpha/(2 pi) z (5/2 - 5 y + 3 y^2 - z (1/2 - y + y^2))
-spec massless_truncated(float(), float(), float()) -> float().
massless_truncated(Alpha, Y, Z) ->
    massless_rate(Alpha, Y, Z) + Alpha / (2 * math:pi()) * Z * (2.5 - 5 * Y + 3 * Y * Y - Z * (0.5 - Y + Y * Y)).
