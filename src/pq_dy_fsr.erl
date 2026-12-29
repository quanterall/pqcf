%% Photons radiated by the leptons in p p -> Z, gamma -> l- l+ and p p -> W -> l nu: relative corrections to distributions, with cuts and a real grid of
%% parton densities. The first order in alpha with the lepton's mass; the event loop is in Rust (fsr.rs).
%%
%% For the Z the photon's part is a gauge invariant set of diagrams. For the W it is the decay of a W boson of the mass of the lepton pair and photon,
%% and virtual and soft photons are fixed so that the width does not change, the prescription of https://arxiv.org/abs/1212.6783 for comparisons with PHOTOS.
%% For the Z the width changes by 3 alpha / (4 pi).
-module(pq_dy_fsr).
-export([parameters/1, luminosities/1, corrections/1]).

-define(PI, 3.141592653589793).

%% boson: z or w; pdf: file of the grid; energy: of the proton pair, GeV; ml: lepton's mass; cone: recombination with a photon within this distance (0: none);
%% pt: least transverse momenta of the leptons; window: of the pair's mass; range: of the mass at the lowest order; mass: limits of the histogram in the
%% (transverse) mass, transverse: in the lepton's momentum; cut: least photon energy over sqrt(s) / 2; scale: of the densities, pair: the mass at the
%% lowest order, or a number
-spec parameters(map()) -> map().
parameters(#{boson := B} = O) ->
    D = #{energy => 7000.0, mw => 80.403, gw => 2.091, mz => 91.1876, gz => 2.4952, alpha => 1 / 137.03599911, ml => 0.10566, cone => 0.0, cut => 1.0e-5, bins => 40, points => 1000000, copies => 8, seed => 1, scale => pair,
          vud => 0.9738, vus => 0.2272, vcd => 0.2271, vcs => 0.9730},
    maps:merge(maps:merge(D, case B of
        z -> #{pt => {15.0, 15.0}, window => {70.0, 110.0}, range => {65.0, 1000.0}, mass => {70.0, 110.0}, transverse => {15.0, 55.0}};
        w -> #{pt => {0.1, 0.1}, window => {0.0, 1.0e9}, range => {20.0, 1000.0}, mass => {40.0, 120.0}, transverse => {15.0, 55.0}}
    end), O).

%% ln (tau d L / d tau) at 61 masses: for the Z [u and c, d, s and b], for the W- one table with the squares of the mixing matrix
-spec luminosities(map()) -> [[float()]].
luminosities(#{pdf := File, boson := B, energy := E, range := {A, C}} = P) ->
    Mu = fun(M) -> case maps:get(scale, P, pair) of pair -> M; Fixed -> float(Fixed) end end,
    Set = pq_pdf:load(File), N = 60, Ms = [A * math:pow(C / A, J / N) || J <- lists:seq(0, N)],
    Kinds = case B of
        z -> [[{1.0, I, -I} || I <- [2, 4]], [{1.0, I, -I} || I <- [1, 3, 5]]];
        w -> [[{math:pow(maps:get(K, P), 2), D, U} || {K, D, U} <- [{vud, 1, -2}, {vus, 3, -2}, {vcd, 1, -4}, {vcs, 3, -4}]]]
    end,
    [[math:log(lists:sum([V * pq_pdf:luminosity(X, Y, M * M / E / E, Mu(M), Set) || {V, X, Y} <- K])) || M <- Ms] || K <- Kinds].

%% corrections in parts of the lowest order: #{mass | transverse => [{centre of the bin, correction, error}]}
-spec corrections(map()) -> #{mass | transverse => [{float(), float(), float()}]}.
corrections(O) ->
    #{boson := B, mw := Mw, gw := Gw, mz := Mz, gz := Gz, alpha := Al, ml := Ml, cone := R, cut := Cut, bins := N, points := Pt, copies := C, seed := Seed, pt := {P1, P2}, window := {W1, W2},
      range := {R1, R2}, mass := {M1, M2}, transverse := {T1, T2}} = P = parameters(O),
    Lum = maps:get(luminosity, P, none), L = case Lum of none -> luminosities(P); _ -> Lum end, {K, M, G} = case B of z -> {0, Mz, Gz}; w -> {1, Mw, Gw} end,
    Sw = 1 - Mw * Mw / Mz / Mz, Q = fun(Qf, I) -> F = 1 / math:sqrt(Sw * (1 - Sw)), {(I - Qf * Sw) * F, -Qf * Sw * F} end, {Le, Re} = Q(-1.0, -0.5),
    Cs = [begin {Lq, Rq} = Q(Qf, I), [-Qf, Lq, Rq, Le, Re] end || B =:= z, {Qf, I} <- [{2 / 3, 0.5}, {-1 / 3, -0.5}]],
    Par = [float(X) || X <- [K, Ml, M, G, R1, R2, Cut, P1, P2, W1, W2, R, M1, M2, T1, T2]], Self = self(),
    Pids = [spawn_link(fun() -> _ = rand:seed(exsss, {Seed, J, 1212}), {ok, {{A1, A2}, {B1, B2}, _}} = pq_nif:fsr_sum(Par, Cs, L, N, [rand:uniform() || _ <- lists:seq(1, 8)], Pt), Self ! {self(), {{A1, B1}, {A2, B2}}} end)
            || J <- lists:seq(1, C)],
    Rs = [receive {Pid, X} -> X end || Pid <- Pids], U = Al / 4 / ?PI, Const = case B of z -> 0.75 * Al / ?PI; w -> 0.0 end,
    Bins = fun(Sel, {Lo, Hi}) ->
        Runs = [begin {A, D} = Sel(X), [case Y of +0.0 -> 0.0; _ -> U * Z / Y end || {Y, Z} <- lists:zip(A, D)] end || X <- Rs],
        [begin {V, E} = pq_top_gluon:stat(Vs), {Lo + (Hi - Lo) * (J - 0.5) / N, V + Const, E} end || {J, Vs} <- lists:enumerate(transpose(Runs))] end,
    #{mass => Bins(fun({X, _}) -> X end, {M1, M2}), transverse => Bins(fun({_, X}) -> X end, {T1, T2})}.

transpose([[] | _]) -> [];
transpose(L) -> [[hd(X) || X <- L] | transpose([tl(X) || X <- L])].
