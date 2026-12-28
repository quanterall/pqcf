%% pq_top_weak, pq_cc_oneloop, pq_triangle: integrals against pq_oneloop, poles, independence of cut and masses, the limit of a narrow W, and
%% the values of https://arxiv.org/abs/0903.1533
-module(pq_top_weak_tests).
-include_lib("eunit/include/eunit.hrl").

near(A, B, Eps) -> ?assert(abs(A - B) < Eps, {A, B}).
t() -> math:pow(174.2 / 80.403, 2).

%% values of pq_oneloop with 60 digits
integrals_test() ->
    T = 4.694094132376624, Z = 1.2862549647268509, S = 1.201, E = 1.0e-6,
    [near(apply(pq_triangle, F, A), V, Eps) || {F, A, V, Eps} <- [
        {c0, [T, S, 0.0, 0.0, 1.0, Z], -0.37538349388890224, 1.0e-12}, {c0, [0.0, S, 0.0, Z, 0.0, 0.0], -0.6838618577251467, 1.0e-12}, {c0, [T, E, 2.25, E, 1.0, E], 0.6763068564230446, 1.0e-12},
        {photon, [E, 1.0, E, S], -20.230490581761334, 1.0e-11}, {photon, [E, 1.0, T, S], 14.43414699908805, 1.0e-11}, {photon, [T, 1.0, E, S], -1.2137688665417183, 1.0e-11},
        {heavy_box, [top, Z, T, S, 2.25], 0.22646191622948209, 1.0e-11}]].

backends_test() ->
    Has = try pq_nif:top_photon_sum({0, true}, [0.0, 174.2, 0.1, 0.1, 0.1, 0.0, 80.4, 2.1, 1.0, 1.0, 2 / 3, -1 / 3, 0.0, -1.0], [0.1, 0.2, 0.3, 0.4, 0.5], 1) of {ok, _} -> true catch error:nif_not_loaded -> false end,
    [begin
         [{A, _}, {B, _}] = [pq_top_weak:hard(#{pair => P, points => 150, copies => 2, cut => 0.01, backend => X}) || X <- [rust, erlang]], ?assert(A > 0), near(A / B, 1, 1.0e-9)
     end || Has, P <- [leptons, quarks]].

%% ultraviolet poles cancel in each of the parts
poles_test_() ->
    {timeout, 60, fun() ->
        Ew = pq_ew:model(#{mw => 80.403, mz => 91.1876, mh => 120.0, mt => 174.2, mb => 4.7, mu => 0.062, md => 0.083, ms => 0.215, mc => 1.5, me => 0.51099892e-3, mmu => 0.105658369, mtau => 1.77699}),
        P = #{t => {47, 10}, qu => 2 / 3, qd => -1 / 3, la => {1, 100000000000000}, mb => {1, 1000000}, ml => {1, 1000000}, model => Ew#{t => 4.7}},
        [{A, _}, {B, _}] = [pq_cc_oneloop:F({6, 5}, {9, 4}, P) || F <- [photon_boxes, z_boxes]], near(A, 0.0, 1.0e-12), near(B, 0.0, 1.0e-12)
    end}.

%% table 5
decays_test_() ->
    {timeout, 60, fun() ->
        #{top := {T, Dt}, w := {W, Dw}, born := B, product := P, sum := S, complex_mass := {Ct, Cw}, complex_mass_product := Cp} = pq_top_weak:cascade(#{}),
        near(1000 * T, 1480.0, 0.05), near(1000 * W, 219.70, 0.005), near(1000 * B, 151.87, 0.006), near(100 * Dt, 4.495, 6.0e-4), near(100 * Dw, 2.538, 6.0e-4),
        near(100 * P, 7.147, 0.001), near(100 * S, 7.033, 6.0e-4),
        % (the paper prints 7.155 for the product, but its own 4.495 and 2.538 give 7.147); table 6 for a narrow W
        near(100 * Ct, 4.26, 0.005), near(100 * Cw, 2.31, 0.006), near(100 * Cp, 6.67, 0.006),
        [near(element(2, pq_top_weak:decay(A, O)), D, 5.0e-6) || {A, D} <- [{top, Dt}, {w, Dw}], O <- [#{cut => 1.0e-5}, #{mass => {1, 300}}]]
    end}.

%% table 7, lowest order; the paper has a b quark of 1 GeV
pole_test() -> [near(1000 * pq_top_weak:pole_born(N, #{}) / B, 1, 1.0e-4) || {N, B} <- [{1, 153.244}, {10, 152.007}, {100, 151.880}, {1000, 151.868}]].

%% log|S - M^2| of the diagrams against the classical currents of the two stages
resonance_test_() ->
    {timeout, 120, fun() ->
        {N, D} = {1, 1000000}, T = t(), Y = 0.6755676981853117, Me = self(), Ew = maps:get(ew, pq_top_weak:input(#{})),
        [begin
             P = #{t => ratio(T), qu => Qu, qd => Qd, la => {1, 100000000000000}, mb => {N, D}, ml => {N, D}, model => Ew},
             F = fun(S) -> {_, A} = pq_cc_oneloop:by_virtuality(ratio(S), P, off_shell), {_, B} = pq_cc_oneloop:photon_boxes(ratio(S), ratio(Y * (T - S)), P), A + B end,
             Pids = [spawn_link(fun() -> Me ! {self(), Sg * F(1 + X)} end) || {Sg, X} <- [{1, 1.0e-4}, {1, -1.0e-4}, {-1, 1.0e-6}, {-1, -1.0e-6}]],
             near(lists:sum([receive {Pid, X} -> X end || Pid <- Pids]) / 2 / math:log(100), pq_top_weak:resonance(Y, #{pair => Pair}), 0.01)
         end || {Pair, Qu, Qd} <- [{leptons, 0, -1}, {quarks, 2 / 3, -1 / 3}]]
    end}.
ratio(X) -> K = 1 bsl 50, {round(X * K), K}.

%% the whole correction, percent, on a coarse grid: table 2 for leptons. The quarks are lower than in the paper by 8 pi^2 / 27 units
width_test_() ->
    {timeout, 300, fun() ->
        O = #{nodes => {3, 3, 4}, points => 100000}, #{delta := {D, E}, born := B} = pq_top_weak:width(O), near(1000 * B, 149.484, 0.001), ?assert(E < 3.0e-4), near(100 * D, 6.997, 0.05 + 400 * E)
    end}.

%% a W a hundred times narrower: photons do not connect the two decays, once the width is in the logarithm
narrow_test_() ->
    {timeout, 300, fun() ->
        O = #{gw => 0.02141, cut => 1.0e-7, points => 200000, nodes => {4, 3, 5}}, #{delta := {D, E}} = pq_top_weak:width(O), #{sum := S} = pq_top_weak:cascade(#{}),
        near(100 * (D + pq_top_weak:log_shift(1, O)), 100 * S, 0.02 + 400 * E)
    end}.

%% https://arxiv.org/abs/hep-ph/0703043: the scheme with the Fermi constant, table 8
fermi_test() ->
    {F, Dr} = pq_top_weak:fermi(#{}), ?assert(abs(pq_top_weak:born(#{}) * F * F - 0.16018) < 1.0e-5), ?assert(abs(1.4800 * F - 1.5321) < 1.0e-4), ?assert(abs(4.495 - 100 * Dr - 1.64) < 0.01).

%% photons with all masses: the slope in the least energy and the CompHEP propagators of table 2 for a tau lepton
photons_test_() ->
    {timeout, 60, fun() ->
        Rust = try pq_nif:nif_version() of _ -> true catch error:_ -> false end,
        [begin
             G = fun(E, R) -> element(1, pq_top_weak:photons(#{ml => 1.77699, e_min => E, real_products => R, points => 100000})) end, X = G(1.0, false),
             ?assert(abs(G(1.0e-4, false) / X / (3.4525 / 0.8582) - 1) < 0.01), ?assert(abs(G(1.0, true) / X - 0.6982 / 0.8582) < 0.004)
         end || Rust]
    end}.
