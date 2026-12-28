%% pq_single_top: the box for every channel, W exchange at high energy, independence of cut and masses, the values of https://arxiv.org/abs/1008.1859
-module(pq_single_top_tests).
-include_lib("eunit/include/eunit.hrl").

near(A, B, Eps) -> ?assert(abs(A - B) < Eps, {A, B}).
rust() -> try pq_nif:nif_version() of _ -> true catch error:_ -> false end.
u() -> 100 / 137.035999 / 4 / math:pi().

born_test() ->
    [near(pq_single_top:born(#{process => P, rs => R}) / B, 1, 3.0e-7) || {P, R, B} <- [{s, 200.0, 0.30809055}, {s, 7000.0, 0.00223529503}, {bu, 200.0, 7.3551155}, {bu, 7000.0, 50.82423111}, {bd, 200.0, 4.495790646}, {bd, 1000.0, 46.68695597}]],
    % and for a light b quark the closed forms
    [begin A = pq_single_top:born(#{process => P, rs => R, mb => 1.0e-3}) / pq_single_top:lowest(R * R / 80.403 / 80.403, I), B = pq_single_top:born(#{process => P, rs => 500.0, mb => 1.0e-3}) / pq_single_top:lowest(250000 / 80.403 / 80.403, I), near(A / B, 1, 1.0e-6) end
     || P <- [s, bu, bd], R <- [200.0, 3000.0], I <- [pq_single_top:input(#{process => P})]].

%% in the decay's region the two boxes are the same function
box_test_() ->
    {timeout, 60, fun() -> [near(pq_triangle:crossed_box(H, 1.25, 4.75, S, P) / pq_triangle:heavy_box(H, 1.25, 4.75, S, P), 1, 1.0e-6) || H <- [top, bottom], {S, P} <- [{0.5, 1.0}, {3.0, 1.5}]] end}.

%% t channel, change per log s of the boxes with a Z or a photon against the transverse integral of two exchanged bosons
high_energy_test_() ->
    {timeout, 120, fun() ->
        #{t := T, ew := Ew = #{sw := Sw, z := Z}} = pq_single_top:input(#{}), X = fun pq_top_weak:exact/1, D = #{t => X(T), qu => 2 / 3, qd => -1 / 3, la => {1, 100000000000000}, mb => {1, 1000000}, ml => {1, 1000000}, model => Ew},
        L = fun(B) -> R = math:sqrt((2 + B) * (2 + B) - 4 * B), 2 / R * math:log((2 + B + R) * (2 + B + R) / (4 * B)) end,
        [case rust() of
             false -> ok;
             true -> [A, B] = [element(2, pq_cc_oneloop:F(X(-1.0), X(T - S + 1.0), D)) || S <- [15400.0, 154000.0]], near((B - A) / math:log(10) / (-4 * K * L(M)), 1, 2.0e-3)
         end || {F, K, M} <- [{z_boxes, (1 - Sw * Sw) / Sw / Sw, Z}, {photon_boxes, 1, 1.0e-14}]]
    end}.

%% the subtraction and the logarithms of the masses: the two columns of tables 21 to 26 and 33 to 44 differ by these
subtraction_test() ->
    [near(u() * (pq_single_top:collinear(msbar, O) - pq_single_top:collinear(masses, O)), D, 0.006) || {P, R, D} <- [{s, 1000.0, -2.631}, {bu, 200.0, 3.728}, {bu, 1000.0, 0.147}, {bd, 200.0, 1.242}, {bd, 1000.0, 0.068}], O <- [#{process => P, rs => R}]].

%% photons below and above the cut together, with masses that cancel in the MS-bar scheme
cut_test_() ->
    {timeout, 120, fun() ->
        [begin
             F = fun(O0) -> O = O0#{process => P, rs => R, points => 400000}, I = pq_single_top:input(O), #{cut := C, s := S} = I, {H, _} = pq_single_top:hard(O),
                            u() * (H + pq_single_top:collinear(msbar, O) + lists:sum([W * pq_single_top:soft(I, X, C * math:sqrt(S) / 2) || {X, W} <- pq_single_top:angles(I#{nodes => 12})])) end,
             near(F(#{cut => 1.0e-4}), F(#{cut => 1.0e-5}), 0.05)
         end || rust(), {P, R} <- [{s, 500.0}, {bu, 200.0}, {bd, 200.0}]]
    end}.

%% s channel of tables 22 and 25
s_channel_test_() ->
    {timeout, 120, fun() ->
        case rust() of
            true -> #{delta := D, msbar := M, error := E} = pq_single_top:correction(#{rs => 1000.0, points => 1000000, nodes => 6}), ?assert(E < 5.0e-4), near(100 * D, -2.928, 0.03), near(100 * M, -5.559, 0.03);
            false -> ok
        end
    end}.

width_test_() ->
    {timeout, 120, fun() ->
        [near(pq_single_top:width_shift(#{process => P, rs => R}), -16 / 9, 0.01) || {P, R} <- [{s, 200.0}, {bu, 1000.0}, {bd, 300.0}]],
        [begin
             {A, _} = pq_single_top:width_effect(#{process => bd, rs => 200.0, points => 200000}), near(u() * A, -0.039, 0.012),
             {B, _} = pq_single_top:decay_width_effect(#{points => 300000}), near(u() * B, 0.864, 0.01)
         end || rust()]
    end}.
