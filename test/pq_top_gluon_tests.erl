%% pq_top_gluon: Rust against Erlang, independence of the cut, known limits, and the values of https://arxiv.org/abs/1110.3622
-module(pq_top_gluon_tests).
-include_lib("eunit/include/eunit.hrl").

near(A, B, Eps) -> ?assert(abs(A - B) < Eps, {A, B}).
unit() -> 0.107 * 4 / 3 / math:pi().

backends_test() ->
    Has = try pq_nif:top_gluon_sum({0, true, false}, [0.0, 174.2, 4.7, 1.0e-6, 0.1, 0.0, 80.4, 2.1, 1.0, 1.0], [0.1, 0.2, 0.3, 0.4, 0.5], 1) of {ok, _} -> true catch error:nif_not_loaded -> false end,
    [begin
         O = #{points => 150, copies => 2, compound => C, gt => G, rs => Rs, process => P, m1 => 0.062, m2 => 0.083, cut => 2.0},
         {A, _} = pq_top_gluon:hard(L, O#{backend => rust}), {B, _} = pq_top_gluon:hard(L, O#{backend => erlang}), ?assert(A > 0), near(A / B, 1, 1.0e-9)
     end || Has, L <- [top, light], C <- [true, false], G <- [0.0, 1.5517], {Rs, P} <- [{0.0, s}, {300.0, s}, {300.0, bu}, {300.0, bd}]].

born_test() ->
    [near(pq_top_gluon:born(#{mb => M}), G, 1.1e-6) || {M, G} <- [{4.7, 0.149094}, {1.0, 0.149466}, {0.1, 0.149483}]],
    [near(pq_top_gluon:born(#{mb => M, colours => 3, m2 => 0.0}), G, 1.1e-6) || {M, G} <- [{4.7, 0.447284}, {1.0, 0.448399}, {0.1, 0.448451}]].

decay_test_() ->
    {timeout, 60, fun() ->
        [begin #{delta := {D, E}} = pq_top_gluon:width(#{cut => C, points => 20000}), near(100 * D, -8.437, 0.003 + 400 * E), ?assert(E < 0.002) end || C <- [0.1, 0.01]]
    end}.

%% as / pi for a pair of light quarks, whose logarithms cancel
pair_test_() ->
    {timeout, 60, fun() ->
        O = #{colours => 3, m1 => 0.5, m2 => 0.5, compound => true, points => 40000}, {H, E} = pq_top_gluon:hard(light, O), B = pq_top_gluon:born(O),
        V = unit() * pq_top_gluon:fold(O, fun(Q2) -> pq_top_gluon:delta_light(Q2, {0.5, 0.5}, 0.01) end), ?assert(E / B < 0.005), near((H + V) / B, 0.107 / math:pi(), 0.001 + 4 * E / B)
    end}.

%% delta of table 9 and the subtracted one, percent
production_test() ->
    O = #{m1 => 0.062, m2 => 0.083, rs => 1000.0}, #{born := B, delta := D, msbar := M} = pq_top_gluon:cross(O), near(1000 * B, 105.97718, 3.0e-5), near(100 * D, 243.90, 0.02), near(100 * M, 60.95, 0.02),
    #{msbar := M1} = pq_top_gluon:cross(O#{mb => 0.01, rs => 200.0}), near(100 * M1, 68.52, 0.02),
    % far above the threshold t and b are light: 3/4
    near(pq_top_gluon:delta_final(1.0e-9), 0.75, 1.0e-6).

%% the b quark's mass above the threshold, against the closed form for a light one and the published value for 4.7 GeV
final_test_() ->
    {timeout, 60, fun() ->
        F = fun(Mb) -> O = #{mb => Mb, rs => 200.0, cut => 0.01, points => 50000}, {H, E} = pq_top_gluon:hard(top, O), B = pq_top_gluon:born_cross(O),
                       {100 * (H / B + unit() * pq_top_gluon:delta_final({174.2, Mb}, 4.0e4, 0.01)), 100 * E / B} end,
        {A, Ea} = F(0.5), near(A, 100 * unit() * pq_top_gluon:delta_final(174.2 * 174.2 / 4.0e4), 0.05 + 4 * Ea), {B, Eb} = F(4.7), near(B, 29.99, 0.03 + 4 * Eb)
    end}.

%% t channel, tables 12 to 15: the lowest order, pb, and the correction, percent
exchange_test_() ->
    {timeout, 60, fun() ->
        [begin
             #{born := B, delta := D, msbar := M, error := E} = pq_top_gluon:exchange(#{process => P, rs => 200.0, m1 => 0.062, m2 => 0.083, cut => 2.0e-3, points => 40000}),
             near(B, B0, 2.0e-6), ?assert(E < 0.01), near(100 * D, D0, 0.02 + 400 * E), near(100 * M, M0, 0.03 + 400 * E)
         end || {P, B0, D0, M0} <- [{bu, 7.3551153, -178.06, 38.88}, {bd, 4.4957906, -172.64, 45.88}]]
    end}.

%% the light quarks' line against the coefficient functions of deep inelastic scattering. The integral over t needs nodes that see
%% log(-t)^2, and the soft part narrow panels: with the first choice of nodes the value at 7 TeV was 0.35 lower
light_line_test_() ->
    {timeout, 60, fun() ->
        [begin
             O = #{process => P, rs => Rs, m1 => 0.62, m2 => 0.62, mb => 0.62, cut => 1.0e-5 * Rs, points => 60000}, #{born := B, light := L, subtraction := Sub} = pq_top_gluon:exchange_parts(O),
             {H, E} = pq_top_gluon:hard(light, O), ?assert(E / B < 0.006), near(100 * (unit() * (L + Sub / 2) + H / B), 100 * unit() * pq_top_gluon:light_line(O), 0.06 + 300 * E / B)
         end || {P, Rs} <- [{bu, 200.0}, {bd, 1000.0}, {bu, 7000.0}]],
        near(100 * unit() * pq_top_gluon:light_line(#{process => bu, rs => 7000.0}), -0.0956, 0.0002)
    end}.

%% with a width the correction tends to the one without
width_limit_test_() ->
    {timeout, 60, fun() ->
        [#{delta := {A, E}}, #{delta := {B, _}}] = [pq_top_gluon:width(#{gt => G, cut => C, points => 40000}) || {G, C} <- [{0.0155, 1.0e-4}, {0.0, 0.01}]], near(100 * A, 100 * B, 0.01 + 500 * E),
        near(pq_top_gluon:delta_final({174.2, 4.7, 1.0e-3}, 4.0e4, 1.0e-7) - pq_top_gluon:delta_final({174.2, 4.7, 1.0e-4}, 4.0e4, 1.0e-8),
             pq_top_gluon:delta_final({174.2, 4.7, 1.0e-4}, 4.0e4, 1.0e-8) - pq_top_gluon:delta_final({174.2, 4.7, 1.0e-5}, 4.0e4, 1.0e-9), 1.0e-3)
    end}.
