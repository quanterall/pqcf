#!/usr/bin/env escript
%% Single top quark production with first-order electroweak corrections, https://arxiv.org/abs/1008.1859. Needs the Rust library.
%%   rebar3 compile && escript comparison/sanc/single_top.escript [Part] [Points]
%% Part: born, s, bu, bd, gmu, width, hard, slopes, or all (default); Points: a factor for the number of Monte Carlo points (default 1).
main(Args) ->
    ok = io:setopts([{encoding, unicode}]),
    [code:add_patha(D) || D <- filelib:wildcard("_build/default/lib/*/ebin")],
    {ok, M, Bin} = compile:file(filename:join(filename:dirname(escript:script_name()), "sanc"), [binary]), {module, M} = code:load_binary(M, "", Bin),
    {Part, K} = case Args of [P, X | _] -> {P, sanc:num(X)}; [P] -> {P, 1}; [] -> {"all", 1} end,
    [part(X, K) || X <- ["born", "s", "bu", "bd", "gmu", "width", "hard", "slopes"], Part =:= "all" orelse Part =:= X].

f(X, D) -> lists:flatten(io_lib:format("~.*f", [D, float(X)])).
c({X, E}, D) -> [case X < 0 of true -> "−"; false -> "" end, sanc:e(abs(X), E, D)].
name(s) -> "u anti-d → t anti-b"; name(bu) -> "b u → t d"; name(bd) -> "b anti-d → t anti-u".
u() -> 100 * pq_top_weak:unit(#{alpha => 1 / 137.035999}).

part("born", _) ->
    sanc:table("Lowest order, pb", ["", "GeV", "PQCF", "published"],
        [[name(P), integer_to_list(Rs), f(pq_single_top:born(#{process => P, rs => float(Rs)}), D), V]
         || {P, Rs, D, V} <- [{s, 200, 8, "0.30809055(1)"}, {s, 1000, 9, "0.105977185(2)"}, {s, 7000, 11, "0.00223529503(4)"}, {bu, 200, 7, "7.3551155(1)"}, {bu, 1000, 8, "48.99340951(6)"}, {bu, 7000, 8, "50.82423111(8)"},
                              {bd, 200, 9, "4.495790646(3)"}, {bd, 1000, 8, "46.68695597(6)"}, {bd, 7000, 8, "50.72449055(7)"}]]);
part("s", K) -> corrections(s, [{200, "2.297(1)", "6.489(1)"}, {1000, "−2.928(3)", "−5.559(3)"}, {7000, "−28.79(1)", "−34.84(1)"}], round(4000000 * K), 8);
part("bu", K) -> corrections(bu, [{200, "6.3146(6)", "10.043(1)"}, {1000, "8.881(2)", "9.028(2)"}, {7000, "9.587(4)", "9.592(4)"}], round(1000000 * K), 8);
part("bd", K) -> corrections(bd, [{200, "8.3603(7)", "9.6023(7)"}, {1000, "9.354(2)", "9.422(2)"}, {7000, "9.572(4)", "9.575(4)"}], round(1000000 * K), 8);
part("gmu", K) ->
    % alpha(0) of the lowest order in the place of the Fermi constant: 2 Delta r less
    {_, R} = pq_ew:delta_r(maps:get(ew, pq_single_top:input(#{}))), Dr = 2 * u() * R,
    sanc:table("b u → t d with the Fermi constant as input, MS-bar at M_W, %", ["GeV", "PQCF", "from the paper"],
        [[integer_to_list(Rs), c({100 * X - Dr, 100 * E}, 2), V] || {Rs, V0} <- [{200, 10.043}, {300, none}, {500, none}, {1000, 9.028}], V <- [case V0 of none -> "—"; _ -> f(V0 - Dr, 2) end],
                                                             #{msbar := X, error := E} <- [pq_single_top:correction(#{process => bu, rs => float(Rs), points => round(300000 * K)})]]),
    io:format("~nDelta r is ~.3f %.~n", [Dr / 2]);
part("width", K) ->
    R = [[name(P), integer_to_list(Rs), c({u() * H, u() * E}, 3), V] || {P, Rs, Cut, V} <- [{s, 200, 1.0e-6, "+0.099"}, {s, 1000, 1.0e-6, "−0.096"}, {s, 7000, 1.0e-7, "−0.10"}, {bu, 200, 1.0e-6, "0.000"}, {bu, 1000, 1.0e-6, "−0.105"}, {bu, 7000, 1.0e-7, "−0.111"},
                                                                                       {bd, 200, 1.0e-6, "−0.039"}, {bd, 1000, 1.0e-6, "−0.105"}, {bd, 7000, 1.0e-7, "−0.103"}],
                                                          {H, E} <- [pq_single_top:width_effect(#{process => P, rs => float(Rs), cut => Cut, points => round((case P of s -> 1000000; _ -> 400000 end) * K)})]],
    Dec = [[N, "", c({u() * H, u() * E}, 3), V] || {P, N, V} <- [{leptons, "t → b μ ν", "+0.864"}, {quarks, "t → b u anti-d", "+0.879"}], {H, E} <- [pq_single_top:decay_width_effect(#{pair => P, points => round(1000000 * K)})]],
    sanc:table("What the top quark's width of 1.54688 GeV adds to the correction, %", ["", "GeV", "PQCF", "published"], R ++ Dec),
    io:format("~nLimit of a small width, any process: ~.4f %; - 4 alpha / (9 pi) is ~.4f %.~n", [u() * pq_single_top:width_shift(#{process => s, rs => 1000.0}), -400 / 137.035999 / 9 / math:pi()]);
part("hard", K) ->
    % CompHEP's constants, which the paper does not list; the same as in top_gluon.escript
    Sw = 0.48076, H = #{alpha => 0.31333 * 0.31333 / 4 / math:pi(), mz => 91.1876, mw => 91.1876 * math:sqrt(1 - Sw * Sw), gw => 2.08895, mt => 174.3, e_min => 2.0}, Gt = 1.54688,
    Table = fun(P, Unit, D, N, Rows) ->
                    sanc:table(["Photons above 2 GeV, ", name(P)], ["GeV", "Γt", "m_q, MeV", "CompHEP", "SANC", "PQCF"],
                        [[integer_to_list(Rs), case G > 0 of true -> "1.54688"; false -> "0" end, integer_to_list(round(1000 * Mq)), A, B, c({Unit * X, Unit * E}, D)]
                         || {G, Mq, Row} <- Rows, {Rs, {A, B}} <- lists:zip([200, 1000, 7000], Row), {X, E} <- [pq_single_top:photons(H#{process => P, rs => float(Rs), gt => G, mu => Mq, md => Mq, points => round(N * K)})]]) end,
    Table(s, 1000, 3, 500000, [{0.0, 0.066, [{"8.172(1)", "8.173(1)"}, {"17.19(1)", "17.19(1)"}, {"0.7966(2)", "0.7964(1)"}]}, {Gt, 0.066, [{"7.788(1)", "7.788(1)"}, {"16.90(1)", "16.91(1)"}, {"0.7884(1)", "0.7884(1)"}]}]),
    Table(bu, 1, 4, 200000, [{0.0, 0.066, [{"0.2468(1)", "0.2467(1)"}, {"9.078(1)", "9.090(1)"}, {"18.68(1)", "18.45(1)"}]}, {Gt, 0.066, [{"0.2392(1)", "0.2392(1)"}, {"9.161(1)", "9.174(1)"}, {"18.68(1)", "18.70(1)"}]},
                          {0.0, 0.66, [{"0.1740(1)", "0.1740(1)"}, {"7.512(1)", "7.514(1)"}, {"16.11(1)", "16.12(1)"}]}, {Gt, 0.66, [{"0.1694(1)", "0.1694(1)"}, {"7.597(1)", "7.599(1)"}, {"16.36(1)", "16.37(1)"}]}]),
    Table(bd, 1, 4, 200000, [{0.0, 0.066, [{"0.1562(1)", "0.1562(2)"}, {"8.620(1)", "8.634(1)"}, {"18.27(1)", "18.33(1)"}]}, {Gt, 0.066, [{"0.1522(1)", "0.1522(1)"}, {"8.706(1)", "8.717(1)"}, {"18.53(1)", "18.57(1)"}]},
                          {0.0, 0.66, [{"0.1032(1)", "0.1032(1)"}, {"7.120(1)", "7.123(1)"}, {"15.98(1)", "15.98(1)"}]}, {Gt, 0.66, [{"0.1009(1)", "0.1009(1)"}, {"7.204(1)", "7.207(1)"}, {"16.22(1)", "16.24(1)"}]}]);
part("slopes", _) ->
    #{t := T, ew := Ew = #{sw := Sw, z := Z}} = pq_single_top:input(#{}), M2 = {1, 1000000}, Me = self(), X = fun pq_top_weak:exact/1,
    D = #{t => X(T), qu => 2 / 3, qd => -1 / 3, la => {1, 100000000000000}, mb => M2, ml => M2, model => Ew},
    % (1 - t) / pi int d^2k / ((k^2 + b) ((k - q)^2 + 1)), q^2 = - t
    Tr = fun(S, B) -> R = math:sqrt((1 + B - S) * (1 + B - S) - 4 * B), (1 - S) / R * math:log((1 + B - S + R) * (1 + B - S + R) / (4 * B)) end,
    Js = [{K, P, S, S0} || K <- [z, photon], P <- [bu, bd], S <- [-0.001, -1.0, -10.0], S0 <- [15400.0, 154000.0]],
    [spawn_link(fun() -> U = case P of bu -> T - S0 - S; bd -> S0 end, Me ! {J, element(2, case K of z -> pq_cc_oneloop:z_boxes(X(S), X(U), D); photon -> pq_cc_oneloop:photon_boxes(X(S), X(U), D) end)} end) || {K, P, S, S0} = J <- Js],
    R = maps:from_list([receive {J, V} -> {J, V} end || J <- Js]),
    sanc:table("Boxes at a fixed t: change per unit of log s, in α/4π", ["", "", "t / M_W²", "PQCF, diagrams", "W exchange at high energy"],
        [[case K of z -> "Z"; _ -> "photon" end, name(P), f(S, 3), f((maps:get({K, P, S, 154000.0}, R) - maps:get({K, P, S, 15400.0}, R)) / math:log(10), 3), f(-4 * case K of z -> (1 - Sw * Sw) / Sw / Sw * Tr(S, Z); photon -> Tr(S, 1.0e-14) end, 3)]
         || K <- [z, photon], P <- [bu, bd], S <- [-0.001, -1.0, -10.0]]).

corrections(P, L, N, Nodes) ->
    sanc:table(["Correction of ", name(P), ", %"], ["GeV", "with quark masses", "published", "MS-bar", "published"],
        [[integer_to_list(Rs), c({100 * D, 100 * E}, 3), V1, c({100 * X, 100 * E}, 3), V2]
         || {Rs, V1, V2} <- L, #{delta := D, msbar := X, error := E} <- [pq_single_top:correction(#{process => P, rs => float(Rs), points => N, nodes => Nodes, cut => if Rs > 5000 -> 1.0e-6; true -> 1.0e-5 end})]]).
