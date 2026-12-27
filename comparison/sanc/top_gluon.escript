#!/usr/bin/env escript
%% Top quark decays and single-top production with first-order QCD corrections, https://arxiv.org/abs/1110.3622. Eight minutes with Rust.
%%   rebar3 compile && escript comparison/sanc/top_gluon.escript [Millions of points]
main(Args) ->
    ok = io:setopts([{encoding, unicode}]),
    [code:add_patha(D) || D <- filelib:wildcard("_build/default/lib/*/ebin")],
    {ok, M, Bin} = compile:file(filename:join(filename:dirname(escript:script_name()), "sanc"), [binary]), {module, M} = code:load_binary(M, "", Bin),
    N = case Args of [K | _] -> round(sanc:num(K) * 1.0e6); _ -> 1000000 end, P = #{points => N}, Gt = 1.5517, Q = #{m1 => 0.062, m2 => 0.083},
    F = fun(X, D) -> lists:flatten(io_lib:format("~.*f", [D, X])) end, C = fun(X, E, D) -> sanc:e(X, E, D) end, Pc = fun({X, E}) -> C(100 * X, 100 * E, 3) end,

    % soft gluons: also 2 pt.k much smaller than mt Gt
    Cut = fun(E, Rs, G) -> case G > 0 of true -> min(E, 0.01 * 174.2 * G / Rs); false -> E end end,

    sanc:table("Lowest order", ["quantity", "published", "PQCF"],
        [[["Γ(t → b μ ν), m_b = ", F(Mb, 1), ", GeV"], F(V, 6), F(pq_top_gluon:born(#{mb => Mb}), 7)] || {Mb, V} <- [{4.7, 0.149094}, {1.0, 0.149466}, {0.1, 0.149483}]]
        ++ [[["Γ(t → b u anti-d), m_b = ", F(Mb, 1), ", GeV"], F(V, 6), F(pq_top_gluon:born(#{mb => Mb, colours => 3, m2 => 0.0}), 7)] || {Mb, V} <- [{4.7, 0.447284}, {1.0, 0.448399}, {0.1, 0.448451}]]
        ++ [[["σ(u anti-d → t anti-b), ", integer_to_list(Rs), " GeV, fb"], V, F(1000 * pq_top_gluon:born_cross(#{rs => float(Rs)}), 6)] || {Rs, V} <- [{200, "308.09055"}, {1000, "105.97718"}, {7000, "2.2352950"}]]
        ++ [[[Name, integer_to_list(Rs), " GeV, pb"], V, F(maps:get(born, pq_top_gluon:exchange_parts(#{rs => float(Rs), process => Pr, m1 => 0.062, m2 => 0.083})), 6)]
            || {Pr, Name, Vs} <- [{bu, "σ(b u → t d), ", ["7.3551153", "48.993407", "50.824228"]}, {bd, "σ(b anti-d → t anti-u), ", ["4.4957906", "46.6869560", "50.72449"]}],
               {Rs, V} <- lists:zip([200, 1000, 7000], Vs)]),

    W = fun(Mb, G, O) -> maps:get(delta, pq_top_gluon:width(maps:merge(P#{mb => Mb, gt => G, cut => Cut(0.01, 174.2, G), points => 3 * N}, O))) end,
    Decay = fun(Title, O, Rows) ->
                    sanc:table(Title, ["m_b, GeV", "Γt = 1.5517 GeV", "published", "Γt / 10", "published", "Γt / 100", "published", "Γt = 0", "published"],
                               [[F(Mb, 1) | lists:append([[Pc(W(Mb, G, O)), V] || {G, V} <- lists:zip([Gt, Gt / 10, Gt / 100, 0.0], Vs)])] || {Mb, Vs} <- Rows])
            end,
    Decay("Decay to leptons: correction in %", #{}, [{4.7, ["−7.881(1)", "−8.384(1)", "−8.436(2)", "−8.437(2)"]}, {1.0, ["−7.726(1)", "−8.448(1)", "−8.523(2)", "−8.530(2)"]},
                                                      {0.1, ["−7.362(1)", "−8.418(1)", "−8.526(2)", "−8.537(3)"]}]),
    Decay("Decay to quarks: correction in %", #{colours => 3, m2 => 0.0}, [{4.7, ["−19.39(2)", "−19.89(2)", "−19.94(2)", "−19.94(1)"]}, {1.0, ["−19.25(2)", "−19.96(2)", "−20.02(2)", "−20.00(1)"]},
                                                                {0.1, ["−18.88(2)", "−19.95(2)", "−20.05(2)", "−20.03(2)"]}]),
    Pair = P#{colours => 3, m1 => 0.1, m2 => 0.1, compound => true, cut => 1.0e-3, points => 4 * N}, {X, Dx} = pq_top_gluon:hard(light, Pair), Y = pq_top_gluon:born(Pair),
    U = 0.107 * 4 / 3 / math:pi(),
    sanc:table("The correction of the pair of quarks, %", ["", "PQCF"],
        [["virtual, soft and hard parts with quarks of 0.1 GeV", C(100 * (X + U * pq_top_gluon:fold(Pair, fun(Q2) -> pq_top_gluon:delta_light(Q2, {0.1, 0.1}, 1.0e-3) end)) / Y, 100 * Dx / Y, 2)], ["αs/π, for massless quarks", F(100 * 0.107 / math:pi(), 2)],
         ["the same without the term C_F αs/π · π²/3", F(100 * (0.107 / math:pi() - U * math:pi() * math:pi() / 3), 2)], ["published: decay to quarks − decay to leptons, m_b = 4.7 GeV, Γt = 0", F(-19.94 + 8.437, 2)]]),

    Cross = fun(O) -> #{delta := D, msbar := Ms, error := E} = pq_top_gluon:cross(maps:merge(maps:merge(Q, P#{cut => 1.0e-3, final => exact}), O)), {{D, E}, {Ms, E}} end,
    sanc:table("s channel: corrections in %", ["GeV", "Γt", "δ", "published", "δ, MS-bar", "published"],
        [[integer_to_list(Rs), case G > 0 of true -> "1.5517"; false -> "0" end, Pc(D), Vd, Pc(Ms), Vm]
         || {Rs, G, Vd, Vm} <- [{200, 0.0, "−221.41(1)", "70.51(1)"}, {1000, 0.0, "243.90(1)", "60.95(1)"}, {7000, 0.0, "687.34(1)", "267.28(1)"},
                                {200, Gt, "−221.02(1)", "70.90(1)"}, {1000, Gt, "243.99(1)", "61.03(1)"}, {7000, Gt, "687.40(1)", "267.34(1)"}],
            {D, Ms} <- [Cross(#{rs => float(Rs), gt => G, cut => Cut(1.0e-5 * Rs, Rs, G), points => case Rs of 7000 -> 8 * N; _ -> N end})]]),
    sanc:table("s channel at 200 GeV: MS-bar correction in %", ["m_b, GeV", "Γt = 1.5517 GeV", "published", "Γt / 100", "published", "Γt = 0", "published"],
        [[F(Mb, 2) | lists:append([[Pc(element(2, Cross(#{rs => 200.0, mb => Mb, gt => G, cut => Cut(1.0e-3, 200, G)}))), V] || {G, V} <- lists:zip([Gt, Gt / 100, 0.0], Vs)])]
         || {Mb, Vs} <- [{4.7, ["70.90(1)", "70.50(1)", "70.51(1)"]}, {1.0, ["69.65(1)", "68.64(1)", "68.62(1)"]}, {0.1, ["70.44(1)", "68.54(1)", "68.52(1)"]}, {0.01, ["71.30(1)", "68.55(1)", "68.52(1)"]}]]),

    Ex = fun(Pr, Rs, G, Q1) -> #{delta := D, msbar := Ms, error := E} = pq_top_gluon:exchange(P#{process => Pr, rs => float(Rs), gt => G, m1 => Q1 * 0.062, m2 => Q1 * 0.083, cut => Cut(1.0e-5 * Rs, Rs, G), points => 2 * N}), {{D, E}, {Ms, E}} end,
    [sanc:table(["t channel, ", Name, ": corrections in %"], ["GeV", "Γt", "m_q", "δ", "published", "δ, MS-bar", "published"],
        [[integer_to_list(Rs), case G > 0 of true -> "1.5517"; false -> "0" end, case Q1 of 1 -> "62, 83 MeV"; _ -> "a tenth" end, Pc(D), Vd, case G > 0 of true -> "—"; false -> Pc(Ms) end, Vm]
         || {G, Q1, Row} <- Rows, {Rs, {Vd, Vm}} <- lists:zip([200, 1000, 7000], Row), {D, Ms} <- [Ex(Pr, Rs, G, Q1)]])
     || {Pr, Name, Rows} <- [
        {bu, "b u → t d", [{0.0, 1, [{"−178.06(1)", "38.88(1)"}, {"−10.90(2)", "−2.70(2)"}, {"−0.50(3)", "−0.23(3)"}]},
                           {0.0, 0.1, [{"—", "38.88(2)"}, {"—", "−2.73(4)"}, {"—", "−0.22(5)"}]},
                           {Gt, 1, [{"−175.77(1)", "—"}, {"−10.29(3)", "—"}, {"0.097(29)", "—"}]}]},
        {bd, "b anti-d → t anti-u", [{0.0, 1, [{"−172.64(1)", "45.88(1)"}, {"−14.95(2)", "−2.98(2)"}, {"−0.99(3)", "−0.38(3)"}]},
                           {0.0, 0.1, [{"—", "45.91(2)"}, {"—", "−3.01(4)"}, {"—", "−0.42(5)"}]},
                           {Gt, 1, [{"−170.12(1)", "—"}, {"−14.35(2)", "—"}, {"−0.40(3)", "—"}]}]}]],

    % CompHEP's constants, which the paper does not list; see the README
    H = P#{alpha => 0.31333 * 0.31333 / 4 / math:pi(), sw2 => 0.48076 * 0.48076, mw => 91.1876 * math:sqrt(1 - 0.48076 * 0.48076), gw => 2.08895, mt => 174.3, alpha_s => 0.12201, points => 2 * N},
    Two = fun(O) -> {A, Da} = pq_top_gluon:hard(top, O), {B, Db} = pq_top_gluon:hard(light, O), {A + B, math:sqrt(Da * Da + Db * Db)} end,
    [sanc:table(["t channel, ", Name, ": hard gluons above 2 GeV, pb"], ["GeV", "Γt", "m_q, MeV", "CompHEP", "SANC", "PQCF"],
        [[integer_to_list(Rs), case G > 0 of true -> "1.5517"; false -> "0" end, integer_to_list(round(1000 * Mq)), A, B, C(V, Dv, 2)]
         || {G, Mq, Row} <- Rows, {Rs, {A, B}} <- lists:zip([200, 1000, 7000], Row), {V, Dv} <- [Two(H#{process => Pr, rs => float(Rs), gt => G, m1 => Mq, m2 => Mq, cut => 2.0})]])
     || {Pr, Name, Rows} <- [
        {bu, "b u → t d", [{0.0, 0.066, [{"17.908(1)", "17.904(1)"}, {"415.04(6)", "416.39(1)"}, {"617.40(6)", "618.94(1)"}]},
                           {Gt, 0.066, [{"17.761(1)", "17.760(1)"}, {"404.29(6)", "405.63(1)"}, {"574.02(6)", "575.62(1)"}]},
                           {Gt, 0.66, [{"11.792(1)", "11.789(1)"}, {"286.79(7)", "287.08(1)"}, {"400.29(2)", "400.48(1)"}]}]},
        {bd, "b anti-d → t anti-u", [{0.0, 0.066, [{"10.335(1)", "10.332(1)"}, {"388.74(7)", "389.87(1)"}, {"615.5(1)", "616.86(1)"}]},
                           {Gt, 0.066, [{"10.245(1)", "10.241(1)"}, {"378.21(7)", "379.35(1)"}, {"572.0(1)", "573.59(1)"}]},
                           {Gt, 0.66, [{"6.641(1)", "6.640(1)"}, {"266.75(2)", "266.83(1)"}, {"398.68(4)", "398.83(1)"}]}]}]],
    sanc:table("s channel: hard gluons above 2 GeV", ["GeV", "fb: published, Γt = 0", "PQCF", "width / no width: published", "PQCF"],
        [begin
             O = H#{rs => float(Rs), m1 => 0.066, m2 => 0.066, cut => 2.0}, {A, Da} = Two(O), {B, _} = Two(O#{gt => Gt}),
             [integer_to_list(Rs), F(1000 * V0, 2), C(1000 * A, 1000 * Da, 2), F(V1 / V0, 5), F(B / A, 5)]
         end || {Rs, V0, V1} <- [{200, 0.72928, 0.72636}, {1000, 1.6340, 1.6322}, {7000, 0.071228, 0.070942}]]),
    % the pair's own radiation does not know the top quark's width
    sanc:table("Decays: hard gluons", ["decay, cut", "MeV: published, Γt = 0", "PQCF", "width / no width: published", "PQCF"],
        [begin
             O = (maps:merge(H, O1))#{cut => float(E), compound => Cm}, T = fun(O2) -> case O1 of #{colours := 3} -> Two(O2); _ -> pq_top_gluon:hard(top, O2) end end, {A, Da} = T(O), {B, _} = T(O#{gt => Gt}),
             [[Name, integer_to_list(E), " GeV", case Cm of true -> ", pair's frame"; false -> "" end], F(V0, 2), C(1000 * A, 1000 * Da, 2), F(V1 / V0, 5), F(B / A, 5)]
         end || {Name, O1, E, Cm, V0, V1} <- [{"b μ ν, ", #{}, 5, false, 72.28, 71.79}, {"b μ ν, ", #{}, 10, false, 47.20, 47.10}, {"b μ ν, ", #{}, 5, true, 96.446, 94.459}, {"b μ ν, ", #{}, 10, true, 67.492, 67.085},
                {"b u anti-d, ", #{colours => 3, m1 => 0.066, m2 => 0.066}, 5, false, 1296.3, 1294.9}, {"b u anti-d, ", #{colours => 3, m1 => 0.066, m2 => 0.066}, 10, false, 819.8, 819.5},
                {"b u anti-d, ", #{colours => 3, m1 => 0.066, m2 => 0.066}, 5, true, 1245.6, 1239.6}, {"b u anti-d, ", #{colours => 3, m1 => 0.066, m2 => 0.066}, 10, true, 763.09, 761.87}]]).
