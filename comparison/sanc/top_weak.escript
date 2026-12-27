#!/usr/bin/env escript
%% The top quark's decay with first-order electroweak corrections, https://arxiv.org/abs/0903.1533. Three minutes with Rust.
%%   rebar3 compile && escript comparison/sanc/top_weak.escript [Millions of points]
main(Args) ->
    ok = io:setopts([{encoding, unicode}]),
    [code:add_patha(D) || D <- filelib:wildcard("_build/default/lib/*/ebin")],
    {ok, M, Bin} = compile:file(filename:join(filename:dirname(escript:script_name()), "sanc"), [binary]), {module, M} = code:load_binary(M, "", Bin),
    N = case Args of [K | _] -> round(sanc:num(K) * 1.0e6); _ -> 10000000 end,
    F = fun(X, D) -> lists:flatten(io_lib:format("~.*f", [D, float(X)])) end, C = fun(X, E, D) -> sanc:e(X, E, D) end,
    Pi = math:pi(), U = pq_top_weak:unit(#{}), Miss = 8 * Pi * Pi / 27, Sg = fun(X, D) -> case X < 0 of true -> ["−", F(-X, D)]; false -> ["+", F(X, D)] end end,

    #{top := {T, Dt}, w := {W, Dw}, born := B, product := P, sum := Su, complex_mass := {Ct, Cw}, complex_mass_product := Cp} = pq_top_weak:cascade(#{}), {_, Dq} = pq_top_weak:decay(w, #{pair => quarks}),
    sanc:table("Table 5: the two decays and their product", ["", "PQCF", "published"],
        [["Γ(t → W b), lowest order, MeV", F(1000 * T, 2), "1480.0"], ["correction, %", F(100 * Dt, 3), "4.495"], ["Γ(W → e ν), lowest order, MeV", F(1000 * W, 3), "219.70"], ["correction, %", F(100 * Dw, 3), "2.538"],
         ["product over ΓW, lowest order, MeV", F(1000 * B, 3), "151.87"], ["corrections multiplied, %", F(100 * P, 3), "7.155"], ["corrections added, %", F(100 * Su, 3), "7.033"],
         ["correction of W → u anti-d, %", F(100 * Dq, 3), "—"]]),

    R = [{Pair, pq_top_weak:width(#{pair => Pair, points => N})} || Pair <- [leptons, quarks]], [{_, #{delta := {Dl, El}}}, {_, #{delta := {Du, Eu}}}] = R,
    sanc:table("The parts of the correction, in units of α/4π", ["", "t → b l ν", "t → b u anti-d"],
        [[Name | [G(X) || {_, X} <- R]] || {Name, G} <- [{"diagrams without Z boxes, photons below 10⁻⁵ M_W", fun(X) -> F(maps:get(virtual, X), 3) end}, {"boxes with a Z", fun(X) -> F(maps:get(boxes, X), 3) end},
                                                       {"photons above", fun(X) -> {H, E} = maps:get(hard, X), C(H, E, 3) end}]]),
    sanc:table("Table 2: the complete correction, no width in the logarithms", ["", "PQCF", "published, m_b = 1 GeV"],
        lists:append([[[["Γ(", Name, "), lowest order, MeV"], F(1000 * maps:get(born, X), 3), Vb], ["with the correction, MeV", C(1000 * element(1, maps:get(one_loop, X)), 1000 * element(2, maps:get(one_loop, X)), 3), V1],
                       ["correction, %", C(100 * element(1, maps:get(delta, X)), 100 * element(2, maps:get(delta, X)), 4), Vd]] || {{_, X}, {Name, Vb, V1, Vd}} <- lists:zip(R, [{"t → b l ν", "149.484(1)", "159.938(3)", "6.993(2)"}, {"t → b u anti-d", "448.451(1)", "480.658(6)", "7.182(1)"}])])
        ++ [["correction of t → b u anti-d with 8π²/27 α/4π added, %", C(100 * (Du + U * Miss), 100 * Eu, 4), "7.182(1)"]]),

    Sh = fun(Pair, Nw) -> 100 * pq_top_weak:log_shift(Nw, #{pair => Pair}) end,
    sanc:table("Table 4: the change by a width ΓW / N in the logarithms, %", ["N", "t → b l ν", "published", "t → b u anti-d", "published"],
        [[integer_to_list(Nw), Sg(Sh(leptons, Nw), 4), Vl, Sg(Sh(quarks, Nw), 4), Vq] || {Nw, Vl, Vq} <- [{1, "−0.044", "−0.071"}, {10, "+0.004", "−0.005"}, {100, "+0.001", "0.000"}, {1000, "0.000", "0.000"}]]),

    sanc:table("Table 6: the W's width in the place of the photon's mass, %", ["", "PQCF, ΓW → 0", "published, ΓW / 1000", "published, ΓW"],
        [["t → W b", F(100 * Ct, 3), "4.26", "4.29"], ["W → e ν", F(100 * Cw, 3), "2.31", "2.43"], ["multiplied", F(100 * Cp, 3), "6.67", "6.83"]]),
    sanc:table("Table 7: pole approximation, lowest order, MeV", ["N", "PQCF", "published"], [[integer_to_list(Nw), F(1000 * pq_top_weak:pole_born(Nw, #{}), 3), V] || {Nw, V} <- [{1, "153.244(1)"}, {10, "152.007(1)"}, {100, "151.880(1)"}, {1000, "151.868(1)"}]]),

    % a W a hundred times narrower
    Nr = [{Pair, pq_top_weak:width(#{pair => Pair, gw => 0.02141, cut => 1.0e-7, points => N}), Sum} || {Pair, Sum} <- [{leptons, Dt + Dw}, {quarks, Dt + Dq}]],
    sanc:table("A W with a hundredth of its width: the complete correction and the sum of the two decays, %", ["", "complete", "with the width in the logarithm", "sum of the decays"],
        [[atom_to_list(Pair), C(100 * X, 100 * E, 4), C(100 * X + Sh(Pair, 1), 100 * E, 4), F(100 * Sum, 4)] || {Pair, #{delta := {X, E}}, Sum} <- Nr]),
    io:format("~nCorrection with the width in the logarithm: leptons ~s %, quarks ~s %; error of the photon loop ~.4f and ~.4f %.~n", [F(100 * Dl + Sh(leptons, 1), 3), F(100 * Du + Sh(quarks, 1), 3), 100 * El, 100 * Eu]).
