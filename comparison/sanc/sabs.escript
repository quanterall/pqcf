#!/usr/bin/env escript
%% Small-angle Bhabha scattering, https://arxiv.org/abs/2312.14766: first-order cross sections for the selections of the 1996 LEP workshop
%% (https://arxiv.org/abs/hep-ph/9602393) at 92.3 GeV and of the paper at 91.18 and 240 GeV. A few seconds with Rust.
%%   rebar3 compile && escript comparison/sanc/sabs.escript [Millions of points]
main(Args) ->
    ok = io:setopts([{encoding, unicode}]),
    [code:add_patha(D) || D <- filelib:wildcard("_build/default/lib/*/ebin")],
    {ok, M, B} = compile:file(filename:join(filename:dirname(escript:script_name()), "sanc"), [binary]), {module, M} = code:load_binary(M, "", B),
    N = case Args of [K | _] -> sanc:num(K); _ -> 32 end, O = #{points => round(N * 1000000), copies => 8, omega => 1.0e-4},
    Zs = [0.1, 0.3, 0.5, 0.7, 0.9],
    [begin
         {B0, L} = pq_ee_sabs:cross_sections(92.3, [{Kind, 0.024, 0.058, Z} || Z <- Zs], O),
         sanc:table([Name, " at 92.3 GeV, nb"], ["z_min", "0.1", "0.3", "0.5", "0.7", "0.9"],
                    [[T | V] || {T, V} <- Pub] ++ [["PQCF" | [sanc:e((B0 + X) / 1000, D / 1000, 3) || {X, D} <- L]]])
     end || {Kind, Name, Pub} <- [
        {bare, "BARE1", [{"ReneSANCe", ["166.01(1)", "164.71(1)", "162.19(1)", "155.41(1)", "134.36(2)"]}, {"BHLUMI", ["166.05(2)", "164.74(2)", "162.24(2)", "155.43(2)", "134.39(2)"]},
                         {"OLDBIS, 1996", ["166.079(13)", "164.772(13)", "162.277(13)", "155.465(13)", "134.417(12)"]}]},
        {calo, "CALO1", [{"ReneSANCe", ["166.33(1)", "166.05(1)", "165.26(1)", "161.77(1)", "149.91(1)"]}, {"BHLUMI", ["166.33(2)", "166.05(2)", "165.29(2)", "161.79(2)", "149.93(2)"]}]}]],
    P = #{alpha => 1 / 137.035999084, mz => 91.1876, mw => 80.379, gz => 2.4952, mh => 125.0, me => 0.51099895e-3, mmu => 0.1056583745, mtau => 1.77686, mt => 172.76},
    Pub = [{91.18, ["135008.970(1)", "4.6527(1)", "−6.296(1)", "−3.618(1)", "−3.488(1)", "1.30(1)", "0.65"]},
           {240.0, ["19473.550(1)", "6.1866(1)", "−7.002(1)", "−3.986(1)", "−3.854(1)", "1.32(1)", "below 1"]}],
    sanc:table("Selections of the paper, 30 mrad to 10 degrees",
               ["energy, program", "lowest order, pb", "vacuum polarisation, %", "QED, bare, %", "QED, calo above 30 mrad, %", "QED, calo, %", "below 30 mrad, 10⁻³", "below 10 mrad, 10⁻⁴"],
               lists:append([begin
                    T2 = math:pi() / 18, {W, Vp} = born(E, T2, P),
                    {B0, [{X1, D1}, {X2, D2}, {X3, D3}, {X4, D4}]} = pq_ee_sabs:cross_sections(E, [{Kd, 0.03, T2, 0.5} || Kd <- [arms_bare, {arms_calo, 0.03}, arms_calo, {arms_calo, 0.01}]], O),
                    _ = D4, Pc = fun(X, D) -> sanc:e(100 * X / B0, 100 * D / B0, 3) end, Ec = io_lib:format("~w GeV, ", [E]),
                    [[[Ec, "paper"] | V], [[Ec, "PQCF"], sanc:f(W, 3), sanc:f(Vp, 4), Pc(X1, D1), Pc(X2, D2), Pc(X3, D3), sanc:f(1000 * (X3 - X2) / B0, 3), sanc:f(10000 * (X3 - X4) / B0, 3)]]
                end || {E, V} <- Pub])).

%% the lowest order with photon and Z in both channels, pb, and the vacuum polarisation of the photon exchange in t, per cent
born(E, T2, P) ->
    S = E * E, N = 2000, A = math:log(2 * math:pow(math:sin(0.015), 2)), H = (math:log(1 - math:cos(T2)) - A) / N,
    {X, Y} = lists:foldl(fun(I, {U, V}) ->
                                 Vs = math:exp(A + H * I), T = -S * Vs / 2,
                                 W = H / 3 * Vs * (if I =:= 0; I =:= N -> 1; true -> 2 + 2 * (I rem 2) end) * pq_ee_born:polarised(pq_ee_born:distribution(bhabha, S, 1 - Vs, P), {0, 0}),
                                 {U + W, V + W * 2 * pq_ew:delta_alpha(T, P)}
                         end, {0.0, 0.0}, lists:seq(0, N)),
    {X, 100 * Y / X}.
