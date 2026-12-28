#!/usr/bin/env escript
%% The neutral-current Drell-Yan process q antiq -> mu- mu+ of free quarks, https://arxiv.org/abs/0711.0625. Needs the Rust library.
%%   rebar3 compile && escript comparison/sanc/dy_nc.escript [Part]
%% Part: born, correction, higgs, photons, or all (default).
main(Args) ->
    ok = io:setopts([{encoding, unicode}]),
    [code:add_patha(D) || D <- filelib:wildcard("_build/default/lib/*/ebin")],
    {ok, M, Bin} = compile:file(filename:join(filename:dirname(escript:script_name()), "sanc"), [binary]), {module, M} = code:load_binary(M, "", Bin),
    Part = case Args of [P | _] -> P; [] -> "all" end, Want = [X || X <- ["born", "correction", "higgs", "photons"], Part =:= "all" orelse Part =:= X],
    Boxes = case Want -- ["born", "photons"] of [] -> []; _ -> [pq_dy_nc:boxes(#{rs => E}) || E <- energies()] end, [part(X, Boxes) || X <- Want].

energies() -> [70, 90, 110, 500, 1000, 2000, 5000, 14000].
f(X, D) -> [case X < 0 of true -> "−"; false -> "" end, lists:flatten(io_lib:format("~.*f", [D, abs(float(X))]))].
g(X) -> lists:flatten(io_lib:format("~.4g", [float(X)])).
name(up) -> "u anti-u";
name(down) -> "d anti-d".

%% lowest order: alpha(0), G_F, G_F'
published(up) -> [[4.312, 369.6, 4.995, 7.324e-2, 1.806e-2, 4.499e-3, 7.191e-4, 9.171e-5], [4.434, 394.9, 5.259, 7.464e-2, 1.839e-2, 4.581e-3, 7.323e-4, 9.338e-5], [4.608, 395.0, 5.338, 7.826e-2, 1.929e-2, 4.807e-3, 7.685e-4, 9.800e-5]];
published(down) -> [[2.895, 472.9, 5.237, 3.968e-2, 9.601e-3, 2.381e-3, 3.802e-4, 4.847e-5], [3.055, 505.3, 5.573, 4.144e-2, 1.002e-2, 2.485e-3, 3.966e-4, 5.057e-5], [3.094, 505.3, 5.596, 4.240e-2, 1.026e-2, 2.545e-3, 4.062e-4, 5.180e-5]].
%% corrections in per cent: alpha(0) with the smaller cut and m_q = 66 MeV, and G_F
corrections(up) -> [[9.303, 7.481, -5.261, 14.74, 16.61, 16.84, 14.99, 10.09], [6.878, 2.019, -9.718, 13.25, 15.23, 15.47, 13.53, 8.443]];
corrections(down) -> [[6.327, 5.167, 1.550, 11.88, 13.53, 13.04, 9.141, 0.317], [1.781, -0.306, -3.593, 8.268, 9.994, 9.509, 5.550, -3.408]].

part("born", _) ->
    [sanc:table(["Lowest order, ", name(Q), ", pb"], ["energy, GeV", "α(0)", "paper", "G_F", "paper", "G_F'", "paper"],
        [[integer_to_list(E) | lists:append([[g(pq_dy_nc:born(#{quark => Q, rs => E, scheme => S})), g(V)] || {S, V} <- lists:zip([alpha0, gf, gf_photon], [A, B, C])])] || {E, A, B, C} <- zip4([energies() | published(Q)])])
     || Q <- [up, down]],
    sanc:table("Lowest order at 90 GeV with the printed mass of the Z, 91.1867 GeV, over the paper", ["quark", "α(0)", "G_F", "G_F'", "with 91.1876 GeV: α(0)", "G_F", "G_F'"],
        [[name(Q) | [f(pq_dy_nc:born(#{quark => Q, rs => 90, scheme => S, mz => Z}) / lists:nth(2, V), 5) || Z <- [91.1867, 91.1876], {S, V} <- lists:zip([alpha0, gf, gf_photon], published(Q))]] || Q <- [up, down]]);
part("correction", Bs) ->
    [sanc:table(["Correction, ", name(Q), ", printed input, %"], ["energy, GeV", "quarks' photons", "leptons' photons", "interference", "weak", "sum, α(0)", "paper", "G_F", "paper"],
        [begin
             O = #{quark => Q, rs => E, boxes => B}, #{quarks := X, leptons := L, interference := I, weak := W, delta := D} = pq_dy_nc:correction(O), #{delta := Dg} = pq_dy_nc:correction(O#{scheme => gf}),
             [integer_to_list(E)] ++ [f(100 * V, 2) || V <- [X, L, I, W, D]] ++ [f(A, 2), f(100 * Dg, 2), f(G, 2)]
         end || {E, B, A, G} <- zip4([energies(), Bs | corrections(Q)])]) || Q <- [up, down]];
part("higgs", Bs) ->
    In = [{E, B, Q, S, V} || Q <- [up, down], {S, Vs} <- lists:zip([alpha0, gf], corrections(Q)), {E, B, V} <- lists:zip3(energies(), Bs, Vs)],
    Rs = [{N, pq_top_weak:spread(fun({E, B, Q, S, V}) -> #{delta := D} = pq_dy_nc:correction(maps:merge(P, #{quark => Q, rs => E, scheme => S, boxes => B})), {{Q, S}, 100 * D - V} end, In)}
          || {N, P} <- [{"printed: 150 and 174.17", #{}}, {"120 and 174.17", #{mh => 120.0}}, {"80 and 174.17", #{mh => 80.0}}, {"60 and 174.17", #{mh => 60.0}}, {"150 and 179", #{mt => 179.0}}]],
    sanc:table("Masses of the Higgs boson and the top quark, GeV, and the difference PQCF − paper, %", ["masses", "mean square root", "largest"],
        [[N, f(math:sqrt(lists:sum([D * D || {_, D} <- L]) / length(L)), 3), f(lists:max([abs(D) || {_, D} <- L]), 2)] || {N, L} <- Rs]),
    [begin {N, L} = lists:keyfind(N0, 1, Rs), sanc:table(["Difference PQCF − paper, %, ", T], ["quark, scheme" | [integer_to_list(E) || E <- energies()]],
        [[[name(Q), ", ", case S of alpha0 -> "α(0)"; gf -> "G_F" end] | [f(D, 2) || {K, D} <- L, K =:= {Q, S}]] || Q <- [up, down], S <- [alpha0, gf]]), N end
     || {N0, T} <- [{"printed: 150 and 174.17", "printed input"}, {"80 and 174.17", "Higgs boson of 80 GeV"}]];
part("photons", _) ->
    sanc:table("Photons above rs / 2000 from the loop in Rust over the closed formulas", ["quark, energy", "quarks' photons", "leptons' photons", "interference"],
        [begin
             O = #{quark => Q, rs => E, mq => 0.1, cut => 1.0e-3, points => 100000}, R = fun(K) -> pq_dy_nc:photons(O#{radiate => K}) end, {{A, Ea}, {B, Eb}, {C, Ec}, {D, Ed}} = {R(quarks), R(leptons), R(both), R(opposite)},
             [[name(Q), ", ", integer_to_list(E)], sanc:e(A / pq_dy_nc:hard(quarks, O), Ea / A, 2), sanc:e(B / pq_dy_nc:hard(leptons, O), Eb / B, 2),
              begin H = pq_dy_nc:hard(interference, O), sanc:e((C - D) / 2 / H, math:sqrt(Ec * Ec + Ed * Ed) / 2 / abs(H), 2) end]
         end || {Q, E} <- [{up, 90}, {up, 1000}, {down, 110}, {down, 14000}]]).

zip4([[], [], [], []]) -> [];
zip4([[A | As], [B | Bs], [C | Cs], [D | Ds]]) -> [{A, B, C, D} | zip4([As, Bs, Cs, Ds])].
