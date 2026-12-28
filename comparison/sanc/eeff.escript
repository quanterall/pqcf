#!/usr/bin/env escript
%% e- e+ -> f fbar at one loop, https://arxiv.org/abs/hep-ph/0207156.
%%   rebar3 compile && escript comparison/sanc/eeff.escript [Part]
%% Part: form_factors, improved, total, top, cross_sections, or all (default).
main(Args) ->
    ok = io:setopts([{encoding, unicode}]),
    [code:add_patha(D) || D <- filelib:wildcard("_build/default/lib/*/ebin")],
    [begin {ok, M, Bin} = compile:file(filename:join(filename:dirname(escript:script_name()), F), [binary]), {module, M} = code:load_binary(M, "", Bin) end || F <- ["sanc", "eeff_published"]],
    Part = case Args of [P | _] -> P; [] -> "all" end, [part(X) || X <- ["form_factors", "improved", "total", "top", "cross_sections"], Part =:= "all" orelse Part =:= X].

%% at most 8 jobs at a time, results in order
pmap(F, L) -> Me = self(), run(F, Me, lists:enumerate(L), 0, #{}, length(L)).
run(_, _, [], 0, Acc, N) -> [maps:get(I, Acc) || I <- lists:seq(1, N)];
run(F, Me, [{I, X} | T], K, Acc, N) when K < 8 -> spawn_link(fun() -> Me ! {done, I, F(X)} end), run(F, Me, T, K + 1, Acc, N);
run(F, Me, T, K, Acc, N) -> receive {done, I, V} -> run(F, Me, T, K - 1, Acc#{I => V}, N) end.

f(X, 0) -> integer_to_list(round(X));
f(X, D) -> [case X < 0 of true -> "−"; false -> "" end, io_lib:format("~.*f", [D, abs(float(X))])].
c({A, B}, D) -> [f(A, D), case B < 0 of true -> " − "; false -> " + " end, f(abs(B), D), " i"].
%% largest relative deviation in 1e-6
dev(L, V) -> f(1.0e6 * element(2, lists:max([{abs(A / B - 1), A / B - 1} || {A, B} <- lists:zip(L, V)])), 1).
far({A, B}, {C, D}) -> max(abs(A - C), abs(B - D)).

channel({b, M}) -> #{f => b, mf => M};
channel(F) -> #{f => F}.
name({b, M}) -> io_lib:format("b, ~.1f GeV", [M]);
name(F) -> maps:get(F, #{nu => "ν", e => "e", mu => "μ", tau => "τ", u => "u", d => "d", b => "b"}).
up(F) -> string:uppercase(atom_to_list(F)).

%% the paper's second input, and alpha(s) / alpha: one real number per energy, fitted to the muon pairs of table 4 at cos = 0
improved(F, E, Cs) -> improved(F, E, Cs, #{}).
improved(F, E, Cs, O) -> pq_ee_ff:improved(maps:merge((channel(F))#{rs => E, cos => Cs, mw => 80.4467671, gz => 2.499538, dr => 0.0284495385, alpha_s => pq_ee_ff:running(E, maps:get(E, coupling()))}, O)).
coupling() -> #{100.0 => 1.064011058, 200.0 => 1.072055072, 300.0 => 1.0761923, 400.0 => 1.0786490, 700.0 => 1.0882934, 1000.0 => 1.0939211}.
energies() -> [100.0, 200.0, 300.0, 400.0, 700.0, 1000.0].

part("form_factors") ->
    Es = [100.0, 200.0, 300.0], O = fun(F) -> #{f => F, mf => case F of b -> 0.01; _ -> 0.1 end, parts => [self, weak, zz, ww], cos => 0.0} end,
    R = maps:from_list(pmap(fun({F, E}) -> {{F, E}, pq_ee_ff:form_factors((O(F))#{rs => E})} end, [{F, E} || F <- [u, d, b], E <- Es])),
    sanc:table("Form factors of light quarks at cos θ = 0", ["f", "√s, GeV", "", "PQCF", "eeffLib", "ZFITTER", "PQCF − eeffLib"],
        [begin X = maps:get(K, maps:get({F, E}, R)), [name(F), f(E, 0), up(K), c(X, 5), c(V, 5), c(Z, 5), f(far(X, V), 5)] end
         || {F, K, Vs, Zs} <- eeff_published:table1(), {E, V, Z} <- lists:zip3(Es, Vs, Zs)]),
    H = pmap(fun(Mh) -> {Mh, pq_ee_ff:form_factors((O(u))#{rs => 100.0, mh => Mh})} end, [100.0, 119.0, 120.0, 121.0, 150.0]),
    sanc:table("The mass of the Higgs boson: u quarks at 100 GeV; eeffLib has 12.89583, 29.30446, 29.10831, 44.88228", ["MH, GeV", "LL", "QL", "LQ", "QQ"],
        [[f(Mh, 0) | [f(element(1, maps:get(K, X)), 5) || K <- [ll, ql, lq, qq]]] || {Mh, X} <- H]);
part("improved") ->
    Cs = [-0.9, 0.0, 0.9], T = eeff_published:table4(), R = maps:from_list(pmap(fun({F, E}) -> {{F, E}, improved(F, E, Cs)} end, [{F, E} || {F, _} <- T, E <- energies()])),
    sanc:table("α(s)/α, fitted to one number for each energy", ["√s, GeV", "real part", "imaginary part"], [[f(E, 0), f(A, 7), f(B, 5)] || E <- energies(), {A, B} <- [pq_ee_ff:running(E, maps:get(E, coupling()))]]),
    sanc:table("Improved Born cross sections dσ/dcos θ, pb, and the largest of three deviations in 10⁻⁶", ["f", "√s, GeV", "cos θ = −0.9", "0", "0.9", "from eeffLib", "from ZFITTER"],
        [begin X = maps:get({F, E}, R), [name(F), f(E, 0)] ++ [f(Y, 6) || Y <- X] ++ [dev(X, [lists:nth(I, B) || {_, B} <- Rows]), dev(X, [lists:nth(I, A) || {A, _} <- Rows])] end
         || {F, Rows} <- T, {I, E} <- lists:enumerate(energies())]),
    {_, Rows} = lists:keyfind(d, 1, T),
    %% the printed sign of Im F_LL: the products carry F_LL times L_e L_f = 1 for d quarks
    Flip = fun(#{ll := {A, B}} = P) -> P#{ll := {A, -B}} end,
    sanc:table("d quarks with the printed sign of the imaginary part of the form factor LL", ["√s, GeV", "cos θ", "eeffLib, pb", "PQCF", "with the printed sign", "deviation of the last, 10⁻⁶"],
        lists:append(pmap(fun({I, E}) -> [[f(E, 0), f(C, 1), f(V, 6), f(X, 6), f(Y, 6), dev([Y], [V])] || {{C, X}, Y, V} <- lists:zip3(lists:zip(Cs, maps:get({d, E}, R)), improved(d, E, Cs, #{change => Flip}), [lists:nth(I, B) || {_, B} <- Rows])] end,
            [{2, 200.0}, {3, 300.0}])));
part("total") ->
    N = 16, G = pq_top_gluon:legendre(N), Nodes = [{Sg * 0.999 * (1 + Z) / 2, 0.999 * W / 2, Sg} || {Z, W} <- G, Sg <- [1, -1]], T = eeff_published:table5(), Es = [100.0, 200.0, 300.0],
    R = maps:from_list(pmap(fun({F, E}) -> V = improved(F, E, [C || {C, _, _} <- Nodes]), {{F, E}, {lists:sum([W * X || {{_, W, _}, X} <- lists:zip(Nodes, V)]), lists:sum([Sg * W * X || {{_, W, Sg}, X} <- lists:zip(Nodes, V)])}} end, [{F, E} || {F, _, _} <- T, E <- Es])),
    sanc:table("Improved Born cross sections integrated over cos θ from −0.999 to 0.999, pb: total and forward minus backward, deviations in 10⁻⁶", ["f", "√s, GeV", "total", "eeffLib", "deviation", "ZFITTER", "F − B", "eeffLib", "deviation", "ZFITTER"],
        [begin
             {A, B} = maps:get({F, E}, R), [Z1, Z2, V1, V2] = [lists:nth(2 * I - J, L) || L <- [Zf, Ee], J <- [1, 0]],
             [name(F), f(E, 0), f(A, 6), f(V1, 6), dev([A], [V1]), f(Z1, 6), f(B, 6), f(V2, 6), dev([B], [V2]), f(Z2, 6)]
         end || {F, Zf, Ee} <- T, {I, E} <- lists:enumerate(Es)]);
part("top") ->
    Es = [400.0, 700.0, 1000.0], Cs = [-0.9, 0.0, 0.9],
    R = maps:from_list(lists:append(pmap(fun(E) -> [{{E, C}, X} || {C, X} <- lists:zip(Cs, pq_ee_ff:form_factors(#{rs => E, cos => Cs}))] end, Es))),
    {P, _} = pq_ee_ff:amplitude(#{rs => 700.0, cos => 0.3}), io:format("~nLargest pole at 700 GeV: ~.2e~n", [P]),
    [sanc:table(["Form factors of top quarks at ", f(E, 0), " GeV; LD and QD in 10⁻⁴ GeV⁻²"], ["cos θ", "", "PQCF", "eeffLib", "difference"],
        [begin Sc = case lists:member(K, [ld, qd]) of true -> 1.0e4; false -> 1.0 end, X = pq_ee_int:sc(Sc, maps:get(K, maps:get({E, C}, R))), V = lists:nth(I, Vs), [f(C, 1), up(K), c(X, 5), c(V, 5), c(pq_ee_int:sub(X, V), 5)] end
         || {C, K, Vs} <- eeff_published:table6()]) || {I, E} <- lists:enumerate(Es)];
part("cross_sections") ->
    Es = [400.0, 700.0, 1000.0], Cs = [-0.9, -0.5, 0.0, 0.5, 0.9],
    R = maps:from_list(lists:append(pmap(fun(E) -> [{{E, C}, X} || {C, X} <- lists:zip(Cs, pq_ee_ff:cross_section(#{rs => E, cos => Cs, soft => E / 10}))] end, Es))),
    Row = fun(T, Sum) -> [[f(E, 0), f(C, 1), f(B, 8), f(X, 8), f(V, 8), f(1.0e6 * (X / V - 1), 3), f(100 * (X / B - 1), 2)]
                          || {I, E} <- lists:enumerate(Es), {C, Vs} <- T, #{born := B} = M <- [maps:get({E, C}, R)], X <- [Sum(M)], V <- [lists:nth(I, Vs)]] end,
    sanc:table("Top quarks, lowest order and one loop with a photon mass of 1 GeV, dσ/dcos θ in pb", ["√s, GeV", "cos θ", "lowest order", "with one loop", "eeffLib", "deviation, 10⁻⁶", "correction, %"], Row(eeff_published:table7(), fun(#{born := B, loops := L}) -> B + L end)),
    sanc:table("Top quarks, one loop and soft photons up to √s/10, dσ/dcos θ in pb", ["√s, GeV", "cos θ", "lowest order", "with corrections", "eeffLib", "deviation, 10⁻⁶", "correction, %"], Row(eeff_published:table8(), fun(#{born := B, loops := L, soft := So}) -> B + L + So end)).
