#!/usr/bin/env escript
%% Evolution of parton densities with photons, https://arxiv.org/abs/1401.1133: QCDNUM+QED against partonevolution, MRST2004QED and APFEL; and the benchmark tables of
%% https://arxiv.org/abs/hep-ph/0204316 for the part without photons.
%%   rebar3 compile && escript comparison/sanc/sanc_evolution.escript Grid
%% Grid: the file MRST2004qed_proton_0000.dat of https://lhapdfsets.web.cern.ch/current/MRST2004qed_proton.tar.gz. Needs the Rust library.
main([Grid]) ->
    ok = io:setopts([{encoding, unicode}]),
    [code:add_patha(D) || D <- filelib:wildcard("_build/default/lib/*/ebin")],
    [begin {ok, M, Bin} = compile:file(filename:join(filename:dirname(escript:script_name()), F), [binary]), {module, M} = code:load_binary(M, "", Bin) end || F <- ["sanc", "sanc_evolution_published"]],
    benchmark(), toy(), mrst(Grid), apfel();
main(_) -> io:format("usage: sanc_evolution.escript MRST2004qed_proton_0000.dat~n"), halt(1).

f(X, D) -> [case X < 0 of true -> "−"; false -> "" end, sanc:f(abs(X), D)].
g(X) -> T = lists:flatten(io_lib:format("~.4g", [float(X)])), case string:split(T, "e") of [A, E] -> [minus(A), "e", minus(E)]; _ -> minus(T) end.
minus("-" ++ T) -> ["−", T]; minus("+" ++ T) -> T; minus(T) -> T.
names() -> [{delta, "Δ"}, {singlet, "Σ"}, {gluon, "g"}, {photon, "γ"}, {dv, "dv"}, {uv, "uv"}, {deltads, "Δds"}, {deltauc, "Δuc"}, {deltasb, "Δsb"}].
xs() -> sanc_evolution_published:x().
head() -> [["x = ", sanc:f(X, max(1, -floor(math:log10(X))))] || X <- xs()].
at(X, V) -> [pq_dglap:at(Y, X, V) || Y <- xs()].
pmap(F, L) -> S = self(), Ps = [spawn_link(fun() -> S ! {self(), F(X)} end) || X <- L], [receive {P, R} -> R end || P <- Ps].

benchmark() ->
    M0 = math:sqrt(2), X = pq_dglap:grid(0.99999e-7, 1.0e-3, 300), Sets = [{lo_ffn, "first", 1, 4, 0.117374}, {lo_vfn, "first", 1, {variable, M0, 4.5}, 0.122306}, {nlo_ffn, "second", 2, 4, 0.110902}, {nlo_vfn, "second", 2, {variable, M0, 4.5}, 0.116032}],
    Rs = pmap(fun({K, N, O, Nf, A}) ->
        As = pq_dglap:strong({0.35, M0}, O, Nf), R = pq_dglap:evolve(pq_dglap:benchmark(X), #{from => M0, to => 100.0, strong => As, electromagnetic => fun(_) -> 0.0 end, flavours => Nf, order => O}),
        G = fun(Q, Y) -> pq_dglap:at(Y, X, maps:get(Q, R, [0.0 || _ <- X])) end,
        T = [{Y, lists:zip([G(2, Y) - G(-2, Y), G(1, Y) - G(-1, Y), G(-1, Y) - G(-2, Y), 2 * (G(-1, Y) + G(-2, Y)), 2 * G(3, Y), 2 * G(4, Y)] ++ [2 * G(5, Y) || length(V) =:= 8] ++ [G(gluon, Y)], V)} || [Y | V] <- sanc_evolution_published:benchmark(K)],
        D = fun(L) -> [abs(P / W - 1) || {P, W} <- L, W /= 0] end, All = lists:append([D(L) || {_, L} <- T]),
        {[N, case Nf of 4 -> "4"; _ -> "3 to 5" end, io_lib:format("~.6f", [2 * math:pi() * As(1.0e4)]), io_lib:format("~.6f", [A]), integer_to_list(length(All)), f(1.0e5 * lists:sum(All) / length(All), 1),
          f(1.0e5 * lists:max(lists:append([D(L) || {Y, L} <- T, Y < 0.8])), 1), f(1.0e5 * lists:max(lists:append([D(L) || {Y, L} <- T, Y > 0.8])), 1)], T} end, Sets),
    sanc:table("Benchmark tables without photons, 1e-7 to 0.9 in x; differences in units of 0.00001", ["order", "flavours", "αs, PQCF", "αs, printed", "numbers", "mean difference", "greatest, x to 0.7", "greatest, x = 0.9"], [A || {A, _} <- Rs]),
    {_, T} = lists:last(Rs), sanc:table("Second order, 3 to 5 flavours: PQCF (printed)", ["x", "x uv", "2x (anti-d + anti-u)", "x c₊", "x b₊", "x g"],
        [[io_lib:format("~.2e", [Y]) | [[e5(P), " (", e5(W), ")"] || J <- [1, 4, 6, 7, 8], {P, W} <- [lists:nth(J, L)]]] || {Y, L} <- T, Y < 0.8]).
e5(X) -> T = lists:flatten(io_lib:format("~.4e", [float(X)])), [A, E] = string:split(T, "e"), [minus(A), "e", minus(E)].

toy() ->
    X = pq_dglap:grid(1.0e-5, 1.0e-3, 250), Run = fun({C, L}) -> pq_dglap:combine(pq_dglap:evolve(pq_dglap:toy(X), maps:merge(pq_dglap:toy_couplings(), #{from => 2.0, to => 100.0, colour => C, leptons => L}))) end,
    [R, R30, R33] = pmap(Run, [{1, 0}, {3, 0}, {3, 3}]),
    sanc:table("Toy model at 100 GeV: x f of PQCF", ["density" | head()], [[N | [g(V) || V <- at(X, maps:get(K, R))]] || {K, N} <- names(), K =/= deltasb]),
    sanc:table("Toy model: PQCF over the figures minus one, per cent (Δ: difference in units of 0.001)", ["density", "one pixel" | head()],
        [begin {Kind, U} = sanc_evolution_published:pixel(toy, K), P = sanc_evolution_published:density(toy, K),
             [N, f(case Kind of absolute -> 1000 * U; _ -> U end, 1) | [f(case Kind of absolute -> 1000 * (V - W); _ -> 100 * (V / W - 1) end, 1) || {V, W} <- lists:zip(at(X, maps:get(K, R)), P)]] end || {K, N} <- names(), K =/= deltasb]),
    Ph = fun(A) -> [f(100 * (V / W - 1), 3) || {V, W} <- lists:zip(at(X, maps:get(photon, A)), at(X, maps:get(photon, R33)))] end,
    sanc:table("Toy model: the photon density relative to the one with colour factor and leptons, per cent", ["photon's loss" | head()],
        [["as printed, no colour factor" | Ph(R)], ["with colour factor, no leptons" | Ph(R30)], ["figure: QCDNUM+QED over partonevolution" | [f(V, 3) || V <- sanc_evolution_published:ratio(partonevolution, photon)]]]).

mrst(Grid) ->
    X = pq_dglap:grid(1.0e-5, 1.0e-3, 250), Set = pq_pdf:load(Grid, parabola), Id = fun(gluon) -> 21; (photon) -> 22; (Q) -> Q end,
    At = fun(M) -> maps:from_list([{x, X} | [{K, [pq_pdf:xf(Id(K), Y, M, Set) || Y <- X]} || K <- [gluon, photon, 1, 2, 3, 4, 5, -1, -2, -3, -4, -5]]]) end, Start = At(2.0), End = pq_dglap:combine(At(100.0)),
    #{electromagnetic := Running} = pq_dglap:toy_couplings(), Fixed = fun(_) -> 1 / 137.035999 / 2 / math:pi() end,
    Run = fun({A, E, C, Mb}) -> Nf = {variable, 1.43, Mb}, R = pq_dglap:combine(pq_dglap:evolve(Start, #{from => 2.0, to => 100.0, strong => pq_dglap:strong({A, 91.1876}, 2, Nf), electromagnetic => E, flavours => Nf, colour => C, leptons => 0})),
                              fun(K) -> [100 * (V / W - 1) || {V, W} <- lists:zip(at(X, maps:get(K, R)), at(X, maps:get(K, End)))] end end,
    [A, B, C, D, F] = pmap(Run, [{0.1205, Fixed, 1, 4.3}, {0.1208, Fixed, 1, 4.3}, {0.1208, Fixed, 3, 4.3}, {0.1208, Running, 1, 4.3}, {0.1208, Fixed, 1, 4.15}]),
    Row = fun(N, T, V) -> [N, T | [case Y of none -> "–"; _ -> f(Y, 2) end || Y <- V]] end, Pub = fun(K) -> sanc_evolution_published:ratio(mrst, K) end,
    sanc:table("Evolution of MRST2004QED from 2 to 100 GeV over the grid itself minus one, per cent", ["density", "evolution" | head()],
        lists:append([[Row(N, "PQCF, αs = 0.1205", A(K)), Row(N, "PQCF, αs = 0.1208", B(K)), Row(N, "QCDNUM+QED, figure", Pub(K))] || {K, N} <- names()])),
    sanc:table("The same for other assumptions, αs = 0.1208", ["density", "assumption" | head()],
        [Row("γ", "α fixed, no colour factor", B(photon)), Row("γ", "α fixed, colour factor", C(photon)), Row("γ", "α running, no colour factor", D(photon)), Row("γ", "QCDNUM+QED, figure", Pub(photon)),
         Row("Δsb", "b quark from 4.3 GeV", B(deltasb)), Row("Δsb", "b quark from 4.15 GeV", F(deltasb)), Row("Δsb", "QCDNUM+QED, figure", Pub(deltasb))]).

apfel() ->
    X = pq_dglap:grid(1.0e-5, 1.0e-3, 250), M0 = math:sqrt(2), Nf = {variable, M0, 4.5}, #{electromagnetic := Al} = pq_dglap:toy_couplings(),
    Rs = pmap(fun({N, From, A}) -> R = pq_dglap:combine(pq_dglap:evolve(pq_dglap:benchmark(X), #{from => From, to => 100.0, strong => pq_dglap:strong(A, 2, Nf), electromagnetic => Al, flavours => Nf, colour => 1, leptons => 0})), {N, R} end,
              [{"2 GeV²", M0, {0.35, M0}}, {"2 GeV, αs = 0.35 there", 2.0, {0.35, 2.0}}]),
    sanc:table("Densities of hep-ph/0204316 at 100 GeV: PQCF over the curves of QCDNUM+QED minus one, per cent (Δ: difference)", ["start", "density", "one pixel" | head()],
        [begin {Kind, U} = sanc_evolution_published:pixel(apfel, K), P = sanc_evolution_published:density(apfel, K),
             [N, Kn, f(U, 2) | [case W of none -> "–"; _ when Kind =:= absolute -> f(V - W, 2); _ -> f(100 * (V / W - 1), 1) end || {V, W} <- lists:zip(at(X, maps:get(K, R)), P)]] end || {N, R} <- Rs, {K, Kn} <- names()]).
