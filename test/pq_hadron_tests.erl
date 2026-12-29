%% inclusive cross sections of pq_hadron and single top quarks of pq_top_hadron, with a grid of densities made for the test
-module(pq_hadron_tests).
-include_lib("eunit/include/eunit.hrl").

near(A, B, Eps) -> ?assert(abs(A - B) < Eps, {A, B, Eps}).
f(X) -> math:pow(X, 0.2) * math:pow(1 - X, 4).
g(X) -> 3 * math:pow(X, -0.1) * math:pow(1 - X, 5).
file(Name) -> File = filename:join(filename:basedir(user_cache, "pqcf_test"), Name), ok = filelib:ensure_dir(File), File.

%% x f(x) of all quarks and of the gluon as above at all scales; alpha_s = 0.118 at all scales
grid(Name) ->
    F = fun(X) -> io_lib:format("~.12e", [X * 1.0]) end, Row = fun(L) -> [lists:join(" ", L), "\n"] end, Xs = [math:exp(-13.0 * math:pow(1 - J / 80, 1.5)) || J <- lists:seq(0, 79)] ++ [1.0], File = file(Name),
    ok = file:write_file(File, ["Format: lhagrid1\n---\n", Row([F(X) || X <- Xs]), Row([F(Q) || Q <- [1.0, 10.0, 100.0, 20000.0]]), "-5 -4 -3 -2 -1 1 2 3 4 5 21\n",
                                [Row(lists:duplicate(10, F(f(X))) ++ [F(g(X))]) || X <- Xs, _ <- [1, 2, 3, 4]], "---\n"]), File.
info() -> File = file("hadron.info"), ok = file:write_file(File, "AlphaS_Qs: [1, 1.0e1, 1e+02, 2.0e4, 1.0e5]\nAlphaS_Vals: [0.118, 1.18e-1, 0.118, 0.118, 0.118]\n"), File.

alpha_s_test() -> near(pq_hadron:alpha_s(91.0, info()), 0.118, 1.0e-12).

luminosity_test() ->
    Set = pq_pdf:load(grid("hadron.dat")), L = pq_hadron:luminosities([{2, -1, 0.5}], 80.0, 1.0e-5, Set),
    [begin D = -math:log(T), Fold = fun(A, B) -> pq_hadron:integral(fun(U) -> X = math:exp(-D * U), D * A(X) * B(T / X) end, 0.0, 1.0, 6) end,
           near(L(quarks, T) / Fold(fun f/1, fun f/1), 1.0, 1.0e-3), near(L(gluons, T) / Fold(fun g/1, fun f/1) / 2, 1.0, 1.0e-3) end || T <- [3.0e-5, 1.0e-3, 0.02]].

%% integrals against the events of pq_dy_qcd, for a scale that is not the pair's mass and masses down to 20 GeV
events_test_() ->
    {timeout, 300, fun() ->
        O = #{pdf => grid("hadron_z.dat"), energy => 8000.0, mass => 20.0}, #{born := B, quarks := Q, gluons := G} = pq_hadron:cross(z, O#{info => info()}),
        #{born := {B1, Eb}, gluons := {Q1, Eq}, quarks := {G1, Eg}} = pq_dy_qcd:run(maps:merge(maps:remove(info, maps:merge(pq_hadron:parameters(#{}), O)),
            #{boson => z, alphas => 0.118, scale => 91.1876, pt => {0.0, 0.0}, eta => {1.0e3, 1.0e3}, points => 30000, ml => 1.0e-3})),
        near(B1 / B, 1.0, 5 * Eb / B + 1.0e-3), near(Q1, Q, 5 * Eq + 1.5e-3), near(G1, G, 5 * Eg + 1.0e-3)
    end}.

%% the lowest orders for quarks are, up to one constant, those of the modules whose corrections are folded, for a light b quark
lowest_order_test() ->
    P = pq_hadron:parameters(#{}),
    [begin #{parts := [{_, F} | _]} = pq_hadron:process({K, 1}, P), R = [F(E * E) / pq_single_top:born(#{process => C, rs => E, mw => 80.399, mz => 91.1876, gw => 2.085, mt => 172.9, mb => 0.01, mu_f => 172.9}) || E <- [200.0, 400.0, 2000.0]],
           [near(X / lists:last(R), 1.0, 1.0e-4) || X <- R] end || {K, C} <- [{top_s, s}, {top_b, bu}, {top_d, bd}]].

%% the mass of the quarks from the gluon drops out after the subtraction
gluon_test_() ->
    {timeout, 120, fun() ->
        [begin [{_, A, Ea}, {_, B, Eb}] = [hd(pq_top_hadron:table(K, #{energies => [500.0], mq => M, points => 60000})) || M <- [0.05, 0.2]], near(A, B, 5 * (Ea + Eb) + 2.0e-4) end || K <- [gluon_u, gluon_d, gluon_b]]
    end}.

table_test() ->
    Y = fun(E) -> math:log(E * E - 100.0) end, H = pq_top_hadron:at([{E, math:pow(Y(E), 3) - Y(E), 0.0} || E <- [11.0, 15.0, 30.0, 70.0, 200.0]], 10.0), [near(H(E), math:pow(Y(E), 3) - Y(E), 1.0e-8) || E <- [12.0, 25.0, 100.0]].
