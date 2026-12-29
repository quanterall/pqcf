%% W and Z production with corrections: alpha_s (pq_dy_qcd) and electroweak (pq_dy_z), with a grid of densities made for the test
-module(pq_dy_qcd_tests).
-include_lib("eunit/include/eunit.hrl").

near(A, B, Eps) -> ?assert(abs(A - B) < Eps, {A, B, Eps}).

f(X) -> math:pow(X, 0.2) * math:pow(1 - X, 4).
g(X) -> 3 * math:pow(X, -0.1) * math:pow(1 - X, 5).

%% x f(x) of all quarks and of the gluon as above at all scales
grid(Name) ->
    F = fun(X) -> io_lib:format("~.12e", [X * 1.0]) end, Row = fun(L) -> [lists:join(" ", L), "\n"] end, Xs = [math:exp(-13.0 * math:pow(1 - J / 80, 1.5)) || J <- lists:seq(0, 79)] ++ [1.0],
    File = filename:join(filename:basedir(user_cache, "pqcf_test"), Name), ok = filelib:ensure_dir(File),
    ok = file:write_file(File, ["Format: lhagrid1\n---\n", Row([F(X) || X <- Xs]), Row([F(Q) || Q <- [1.0, 10.0, 100.0, 20000.0]]), "-5 -4 -3 -2 -1 1 2 3 4 5 21\n",
                                [Row(lists:duplicate(10, F(f(X))) ++ [F(g(X))]) || X <- Xs, _ <- [1, 2, 3, 4]], "---\n"]), File.

int(H, A, B) -> N = 6, lists:sum([(B - A) / N / 2 * W * H(A + (B - A) * (K + (1 + T) / 2) / N) || K <- lists:seq(0, N - 1), {T, W} <- pq_top_gluon:legendre(12)]).
%% int_t^1 dx / x A(x) B(t / x)
fold(A, B, T) -> L = -math:log(T), int(fun(U) -> X = math:exp(-L * U), L * A(X) * B(T / X) end, 0.0, 1.0).

%% without cuts and for a narrow W the corrections are the known coefficient functions of the Drell-Yan process
inclusive_test_() ->
    {timeout, 300, fun() ->
        As = 0.118, M = 80.0, E = 8000.0, Tau = M * M / E / E, B = fold(fun f/1, fun f/1, Tau), Lt = -math:log(Tau), Pi = math:pi(),
        Cg = fun(Z) -> ((Z * Z + (1 - Z) * (1 - Z)) * math:log((1 - Z) * (1 - Z) / Z) + 0.5 + 3 * Z - 3.5 * Z * Z) / 2 end,
        % z = tau^u, with more nodes towards z = 1
        Over = fun(H) -> int(fun(V) -> U = V * V * V, Z = math:exp(-Lt * U), 3 * V * V * Lt * Z * H(Z) end, 0.0, 1.0) end,
        G = 2 * As / 2 / Pi * Over(fun(Z) -> Cg(Z) * fold(fun f/1, fun g/1, Tau / Z) end) / B,
        Q = As / 2 / Pi * 4 / 3 * (Over(fun(Z) -> (4 * (1 + Z * Z) * math:log(1 - Z) - 2 * (1 + Z * Z) * math:log(Z)) / (1 - Z) * fold(fun f/1, fun f/1, Tau / Z) / B - 8 * math:log(1 - Z) / (1 - Z) end)
                                   + 4 * math:pow(math:log(1 - Tau), 2) + 2 * Pi * Pi / 3 - 8),
        #{gluons := {A, Ea}, quarks := {C, Ec}} = pq_dy_qcd:run(#{boson => w, pdf => grid("qcd.dat"), alphas => As, mw => M, gw => 0.02, energy => E, pt => {0.0, 0.0}, eta => {1.0e3, 1.0e3}, mass => 60.0, points => 60000, ml => 1.0e-3}),
        near(A, Q, 5 * Ea + 1.0e-3), near(C, G, 5 * Ec + 1.0e-3)
    end}.

%% the mass of the quarks drops out of the photons' part when the densities are changed (without the tables of the parts that do not contain it)
photons_test_() ->
    {timeout, 300, fun() ->
        No = [[[0.0, 0.0] || _ <- [1, 2, 3, 4]] || _ <- [up, down]], T = {[3.0, 5.0, 7.0, 9.0], No, No},
        [{D1, E1}, {D2, E2}] = [begin #{alpha := #{delta := D}} = pq_dy_z:run(#{pdf => grid("z.dat"), tables => T, mq => Mq, seed => S, energy => 8000.0, pt => {25.0, 25.0}, eta => {2.5, 2.5}, mass => 50.0, points => 30000, bins => [1, 1, 1, 1]}), D end
                                || {Mq, S} <- [{0.1, 1}, {1.0, 2}]],
        near(D1, D2, 5 * math:sqrt(E1 * E1 + E2 * E2) + 1.0e-4)
    end}.

%% the correction at single angles averages to that over all angles
angles_test_() ->
    {timeout, 60, fun() ->
        I = #{rs => 120.0, quark => down, pair => 50.0, cut => 1.0e-4, nodes => 8}, #{couplings := {Ql, Qr, Ll, Lr}, s := S, z := Z, g := G, q := Q} = pq_dy_nc:input(I), N = [{X, W} || {X, W} <- pq_top_gluon:legendre(12)], Cs = [X || {X, _} <- N, X > 0],
        A = fun(X, Y) -> D = (S - Z) * (S - Z) + G * G, math:pow(-Q / S + X * Y * (S - Z) / D, 2) + math:pow(X * Y * G / D, 2) end, {E, D} = {A(Ql, Ll) + A(Qr, Lr), A(Ql, Lr) + A(Qr, Ll)},
        V = lists:keysort(1, pq_dy_nc:angular(I#{cosines => Cs})), W = [Wx * (E * (1 - C) * (1 - C) + D * (1 + C) * (1 + C)) || {{C, _, _}, {_, Wx}} <- lists:zip(V, lists:keysort(1, N))],
        near(lists:sum([X * Y || {X, {_, Y, _}} <- lists:zip(W, V)]) / lists:sum(W) / pq_dy_nc:weak(I#{nodes => 16}), 1.0, 1.0e-4)
    end}.

%% numbers without a space between them and a doubled first node, as in the file of CT14qed_inc_proton
grid_test() ->
    File = filename:join(filename:basedir(user_cache, "pqcf_test"), "glued.dat"), ok = filelib:ensure_dir(File),
    ok = file:write_file(File, "Format: lhagrid1\n---\n1.0e-02 1.0e-02 1.0e-01 1.0e+00\n1.0e+00 1.0e+02\n1 2\n1.0e+00 2.0e+00\n1.0e+00 2.0e+00\n1.0e+00 2.0e+00\n1.0e+00 2.0e+00\n5.0e-01 1.0e+00\n5.0e-01 1.0e+00\n0.0e+000.0e+00\n0.0e+000.0e+00\n---\n"),
    S = pq_pdf:load(File), near(pq_pdf:xf(2, 0.1, 10.0, S), 1.0, 1.0e-9), near(pq_pdf:greatest(S), 100.0, 1.0e-9).
