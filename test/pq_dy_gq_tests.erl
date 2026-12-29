%% photons from the protons in W and Z production (pq_dy_gq), with a grid of densities made for the test
-module(pq_dy_gq_tests).
-include_lib("eunit/include/eunit.hrl").

near(A, B, Eps) -> ?assert(abs(A - B) < Eps, {A, B, Eps}).

%% x f = x^0.2 (1 - x)^4 for all quarks and a hundredth of it for the photon, at all scales
grid(Name) ->
    F = fun(X) -> io_lib:format("~.12e", [X]) end, Row = fun(L) -> [lists:join(" ", L), "\n"] end, Xs = [math:exp(-13.0 + 13.0 * J / 60) || J <- lists:seq(0, 59)] ++ [1.0],
    File = filename:join(filename:basedir(user_cache, "pqcf_test"), Name), ok = filelib:ensure_dir(File),
    ok = file:write_file(File, ["Format: lhagrid1\n---\n", Row([F(X) || X <- Xs]), Row([F(Q) || Q <- [1.0, 10.0, 100.0, 1000.0]]), "-5 -4 -3 -2 -1 1 2 3 4 5 22\n",
                                [Row(lists:duplicate(10, F(V)) ++ [F(V / 100)]) || X <- Xs, V <- [math:pow(X, 0.2) * math:pow(1 - X, 4)], _ <- [1, 2, 3, 4]], "---\n"]), File.

%% the mass of the quarks drops out, for the W and for the Z with its two collinear parts
mass_test_() ->
    [{timeout, 60, fun() ->
        R = fun(M, S) -> #{delta := D, photon := {A, _}} = pq_dy_gq:run(#{boson => B, pdf => grid(atom_to_list(B) ++ "_gq.dat"), mq => M, seed => S, points => 60000, bins => [1, 1, 1, 1], mass => 60.0}), {D, A} end,
        {{X, Ex}, A} = R(0.2, 1), {{Y, Ey}, C} = R(1.0, 2), near(X, Y, 5 * math:sqrt(Ex * Ex + Ey * Ey) + 1.0e-5), ?assert(A > C)
    end} || B <- [w, z]].

%% the lowest order of the W by a second method
lowest_test_() ->
    {timeout, 60, fun() ->
        File = grid("lowest_gq.dat"), O = #{pdf => File, mw => 80.425, gw => 2.124}, #{born := {B, E}} = pq_dy_gq:run(O#{boson => w, eta => {2.5, 1.0e3}, points => 100000, mass => 40.001}),
        #{gmu := L} = pq_dy_w:lowest(O), near(B / L, 1.0, 5 * E / B + 2.0e-4)
    end}.

%% with x f(x) = c (1 - x) for the photon the quark's change is a sum of logarithms and powers: int_x^1 (z^2 + (1 - z)^2) (1 - x / z) dz
change_test() ->
    File = filename:join(filename:basedir(user_cache, "pqcf_test"), "line_gq.dat"), ok = filelib:ensure_dir(File), F = fun(X) -> io_lib:format("~.12e", [X]) end, Row = fun(L) -> [lists:join(" ", L), "\n"] end,
    Xs = [math:exp(-7.0 + 7.0 * J / 300) || J <- lists:seq(0, 299)] ++ [1.0],
    ok = file:write_file(File, ["Format: lhagrid1\n---\n", Row([F(X) || X <- Xs]), Row([F(Q) || Q <- [1.0, 10.0, 100.0, 1000.0]]), "-5 -4 -3 -2 -1 1 2 3 4 5 22\n", [Row(lists:duplicate(11, F(1 - X))) || X <- Xs, _ <- [1, 2, 3, 4]], "---\n"]),
    Al = 1 / 137.0, Mq = 0.1, {Lx, _, [U | _], [_], _} = pq_dy_gq:tables(#{boson => w, pdf => File, alpha => Al, mq => Mq}), I = 150, X = math:exp(lists:nth(I, Lx)), {V, _} = lists:nth(I, U),
    G = fun(Z) -> 2 * Z * Z * Z / 3 - Z * Z + Z - X * (Z * Z - 2 * Z + math:log(Z)) end,
    near(V / (3 * Al / 2 / math:pi() * 4 / 9 * 2 * math:log(80.425 / Mq) * (G(1.0) - G(X))), 1.0, 1.0e-5).
