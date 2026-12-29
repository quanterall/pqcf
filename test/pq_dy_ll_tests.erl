-module(pq_dy_ll_tests).
-include_lib("eunit/include/eunit.hrl").

near(A, B, E) -> ?assert(abs(A - B) =< E).

%% a power p^-N under the operator: int_0^1 dz (1 + z^2) / (1 - z) (z^N - 1) = - (H(N) + H(N + 2) - H(0) - H(2)), harmonic numbers without the pole
operator_test() ->
    H = fun(N) -> lists:sum([1 / K || K <- lists:seq(1, N)]) end,
    [near(pq_dy_ll:operator(fun(P) -> math:pow(P, -N) end, 1.0, 1.0e30), -(H(N) + H(N + 2) - H(2)), 1.0e-9) || N <- [1, 2, 5]].

%% a table with the power p^-3: one and two photons give the operator's number and half its square, up to the end of the table
photons_test() ->
    L = [math:log(25.0) + 0.02 * J || J <- lists:seq(0, 1200)], T = list_to_tuple([{X, -3 * X} || X <- L]), E = -(1 + 1 / 2 + 1 / 3 + 1 / 3 + 1 / 4 + 1 / 5),
    #{first := A, second := B} = pq_dy_ll:photons(30.0, #{table => T, top => 1.0e9}), K = 1 / 137.035999 / 2 / math:pi() * (2 * math:log(80.385 / 0.105658372) - 1),
    near(A, K * E, 1.0e-7), near(B, K * E * K * E / 2, 1.0e-7).

grid(Name) ->
    F = fun(X) -> io_lib:format("~.12e", [X]) end, Row = fun(L) -> [lists:join(" ", L), "\n"] end, Xs = [math:exp(-13.0 + 13.0 * J / 60) || J <- lists:seq(0, 59)] ++ [1.0],
    File = filename:join(filename:basedir(user_cache, "pqcf_test"), Name), ok = filelib:ensure_dir(File),
    ok = file:write_file(File, ["Format: lhagrid1\n---\n", Row([F(X) || X <- Xs]), Row([F(Q) || Q <- [1.0, 10.0, 100.0, 20000.0]]), "-4 -3 -2 -1 1 2 3 4\n",
                                [Row(lists:duplicate(8, F(math:pow(X, 0.2) * math:pow(1 - X, 4)))) || X <- Xs, _ <- [1, 2, 3, 4]], "---\n"]), File.

%% the lowest order of three programs: here, pq_dy_w:lowest and the event loop; and the scale of photon events makes no difference if the densities do not depend on it
lowest_test_() ->
    {timeout, 120, fun() ->
        File = grid("ll1.dat"), I = #{mw => 80.385, gw => 2.085, vud => 0.97427, vcs => 0.97427, vus => 0.22534, vcd => 0.22534, gf => 1.16637e-5, pt => {25.0, 25.0}, range => {50.001, 13000.0}, pdf => File, slopes => average},
        A = pq_dy_ll:lowest(25.0, #{pdf => pq_pdf:load(File, average), scale => mw}), #{gmu := B} = pq_dy_w:lowest(I), near(A / B, 1.0, 1.0e-3),
        Run = fun(Sc) -> maps:get(gmu, pq_dy_w:run(I#{scale => Sc, weak_table => {[3.0, 4.0, 5.0, 10.0], lists:duplicate(4, [-0.5])}, points => 50000, bins => [1, 1, 1], ml => 1.0})) end,
        #{born := {C, E}, delta := {D1, _}, weak := {W, _}, product := {X, _}} = Run(pair), #{delta := {D2, _}} = Run(quarks), near(C / A, 1.0, 5 * E / C + 1.0e-3), near(D1, D2, 1.0e-5),
        %% a constant weak correction W multiplies the photons' part D - W
        near(W, -0.5, 1.0e-9), near(X, W * (D1 - W), 1.0e-6)
    end}.
