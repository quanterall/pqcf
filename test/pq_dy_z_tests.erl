%% the densities of pq_dy_z in both schemes, with a grid made for the test: photons collinear to a quark do not change the number of quarks
-module(pq_dy_z_tests).
-include_lib("eunit/include/eunit.hrl").

grid() ->
    F = fun(X) -> io_lib:format("~.12e", [X]) end, Row = fun(L) -> [lists:join(" ", L), "\n"] end, Xs = [math:exp(-13.0 + 13.0 * J / 60) || J <- lists:seq(0, 59)] ++ [1.0], Ids = [-5, -4, -3, -2, -1, 1, 2, 3, 4, 5],
    File = filename:join(filename:basedir(user_cache, "pqcf_test"), "dy_z.dat"), ok = filelib:ensure_dir(File),
    ok = file:write_file(File, ["Format: lhagrid1\n---\n", Row([F(X) || X <- Xs]), Row([F(Q) || Q <- [1.0, 10.0, 100.0, 1000.0]]), lists:join(" ", [integer_to_list(I) || I <- Ids]), "\n",
                                [Row([F(X * math:pow(1 - X, 3)) || _ <- Ids]) || X <- Xs, _ <- [1, 2, 3, 4]], "---\n"]), File.

scheme_test_() ->
    {timeout, 60, fun() ->
        File = grid(), [{Lx, Ms}, {Lx, Dis}] = [begin {L, _, C, _, _} = pq_dy_z:densities(#{pdf => File, factorization => S, scale => 91.1876, mass => 50.0, pt => {20.0, 20.0}, eta => {2.5, 2.5}, energy => 14000.0}), {L, C} end || S <- [msbar, dis]],
        Int = fun(T) -> P = lists:zip(Lx, [V || {V, _} <- T]), lists:sum([(B - A) * (U + V) / 2 || {{A, U}, {B, V}} <- lists:zip(lists:droplast(P), tl(P))]) end,
        Abs = fun(T) -> Int([{abs(V), S} || {V, S} <- T]) end,
        [begin ?assert(Abs(T) > 0), ?assert(abs(Int(T)) < 0.03 * Abs(T), {Int(T), Abs(T)}) end || C <- [Ms, Dis], T <- lists:sublist(C, 4)],
        ?assert(Abs(lists:zipwith(fun({A, _}, {B, _}) -> {A - B, 0.0} end, hd(Ms), hd(Dis))) > 0.01 * Abs(hd(Ms)))
    end}.
