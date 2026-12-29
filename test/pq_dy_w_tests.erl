%% p p -> W+ -> l+ nu with electroweak corrections (pq_dy_w), with a grid of densities made for the test
-module(pq_dy_w_tests).
-include_lib("eunit/include/eunit.hrl").

near(A, B, Eps) -> ?assert(abs(A - B) < Eps, {A, B}).

%% x f = N x^0.2 (1 - x)^4 for all quarks and at all scales
grid(Name) ->
    F = fun(X) -> io_lib:format("~.12e", [X]) end, Row = fun(L) -> [lists:join(" ", L), "\n"] end, Xs = [math:exp(-13.0 + 13.0 * J / 60) || J <- lists:seq(0, 59)] ++ [1.0],
    File = filename:join(filename:basedir(user_cache, "pqcf_test"), Name), ok = filelib:ensure_dir(File),
    ok = file:write_file(File, ["Format: lhagrid1\n---\n", Row([F(X) || X <- Xs]), Row([F(Q) || Q <- [1.0, 10.0, 100.0, 1000.0]]), "-3 -1 2 4\n",
                                [Row(lists:duplicate(4, F(math:pow(X, 0.2) * math:pow(1 - X, 4)))) || X <- Xs, _ <- [1, 2, 3, 4]], "---\n"]), File.

%% the loops minus the soft photons' formula: free of the cut and of the regulating mass, and with the printed charge not
bracket_test_() ->
    {timeout, 120, fun() ->
        W = fun(O) -> [V] = pq_dy_w:weak(80.4, [-0.3], O), 100 * V end, A = W(#{}),
        near(A, -0.1104, 1.0e-3), near(W(#{soft => 1.0e-6}), A, 1.0e-4), near(W(#{soft => 1.0e-6, bracket => down}) - W(#{bracket => down}), 0.4608, 1.0e-3)
    end}.

%% two methods for the lowest order; hard photons with a table of zeros for the weak part: the cut drops out
photons_test_() ->
    {timeout, 120, fun() ->
        O = #{pdf => grid("w1.dat"), weak_table => {[3.0, 4.0, 5.0, 8.0], lists:duplicate(4, [0.0])}, points => 100000, bins => [2, 2, 2], ml => 1.0},
        #{gmu := #{born := {B, E}, delta := {D, De}, weak := {+0.0, _}}, mass := M} = pq_dy_w:run(O), #{gmu := L} = pq_dy_w:lowest(O), near(B / L, 1.0, 5 * E / B + 1.0e-4),
        #{gmu := #{delta := {D2, De2}}} = pq_dy_w:run(O#{cut => 1.0e-5, seed => 2}), near(D, D2, 5 * math:sqrt(De * De + De2 * De2) + 1.0e-5),
        2 = length(M), ?assert(D < 0)
    end}.

%% without cuts on the leptons the photons of lepton and interference are the closed rate: the event loop adds nothing on average
inclusive_test_() ->
    {timeout, 120, fun() ->
        O = #{pdf => grid("w2.dat"), weak_table => {[0.0, 4.0, 5.0, 8.0], lists:duplicate(4, [0.0])}, points => 100000, bins => [1, 1, 1], ml => 1.0, pt => {0.0, 0.0}, eta => 1.0e3},
        #{gmu := #{delta := {D, De}}} = pq_dy_w:run(O), ?assert(De < 1.0e-3), near(D, 0.0, 5.0e-3)
    end}.

%% the quarks' mass drops out of the photons with MS-bar densities
quarks_test_() ->
    {timeout, 120, fun() ->
        Q = fun(M) -> pq_dy_w:quarks(#{pdf => grid("w3.dat"), mq => M, points => 100000}) end, {A, Ea} = Q(0.5), {B, Eb} = Q(2.0), near(A, B, 5 * math:sqrt(Ea * Ea + Eb * Eb) + 2.0e-4)
    end}.

%% the table of the weak correction begins just above the least mass that passes the cuts, whatever they are
weak_table_nodes_test_() ->
    {timeout, 300, fun() ->
        Nodes = fun(Pt) -> {L, _} = pq_dy_w:weak_table(#{pt => {Pt, Pt}, range => {2 * Pt + 0.001, 45.0}, angles => 1}), [round(100 * math:exp(X)) / 100 || X <- L] end,
        ?assertEqual([40.2, 42.0, 48.0], Nodes(20.0)), ?assertEqual([50.03, 51.0, 52.5], Nodes(25.0))
    end}.
