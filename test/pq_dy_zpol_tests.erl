%% p p -> l- l+ of longitudinally polarized protons (pq_dy_zpol), with grids of densities made for the test
-module(pq_dy_zpol_tests).
-include_lib("eunit/include/eunit.hrl").

near(A, B, Eps) -> ?assert(abs(A - B) < Eps, {A, B}).

%% x f = C x^P (1 - x)^4 for quarks and antiquarks, {C, P} by flavour, at all scales
grid(Name, Cs) ->
    F = fun(X) -> io_lib:format("~.12e", [X]) end, Row = fun(L) -> [lists:join(" ", L), "\n"] end, Xs = [math:exp(-13.0 + 13.0 * J / 60) || J <- lists:seq(0, 59)] ++ [1.0], Ids = [-5, -4, -3, -2, -1, 1, 2, 3, 4, 5],
    File = filename:join(filename:basedir(user_cache, "pqcf_test"), Name), ok = filelib:ensure_dir(File),
    ok = file:write_file(File, ["Format: lhagrid1\n---\n", Row([F(X) || X <- Xs]), Row([F(Q) || Q <- [1.0, 10.0, 100.0, 1000.0]]), lists:join(" ", [integer_to_list(I) || I <- Ids]), "\n",
                                [Row([F(C * math:pow(X, P) * math:pow(1 - X, 4)) || I <- Ids, {C, P} <- [Cs(I)]]) || X <- Xs, _ <- [1, 2, 3, 4]], "---\n"]), File.
none(I) -> {case I of 2 -> 2.0; _ when I > 0 -> 1.0; _ -> 0.5 end, 0.3}.
part(2) -> {1.0, 0.6};
part(1) -> {-0.4, 0.6};
part(-1) -> {-0.1, 0.5};
part(_) -> {0.05, 0.5}.

options(Pol, N) ->
    No = [[[0.0, 0.0] || _ <- [1, 2, 3, 4]] || _ <- [1, 2, 3, 4]],
    #{pdf => grid("zpol0.dat", fun none/1), polarized => Pol, tables => {[3.0, 5.0, 7.0, 9.0], No, No}, pt => {25.0, 25.0}, eta => {2.5, 2.5}, mass => 50.0, points => N, bins => [6, 4, 4], ml => 1.0, scale => 91.1876}.

%% without polarization the sums are those of pq_dy_z
unpolarized_test_() ->
    {timeout, 300, fun() ->
        #{tables := {Le, W, B}} = O = options(grid("zpol1.dat", fun part/1), 40000), #{none := #{born := {B1, E1}, delta := {D1, F1}}} = pq_dy_zpol:run(O),
        #{alpha := #{born := {B2, E2}, delta := {D2, F2}}} = pq_dy_z:run(O#{tables => {Le, lists:sublist(W, 2), lists:sublist(B, 2)}, energy => 500.0, bins => [1, 1, 1, 1], seed => 7}),
        near(B1 / B2, 1, 5 * (E1 + E2) / B1 + 1.0e-4), near(D1, D2, 5 * (F1 + F2) + 1.0e-4)
    end}.

%% if all quarks and antiquarks have the helicity of their proton, two protons of equal helicity give no pairs, s(++) = none + first + second + both = 0, and
%% with photons this needs the term of the flipped helicity in the kernel; the second proton's total is that of the first
equal_helicities_test_() ->
    {timeout, 300, fun() ->
        O = (options(grid("zpol2.dat", fun none/1), 40000))#{mq => 0.05},
        Sum = fun(Flip) ->
                  #{samples := Rs} = pq_dy_zpol:run(O#{flip => Flip}), {Born, _} = pq_top_gluon:stat([(N + 2 * F + B) / N || [[{N, _} | _], [{F, _} | _], [{B, _} | _]] <- Rs]),
                  near(Born, 0.0, 1.0e-12), pq_top_gluon:stat([(Nc + 2 * F + B) / N || [[{N, Nc} | _], [{_, F} | _], [{_, B} | _]] <- Rs]) end,
        {A, Ea} = Sum(true), {C, _} = Sum(false), near(A, 0.0, 5 * Ea + 5.0e-6), ?assert(abs(C) > 1.0e-4, C)
    end}.

%% the quarks' mass drops out of the polarized sums too, and both couplings of the correction differ by a factor
masses_test_() ->
    {timeout, 300, fun() ->
        O = options(grid("zpol3.dat", fun part/1), 40000),
        [R1, R2, R3] = [pq_dy_zpol:run(maps:merge(O, X)) || X <- [#{mq => 0.1}, #{mq => 1.0, seed => 5}, #{mq => 0.1, loops => gmu}]],
        [begin #{K := #{delta := {D1, E1}}} = R1, #{K := #{delta := {D2, E2}}} = R2, #{K := #{delta := {D3, _}}} = R3, near(D1, D2, 5 * (E1 + E2) + 2.0e-4), near(D3 / D1, 1.0337, 1.0e-4) end || K <- [none, first, both]]
    end}.

%% totals and bins, and what exchanging the protons does: A_LL is symmetric in the rapidity
bins_test_() ->
    {timeout, 300, fun() ->
        #{none := #{born := {B, _}, rapidity := Y}} = R = pq_dy_zpol:run((options(grid("zpol4.dat", fun part/1), 40000))#{scale => pair}), #{total := T, rapidity := A} = pq_dy_zpol:asymmetries(R),
        near(lists:sum([X || {_, {X, _}, _} <- Y]) / B, 1, 0.01), #{first := #{born := {F, _}}} = R, {Al, _} = element(1, T), near(Al, F / B, 1.0e-3),
        {{_, _, _, _, {L1, E1}, _, _}, {_, _, _, _, {L2, E2}, _, _}} = {hd(A), lists:last(A)}, near(L1, L2, 5 * (E1 + E2) + 1.0e-4)
    end}.

%% the corrections of both helicities average to that without polarization, weighted with their lowest orders
helicity_test_() ->
    {timeout, 300, fun() ->
        I = #{rs => 91.0, quark => down, pair => 1.0, nodes => 4}, W = fun(O) -> {pq_dy_nc:weak(maps:merge(I, O)), pq_dy_nc:strength(maps:merge(I, O))} end,
        {All, _} = W(#{}), {L, Sl} = W(#{helicity => l}), {R, Sr} = W(#{helicity => r}), near((L * Sl + R * Sr) / (Sl + Sr), All, 1.0e-10), ?assert(abs(L - R) > 1.0e-3)
    end}.
