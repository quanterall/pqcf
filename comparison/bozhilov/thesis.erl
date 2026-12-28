%% The thesis 1507.06762 repeats the papers [1] to [30] of its list. Every program of these papers runs again, with the formulas as the thesis prints them (formulas.config in its folder, names "ID name").
%% Only rows that test formulas of the thesis are kept. select/2 finds them: a row is kept if it changes when the formulas of the thesis are disturbed, and does not change when all others are.
%% The kept rows are listed in thesis_rows.config:  escript comparison/bozhilov/thesis_rows.escript [ID ...]
-module(thesis).
-export([ids/0, run/2, select/2, papers/0]).
ids() -> ["1507.06762"].
papers() -> [{"hep-th/9909092", null_branes}, {"hep-th/9911210", null_branes}, {"hep-th/0103154", strings_d}, {"hep-th/0211181", probe_branes}, {"hep-th/0307113", duality}, {"hep-th/0308087", duality},
    {"hep-th/0309215", m2_branes}, {"hep-th/0507149", m2_branes}, {"hep-th/0511253", g2_branes}, {"hep-th/0605157", g2_branes}, {"hep-th/0612175", membranes}, {"0704.3082", membranes}, {"0706.1443", chains},
    {"0711.1524", chains}, {"0806.1085", magnons_spikes}, {"0807.0566", magnons_spikes}, {"0810.2171", magnons_spikes}, {"0810.2079", magnons_fs}, {"1005.2508", magnons_fs}, {"1105.3084", hhl_ads5},
    {"1106.5656", hhl_ads5}, {"1106.3686", magnons_fs}, {"1107.2645", hhl_ads5}, {"1108.3812", hhl_ads5}, {"1212.3485", hhl_ads5}, {"1304.2139", hhl_ads5}, {"1404.7644", nr_strings}, {"1406.0628", eta_magnons},
    {"1412.6668", eta_magnons}, {"1502.00610", eta_magnons}].
numbered() -> [{integer_to_list(I), P, M} || {I, {P, M}} <- lists:zip(lists:seq(1, 30), papers())].

run(Id, Dir) ->
    T = bz:load(Dir, Id), {ok, Keep} = file:consult(filename:join(Dir, "thesis_rows.config")), io:format("~n## arXiv:~s  Thesis: the papers [1] to [30], with the formulas of the thesis~n", [Id]),
    L = [{N, P, begin {ok, Rs} = rows(P, M, Dir, fun(F) -> maps:merge(F, own(P, T)) end), [R || {I, R} <- lists:zip(lists:seq(1, length(Rs)), Rs), lists:member(I, Ks)] end}
         || {N, P, M} <- numbered(), Ks <- [proplists:get_value(P, Keep, [])], Ks =/= []],
    [io:format("[~s] ~s: ~b comparisons~n", [N, P, length(Rs)]) || {N, P, Rs} <- L],
    bz:print(Id, [setelement(1, R, "[" ++ N ++ "]" ++ element(1, R)) || {N, _, Rs} <- L, R <- Rs]).

own(P, T) -> maps:from_list([{lists:nthtail(length(P) + 1, K), V} || {K, V} <- maps:to_list(T), lists:prefix(P ++ " ", K)]).
%% the rows of a paper, with its formulas changed by F
rows(P, M, Dir, F) ->
    {Pid, Ref} = spawn_monitor(fun() -> put(dir, Dir), put(collect, true), put(instead, F), {rows, _, Rs} = M:run(P, Dir), exit({rows, [setelement(1, R, bz:number(P, element(1, R))) || R <- Rs]}) end),
    receive {'DOWN', Ref, process, Pid, {rows, Rs}} -> {ok, Rs}; {'DOWN', Ref, process, Pid, E} -> {error, E} end.

%% the numbers of the rows of paper P that test the thesis; po, a polynomial that g2_branes.erl itself tests, stays as it is
select(P, Dir) ->
    {P, M} = lists:keyfind(P, 1, papers()), O = own(P, bz:load(Dir, "1507.06762")), Dis = fun(K, X) -> {'+', X, {'/', {'+', X, {'/', 3, 7}}, 10000019 + 9973 * erlang:phash2(K, 1000)}} end,
    Go = fun(Which) -> rows(P, M, Dir, fun(F) -> G = maps:merge(F, O), maps:map(fun(K, X) -> case maps:is_key(K, O) =:= Which andalso K =/= "po" of true -> Dis(K, X); false -> X end end, G) end) end,
    {ok, A} = rows(P, M, Dir, fun(F) -> maps:merge(F, O) end), Moved = fun({ok, B}) when length(B) =:= length(A) -> [lists:any(fun(I) -> far(element(I, X), element(I, Y)) end, [3, 4, 5]) || {X, Y} <- lists:zip(A, B)]; (E) -> io:format("~p: ~P~n", [P, E, 12]), all end,
    case {Moved(Go(true)), Moved(Go(false))} of
        {T, N} when is_list(T), is_list(N) -> [io:format("    ~ts ~ts~n", [element(1, R), element(2, R)]) || {R, true, true} <- lists:zip3(A, T, N)], {P, length(A), lists:usort([I || {I, {true, false}} <- lists:zip(lists:seq(1, length(A)), lists:zip(T, N))] ++ [I || {I, R} <- lists:zip(lists:seq(1, length(A)), A), lists:any(fun(W) -> string:prefix(element(2, R), W) =/= nomatch end, also(P))])};
        _ -> {P, length(A), error} end.
%% rows with formulas that the programs contain themselves, and that the thesis prints with the same words: the Luescher term, the polynomial po, and the coordinates that 0103154, 0511253 and 0605157 keep fixed
also("0810.2079") -> ["Luescher term"];
also("hep-th/0605157") -> ["D2-brane 2: K_rr at the zero v_+", "motion:"];
also("hep-th/0511253") -> ["motion: membrane " ++ N || N <- ["1", "2", "3", "4"]];
also("hep-th/0103154") -> ["string field: equation", "AdS5, r varies", "AdS5, theta varies"];
also(_) -> [].
far(none, _) -> false;
far(X, Y) -> bz:rel(X, Y) > 1.0e-13.
