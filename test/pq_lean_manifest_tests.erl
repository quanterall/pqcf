%% Every module has its Lean 4 certificate or a stated reason (examples/lean/certificates/MANIFEST.md): the rule that
%% a functionality is not done without one, checked mechanically. Fails when a module in src/ is missing from the
%% manifest, listed twice, or names a certificate file that does not exist.
-module(pq_lean_manifest_tests).
-include_lib("eunit/include/eunit.hrl").

root() ->
    Dir = filename:dirname(code:which(?MODULE)),
    [R | _] = [R || R <- [filename:join(Dir, ".."), filename:join([Dir, "..", "..", "..", ".."]), "."],
                    filelib:is_regular(filename:join([R, "examples", "lean", "certificates", "MANIFEST.md"]))],
    R.

rows() ->
    {ok, B} = file:read_file(filename:join([root(), "examples", "lean", "certificates", "MANIFEST.md"])),
    [[string:trim(C) || C <- string:split(L, "|", all)]
     || L <- string:split(unicode:characters_to_list(B), "\n", all), string:prefix(L, "| pq_") =/= nomatch].

manifest_test() ->
    Rows = rows(),
    Listed = [M || [_, M | _] <- Rows],
    Src = [filename:basename(F, ".erl") || F <- filelib:wildcard(filename:join([root(), "src", "pq_*.erl"]))],
    ?assertEqual([], Src -- Listed),                          % every module listed
    ?assertEqual([], Listed -- lists:usort(Listed)),          % once
    Statuses = [S || [_, _, S | _] <- Rows],
    ?assertEqual([], [S || S <- Statuses, not lists:member(S, ["certified", "partial", "planned", "numerical", "infrastructure"])]),
    % certified modules name their certificates, and the files exist
    Dir = filename:join([root(), "examples", "lean", "certificates"]),
    Files = lists:append([string:lexemes(C, " ") || [_, _, S, C | _] <- Rows, lists:member(S, ["certified", "partial"])]),
    ?assertEqual([], [F || F <- Files, not filelib:is_regular(filename:join(Dir, F))]),
    ?assert(lists:all(fun([_, _, "certified", C | _]) -> C =/= ""; (_) -> true end, Rows)).
