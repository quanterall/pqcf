%% What the scripts of this folder share: published numbers "123.4(5)", tables, deviations. Compiled by the scripts themselves.
-module(sanc).
-export([p/1, num/1, table/3, dev/2, dev/3, f/2, e/3, pol/2, timed/1]).

%% "123.45(6)" -> {123.45, 0.06}; without brackets the error is one unit of the last digit
p(T) ->
    [V | R] = string:lexemes(T, "()"), D = case string:split(V, ".") of [_, X] -> length(X); _ -> 0 end,
    {num(V), case R of [N | _] -> list_to_integer(N); _ -> 1 end * math:pow(10, -D)}.
num(T) -> try list_to_float(T) catch error:badarg -> float(list_to_integer(T)) end.

%% (PQCF - published) / combined error
dev(P, V) -> dev(P, V, 0.0).
dev(P, V, D) -> {W, E} = p(P), f((V - W) / math:sqrt(E * E + D * D), 1).

f(V, 0) -> integer_to_list(round(V));
f(V, N) -> io_lib:format("~.*f", [N, float(V)]).
%% a Monte Carlo value with its error in the last digits, at least Min digits after the point
e(V, D, Min) ->
    N = min(Min + 2, max(Min, 1 - floor(math:log10(max(D, 1.0e-12))))), io_lib:format("~.*f(~b)", [N, float(V), max(1, ceil(D * math:pow(10, N)))]).

%% a cross section for the polarisations P1, P2 from those of the helicities
pol(H, {P1, P2}) -> lists:sum([(1 + A * P1) * (1 + B * P2) / 4 * maps:get(K, H) || {K, A, B} <- [{'--', -1, -1}, {'-+', -1, 1}, {'+-', 1, -1}, {'++', 1, 1}]]).

table(Title, Head, Rows) ->
    io:format("~n## ~ts~n~n| ~ts |~n|~ts~n", [Title, lists:join(" | ", Head), [" --- |" || _ <- Head]]),
    [io:format("| ~ts |~n", [lists:join(" | ", R)]) || R <- Rows], ok.

timed(F) -> T = erlang:monotonic_time(millisecond), V = F(), {V, (erlang:monotonic_time(millisecond) - T) / 1000}.
