%% Minimum-weight decoding with a proof of optimality (decision record Q6), in integers.
%%
%% A decoding graph has the detectors 0 .. N - 1 and the boundary N as vertices; an edge is an error that flips the detectors at its
%% ends, with an integer weight and the observables it flips. For a syndrome (the detectors that fired) a correction is a set of edges
%% that meets every fired detector an odd number of times and every other an even number; the boundary is free.
%%
%% `correct/2` gives a correction of the least weight and a packing of odd cuts: sets S of detectors with an odd number of fired ones,
%% each with a number y > 0, such that for every edge the y of the sets it leaves sum up to at most twice its weight. Every correction
%% leaves every such S at least once, so twice its weight is at least the sum of all y; PQCF's packing sums up to exactly twice the
%% weight of its correction, so nothing lighter exists. `check/3` verifies this without knowing how it was found, and
%% `pq_lean:decoding/3` has Lean prove it.
%%
%% Method: the fired detectors (and the boundary, if their number is odd) are matched in pairs at the least total distance by Edmonds'
%% algorithm on the complete graph of their distances. All unmatched vertices grow at once, so the dual variables, doubled, stay
%% integers; from zero, and with distances that obey the triangle inequality, none becomes negative. The dual variable of a vertex or
%% a blossom is then a moat around it in the decoding graph, and the moats' levels are the cuts.
-module(pq_matching).
-export([graph/2, from_dem/2, correct/2, check/3, syndrome/2, weight/2, flips/2]).
-export_type([graph/0, correction/0]).

-type vertex() :: non_neg_integer().
-type graph() :: #{detectors := pos_integer(), edges := tuple(), adj := tuple(), dist := tuple(), via := tuple()}.
-type correction() :: #{edges := [non_neg_integer()], weight := non_neg_integer(), flips := non_neg_integer(),
                        cuts := [{pos_integer(), [vertex()]}]}.

-define(INF, infinity).

%%% Graphs

%% N detectors and edges {U, V, Weight, Observables}: V is a detector or `boundary`, Weight a non-negative integer, Observables a
%% bit mask. The distances of all pairs of vertices are computed here, once per graph
-spec graph(pos_integer(), [{vertex(), vertex() | boundary, non_neg_integer(), non_neg_integer()}]) -> graph().
graph(N, Edges0) ->
    Edges = [case V of boundary -> {U, N, W, O}; _ -> {U, V, W, O} end || {U, V, W, O} <- Edges0],
    lists:all(fun({U, V, W, O}) -> U >= 0 andalso U < N andalso V >= 0 andalso V =< N andalso U =/= V andalso is_integer(W) andalso W >= 0 andalso O >= 0 end, Edges)
        orelse error({pq_matching, edges}),
    Adj = lists:foldl(fun({I, {U, V, W, _}}, A) ->
                              setelement(V + 1, setelement(U + 1, A, [{V, W, I} | element(U + 1, A)]), [{U, W, I} | element(V + 1, A)])
                      end, erlang:make_tuple(N + 1, []), lists:zip(lists:seq(0, length(Edges) - 1), Edges)),
    Ds = [dijkstra(S, N, Adj) || S <- lists:seq(0, N)],
    #{detectors => N, edges => list_to_tuple(Edges), adj => Adj, dist => list_to_tuple([D || {D, _} <- Ds]), via => list_to_tuple([V || {_, V} <- Ds])}.

%% Stim's detector error model with decomposed errors ("error(p) D1 D2 ^ D3 L0", flattened). Each part of an error is an edge;
%% edges with the same detectors and observables are combined to the probability of an odd number of them. The weight is
%% round(Unit * log((1 - p)/p)): the correction is of the least weight for these integers
-spec from_dem(binary() | string(), pos_integer()) -> graph().
from_dem(Text, Unit) ->
    Lines = [string:trim(hd(binary:split(L, <<"#">>))) || L <- binary:split(iolist_to_binary([Text]), <<"\n">>, [global])],
    {N, M} = lists:foldl(fun(L, Acc) -> dem_line(L, Acc) end, {0, #{}}, Lines),
    graph(N, [begin P < 0.5 orelse error({pq_matching, {probability, P}}), {U, V, round(Unit * math:log((1 - P) / P)), O} end || {{U, V, O}, P} <- lists:sort(maps:to_list(M)), P > 0]).

dem_line(<<"error(", R/binary>>, {N, M}) ->
    [P0, Targets] = binary:split(R, <<")">>), P = number(P0),
    Parts = [string:lexemes(X, " ") || X <- binary:split(Targets, <<"^">>, [global])],
    lists:foldl(fun(Ts, {N1, M1}) ->
                        Ds = lists:sort([binary_to_integer(D) || <<"D", D/binary>> <- Ts]), O = lists:foldl(fun(B, A) -> A bxor (1 bsl B) end, 0, [binary_to_integer(L) || <<"L", L/binary>> <- Ts]),
                        N2 = lists:max([N1 | [D + 1 || D <- Ds]]),
                        case Ds of
                            [] -> {N2, M1};
                            [U] -> {N2, odd({U, boundary, O}, P, M1)};
                            [U, V] -> {N2, odd({U, V, O}, P, M1)};
                            _ -> error({pq_matching, {not_decomposed, Ds}})
                        end
                end, {N, M}, Parts);
dem_line(<<"detector", R/binary>>, {N, M}) ->
    {lists:max([N | [binary_to_integer(D) + 1 || <<"D", D/binary>> <- string:lexemes(R, " ")]]), M};
dem_line(<<"logical_observable", _/binary>>, Acc) -> Acc;
dem_line(<<>>, Acc) -> Acc;
dem_line(L, _) -> error({pq_matching, {line, L}}).

odd(K, P, M) -> maps:update_with(K, fun(Q) -> P * (1 - Q) + Q * (1 - P) end, P, M).

number(B) ->
    try binary_to_float(B) catch error:badarg ->
        case binary:split(B, [<<"e">>, <<"E">>]) of
            [A, X] -> binary_to_integer(A) * math:pow(10, binary_to_integer(X));
            [A] -> float(binary_to_integer(A))
        end
    end.

%% distances from S, and for each vertex the edge it is reached by
dijkstra(S, N, Adj) -> dijkstra(gb_sets:singleton({0, S, none}), Adj, erlang:make_tuple(N + 1, ?INF), erlang:make_tuple(N + 1, none)).

dijkstra(Q, Adj, Dist, Via) ->
    case gb_sets:is_empty(Q) of
        true -> {Dist, Via};
        false ->
            {{D, X, E}, Q1} = gb_sets:take_smallest(Q),
            case element(X + 1, Dist) of
                ?INF -> dijkstra(lists:foldl(fun({Y, W, I}, A) -> case element(Y + 1, Dist) of ?INF -> gb_sets:add_element({D + W, Y, I}, A); _ -> A end end, Q1, element(X + 1, Adj)),
                                 Adj, setelement(X + 1, Dist, D), setelement(X + 1, Via, E));
                _ -> dijkstra(Q1, Adj, Dist, Via)
            end
    end.

dist(#{dist := D}, U, V) -> element(V + 1, element(U + 1, D)).

%%% Corrections

%% the detectors a set of edges flips; its weight; the observables it flips
-spec syndrome(graph(), [non_neg_integer()]) -> [vertex()].
syndrome(#{edges := Es, detectors := N}, Is) ->
    [X || {X, K} <- lists:sort(maps:to_list(lists:foldl(fun(I, M) -> {U, V, _, _} = element(I + 1, Es), count(U, count(V, M)) end, #{}, Is))), K rem 2 =:= 1, X < N].
count(X, M) -> maps:update_with(X, fun(K) -> K + 1 end, 1, M).

-spec weight(graph(), [non_neg_integer()]) -> non_neg_integer().
weight(#{edges := Es}, Is) -> lists:sum([element(3, element(I + 1, Es)) || I <- Is]).

-spec flips(graph(), [non_neg_integer()]) -> non_neg_integer().
flips(#{edges := Es}, Is) -> lists:foldl(fun(I, A) -> A bxor element(4, element(I + 1, Es)) end, 0, Is).

-spec correct(graph(), [vertex()]) -> correction().
correct(#{detectors := N} = G, Fired0) ->
    Fired = lists:usort(Fired0),
    lists:all(fun(V) -> is_integer(V) andalso V >= 0 andalso V < N end, Fired) orelse error({pq_matching, {syndrome, Fired0}}),
    T = case length(Fired) rem 2 of 0 -> Fired; 1 -> Fired ++ [N] end,
    {Pairs, Duals} = match(G, T),
    Edges = lists:foldl(fun({U, V}, S) -> lists:foldl(fun toggle/2, S, path(G, U, V)) end, #{}, Pairs), Is = lists:sort(maps:keys(Edges)),
    #{edges => Is, weight => weight(G, Is), flips => flips(G, Is), cuts => cuts(G, Duals)}.

toggle(E, S) -> case S of #{E := _} -> maps:remove(E, S); _ -> S#{E => 1} end.

path(_, U, U) -> [];
path(#{edges := Es, via := Via} = G, U, V) ->
    E = element(V + 1, element(U + 1, Via)), {A, B, _, _} = element(E + 1, Es),
    [E | path(G, U, if A =:= V -> B; true -> A end)].

%% ok when the edges have this syndrome, weight and observables, and the cuts prove that no correction is lighter
-spec check(graph(), [vertex()], correction()) -> ok | {error, term()}.
check(#{detectors := N, edges := Es} = G, Fired, #{edges := Is, weight := W, flips := F, cuts := Cuts}) ->
    T = maps:from_list([{V, 1} || V <- Fired]), Sets = [{Y, maps:from_list([{V, 1} || V <- S]), S} || {Y, S} <- Cuts],
    Tests = [{syndrome, syndrome(G, Is) =:= lists:usort(Fired)}, {weight, weight(G, Is) =:= W}, {flips, flips(G, Is) =:= F},
             {cuts, lists:all(fun({Y, M, S}) -> Y > 0 andalso map_size(M) =:= length(S) andalso lists:all(fun(V) -> V >= 0 andalso V < N end, S)
                                                    andalso length([V || V <- S, is_map_key(V, T)]) rem 2 =:= 1 end, Sets)},
             {packing, lists:all(fun({U, V, We, _}) -> lists:sum([Y || {Y, M, _} <- Sets, is_map_key(U, M) =/= is_map_key(V, M)]) =< 2 * We end, tuple_to_list(Es))},
             {optimal, lists:sum([Y || {Y, _} <- Cuts]) =:= 2 * W}],
    case [K || {K, false} <- Tests] of [] -> ok; Bad -> {error, Bad} end.

%%% The cuts: the levels of the moat around each vertex or blossom

cuts(#{detectors := N} = G, Duals) ->
    All = lists:seq(0, N),
    lists:append([begin
                      % the doubled distance of x from the inner moats' rim; the moat is where it is below y
                      F = [{lists:min([2 * dist(G, V, X) - In || {V, In} <- Vs, dist(G, V, X) =/= ?INF] ++ [?INF]), X} || X <- All],
                      Levels = lists:usort([0, Y | [D || {D, _} <- F, D > 0, D < Y]]),
                      [{B - A, side(N, [X || {D, X} <- F, D =< A], All)} || {A, B} <- lists:zip(lists:droplast(Levels), tl(Levels))]
                  end || {Y, Vs} <- Duals, Y > 0]).

%% the side of the cut without the boundary
side(N, S, All) -> case lists:member(N, S) of true -> All -- S; false -> S end.

%%% Edmonds' algorithm. Sets are vertices or blossoms {b, Id}; a blossom has an odd cycle of sets as children, each with the edge {u, v} to
%%% the next one. The state: top, the outermost sets with their label (s: grows, t: shrinks, f: rests), the edge to the parent in the
%%% tree and the edge they are matched by, both as {own vertex, other vertex}; of, each vertex's outermost set; y, each set's doubled dual variable;
%%% sum, the sum of y over the sets around each vertex.

match(_, []) -> {[], []};
match(G, T) ->
    St = #{g => G, ts => T, top => maps:from_list([{V, #{label => s, up => none, mate => none, vs => [V]}} || V <- T]), kids => #{}, next => 0,
           of_ => maps:from_list([{V, V} || V <- T]), y => maps:from_list([{V, 0} || V <- T]), sum => maps:from_list([{V, 0} || V <- T])},
    #{y := Y} = End = grow(St),
    {Pairs, Sets} = finish(End), {lists:usort([{min(U, V), max(U, V)} || {U, V} <- Pairs]), [{maps:get(S, Y), Vs} || {S, Vs} <- Sets]}.

grow(#{top := Top} = St) ->
    case lists:any(fun(#{mate := M}) -> M =:= none end, maps:values(Top)) of
        false -> St;
        true -> {_, Step} = {D, _} = step(St), act(Step, raise(D, St))
    end.

%% the smallest change of the dual variables that makes an edge tight or a shrinking blossom empty; edges first
step(#{g := G, ts := Ts, top := Top, of_ := Of, sum := Sum, y := Y}) ->
    Vs = [{V, S, L, maps:get(V, Sum)} || V <- Ts, S <- [maps:get(V, Of)], #{label := L} <- [maps:get(S, Top)]],
    Growing = [X || {_, _, s, _} = X <- Vs],
    E = lists:foldl(fun({U, Su, _, Yu}, A) ->
                            lists:foldl(fun({_, _, t, _}, B) -> B;
                                           ({_, Sv, _, _}, B) when Sv =:= Su -> B;
                                           ({V, _, L, Yv}, {D0, _} = B) ->
                                                case dist(G, U, V) of
                                                    ?INF -> B;
                                                    Duv -> Slack = 2 * Duv - Yu - Yv, D = case L of s -> Slack div 2; f -> Slack end,
                                                           if D < D0 -> {D, {edge, L, U, V}}; true -> B end
                                                end
                                        end, A, Vs)
                    end, {?INF, none}, Growing),
    {D, _} = R = maps:fold(fun({b, _} = S, #{label := t}, {D0, _} = A) -> case maps:get(S, Y) of Ys when Ys < D0 -> {Ys, {expand, S}}; _ -> A end;
                              (_, _, A) -> A
                           end, E, Top),
    D =/= ?INF orelse error({pq_matching, no_correction}),
    R.

raise(0, St) -> St;
raise(D, #{top := Top, y := Y, sum := Sum} = St) ->
    {Y1, Sum1} = maps:fold(fun(_, #{label := f}, A) -> A;
                              (S, #{label := L, vs := Vs}, {A, B}) ->
                                   C = case L of s -> D; t -> -D end, Ys = maps:get(S, A) + C, Ys >= 0 orelse error({pq_matching, negative_dual}),
                                   {A#{S := Ys}, lists:foldl(fun(V, M) -> maps:update_with(V, fun(Q) -> Q + C end, M) end, B, Vs)}
                           end, {Y, Sum}, Top),
    St#{y := Y1, sum := Sum1}.

act({edge, f, U, V}, #{top := Top, of_ := Of} = St) ->
    #{V := Sv} = Of, #{Sv := #{mate := {A, B}} = Tv} = Top, #{B := Sb} = Of, #{Sb := Tb} = Top,
    grow(St#{top := Top#{Sv := Tv#{label := t, up := {V, U}}, Sb := Tb#{label := s, up := {B, A}}}});
act({edge, s, U, V}, St) ->
    Pu = ancestors(U, St), Pv = ancestors(V, St),
    case lists:last(Pu) =:= lists:last(Pv) of
        true -> grow(blossom(U, V, Pu, Pv, St));
        false -> grow(reset(augment(V, U, augment(U, V, St))))
    end;
act({expand, S}, St) -> grow(expand(S, St)).

%% the outermost sets from the one around X to its tree's root
ancestors(X, #{top := Top, of_ := Of} = St) ->
    S = maps:get(X, Of), case maps:get(S, Top) of #{up := none} -> [S]; #{up := {_, P}} -> [S | ancestors(P, St)] end.

%% X's set is matched along {X, Z}; its old partner takes the edge to its parent, and so on to the root
augment(X, Z, #{top := Top, of_ := Of} = St) ->
    S = maps:get(X, Of), #{S := #{mate := Old} = Ts} = Top, St1 = St#{top := Top#{S := Ts#{mate := {X, Z}}}},
    case Old of
        none -> St1;
        {_, B} -> #{B := T} = Of, #{T := #{up := {C, D}} = Tt} = Top, #{top := Top1} = St1,
                  augment(D, C, St1#{top := Top1#{T := Tt#{mate := {C, D}}}})
    end.

%% after an augmentation the trees are dissolved: unmatched sets are the roots
reset(#{top := Top} = St) -> St#{top := maps:map(fun(_, #{mate := none} = X) -> X#{label := s, up := none}; (_, X) -> X#{label := f, up := none} end, Top)}.

%% the cycle: from the common ancestor down to U's set, across {U, V}, and up from V's set
blossom(U, V, Pu, Pv, #{top := Top, of_ := Of, kids := Kids, next := Id, y := Y} = St) ->
    [Lca | _] = [S || S <- Pu, lists:member(S, Pv)],
    Up = fun(S) -> #{S := #{up := E}} = Top, E end, Before = fun(P) -> lists:takewhile(fun(S) -> S =/= Lca end, P) end, Rev = fun({A, B}) -> {B, A} end,
    Du = lists:reverse(Before(Pu)), Dv = Before(Pv),
    Cycle = lists:zip([Lca | Du] ++ Dv, [Rev(Up(S)) || S <- Du] ++ [{U, V}] ++ [Up(S) || S <- Dv]),
    B = {b, Id}, Members = [S || {S, _} <- Cycle], Vs = lists:append([maps:get(vs, maps:get(S, Top)) || S <- Members]), #{Lca := #{up := E, mate := M}} = Top,
    St#{top := (maps:without(Members, Top))#{B => #{label => s, up => E, mate => M, vs => Vs}}, of_ := lists:foldl(fun(X, A) -> A#{X := B} end, Of, Vs),
        kids := Kids#{B => [{S, maps:get(vs, maps:get(S, Top)), Ed} || {S, Ed} <- Cycle]}, next := Id + 1, y := Y#{B => 0}}.

%% a shrinking blossom of dual variable 0 is replaced by its children: an even path from the tree's edge to the matched one stays in the
%% tree, the others rest in pairs
expand(B, #{top := Top, of_ := Of, kids := Kids} = St) ->
    #{B := #{up := {X, _} = Up, mate := {Z, _} = Mate}} = Top, #{B := Cycle0} = Kids, In = fun(P) -> fun({_, Vs, _}) -> not lists:member(P, Vs) end end,
    {A1, A2} = lists:splitwith(In(X), Cycle0), Cycle1 = A2 ++ A1, J1 = length(lists:takewhile(In(Z), Cycle1)),
    {Cycle, J} = case J1 rem 2 of 0 -> {Cycle1, J1}; 1 -> {backwards(Cycle1), length(Cycle1) - J1} end,
    Tops = maps:from_list(tree(Cycle, J, Up, Mate) ++ pairs(lists:nthtail(J + 1, Cycle))),
    St#{top := maps:merge(maps:remove(B, Top), Tops), kids := maps:remove(B, Kids), of_ := lists:foldl(fun({S, Vs, _}, A) -> lists:foldl(fun(V, C) -> C#{V := S} end, A, Vs) end, Of, Cycle)}.

backwards([{S, Vs, _} | R] = C) ->
    % the edge from child i + 1 to child i is that from i to i + 1, turned
    Es = [{B, A} || {_, _, {A, B}} <- lists:reverse(C)], [{S1, V1, E} || {{S1, V1}, E} <- lists:zip([{S, Vs} | [{S2, V2} || {S2, V2, _} <- lists:reverse(R)]], Es)].

tree([{S, Vs, _} | _], 0, Up, Mate) -> [{S, #{label => t, up => Up, mate => Mate, vs => Vs}}];
tree([{S, Vs, {A, B}}, {S1, V1, {C, D}} | R], J, Up, Mate) ->
    [{S, #{label => t, up => Up, mate => {A, B}, vs => Vs}}, {S1, #{label => s, up => {B, A}, mate => {B, A}, vs => V1}} | tree(R, J - 2, {D, C}, Mate)].

pairs([]) -> [];
pairs([{S, Vs, {A, B}}, {S1, V1, _} | R]) -> [{S, #{label => f, up => none, mate => {A, B}, vs => Vs}}, {S1, #{label => f, up => none, mate => {B, A}, vs => V1}} | pairs(R)].

%% the matched vertex pairs, and every set with its vertices, each with the sum of the dual variables strictly inside the set
finish(#{top := Top, kids := Kids, y := Y}) ->
    L = [unfold(S, Vs, M, Kids, Y) || {S, #{vs := Vs, mate := M}} <- maps:to_list(Top)], {lists:append([P || {P, _, _} <- L]), lists:append([Q || {_, Q, _} <- L])}.

unfold({b, _} = B, _, {X, _} = Mate, Kids, Y) ->
    {A1, A2} = lists:splitwith(fun({_, Vs, _}) -> not lists:member(X, Vs) end, maps:get(B, Kids)), [{S0, V0, _} | Rest] = A2 ++ A1,
    L = [unfold(S0, V0, Mate, Kids, Y) | [unfold(S, Vs, M, Kids, Y) || {S, #{vs := Vs, mate := M}} <- pairs(Rest)]],
    In = lists:append([I || {_, _, I} <- L]), Yb = maps:get(B, Y),
    {lists:append([P || {P, _, _} <- L]), [{B, In} | lists:append([Q || {_, Q, _} <- L])], [{V, S + Yb} || {V, S} <- In]};
unfold(V, _, Mate, _, Y) -> {[Mate], [{V, [{V, 0}]}], [{V, maps:get(V, Y)}]}.
