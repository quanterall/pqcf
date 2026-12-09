%% Differential forms in components (plan "brane theory and M-theory", BR1): p-forms on a metric's coordinates, the
%% wedge product, the exterior derivative, raised components, the Hodge star and the contractions that supergravity's
%% field equations need. Exact, over pq_radfun (rational functions with radicals).
%%
%% A p-form is #{[I1, .., Ip] => C}, I1 < .. < Ip the coordinates' positions (from 1), C a pq_radfun element: the form
%% sum C dx^I1 ^ .. ^ dx^Ip. Components with the same indices in another order are the stored one times the sign of
%% the permutation. The geometry is pq_geometry:tensors/3's map (metric, inverse, variables), which must be computed
%% first in the same process.
%%
%% Conventions: (d w)_(a0..ap) = sum_k (-1)^k d_(ak) w_(a0..^ak..ap); epsilon_(1..n) = +sqrt|g|;
%% (*w)_(b1..b(n-p)) = (1/p!) epsilon_(a1..ap b1..b(n-p)) w^(a1..ap), so ** = (-1)^(p(n-p)) s with s the sign of
%% det g; the volume form is *1.
-module(pq_forms).
-export([from_components/2, to_components/2, add/2, scale/2, wedge/2, d/2, raise/2, hodge/2, volume/1,
         contract/3, square/2, is_zero/1, sqrt_det/1]).

%% #{[Index] => expression} (any order of the indices; repeated indices give 0) -> a form
from_components(Comps, T) ->
    Vars = maps:get(vars, T),
    lists:foldl(fun({Ix, E}, Acc) ->
                        {ok, C} = pq_symbolic:canonicalise(E),
                        add(Acc, single(Ix, pq_radfun:from_ast(C, Vars)))
                end, #{}, maps:to_list(Comps)).

%% the nonzero components as canonical expressions
to_components(F, T) ->
    Vars = maps:get(vars, T),
    maps:map(fun(_, C) -> pq_radfun:to_ast(C, Vars) end, F).

%% C dx^I in sorted order
single(Ix, C) ->
    case sort_sign(Ix) of
        {0, _} -> #{};
        {S, Sorted} -> case pq_radfun:is_zero(C) of
                           true -> #{};
                           false -> #{Sorted => sgn(S, C)}
                       end
    end.

add(A, B) ->
    maps:fold(fun(K, C, Acc) ->
                      S = pq_radfun:add(maps:get(K, Acc, #{}), C),
                      case pq_radfun:is_zero(S) of true -> maps:remove(K, Acc); false -> Acc#{K => S} end
              end, A, B).

%% a form times a pq_radfun element
scale(F, C) -> maps:filter(fun(_, X) -> not pq_radfun:is_zero(X) end, maps:map(fun(_, X) -> pq_radfun:mul(C, X) end, F)).

wedge(A, B) ->
    lists:foldl(fun({{I, Ca}, {J, Cb}}, Acc) -> add(Acc, single(I ++ J, pq_radfun:mul(Ca, Cb))) end,
                #{}, [{X, Y} || X <- maps:to_list(A), Y <- maps:to_list(B)]).

%% d w = sum_I sum_c d_c w_I dx^c ^ dx^I
d(F, T) ->
    #{coords := Coords, pos := Pos} = T,
    N = length(Coords),
    lists:foldl(fun({I, C}, Acc) ->
                        lists:foldl(fun(K, Acc2) ->
                                            Dc = pq_radfun:deriv(C, maps:get(lists:nth(K, Coords), Pos)),
                                            add(Acc2, single([K | I], Dc))
                                    end, Acc, lists:seq(1, N) -- I)
                end, #{}, maps:to_list(F)).

%% the components with every index raised, w^(A), A sorted: sum over the orderings of each stored component and the
%% inverse metric's nonzero entries
raise(F, T) ->
    Gi = maps:get(inverse, T),
    N = maps:get(n, T),
    Row = fun(B) -> [{A, X} || A <- lists:seq(1, N), X <- [maps:get({A, B}, Gi)], not pq_radfun:is_zero(X)] end,
    Rows = maps:from_list([{B, Row(B)} || B <- lists:seq(1, N)]),
    lists:foldl(fun({Bs, C}, Acc) ->
                        % w^(a1..ap) = sum over (b1..bp) of g^(a1 b1) .. g^(ap bp) w_(b1..bp): the b's run over Bs
                        % (w_B with B a permutation of the stored indices carries its sign); A sorted collects
                        % the antisymmetrised sum, so only increasing a1 < .. < ap after sorting is kept with sign
                        lists:foldl(fun(Perm, Acc2) ->
                                            {Sp, _} = sort_sign(Perm),
                                            Choices = [maps:get(B, Rows) || B <- Perm],
                                            lists:foldl(fun(Pairs, Acc3) ->
                                                                As = [A || {A, _} <- Pairs],
                                                                case lists:sort(As) =:= As andalso length(lists:usort(As)) =:= length(As) of
                                                                    true ->
                                                                        Prod = lists:foldl(fun({_, X}, P) -> pq_radfun:mul(P, X) end, sgn(Sp, C), Pairs),
                                                                        add(Acc3, #{As => Prod});
                                                                    false -> Acc3
                                                                end
                                                        end, Acc2, product(Choices))
                                    end, Acc, perms(Bs))
                end, #{}, maps:to_list(F)).

%% sqrt|det g| (det g of a single radical monomial, as for diagonal metrics or block forms that reduce to one)
sqrt_det(T) ->
    case get({?MODULE, sqrt_det}) of
        {T0, V} when T0 =:= map_get(g, T) -> V;
        _ ->
            Det = det(maps:get(g, T), maps:get(n, T)),
            Abs = case catch pq_radfun:pow(Det, {1, 2}) of
                      {radfun, root_of_a_negative_constant} -> pq_radfun:neg(Det);
                      _ -> Det
                  end,
            V = pq_radfun:pow(Abs, {1, 2}),
            put({?MODULE, sqrt_det}, {maps:get(g, T), V}),
            V
    end.

volume(T) -> #{lists:seq(1, maps:get(n, T)) => sqrt_det(T)}.

%% (*w)_B = sqrt|g| sum over the sorted A complementary to B of sign(A B) w^A
hodge(F, T) ->
    N = maps:get(n, T),
    Sg = sqrt_det(T),
    All = lists:seq(1, N),
    lists:foldl(fun({A, C}, Acc) ->
                        B = All -- A,
                        {S, _} = sort_sign(A ++ B),
                        add(Acc, single(B, sgn(S, pq_radfun:mul(Sg, C))))
                end, #{}, maps:to_list(raise(F, T))).

%% (F . F)_(M N) = F_(M A) F_N^(A) summed over all orderings of A, as #{{M, N} => C} for M =< N (symmetric):
%% Y_M^K = (p-1)! sum over sorted A of F_(M A) F^(K A), then lowered, (F . F)_(M N) = Y_M^K g_(K N)
contract(F, Fup, T) ->
    N = maps:get(n, T),
    G = maps:get(g, T),
    P = case maps:keys(F) of [K | _] -> length(K); [] -> 1 end,
    Fact = pq_radfun:const(fact(P - 1), length(maps:get(vars, T))),
    Comp = fun(Form, M, A) -> case sort_sign([M | A]) of
                                  {0, _} -> #{};
                                  {S, Sorted} -> sgn(S, maps:get(Sorted, Form, #{}))
                              end end,
    As = lists:usort([K -- [M] || K <- maps:keys(F), M <- K]),
    Ix = lists:seq(1, N),
    Y = maps:from_list([{{M, K}, lists:foldl(fun(A, Acc) -> pq_radfun:add(Acc, pq_radfun:mul(Comp(F, M, A), Comp(Fup, K, A))) end, #{}, As)}
                        || M <- Ix, K <- Ix]),
    maps:from_list([{{M, Nn}, pq_radfun:mul(Fact, lists:foldl(fun(K, Acc) -> pq_radfun:add(Acc, pq_radfun:mul(maps:get({M, K}, Y), maps:get({K, Nn}, G))) end, #{}, Ix))}
                    || M <- Ix, Nn <- lists:seq(M, N)]).

%% F^2 = F_(A) F^(A) over all orderings: p! times the sum over sorted A
square(F, Fup) ->
    P = case maps:keys(F) of [K | _] -> length(K); [] -> 0 end,
    NV = case maps:values(F) of [C | _] -> nvars(C); [] -> 0 end,
    S = maps:fold(fun(K, C, Acc) -> pq_radfun:add(Acc, pq_radfun:mul(C, maps:get(K, Fup, #{}))) end, #{}, F),
    case NV of 0 -> #{}; _ -> pq_radfun:mul(pq_radfun:const(fact(P), NV), S) end.

is_zero(F) -> map_size(F) =:= 0.

%%% Helpers

nvars(C) -> [{_, {_, D}} | _] = maps:to_list(C), length(hd(maps:keys(D))).

det(G, N) ->
    Rows = [[maps:get({I, J}, G) || J <- lists:seq(1, N)] || I <- lists:seq(1, N)],
    det_rows(Rows).

det_rows([]) -> pq_radfun:const(1, length(get({pq_geometry, vars})));
det_rows(Rows) ->
    Single = fun(R) -> map_size(hd(R)) =:= 1 end,
    case lists:splitwith(fun(R) -> not Single(R) end, Rows) of
        {_, []} ->
            lists:all(fun(R) -> map_size(hd(R)) =:= 0 end, Rows) andalso throw({forms, singular_metric}),
            throw({radfun, division_by_radical_sum});
        {Pre, [Piv | Post]} ->
            Sign = case length(Pre) rem 2 of 0 -> 1; 1 -> -1 end,
            [P | PivRest] = Piv,
            Inv = pq_radfun:inv(P),
            Red = [begin [F | Rest] = R, F2 = pq_radfun:mul(F, Inv),
                         [pq_radfun:sub(X, pq_radfun:mul(F2, Y)) || {X, Y} <- lists:zip(Rest, PivRest)] end
                   || R <- Pre ++ Post],
            sgn(Sign, pq_radfun:mul(P, det_rows(Red)))
    end.

sgn(1, C) -> C;
sgn(-1, C) -> pq_radfun:neg(C).

%% the sign of the permutation that sorts Ix (0 with a repeat) and the sorted list
sort_sign(Ix) ->
    case length(lists:usort(Ix)) =:= length(Ix) of
        false -> {0, []};
        true -> {inversions(Ix, 1), lists:sort(Ix)}
    end.
inversions([], S) -> S;
inversions([X | Rest], S) -> inversions(Rest, S * case length([Y || Y <- Rest, Y < X]) rem 2 of 0 -> 1; 1 -> -1 end).

perms([]) -> [[]];
perms(L) -> [[H | T] || H <- L, T <- perms(L -- [H])].

product([]) -> [[]];
product([Choices | Rest]) -> [[C | T] || C <- Choices, T <- product(Rest)].

fact(0) -> 1;
fact(N) -> N * fact(N - 1).
