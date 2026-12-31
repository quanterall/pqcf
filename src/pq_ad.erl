%% Reverse-mode automatic differentiation on graphs of real matrices (decision record NN1).
%%
%% build(Fun) runs Fun, which makes variables with the operations below and returns the output variables, and gives a
%% program for eval/2,3. grad(Y, Xs) adds the derivatives of the sum of Y's entries to the same graph, as ordinary
%% variables, so they can be used in further operations and differentiated again: a loss may contain dH/dx (Hamiltonian
%% networks) or u'' (physics-informed networks). A batch is one row per sample; when row i of Y depends on row i of X
%% only, grad(Y, [X]) has the derivatives sample by sample.
%%
%% Matrices are {rmat, Rows, Cols, Binary}: float64, little endian, row by row. eval runs the program in Rust
%% (pq_nif:ad_eval/3); with device => erlang, or without the NIF, in Erlang (slow; the reference in the tests).
-module(pq_ad).
-export([build/1, grad/2, eval/2, eval/3, count/1, inputs/1]).
-export([input/3, const/3, add/2, sub/2, mul/2, scale/2, matmul/2, transpose/1, tanh/1, exp/1, log/1, sin/1, cos/1,
         sigmoid/1, softplus/1, recip/1, square/1, sum_rows/1, tile_rows/2, sum_cols/1, tile_cols/2, sum/1, mean/1,
         cols/3, pad_cols/3, hcat/1]).
-export([rmat/1, to_lists/1]).
-export_type([var/0, program/0, rmat/0]).

-type var() :: {ad, reference(), non_neg_integer(), pos_integer(), pos_integer()}.
-type rmat() :: {rmat, pos_integer(), pos_integer(), binary()}.
-type program() :: #{ops := [tuple()], inputs := [{term(), pos_integer(), pos_integer()}], outputs := [non_neg_integer()]}.

-define(KEY, '$pq_ad_graph').

%%% The graph under construction: in the process dictionary during build/1 only

-spec build(fun(() -> [var()])) -> program().
build(Fun) ->
    Old = put(?KEY, #{ref => make_ref(), next => 0, nodes => #{}, memo => #{}}),
    try
        Outs = [id(V) || V <- Fun()],
        compile(Outs, maps:get(nodes, get(?KEY)))
    after
        case Old of undefined -> erase(?KEY); _ -> put(?KEY, Old) end
    end.

graph() ->
    case get(?KEY) of undefined -> error({pq_ad, outside_build}); G -> G end.

%% the same operation on the same arguments is one node
node(Op, Args, P, R, C) ->
    #{ref := Ref, next := N, nodes := Ns, memo := Memo} = G = graph(),
    Key = {Op, Args, P, R, C},
    case Memo of
        #{Key := Id} -> {ad, Ref, Id, R, C};
        _ ->
            put(?KEY, G#{next := N + 1, nodes := Ns#{N => Key}, memo := Memo#{Key => N}}),
            {ad, Ref, N, R, C}
    end.

id({ad, Ref, Id, _, _}) ->
    case graph() of #{ref := Ref} -> Id; _ -> error({pq_ad, variable_of_another_graph}) end.

%% the nodes the outputs need, renumbered in order
compile(Outs, Ns) ->
    Need = lists:sort(maps:keys(reach(Outs, Ns, #{}))),
    New = maps:from_list([{Id, K} || {K, Id} <- lists:enumerate(0, Need)]),
    {Ops, Ins} = lists:mapfoldl(
        fun(Id, Acc) ->
                {Op, Args, P, R, C} = maps:get(Id, Ns),
                {A, B} = case [maps:get(X, New) || X <- Args] of [] -> {0, 0}; [X] -> {X, 0}; [X, Y] -> {X, Y} end,
                case Op of
                    input -> {{input, length(Acc), 0, 0.0, R, C}, [{P, R, C} | Acc]};
                    _ when is_float(P) -> {{Op, A, B, P, R, C}, Acc};
                    _ -> {{Op, A, P + B, 0.0, R, C}, Acc}        % slices have one argument and an offset
                end
        end, [], Need),
    #{ops => Ops, inputs => lists:reverse(Ins), outputs => [maps:get(O, New) || O <- Outs]}.

reach([], _, Seen) -> Seen;
reach([Id | T], Ns, Seen) when is_map_key(Id, Seen) -> reach(T, Ns, Seen);
reach([Id | T], Ns, Seen) -> reach(element(2, maps:get(Id, Ns)) ++ T, Ns, Seen#{Id => true}).

%% the number of operations of a program
count(#{ops := Ops}) -> length(Ops).
inputs(#{inputs := I}) -> I.

%%% Operations

%% a matrix given at evaluation, by name; the same name is the same variable
-spec input(term(), pos_integer(), pos_integer()) -> var().
input(Name, R, C) when is_integer(R), R > 0, is_integer(C), C > 0 ->
    [error({pq_ad, {input_shape, Name}}) || {input, _, N, R0, C0} <- maps:keys(maps:get(memo, graph())), N =:= Name, {R0, C0} =/= {R, C}],
    node(input, [], Name, R, C).

const(V, R, C) -> node(const, [], float(V), R, C).

add({ad, _, _, R, C} = A, {ad, _, _, R, C} = B) -> node(add, lists:sort([id(A), id(B)]), 0, R, C);
add(A, B) -> shapes(add, A, B).
mul({ad, _, _, R, C} = A, {ad, _, _, R, C} = B) -> node(mul, lists:sort([id(A), id(B)]), 0, R, C);
mul(A, B) -> shapes(mul, A, B).
sub(A, B) -> add(A, scale(-1, B)).
scale(S, {ad, _, _, R, C} = A) -> node(scale, [id(A)], float(S), R, C).
matmul({ad, _, _, R, K} = A, {ad, _, _, K, C} = B) -> node(matmul, [id(A), id(B)], 0, R, C);
matmul(A, B) -> shapes(matmul, A, B).
transpose({ad, _, _, R, C} = A) -> node(transpose, [id(A)], 0, C, R).

-spec shapes(atom(), var(), var()) -> no_return().
shapes(Op, {ad, _, _, R, C}, {ad, _, _, R2, C2}) -> error({pq_ad, {bad_shape, Op, {R, C}, {R2, C2}}}).

unary(Op, {ad, _, _, R, C} = A) -> node(Op, [id(A)], 0, R, C).
tanh(A) -> unary(tanh, A).
exp(A) -> unary(exp, A).
log(A) -> unary(log, A).
sin(A) -> unary(sin, A).
cos(A) -> unary(cos, A).
sigmoid(A) -> unary(sigmoid, A).
softplus(A) -> unary(softplus, A).
recip(A) -> unary(recip, A).
square(A) -> mul(A, A).

%% R x C -> 1 x C, and back
sum_rows({ad, _, _, _, C} = A) -> node(sum_rows, [id(A)], 0, 1, C).
tile_rows({ad, _, _, 1, C} = A, R) -> node(tile_rows, [id(A)], 0, R, C).
sum_cols(A) -> transpose(sum_rows(transpose(A))).
tile_cols(A, C) -> transpose(tile_rows(transpose(A), C)).
sum(A) -> sum_cols(sum_rows(A)).
mean({ad, _, _, R, C} = A) -> scale(1 / (R * C), sum(A)).

%% N columns from From (0-based); and A as columns From.. of a matrix of zeros with Total columns
cols({ad, _, _, _, C} = A, 0, C) -> A;
cols({ad, _, _, R, C} = A, From, N) when From >= 0, N > 0, From + N =< C -> node(cols, [id(A)], From, R, N).
pad_cols({ad, _, _, _, C} = A, 0, C) -> A;
pad_cols({ad, _, _, R, C} = A, From, Total) when From >= 0, From + C =< Total -> node(pad_cols, [id(A)], From, R, Total).
hcat(As) ->
    Total = lists:sum([C || {ad, _, _, _, C} <- As]),
    {Ps, _} = lists:mapfoldl(fun({ad, _, _, _, C} = A, F) -> {pad_cols(A, F, Total), F + C} end, 0, As),
    lists:foldl(fun(A, Acc) -> add(Acc, A) end, hd(Ps), tl(Ps)).

%%% Derivatives

%% d(sum of the entries of Y)/dX for each X (inputs or intermediate variables)
-spec grad(var(), [var()]) -> [var()].
grad({ad, Ref, Yid, R, C} = Y, Xs) ->
    _ = id(Y),
    Xids = [id(X) || X <- Xs],
    Ns = maps:get(nodes, graph()),
    Dep = lists:foldl(fun(Id, S) ->
                              {_, Args, _, _, _} = maps:get(Id, Ns),
                              case lists:member(Id, Xids) orelse lists:any(fun(A) -> is_map_key(A, S) end, Args) of
                                  true -> S#{Id => true};
                                  false -> S
                              end
                      end, #{}, lists:seq(0, Yid)),
    Adj = back(Yid, Ref, Ns, Dep, #{Yid => const(1.0, R, C)}),
    [case Adj of #{I := G} -> G; _ -> const(0.0, Rx, Cx) end || {ad, _, I, Rx, Cx} <- Xs].

back(-1, _, _, _, Adj) -> Adj;
back(Id, Ref, Ns, Dep, Adj) when is_map_key(Id, Adj), is_map_key(Id, Dep) ->
    {Op, Args, P, R, C} = maps:get(Id, Ns),
    Vars = [begin {_, _, _, Ra, Ca} = maps:get(A, Ns), {ad, Ref, A, Ra, Ca} end || A <- Args],
    Gs = vjp(Op, P, Vars, {ad, Ref, Id, R, C}, maps:get(Id, Adj)),
    Adj1 = lists:foldl(fun({{ad, _, A, _, _}, G}, Acc) when is_map_key(A, Dep), is_function(G) ->
                               Gv = G(),
                               maps:update_with(A, fun(Old) -> add(Old, Gv) end, Gv, Acc);
                          (_, Acc) -> Acc
                       end, Adj, lists:zip(Vars, Gs)),
    back(Id - 1, Ref, Ns, Dep, Adj1);
back(Id, Ref, Ns, Dep, Adj) -> back(Id - 1, Ref, Ns, Dep, Adj).

%% the pull-back of G through Y = Op(Vars), one per argument; made only where needed
vjp(_, _, [], _, _) -> [];
vjp(add, _, _, _, G) -> [fun() -> G end, fun() -> G end];
vjp(mul, _, [A, B], _, G) -> [fun() -> mul(G, B) end, fun() -> mul(G, A) end];
vjp(scale, S, _, _, G) -> [fun() -> scale(S, G) end];
vjp(matmul, _, [A, B], _, G) -> [fun() -> matmul(G, transpose(B)) end, fun() -> matmul(transpose(A), G) end];
vjp(transpose, _, _, _, G) -> [fun() -> transpose(G) end];
vjp(tanh, _, _, Y, G) -> [fun() -> sub(G, mul(G, square(Y))) end];
vjp(exp, _, _, Y, G) -> [fun() -> mul(G, Y) end];
vjp(log, _, [A], _, G) -> [fun() -> mul(G, recip(A)) end];
vjp(sin, _, [A], _, G) -> [fun() -> mul(G, cos(A)) end];
vjp(cos, _, [A], _, G) -> [fun() -> scale(-1, mul(G, sin(A))) end];
vjp(sigmoid, _, _, Y, G) -> [fun() -> mul(G, sub(Y, square(Y))) end];
vjp(softplus, _, [A], _, G) -> [fun() -> mul(G, sigmoid(A)) end];
vjp(recip, _, _, Y, G) -> [fun() -> scale(-1, mul(G, square(Y))) end];
vjp(sum_rows, _, [{ad, _, _, R, _}], _, G) -> [fun() -> tile_rows(G, R) end];
vjp(tile_rows, _, _, _, G) -> [fun() -> sum_rows(G) end];
vjp(cols, From, [{ad, _, _, _, C}], _, G) -> [fun() -> pad_cols(G, From, C) end];
vjp(pad_cols, From, [{ad, _, _, _, C}], _, G) -> [fun() -> cols(G, From, C) end].

%%% Evaluation

-spec eval(program(), #{term() => rmat()}) -> {ok, [rmat()]} | {error, term()}.
eval(Prog, Bind) -> eval(Prog, Bind, #{}).

%% Opts: device => cpu (default; Erlang when the NIF is absent) | erlang
-spec eval(program(), #{term() => rmat()}, map()) -> {ok, [rmat()]} | {error, term()}.
eval(#{ops := Ops, inputs := Ins, outputs := Outs} = P, Bind, Opts) ->
    case [N || {N, R, C} <- Ins, not fits(maps:get(N, Bind, none), R, C)] of
        [N | _] -> {error, {bad_shape, #{input => N}}};
        [] ->
            Bins = [element(4, maps:get(N, Bind)) || {N, _, _} <- Ins],
            case maps:get(device, Opts, cpu) of
                erlang -> eval_erl(Ops, Bins, Outs);
                cpu ->
                    try pq_nif:ad_eval([setelement(1, O, code(element(1, O))) || O <- Ops], Bins, Outs) of
                        {ok, Rs} -> {ok, [{rmat, R, C, B} || {R, C, B} <- Rs]};
                        {error, _} = E -> E
                    catch error:nif_not_loaded -> eval(P, Bind, Opts#{device => erlang})
                    end
            end
    end.

fits({rmat, R, C, B}, R, C) when byte_size(B) =:= 8 * R * C -> true;
fits(_, _, _) -> false.

%% the numbering of native/pq_nif/src/ad.rs
code(input) -> 0; code(const) -> 1; code(add) -> 2; code(mul) -> 3; code(scale) -> 4; code(matmul) -> 5;
code(transpose) -> 6; code(tanh) -> 7; code(exp) -> 8; code(log) -> 9; code(sin) -> 10; code(cos) -> 11;
code(sigmoid) -> 12; code(softplus) -> 13; code(recip) -> 14; code(sum_rows) -> 15; code(tile_rows) -> 16;
code(cols) -> 17; code(pad_cols) -> 18.

eval_erl(Ops, Bins, Outs) ->
    In = list_to_tuple(Bins),
    try
        Vals = lists:foldl(fun({K, Op}, V) -> V#{K => op(Op, V, In)} end, #{}, lists:enumerate(0, Ops)),
        {ok, [rmat(maps:get(O, Vals)) || O <- Outs]}
    catch
        error:badarith -> {error, {non_finite, ad}};
        error:function_clause -> {error, {non_finite, ad}}        % a NaN or infinity among the inputs
    end.

%% values as lists of rows
op({input, K, _, _, _, C}, _, In) -> rows(floats(element(K + 1, In)), C);
op({const, _, _, F, R, C}, _, _) -> lists:duplicate(R, lists:duplicate(C, F));
op({add, A, B, _, _, _}, V, _) -> zip(fun(X, Y) -> X + Y end, maps:get(A, V), maps:get(B, V));
op({mul, A, B, _, _, _}, V, _) -> zip(fun(X, Y) -> X * Y end, maps:get(A, V), maps:get(B, V));
op({scale, A, _, S, _, _}, V, _) -> map(fun(X) -> S * X end, maps:get(A, V));
op({matmul, A, B, _, _, _}, V, _) ->
    Bt = turn(maps:get(B, V)),
    [[dot(Row, Col) || Col <- Bt] || Row <- maps:get(A, V)];
op({transpose, A, _, _, _, _}, V, _) -> turn(maps:get(A, V));
op({tanh, A, _, _, _, _}, V, _) -> map(fun math:tanh/1, maps:get(A, V));
op({exp, A, _, _, _, _}, V, _) -> map(fun math:exp/1, maps:get(A, V));
op({log, A, _, _, _, _}, V, _) -> map(fun math:log/1, maps:get(A, V));
op({sin, A, _, _, _, _}, V, _) -> map(fun math:sin/1, maps:get(A, V));
op({cos, A, _, _, _, _}, V, _) -> map(fun math:cos/1, maps:get(A, V));
op({sigmoid, A, _, _, _, _}, V, _) -> map(fun sigm/1, maps:get(A, V));
op({softplus, A, _, _, _, _}, V, _) -> map(fun(X) -> max(X, 0.0) + log1p(math:exp(-abs(X))) end, maps:get(A, V));
op({recip, A, _, _, _, _}, V, _) -> map(fun(X) -> 1 / X end, maps:get(A, V));
op({sum_rows, A, _, _, _, _}, V, _) -> [[lists:sum(Col) || Col <- turn(maps:get(A, V))]];
op({tile_rows, A, _, _, R, _}, V, _) -> lists:duplicate(R, hd(maps:get(A, V)));
op({cols, A, From, _, _, C}, V, _) -> [lists:sublist(Row, From + 1, C) || Row <- maps:get(A, V)];
op({pad_cols, A, From, _, _, C}, V, _) ->
    [lists:duplicate(From, 0.0) ++ Row ++ lists:duplicate(C - From - length(Row), 0.0) || Row <- maps:get(A, V)].

log1p(X) -> case 1 + X of 1.0 -> X; U -> math:log(U) * X / (U - 1) end.
sigm(X) when X >= 0 -> 1 / (1 + math:exp(-X));
sigm(X) -> E = math:exp(X), E / (1 + E).
map(F, M) -> [[F(X) || X <- Row] || Row <- M].
zip(F, A, B) -> lists:zipwith(fun(Ra, Rb) -> lists:zipwith(F, Ra, Rb) end, A, B).
dot(A, B) -> lists:sum(lists:zipwith(fun(X, Y) -> X * Y end, A, B)).
turn([[] | _]) -> [];
turn(M) -> [[hd(R) || R <- M] | turn([tl(R) || R <- M])].
rows([], _) -> [];
rows(L, C) -> {A, B} = lists:split(C, L), [A | rows(B, C)].
floats(<<>>) -> [];
floats(<<X:64/float-little, T/binary>>) -> [X | floats(T)].

%% a matrix from its rows, and back
-spec rmat([[number()]]) -> rmat().
rmat([Row | _] = Rows) ->
    C = length(Row),
    true = lists:all(fun(R) -> length(R) =:= C end, Rows),
    {rmat, length(Rows), C, << <<X:64/float-little>> || R <- Rows, X <- R >>}.
-spec to_lists(rmat()) -> [[float()]].
to_lists({rmat, _, C, B}) -> rows(floats(B), C).
