%% Neural networks for physics (decision record NN1): fully connected networks on pq_ad, and the forms that put a
%% physical structure in the network or in the loss.
%%
%% A network is a map from new/1. Its parameters are one flat list of floats (init/2), the form pq_optimise takes, so
%% a network is trained by the same optimisers as a circuit. Inside pq_ad:build/1, and in the loss given to loss/3:
%% - apply(Net, X): the output, one row per sample;
%% - derivatives(Y, X): the derivatives of Y (one column) with respect to X, sample by sample; again for the second
%%   derivatives of a physics-informed network;
%% - field(Net, X): for form => hamiltonian and port_hamiltonian, the vector field x' at x = (q, p):
%%     hamiltonian       q' = dH/dp, p' = -dH/dq, H the network (S. Greydanus et al., arXiv:1906.01563)
%%     port_hamiltonian  q' = dH/dp, p' = -dH/dq - r dH/dp, with one trained r >= 0 for each p (a dissipation matrix
%%                       R = diag(0, r) >= 0 in x' = (J - R) dH/dx, as in arXiv:1909.02702, eq. (8))
%%   and for form => plain the output itself, x' = f(x).
-module(pq_nn).
-export([new/1, init/2, n_params/1, apply/2, derivatives/2, field/2, damping/1, mse/2, loss/3, eval/3, vector_field/2, energy/3]).
-export_type([net/0]).

-type activation() :: tanh | sin | sigmoid | softplus | {softplus, number()}.
-type net() :: #{name := term(), sizes := [pos_integer()], activation := activation(),
                 form := plain | hamiltonian | port_hamiltonian}.

%% sizes => [In, Hidden.., Out] (required), activation => tanh, form => plain, name => nn (different names for two
%% networks in one graph)
-spec new(map()) -> {ok, net()} | {error, term()}.
new(Opts) ->
    Net = maps:merge(#{name => nn, activation => tanh, form => plain}, Opts),
    case Net of
        #{sizes := [In, _ | _] = Sizes, activation := A, form := F} when map_size(Net) =:= 4 ->
            Checks = [{sizes, lists:all(fun(S) -> is_integer(S) andalso S > 0 end, Sizes)},
                      {activation, activation(A)},
                      {form, lists:member(F, [plain, hamiltonian, port_hamiltonian])},
                      {phase_space, F =:= plain orelse (In rem 2 =:= 0 andalso lists:last(Sizes) =:= 1)}],
            case [K || {K, false} <- Checks] of [] -> {ok, Net}; [K | _] -> {error, {bad_network, K}} end;
        _ -> {error, {bad_network, options}}
    end.

activation({softplus, G}) -> is_number(G) andalso G > 0;
activation(A) -> lists:member(A, [tanh, sin, sigmoid, softplus]).

%% [{Input name, Rows, Cols}] in the order of the flat parameter list
layout(#{name := N, sizes := Sizes, form := Form}) ->
    Layers = lists:enumerate(lists:zip(lists:droplast(Sizes), tl(Sizes))),
    lists:append([[{{N, w, K}, I, O}, {{N, b, K}, 1, O}] || {K, {I, O}} <- Layers])
        ++ [{{N, r}, 1, hd(Sizes) div 2} || Form =:= port_hamiltonian].

-spec n_params(net()) -> pos_integer().
n_params(Net) -> lists:sum([R * C || {_, R, C} <- layout(Net)]).

%% Glorot's uniform weights, zero biases, damping softplus(0) = log 2; the same for the same seed
-spec init(net(), integer()) -> [float()].
init(Net, Seed) ->
    {L, _} = lists:mapfoldl(
        fun({{_, w, _}, R, C}, S) ->
                Lim = math:sqrt(6 / (R + C)),
                lists:mapfoldl(fun(_, S1) -> {U, S2} = rand:uniform_s(S1), {Lim * (2 * U - 1), S2} end, S, lists:seq(1, R * C));
           ({_, R, C}, S) -> {lists:duplicate(R * C, 0.0), S}
        end, rand:seed_s(exsss, Seed), layout(Net)),
    lists:append(L).

%%% In a graph

-spec apply(net(), pq_ad:var()) -> pq_ad:var().
apply(#{name := N, sizes := Sizes, activation := Act}, X) ->
    Last = length(Sizes) - 1,
    lists:foldl(fun({K, {I, O}}, {ad, _, _, Rows, _} = A) ->
                        Z = pq_ad:add(pq_ad:matmul(A, pq_ad:input({N, w, K}, I, O)), pq_ad:tile_rows(pq_ad:input({N, b, K}, 1, O), Rows)),
                        case K of Last -> Z; _ -> act(Act, Z) end
                end, X, lists:enumerate(lists:zip(lists:droplast(Sizes), tl(Sizes)))).

act({softplus, G}, Z) -> pq_ad:scale(1 / G, pq_ad:softplus(pq_ad:scale(G, Z)));
act(F, Z) -> pq_ad:F(Z).

-spec derivatives(pq_ad:var(), pq_ad:var()) -> pq_ad:var().
derivatives({ad, _, _, _, 1} = Y, X) -> [D] = pq_ad:grad(Y, [X]), D.

-spec field(net(), pq_ad:var()) -> pq_ad:var().
field(#{form := plain} = Net, X) -> pq_nn:apply(Net, X);
field(#{form := Form} = Net, {ad, _, _, Rows, C} = X) ->
    N = C div 2,
    D = derivatives(pq_nn:apply(Net, X), X),
    Dq = pq_ad:cols(D, 0, N), Dp = pq_ad:cols(D, N, N),
    Pdot = case Form of
               hamiltonian -> pq_ad:scale(-1, Dq);
               port_hamiltonian -> pq_ad:scale(-1, pq_ad:add(Dq, pq_ad:mul(pq_ad:tile_rows(damping(Net), Rows), Dp)))
           end,
    pq_ad:hcat([Dp, Pdot]).

%% the trained r of a port-Hamiltonian network, 1 x n
-spec damping(net()) -> pq_ad:var().
damping(#{form := port_hamiltonian, name := N, sizes := [C | _]}) -> pq_ad:softplus(pq_ad:input({N, r}, 1, C div 2)).

%% the mean of the squares of A - B over all entries
-spec mse(pq_ad:var(), pq_ad:var()) -> pq_ad:var().
mse(A, B) -> pq_ad:mean(pq_ad:square(pq_ad:sub(A, B))).

%%% Outside a graph

%% loss(Nets, Fun, Data) -> fun(Theta) -> {ok, Loss, Gradient} | {error, _}, for pq_optimise. Data: #{Name => rmat};
%% Fun(#{Name => variable}) makes the loss (1 x 1). Several networks: Theta is their parameters one after another.
-spec loss(net() | [net()], fun((#{term() => pq_ad:var()}) -> pq_ad:var()), #{term() => pq_ad:rmat()}) -> pq_optimise:loss_grad().
loss(Net, Fun, Data) when is_map(Net) -> loss([Net], Fun, Data);
loss(Nets, Fun, Data) ->
    Layout = lists:append([layout(N) || N <- Nets]),
    Prog = pq_ad:build(fun() ->
                               {ad, _, _, 1, 1} = L = Fun(maps:map(fun(K, {rmat, R, C, _}) -> pq_ad:input({data, K}, R, C) end, Data)),
                               [L | pq_ad:grad(L, [pq_ad:input(N, R, C) || {N, R, C} <- Layout])]
                       end),
    Fixed = maps:from_list([{{data, K}, M} || K := M <- Data]),
    fun(Theta) ->
            case pq_ad:eval(Prog, bind(Layout, Theta, Fixed)) of
                {ok, [{rmat, 1, 1, <<L:64/float-little>>} | Gs]} ->
                    {ok, L, [X || {rmat, _, _, B} <- Gs, <<X:64/float-little>> <= B]};
                {error, _} = E -> E
            end
    end.

bind([], [], Acc) -> Acc;
bind([{N, R, C} | T], Theta, Acc) ->
    {A, Rest} = lists:split(R * C, Theta),
    bind(T, Rest, Acc#{N => {rmat, R, C, << <<X:64/float-little>> || X <- A >>}}).

%% eval(Net, Theta, X): the network's output at the rows of X
-spec eval(net(), [float()], [[number()]]) -> {ok, [[float()]]} | {error, term()}.
eval(Net, Theta, Xs) -> run(Net, Theta, Xs, fun(X) -> pq_nn:apply(Net, X) end).

run(Net, Theta, Xs, F) ->
    {rmat, R, C, _} = X = pq_ad:rmat(Xs),
    Prog = pq_ad:build(fun() -> [F(pq_ad:input(x, R, C))] end),
    case pq_ad:eval(Prog, bind(layout(Net), Theta, #{x => X})) of
        {ok, [Y]} -> {ok, pq_ad:to_lists(Y)};
        E -> E
    end.

%% the energy H of a Hamiltonian or port-Hamiltonian network at one state (its constant is arbitrary)
-spec energy(net(), [float()], [number()]) -> {ok, float()} | {error, term()}.
energy(#{form := F} = Net, Theta, X) when F =/= plain ->
    case eval(Net, Theta, [X]) of {ok, [[H]]} -> {ok, H}; E -> E end.

%% the trained field as F(T, Y) for pq_integrators
-spec vector_field(net(), [float()]) -> fun((number(), [number()]) -> [float()]).
vector_field(#{sizes := [C | _]} = Net, Theta) ->
    Prog = pq_ad:build(fun() -> [field(Net, pq_ad:input(x, 1, C))] end),
    Used = [N || {N, _, _} <- pq_ad:inputs(Prog)],
    Bound = maps:with(Used, bind(layout(Net), Theta, #{})),
    fun(_, Y) ->
            {ok, [D]} = pq_ad:eval(Prog, Bound#{x => pq_ad:rmat([Y])}),
            hd(pq_ad:to_lists(D))
    end.
