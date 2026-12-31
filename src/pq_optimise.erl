%% Gradient-based minimisation, the same for circuits and networks (decision record NN1).
%%
%% The function to minimise is LossGrad(Theta) -> {ok, Loss, Gradient} | {error, _}, Theta and Gradient lists of floats:
%% from pq_nn:loss/3, from circuit/4, or written by hand. One step is one evaluation.
%% Methods (g the gradient at the point where the method takes it):
%%   {gradient_descent, Rate}
%%   {heavy_ball, Rate, Beta}         d' = beta d - rate g, q' = q + d'
%%   {nesterov, Rate, Beta}           the same with g at q + beta d
%%   {adam, Rate} | {adam, Rate, B1, B2}   D. P. Kingma, J. Ba, arXiv:1412.6980
%%   {port_hamiltonian, H, B}         q' = w, w' = -g - B w (arXiv:1909.02702, unit inertia) by steps
%%                                    kick, drift, exact damping, drift, kick. From the second step on these are the
%%                                    steps of heavy_ball with beta = exp(-B H), rate = H^2 (1 + beta) / 2.
%% No method is certain to reach a minimum; start from several points.
-module(pq_optimise).
-export([minimise/3, circuit/4]).
-export_type([loss_grad/0]).

-type loss_grad() :: fun(([float()]) -> {ok, float(), [float()]} | {error, term()}).

%% Opts: method (default {adam, 0.01}), steps (1000), target (stop at a loss at or below it), every => K (the history
%% has the loss at each K-th evaluation; default 1, for port_hamiltonian also the energy loss + |w|^2 / 2).
%% The result is the evaluated point with the least loss: #{theta, loss, evaluations, history => [{Evaluation, Loss}]
%% | [{Evaluation, Loss, Energy}], stopped => target | steps}
-spec minimise(loss_grad(), [float()], map()) -> {ok, map()} | {error, term()}.
minimise(F, Theta, Opts) ->
    M = maps:get(method, Opts, {adam, 0.01}),
    case valid(M) of
        true ->
            loop(F, Theta, M, start(M, [0.0 || _ <- Theta]), 1, maps:get(steps, Opts, 1000), maps:get(target, Opts, none),
                 maps:get(every, Opts, 1), none, []);
        false -> {error, {bad_method, M}}
    end.

valid({gradient_descent, R}) -> pos(R);
valid({heavy_ball, R, B}) -> pos(R) andalso unit(B);
valid({nesterov, R, B}) -> pos(R) andalso unit(B);
valid({adam, R}) -> pos(R);
valid({adam, R, B1, B2}) -> pos(R) andalso unit(B1) andalso unit(B2);
valid({port_hamiltonian, H, B}) -> pos(H) andalso is_number(B) andalso B >= 0;
valid(_) -> false.
pos(X) -> is_number(X) andalso X > 0.
unit(X) -> is_number(X) andalso X >= 0 andalso X < 1.

loop(F, Q, M, St, K, Max, Target, Every, Best, Hist) ->
    case F(Q) of
        {ok, L, G} ->
            {Q1, St1, E} = step(M, Q, G, St, K),
            Hist1 = case (K - 1) rem Every of
                        0 when E =:= none -> [{K, L} | Hist];
                        0 -> [{K, L, L + E} | Hist];
                        _ -> Hist
                    end,
            Best1 = case Best of {Lb, _} when Lb =< L -> Best; _ -> {L, Q} end,
            Hit = is_number(Target) andalso L =< Target,
            if Hit -> done(Best1, K, Hist1, target);
               K >= Max -> done(Best1, K, Hist1, steps);
               true -> loop(F, Q1, M, St1, K + 1, Max, Target, Every, Best1, Hist1)
            end;
        {error, Why} -> {error, {Why, #{evaluation => K}}}
    end.

done({L, Q}, K, Hist, Why) -> {ok, #{theta => Q, loss => L, evaluations => K, history => lists:reverse(Hist), stopped => Why}}.

start({adam, _}, Z) -> {Z, Z};
start({adam, _, _, _}, Z) -> {Z, Z};
start({port_hamiltonian, _, _}, Z) -> {first, Z};
start(_, Z) -> Z.

%% {the next point to evaluate, the state, the kinetic energy or none}
step({gradient_descent, R}, Q, G, St, _) -> {axpy(-R, G, Q), St, none};
step({heavy_ball, R, B}, Q, G, D, _) ->
    D1 = axpy(-R, G, scale(B, D)),
    {axpy(1.0, D1, Q), D1, none};
step({nesterov, R, B}, Y, G, D, _) ->
    D1 = axpy(-R, G, scale(B, D)),                  % Y = q + B d; the next q is Y - R g, and the next Y adds B d'
    {axpy(B, D1, axpy(-R, G, Y)), D1, none};
step({adam, R}, Q, G, St, K) -> step({adam, R, 0.9, 0.999}, Q, G, St, K);
step({adam, R, B1, B2}, Q, G, {M, V}, K) ->
    M1 = [B1 * A + (1 - B1) * X || {A, X} <- lists:zip(M, G)],
    V1 = [B2 * A + (1 - B2) * X * X || {A, X} <- lists:zip(V, G)],
    C1 = 1 - math:pow(B1, K), C2 = 1 - math:pow(B2, K),
    {[X - R * (A / C1) / (math:sqrt(S / C2) + 1.0e-8) || {X, A, S} <- lists:zip3(Q, M1, V1)], {M1, V1}, none};
step({port_hamiltonian, H, B}, Q, G, {Phase, W}, _) ->
    Wn = case Phase of first -> W; _ -> axpy(-H / 2, G, W) end,        % the kick that ends the step before
    W1 = axpy(-H / 2, G, Wn),
    W2 = scale(math:exp(-B * H), W1),
    {axpy(H / 2, W2, axpy(H / 2, W1, Q)), {next, W2}, lists:sum([X * X || X <- Wn]) / 2}.

axpy(A, X, Y) -> [Yi + A * Xi || {Xi, Yi} <- lists:zip(X, Y)].
scale(A, X) -> [A * Xi || Xi <- X].

%% an observable of a circuit as a function to minimise, Theta in the order of Symbols; Opts for pq_gradient (mode
%% adjoint unless given). To maximise P: {weighted_sum, [{-1, P}]}.
-spec circuit(pq_circuit:circuit(), pq_gradient:observable(), [atom()], map()) -> loss_grad().
circuit(C, Obs, Symbols, Opts) ->
    fun(Theta) ->
            B = maps:from_list(lists:zip(Symbols, Theta)),
            case pq_gradient:value(C, Obs, Opts#{bindings => B}) of
                {ok, L} ->
                    case pq_gradient:gradient(C, Obs, B, maps:merge(#{mode => adjoint}, Opts)) of
                        {ok, G} -> {ok, L, [maps:get(S, G) || S <- Symbols]};
                        E -> E
                    end;
                E -> E
            end
    end.
