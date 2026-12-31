%% Port-Hamiltonian optimisation (Massaroli et al., arXiv:1909.02702) as a prototype on PQCF.
%%
%% The parameters q get momenta w (inertia M = 1) and follow the autonomous port-Hamiltonian system, eq. (9):
%%   q' = w,  w' = -dJ/dq - b w,   H = J(q) + |w|^2 / 2,   dH/dt = -b |w|^2 <= 0.
%% Grad(Q) -> dJ/dq, lists of floats.
%% - flow/5: the ODE itself, by pq_integrators:dopri5/5.
%% - split/5: kick-drift-damp-drift-kick; the damping exp(-b h) is exact, one new gradient per step.
%% - gd/4, adam/4: the ordinary optimisers it is compared with.
%% The optimisers return the list of the parameters after each gradient evaluation, first the start.
-module(ph_flow).
-export([flow/5, split/5, gd/4, adam/4, energy/2]).

flow(Grad, {Q, W}, B, T, Opts) ->
    N = length(Q),
    F = fun(_, Y) ->
                {Qi, Wi} = lists:split(N, Y),
                Wi ++ [-G - B * V || {G, V} <- lists:zip(Grad(Qi), Wi)]
        end,
    case pq_integrators:dopri5(F, 0.0, Q ++ W, T, Opts) of
        {ok, Y, Info} -> {ok, lists:split(N, Y), Info};
        E -> E
    end.

split(Grad, {Q0, W0}, B, H, N) ->
    D = math:exp(-B * H),
    split(Grad, Q0, W0, Grad(Q0), D, H, N, [{Q0, W0}]).
split(_, _, _, _, _, _, 0, Acc) -> lists:reverse(Acc);
split(Grad, Q, W, G, D, H, N, Acc) ->
    W1 = axpy(-H / 2, G, W),
    W2 = [D * X || X <- W1],
    Q1 = axpy(H / 2, W2, axpy(H / 2, W1, Q)),
    G1 = Grad(Q1),
    W3 = axpy(-H / 2, G1, W2),
    split(Grad, Q1, W3, G1, D, H, N - 1, [{Q1, W3} | Acc]).

gd(Grad, Q0, Lr, N) ->
    lists:reverse(lists:foldl(fun(_, [Q | _] = Acc) -> [axpy(-Lr, Grad(Q), Q) | Acc] end, [Q0], lists:seq(1, N))).

adam(Grad, Q0, Lr, N) ->
    Z = [0.0 || _ <- Q0],
    {Out, _, _} = lists:foldl(
        fun(K, {[Q | _] = Acc, M, V}) ->
                G = Grad(Q),
                M1 = [0.9 * A + 0.1 * X || {A, X} <- lists:zip(M, G)],
                V1 = [0.999 * A + 0.001 * X * X || {A, X} <- lists:zip(V, G)],
                Cm = 1 - math:pow(0.9, K), Cv = 1 - math:pow(0.999, K),
                Q1 = [X - Lr * (A / Cm) / (math:sqrt(S / Cv) + 1.0e-8) || {X, A, S} <- lists:zip3(Q, M1, V1)],
                {[Q1 | Acc], M1, V1}
        end, {[Q0], Z, Z}, lists:seq(1, N)),
    lists:reverse(Out).

energy(J, {Q, W}) -> J(Q) + lists:sum([X * X || X <- W]) / 2.

axpy(A, X, Y) -> [Yi + A * Xi || {Xi, Yi} <- lists:zip(X, Y)].
