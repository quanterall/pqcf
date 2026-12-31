%% Demonstrations of pq_nn (decision record NN1), results in RESULTS.md: nets:main(duffing | pendulum | damped).
-module(nets).
-export([main/1]).

%%% The vector-field example of arXiv:1909.02702, Section V.B: a 2-16-16-2 network (354 parameters), softplus with
%%% gamma = 10, trained on 400 points of one trajectory of a damped Duffing oscillator, derivatives by forward
%%% differences. Loss: the mean over the points of |error|^2 / 2. Parameters start from N(0, 1), as in the paper; the
%%% velocities at 0 (in the paper uniform on [0, 1)).
main(duffing) ->
    Phi = fun(_, [A, B]) -> [B, -A - B - 0.5 * A * A * A] end,
    Dx = 8 / 400,
    Us = path(Phi, [1.5, 1.0], Dx, 400),
    Ys = [[(B - A) / Dx || {A, B} <- lists:zip(U, V)] || {U, V} <- lists:zip(lists:droplast(Us), tl(Us))],
    {ok, Net} = pq_nn:new(#{sizes => [2, 16, 16, 2], activation => {softplus, 10}}),
    F = pq_nn:loss(Net, fun(#{x := X, y := Y}) -> pq_nn:mse(pq_nn:apply(Net, X), Y) end,      % the mean over 2 columns
                   #{x => pq_ad:rmat(lists:droplast(Us)), y => pq_ad:rmat(Ys)}),
    Grid = [[-1 + 2.5 * I / 24, -1.9 + 2.9 * J / 24] || I <- lists:seq(0, 24), J <- lists:seq(0, 24)],
    io:format("duffing: ~b parameters; 1000 evaluations (port-Hamiltonian: h 0.1, so t = 100)~n", [pq_nn:n_params(Net)]),
    Runs = [{S, M} || S <- [1, 2, 3], M <- [{port_hamiltonian, 0.1, 0.5}, {adam, 0.03}]],
    [io:format("  seed ~b ~-28s loss at 300: ~.2e  at 1000: ~.2e  |field error| on the grid: median ~.3f, max ~.3f~n", R)
     || R <- par(fun({S, M}) ->
                         {Th0, _} = lists:mapfoldl(fun(_, R) -> rand:normal_s(R) end, rand:seed_s(exsss, S), lists:seq(1, pq_nn:n_params(Net))),
                         {ok, #{theta := Th, history := H}} = pq_optimise:minimise(F, Th0, #{method => M, steps => 1000}),
                         {ok, Out} = pq_nn:eval(Net, Th, Grid),
                         Es = lists:sort([norm(O, Phi(0, U)) || {O, U} <- lists:zip(Out, Grid)]),
                         [S, io_lib:format("~p", [M]), element(2, lists:nth(300, H)), element(2, lists:last(H)),
                          lists:nth(313, Es), lists:last(Es)]
                 end, Runs)];

%%% The pendulum H = p^2/2 + 1 - cos q from 200 states and their derivatives with noise 0.05: a plain and a Hamiltonian
%%% network of the same size, then the motion from (1.5, 0) to t = 100.
main(pendulum) ->
    io:format("pendulum: largest |H - H(0)| and state error of the learned motion, t <= 100 (true H(0) = ~.4f)~n", [h([1.5, 0.0])]),
    learned([plain, hamiltonian], 0.0, 100, fun(_, _) -> "" end);

%%% The same with p' = -sin q - 0.2 p: the port-Hamiltonian network also gives the damping.
main(damped) ->
    io:format("damped pendulum, r = 0.2: the same to t = 20, and the learned r~n"),
    learned([plain, hamiltonian, port_hamiltonian], 0.2, 20,
            fun(#{form := port_hamiltonian}, Th) -> R = lists:last(Th), io_lib:format("  r = ~.4f", [math:log(1 + math:exp(R))]);
               (_, _) -> "" end).

learned(Forms, Damp, T, Note) ->
    True = fun(_, [Q, P]) -> [P, -math:sin(Q) - Damp * P] end,
    Rows = par(fun({Form, S}) ->
        {Data, _} = lists:mapfoldl(fun(_, R0) ->
                                           {U1, R1} = rand:uniform_s(R0), {U2, R2} = rand:uniform_s(R1),
                                           {N1, R3} = rand:normal_s(R2), {N2, R4} = rand:normal_s(R3),
                                           X = [4 * U1 - 2, 4 * U2 - 2], [A, B] = True(0, X),
                                           {{X, [A + 0.05 * N1, B + 0.05 * N2]}, R4}
                                   end, rand:seed_s(exsss, 100 * S), lists:seq(1, 200)),
        {ok, Net} = pq_nn:new(#{sizes => [2, 24, 24, case Form of plain -> 2; _ -> 1 end], form => Form}),
        F = pq_nn:loss(Net, fun(#{x := X, y := Y}) -> pq_nn:mse(pq_nn:field(Net, X), Y) end,
                       #{x => pq_ad:rmat([X || {X, _} <- Data]), y => pq_ad:rmat([Y || {_, Y} <- Data])}),
        {Us, {ok, #{theta := Th, loss := L}}} =
            timer:tc(fun() -> pq_optimise:minimise(F, pq_nn:init(Net, S), #{method => {adam, 0.01}, steps => 2000, every => 2000}) end),
        Got = path(pq_nn:vector_field(Net, Th), [1.5, 0.0], 0.5, 2 * T), Want = path(True, [1.5, 0.0], 0.5, 2 * T),
        [Form, S, L, lists:max([abs(h(X) - h(Y)) || {X, Y} <- lists:zip(Got, Want)]),
         lists:max([norm(X, Y) || {X, Y} <- lists:zip(Got, Want)]), Us / 2.0e6, Note(Net, Th)]
    end, [{Form, S} || Form <- Forms, S <- [1, 2, 3]]),
    [io:format("  ~-17s seed ~b  loss ~.2e  energy error ~.4f  state error ~.3f  ~.2f ms per step~s~n", R) || R <- Rows].

h([Q, P]) -> P * P / 2 + 1 - math:cos(Q).
norm(A, B) -> math:sqrt(lists:sum([(X - Y) * (X - Y) || {X, Y} <- lists:zip(A, B)])).

%% the states at 0, D, .., N D
path(F, X0, D, N) ->
    lists:reverse(lists:foldl(fun(_, [X | _] = Acc) ->
                                      {ok, Y, _} = pq_integrators:dopri5(F, 0.0, X, D, #{rtol => 1.0e-7, atol => 1.0e-9}), [Y | Acc]
                              end, [X0], lists:seq(1, N))).

par(F, Xs) ->
    Me = self(),
    [receive {P, R} -> R end || P <- [spawn_link(fun() -> Me ! {self(), F(X)} end) || X <- Xs]].
