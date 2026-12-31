%% pq_ad, pq_nn, pq_optimise (decision record NN1)
-module(pq_nn_tests).
-include_lib("eunit/include/eunit.hrl").
-include("../include/pq.hrl").

close(A, B, Tol) -> ?assertEqual([], [{X, Y} || {X, Y} <- lists:zip(lists:flatten(A), lists:flatten(B)), abs(X - Y) > Tol * max(1, abs(Y))]).
eval(P, B, O) -> {ok, L} = pq_ad:eval(P, maps:map(fun(_, M) -> pq_ad:rmat(M) end, B), O), [pq_ad:to_lists(M) || M <- L].

%% every operation: the kernel and the Erlang evaluator agree, and the derivatives are the differences'
operations_test() ->
    X0 = [[0.3, -1.2, 0.7], [1.1, 0.4, -0.5]], W0 = [[0.2, -0.4], [0.9, 0.1], [-0.3, 0.8]],
    F = fun() ->
                X = pq_ad:input(x, 2, 3), W = pq_ad:input(w, 3, 2),
                A = pq_ad:matmul(X, W),
                U = [pq_ad:Op(A) || Op <- [tanh, exp, sin, cos, sigmoid, softplus]],
                P = pq_ad:exp(A),
                V = [pq_ad:recip(P), pq_ad:log(pq_ad:add(P, pq_ad:const(2, 2, 2))), pq_ad:mul(A, pq_ad:transpose(A)),
                     pq_ad:tile_rows(pq_ad:sum_rows(A), 2), pq_ad:tile_cols(pq_ad:sum_cols(A), 2),
                     pq_ad:hcat([pq_ad:cols(X, 2, 1), pq_ad:cols(X, 0, 1)])],
                {lists:foldl(fun({K, T}, Acc) -> pq_ad:add(Acc, pq_ad:scale(K / 7, pq_ad:square(T))) end, pq_ad:const(0, 2, 2),
                             lists:enumerate(U ++ V)), X, W}
        end,
    Prog = pq_ad:build(fun() -> {Y, X, W} = F(), S = pq_ad:mean(Y), [S | pq_ad:grad(S, [X, W])] end),
    [_, Gx, Gw] = R = eval(Prog, #{x => X0, w => W0}, #{device => erlang}),
    close(eval(Prog, #{x => X0, w => W0}, #{}), R, 1.0e-14),
    Val = fun(X, W) -> [[[V]] | _] = eval(Prog, #{x => X, w => W}, #{}), V end,
    H = 1.0e-5,
    Bump = fun(M, I, J, D) -> [[case {A, B} of {I, J} -> V + D; _ -> V end || {B, V} <- lists:enumerate(Row)] || {A, Row} <- lists:enumerate(M)] end,
    close([[(Val(Bump(X0, I, J, H), W0) - Val(Bump(X0, I, J, -H), W0)) / (2 * H) || J <- [1, 2, 3]] || I <- [1, 2]], Gx, 1.0e-8),
    close([[(Val(X0, Bump(W0, I, J, H)) - Val(X0, Bump(W0, I, J, -H))) / (2 * H) || J <- [1, 2]] || I <- [1, 2, 3]], Gw, 1.0e-8).

%% derivatives of derivatives: x^3 sin x sample by sample, three times
higher_derivatives_test() ->
    Xs = [-1.3, 0.2, 2.1],
    P = pq_ad:build(fun() ->
                            X = pq_ad:input(x, 3, 1),
                            D1 = pq_nn:derivatives(pq_ad:mul(pq_ad:mul(X, pq_ad:square(X)), pq_ad:sin(X)), X),
                            D2 = pq_nn:derivatives(D1, X),
                            [D1, D2, pq_nn:derivatives(D2, X)]
                    end),
    [D1, D2, D3] = eval(P, #{x => [[X] || X <- Xs]}, #{}),
    S = fun math:sin/1, C = fun math:cos/1,
    close(D1, [3 * X * X * S(X) + X * X * X * C(X) || X <- Xs], 1.0e-13),
    close(D2, [6 * X * S(X) + 6 * X * X * C(X) - X * X * X * S(X) || X <- Xs], 1.0e-13),
    close(D3, [6 * S(X) + 18 * X * C(X) - 9 * X * X * S(X) - X * X * X * C(X) || X <- Xs], 1.0e-13).

errors_test() ->
    ?assertError({pq_ad, outside_build}, pq_ad:input(x, 1, 1)),
    ?assertError({pq_ad, {bad_shape, matmul, _, _}},
                 pq_ad:build(fun() -> [pq_ad:matmul(pq_ad:input(x, 2, 3), pq_ad:input(y, 2, 3))] end)),
    ?assertError({pq_ad, {input_shape, x}}, pq_ad:build(fun() -> [pq_ad:input(x, 2, 3), pq_ad:input(x, 2, 2)] end)),
    P = pq_ad:build(fun() -> [pq_ad:recip(pq_ad:input(x, 1, 1))] end),
    ?assertEqual({error, {bad_shape, #{input => x}}}, pq_ad:eval(P, #{})),
    [?assertEqual({error, {non_finite, ad}}, pq_ad:eval(P, #{x => pq_ad:rmat([[0]])}, O)) || O <- [#{}, #{device => erlang}]],
    [?assertEqual({error, {bad_network, W}}, pq_nn:new(O))
     || {W, O} <- [{options, #{}}, {options, #{sizes => [2, 1], layers => 3}}, {sizes, #{sizes => [2, 0]}},
                   {activation, #{sizes => [2, 1], activation => relu}}, {phase_space, #{sizes => [3, 4, 1], form => hamiltonian}}]],
    ?assertEqual({error, {bad_method, {adam, 0}}}, pq_optimise:minimise(fun(_) -> {ok, 0.0, [0.0]} end, [0.0], #{method => {adam, 0}})).

%% the parameter gradient of a loss that contains dH/dx, against differences, for each form
field_gradient_test() ->
    Xs = [[0.3, -0.2, 0.5, 0.1], [-0.7, 0.4, 0.2, 0.9], [0.1, 0.8, -0.6, 0.3]],
    [begin
         {ok, Net} = pq_nn:new(#{sizes => [4, 5, Out], form => Form}),
         Th = pq_nn:init(Net, 5),
         ?assertEqual(pq_nn:n_params(Net), length(Th)),
         F = pq_nn:loss(Net, fun(#{x := X, y := Y}) -> pq_nn:mse(pq_nn:field(Net, X), Y) end,
                        #{x => pq_ad:rmat(Xs), y => pq_ad:rmat([lists:reverse(X) || X <- Xs])}),
         {ok, _, G} = F(Th),
         V = fun(K, D) -> {ok, L, _} = F([case I of K -> T + D; _ -> T end || {I, T} <- lists:enumerate(Th)]), L end,
         close(G, [(V(K, 1.0e-5) - V(K, -1.0e-5)) / 2.0e-5 || K <- lists:seq(1, length(Th))], 1.0e-8)
     end || {Form, Out} <- [{plain, 4}, {hamiltonian, 1}, {port_hamiltonian, 1}]].

%% the structure holds for any parameters: dH/dt = 0, and dH/dt = -sum r (dH/dp)^2 <= 0
structure_test() ->
    X0 = [0.4, -0.3, 0.8, 0.2],
    Rate = fun(Form) ->
                   {ok, Net} = pq_nn:new(#{sizes => [4, 8, 1], form => Form}),
                   Th = pq_nn:init(Net, 11),
                   Dx = (pq_nn:vector_field(Net, Th))(0, X0),
                   E = fun(S) -> {ok, H} = pq_nn:energy(Net, Th, [X + S * D || {X, D} <- lists:zip(X0, Dx)]), H end,
                   {(E(1.0e-5) - E(-1.0e-5)) / 2.0e-5, lists:sum([math:log(2) * D * D || D <- lists:sublist(Dx, 2)])}
           end,
    {R1, _} = Rate(hamiltonian), {R2, Want} = Rate(port_hamiltonian),
    ?assert(abs(R1) < 1.0e-10),
    ?assert(Want > 1.0e-3),
    ?assert(abs(R2 + Want) < 1.0e-10).

%% the methods on J = (x^2 + 10 y^2) / 2; and the port-Hamiltonian steps are heavy ball's after the first
methods_test() ->
    F = fun([X, Y]) -> {ok, (X * X + 10 * Y * Y) / 2, [X, 10 * Y]} end,
    [begin
         {ok, #{loss := L, stopped := Why}} = pq_optimise:minimise(F, [3.0, -2.0], #{method => M, steps => 3000, target => 1.0e-12}),
         ?assertEqual({M, target, true}, {M, Why, L =< 1.0e-12})
     end || M <- [{gradient_descent, 0.1}, {heavy_ball, 0.05, 0.7}, {nesterov, 0.05, 0.7}, {adam, 0.1}, {adam, 0.05, 0.8, 0.99}, {port_hamiltonian, 0.3, 1.0}]],
    H = 0.2, B = 0.7, Be = math:exp(-B * H),
    Trace = fun(M, Q0, N) ->
                    Me = self(),
                    {ok, _} = pq_optimise:minimise(fun(Q) -> Me ! {q, Q}, F(Q) end, Q0, #{method => M, steps => N}),
                    [receive {q, Q} -> Q end || _ <- lists:seq(1, N)]
            end,
    [Q0, Q1 | _] = Ph = Trace({port_hamiltonian, H, B}, [3.0, -2.0], 40),
    Hb = lists:foldl(fun(_, [Q, P | _] = Acc) ->
                             {ok, _, G} = F(Q),
                             [[X + Be * (X - Y) - H * H * (1 + Be) / 2 * Gi || {X, Y, Gi} <- lists:zip3(Q, P, G)] | Acc]
                     end, [Q1, Q0], lists:seq(1, 38)),
    close(lists:reverse(Hb), Ph, 1.0e-13).

%% the energy of the port-Hamiltonian method does not rise when the step is small
energy_test() ->
    F = fun([X, Y]) -> {ok, (X * X + 10 * Y * Y) / 2, [X, 10 * Y]} end,
    {ok, #{history := Hs}} = pq_optimise:minimise(F, [3.0, -2.0], #{method => {port_hamiltonian, 0.02, 1.0}, steps => 500, every => 10}),
    Es = [E || {_, _, E} <- Hs],
    ?assertEqual(50, length(Es)),
    ?assertEqual(Es, lists:reverse(lists:sort(Es))).

%% a circuit by the same optimiser: two photons from modes 0, 1 bunched in mode 0, at most 1/2
circuit_test() ->
    {ok, C0} = pq_circuit:new(2, {fock, [1, 1]}),
    C = C0#circuit{instrs = [{beamsplitter, 0, 1, {sym, t}, 0}]},
    F = pq_optimise:circuit(C, {weighted_sum, [{-1, {probability, [0, 1], [2, 0]}}]}, [t], #{}),
    {ok, #{loss := L, theta := [T]}} = pq_optimise:minimise(F, [0.3], #{method => {heavy_ball, 0.2, 0.5}, steps => 200}),
    ?assert(abs(L + 0.5) < 1.0e-10),
    ?assert(abs(T - math:pi() / 4) < 1.0e-5).

%% a small physics-informed network: u'' = -u, u(0) = 0, u'(0) = 1 on [0, 2]
pinn_test_() ->
    {timeout, 60, fun() ->
        {ok, Net} = pq_nn:new(#{sizes => [1, 12, 1]}),
        F = pq_nn:loss(Net, fun(#{x := X, x0 := X0}) ->
                                    U = pq_nn:apply(Net, X),
                                    R = pq_ad:add(pq_nn:derivatives(pq_nn:derivatives(U, X), X), U),
                                    U0 = pq_nn:apply(Net, X0),
                                    D0 = pq_ad:sub(pq_nn:derivatives(U0, X0), pq_ad:const(1, 1, 1)),
                                    pq_ad:add(pq_ad:mean(pq_ad:square(R)), pq_ad:add(pq_ad:square(U0), pq_ad:square(D0)))
                            end, #{x => pq_ad:rmat([[K / 10] || K <- lists:seq(0, 20)]), x0 => pq_ad:rmat([[0]])}),
        {ok, #{theta := Th}} = pq_optimise:minimise(F, pq_nn:init(Net, 1), #{method => {adam, 0.01}, steps => 3000}),
        Xs = [0.05 + K / 10 || K <- lists:seq(0, 19)],
        {ok, Us} = pq_nn:eval(Net, Th, [[X] || X <- Xs]),
        Err = lists:max([abs(U - math:sin(X)) || {[U], X} <- lists:zip(Us, Xs)]),
        ?assertEqual({true, Err}, {Err < 0.02, Err})
    end}.
