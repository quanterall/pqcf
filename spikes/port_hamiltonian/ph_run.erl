%% The experiments of report.md: ph_run:main(exact | a | b | stuck | momentum_a | momentum_b).
-module(ph_run).
-include("../../include/pq.hrl").
-export([main/1]).

main(exact) -> paper(), saddle();
main(a) -> bench("A: 4 modes, |1100> to |0011>, 12 angles", transfer());
main(momentum_a) -> same(transfer()), bench("A, 100 starts", transfer(), 100, momentum_methods(12));
main(momentum_b) -> same(distribution()), bench("B, 100 starts", distribution(), 100, momentum_methods(9));
main(stuck) -> stuck(transfer());
main(b) -> bench("B: 3 modes, |111>, a given output distribution, 9 angles", distribution()).

%%% 1. The paper's single-sample run (Section V.A): u = (0.6, 0.6), label (1, 0), B = 1, alpha = 1, beta = 0, 5 s.
%% The residual r = f - label obeys r'' + r' + |(u,1)|^2 r = 0 exactly, |(u,1)|^2 = 1.72, so y(t) has a closed form.
paper() ->
    U = [0.6, 0.6, 1.0], Lab = [1.0, 0.0],
    Q0 = [0.6, -2.3, -0.1, -1.1, -1.2, 0.3], W0 = [-1.2, 0.3, 0.2, 1.6, -0.4, 1.6],
    Out = fun([A, B, C, D, E, F]) -> [dot([A, B, E], U), dot([C, D, F], U)] end,
    Res = fun(Q) -> [Y - L || {Y, L} <- lists:zip(Out(Q), Lab)] end,
    J = fun(Q) -> dot(Res(Q), Res(Q)) / 2 end,
    Grad = fun(Q) -> [R1, R2] = Res(Q), [U1, U2, U3] = U, [R1 * U1, R1 * U2, R2 * U1, R2 * U2, R1 * U3, R2 * U3] end,
    Opts = #{rtol => 1.0e-11, atol => 1.0e-13},
    io:format("1. paper, single sample~n t   H=J*        y1         y2        |y - exact|~n"),
    Om = math:sqrt(1.72 - 0.25),
    Exact = fun(T) -> [L + math:exp(-T / 2) * (R * math:cos(Om * T) + (V + R / 2) / Om * math:sin(Om * T))
                       || {L, R, V} <- lists:zip3(Lab, Res(Q0), Out(W0))] end,
    [begin
         {ok, {Q, W}, _} = case T of 0 -> {ok, {Q0, W0}, x}; _ -> ph_flow:flow(Grad, {Q0, W0}, 1.0, float(T), Opts) end,
         [Y1, Y2] = Out(Q),
         io:format(" ~w ~11.6f ~10.6f ~10.6f  ~.2e~n",
                   [T, ph_flow:energy(J, {Q, W}), Y1, Y2, lists:max([abs(A - B) || {A, B} <- lists:zip([Y1, Y2], Exact(float(T)))])])
     end || T <- lists:seq(0, 5)],
    Neg = fun(Q) -> [-G || G <- Grad(Q)] end,
    {ok, {Qp, _}, _} = ph_flow:flow(Neg, {Q0, W0}, 1.0, 5.0, Opts),
    io:format(" sign of the gradient as printed under eq. (10): y(5) = ~p, J(5) = ~.3f~n", [Out(Qp), J(Qp)]).

%%% 2. J = (x^2 - y^2)/2 + y^4/4: minima at (0, +-1), saddle at 0. A start with y = 0 converges to the saddle.
saddle() ->
    Grad = fun([X, Y]) -> [X, Y * Y * Y - Y] end,
    io:format("2. saddle~n"),
    [begin
         {ok, {Q, _}, _} = ph_flow:flow(Grad, {[1.0, Y0], [0.0, 0.0]}, 1.0, 60.0, #{}),
         io:format(" y(0) = ~p: ends at ~p~n", [Y0, Q])
     end || Y0 <- [0.0, 1.0e-6]].

%%% 3. Circuits: gradient evaluations to loss < 1e-6, settings tuned on 10 starts, reported on 40 others
transfer() ->
    {C, Syms} = mesh(4, [1, 1, 0, 0], [{0, 1}, {2, 3}, {1, 2}, {0, 1}, {2, 3}, {1, 2}]),
    Obs = {probability, [0, 1, 2, 3], [0, 0, 1, 1]},
    {length(Syms),
     fun(Q) -> {ok, V} = pq_gradient:value(C, Obs, #{bindings => bind(Syms, Q)}), 1 - V end,
     fun(Q) -> [-G || G <- grad(C, Obs, Syms, Q)] end}.

distribution() ->
    {C0, Syms0} = mesh(3, [1, 1, 1], [{0, 1}, {1, 2}, {0, 1}]),
    Ph = [{phaseshift, M, {sym, S}} || {M, S} <- [{0, f0}, {1, f1}, {2, f2}]],
    [I1, I2, I3] = C0#circuit.instrs,
    C = C0#circuit{instrs = [I1, I2] ++ Ph ++ [I3]},
    Syms = Syms0 ++ [f0, f1, f2],
    Hidden = [0.7, 0.3, 1.1, -0.4, 0.5, 0.9, 0.2, -0.6, 0.8],
    Probs = fun(Q) ->
                    {ok, M, _} = pq_api:probabilities(C#circuit{instrs = C#circuit.instrs ++ [{measure_pnr, [0, 1, 2]}]},
                                                      #{bindings => bind(Syms, Q)}), M end,
    Pats = [[A, B, 3 - A - B] || A <- lists:seq(0, 3), B <- lists:seq(0, 3 - A)],
    T = Probs(Hidden),
    Diff = fun(Q) -> M = Probs(Q), [{P, maps:get(P, M, 0.0) - maps:get(P, T, 0.0)} || P <- Pats] end,
    {length(Syms),
     fun(Q) -> lists:sum([D * D || {_, D} <- Diff(Q)]) end,
     fun(Q) -> grad(C, {weighted_sum, [{2 * D, {probability, [0, 1, 2], P}} || {P, D} <- Diff(Q)]}, Syms, Q) end}.

mesh(N, In, Pairs) ->
    {ok, C} = pq_circuit:new(N, {fock, In}),
    L = [{list_to_atom("t" ++ integer_to_list(K)), list_to_atom("p" ++ integer_to_list(K)), M}
         || {K, M} <- lists:enumerate(Pairs)],
    {C#circuit{instrs = [{beamsplitter, A, B, {sym, T}, {sym, P}} || {T, P, {A, B}} <- L]},
     lists:append([[T, P] || {T, P, _} <- L])}.

bind(Syms, Q) -> maps:from_list(lists:zip(Syms, Q)).
grad(C, Obs, Syms, Q) ->
    {ok, G} = pq_gradient:gradient(C, Obs, bind(Syms, Q), #{mode => adjoint}),
    [maps:get(S, G) || S <- Syms].

-define(BUDGET, 600).
bench(Name, {N, _, _} = P) -> bench(Name, P, 40, methods(N)).

methods(N) ->
        [{"gradient descent", [{Lr, fun(G, Q) -> ph_flow:gd(G, Q, Lr, ?BUDGET + 1) end} || Lr <- [0.1, 0.2, 0.5, 1.0, 2.0]]},
         {"Adam", [{Lr, fun(G, Q) -> ph_flow:adam(G, Q, Lr, ?BUDGET + 1) end} || Lr <- [0.02, 0.05, 0.1, 0.2, 0.4]]},
         {"PH, splitting (h, b)", [{{H, B}, fun(G, Q) -> ph_flow:split(G, {Q, zeros(N)}, B, H, ?BUDGET + 1) end}
                                   || H <- [0.3, 0.6, 1.0, 1.4], B <- [0.25, 0.5, 1.0, 2.0]]},
         {"PH, dopri5 (rtol, b)", [{{R, B}, fun(G, Q) -> ph_flow:flow(G, {Q, zeros(N)}, B, 1.0e4, #{rtol => R, atol => R, h0 => 0.1}) end} || R <- [1.0e-3, 1.0e-6], B <- [0.25, 0.5, 1.0, 2.0]]}].

%% 25 settings for each method
momentum_methods(N) ->
    Rates = [0.1, 0.2, 0.4, 0.8, 1.6], Betas = [0.5, 0.6, 0.7, 0.8, 0.9],
    [{"gradient descent", [{Lr, fun(G, Q) -> ph_flow:gd(G, Q, Lr, ?BUDGET + 1) end} || K <- lists:seq(1, 25), Lr <- [0.08 * K]]},
     {"Adam (rate, b1)", [{{Lr, B1}, fun(G, Q) -> ph_flow:adam(G, Q, Lr, B1, ?BUDGET + 1) end}
                          || Lr <- [0.05, 0.1, 0.2, 0.3, 0.4], B1 <- [0.5, 0.7, 0.8, 0.9, 0.95]]},
     {"heavy ball (rate, b)", [{{Lr, Be}, fun(G, Q) -> ph_flow:heavy_ball(G, Q, Lr, Be, ?BUDGET + 1) end} || Lr <- Rates, Be <- Betas]},
     {"Nesterov (rate, b)", [{{Lr, Be}, fun(G, Q) -> ph_flow:nesterov(G, Q, Lr, Be, ?BUDGET + 1) end} || Lr <- Rates, Be <- Betas]},
     {"PH, splitting (h, b)", [{{H, B}, fun(G, Q) -> ph_flow:split(G, {Q, zeros(N)}, B, H, ?BUDGET + 1) end}
                               || H <- [0.3, 0.6, 0.8, 1.0, 1.4], B <- [0.25, 0.5, 0.75, 1.0, 2.0]]}].

%% the splitting and heavy ball with beta = exp(-b h), rate = h^2 (1 + beta) / 2, started with the same first step
same({N, _, Grad}) ->
    {[Q0 | _], _} = starts(N),
    H = 0.6, B = 0.5, Be = math:exp(-B * H), Lr = H * H * (1 + Be) / 2,
    [{Q0, _}, {Q1, _} | _] = Ph = ph_flow:split(Grad, {Q0, zeros(N)}, B, H, 201),
    D1 = [X - Y || {X, Y} <- lists:zip(Q1, Q0)],
    Hb = ph_flow:heavy_ball(Grad, Q1, D1, Lr, Be, 200, [Q1]),
    io:format(" splitting = heavy ball over 200 steps: largest difference ~.2e~n",
              [lists:max([abs(X - Y) || {{A, _}, C} <- lists:zip(tl(Ph), Hb), {X, Y} <- lists:zip(A, C)])]).

bench(Name, {N, J, Grad}, NTest, Methods) ->
    check(N, J, Grad),
    {Tune, Test} = starts(N, NTest),
    io:format(" ~s~n   ~-22s ~-14s ~-9s ~-8s ~s~n", [Name, "method", "best setting", "reached", "median", "quartiles"]),
    [begin
         Scored = [{score(par(fun(Q) -> evals(J, Grad, Run, Q) end, Tune)), Set, Run} || {Set, Run} <- Grid],
         {_, Set, Run} = hd(lists:sort(fun({A, _, _}, {B, _, _}) -> A =< B end, Scored)),
         R = lists:sort(par(fun(Q) -> evals(J, Grad, Run, Q) end, Test)),
         Ok = length([X || X <- R, X =/= none]),
         At = fun(K) -> lists:nth(K * NTest div 4, R) end,
         io:format("   ~-22s ~-14s ~3w/~w   ~-8w ~w-~w~n", [M, io_lib:format("~p", [Set]), Ok, NTest, At(2), At(1), At(3)])
     end || {M, Grid} <- Methods].

starts(N) -> starts(N, 40).
starts(N, NTest) ->
    _ = rand:seed(exsss, {1909, 2702, 1}),
    lists:split(10, [[(rand:uniform() - 0.5) * 2 * math:pi() || _ <- lists:seq(1, N)] || _ <- lists:seq(1, 10 + NTest)]).

%% where problem A's runs that miss the target are after 600 and 3000 steps: loss and gradient norm
stuck({N, J, Grad}) ->
    {_, Test} = starts(N),
    At = fun(Q) -> {J(Q), math:sqrt(dot(Grad(Q), Grad(Q)))} end,
    [begin
         R = par(fun(Q) -> L = Run(Q), {At(lists:nth(601, L)), At(lists:last(L))} end, Test),
         io:format(" ~s: {loss, |gradient|} at 600 and at 3000 steps~n", [M]),
         [io:format("   ~.3e ~.2e   ~.3e ~.2e~n", [A, B, C, D]) || {{A, B}, {C, D}} <- R, A >= 1.0e-6]
     end || {M, Run} <- [{"gradient descent 0.2", fun(Q) -> ph_flow:gd(Grad, Q, 0.2, 3000) end},
                         {"PH splitting h 0.6 b 0.5", fun(Q) -> [X || {X, _} <- ph_flow:split(Grad, {Q, zeros(N)}, 0.5, 0.6, 3000)] end}]].

zeros(N) -> lists:duplicate(N, 0.0).

%% gradient evaluations before the first point with loss < 1e-6; none (sorts after numbers) if not within the budget
evals(J, Grad, Run, Q0) ->
    put(n, 0),
    G = fun(Q) ->
                K = get(n),
                J(Q) < 1.0e-6 andalso throw({reached, K}),
                K =:= ?BUDGET andalso throw({reached, none}),
                put(n, K + 1), Grad(Q)
        end,
    try Run(G, Q0) of _ -> none catch throw:{reached, K} -> K end.

%% fewer failures first, then the mean count
score(R) -> S = [X || X <- R, X =/= none], {length(R) - length(S), lists:sum(S) / max(1, length(S))}.

check(N, J, Grad) ->
    _ = rand:seed(exsss, {7, 7, 7}),
    Q = [rand:uniform() * 2 || _ <- lists:seq(1, N)],
    H = 1.0e-5,
    Sh = fun(K, D) -> [case I of K -> X + D; _ -> X end || {I, X} <- lists:enumerate(Q)] end,
    E = lists:max([abs((J(Sh(K, H)) - J(Sh(K, -H))) / (2 * H) - G) || {K, G} <- lists:enumerate(Grad(Q))]),
    true = E < 1.0e-8.

par(F, Xs) ->
    Me = self(),
    Work = fun(X) -> spawn_link(fun() -> Me ! {self(), F(X)} end) end,
    chunk(Work, Xs).
chunk(_, []) -> [];
chunk(Work, Xs) ->
    {A, B} = lists:split(min(6, length(Xs)), Xs),
    Ps = [Work(X) || X <- A],
    [receive {P, R} -> R end || P <- Ps] ++ chunk(Work, B).

dot(A, B) -> lists:sum([X * Y || {X, Y} <- lists:zip(A, B)]).
