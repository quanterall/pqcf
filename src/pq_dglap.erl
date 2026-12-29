%% Evolution of the densities of quarks, gluon and photon with the scale: QCD kernels of the first or second order and photons of the first, as in
%% https://arxiv.org/abs/1401.1133. The convolutions and the steps are in Rust (native/pq_nif/src/evolve.rs).
%%
%%   d f_i / d log mu^2 = a_s P0 x f + a_s^2 P1 x f + a P_photon x f,  a_s = alpha_s / (2 pi), a = alpha / (2 pi).
%% colour is the factor of a photon's splitting into quarks and in the photon's loss, 3 or, as printed in the paper, 1; leptons: what charged leptons add to
%% that loss, their number, while their own densities are left out.
-module(pq_dglap).
-export([grid/3, at/3, evolve/2, combine/1, strong/3, toy/1, toy_couplings/0, benchmark/1]).

-define(PI, 3.141592653589793).

%% N nodes from X0 to 1 - Y1, equidistant in log(x / (1 - x))
-spec grid(float(), float(), pos_integer()) -> [float()].
grid(X0, Y1, N) -> [A, B] = [math:log(X / (1 - X)) || X <- [X0, 1 - Y1]], [1 / (1 + math:exp(-(A + (B - A) * J / (N - 1)))) || J <- lists:seq(0, N - 1)].

%% the value at one x of densities at the nodes X, with the polynomials of the solver
-spec at(float(), [float()], [float()]) -> float().
at(Y, X, V) ->
    U = math:log(Y / (1 - Y)), C = max(1, min(length(X) - 3, length([1 || A <- X, A =< Y]) - 1)), S = lists:zip([math:log(A / (1 - A)) || A <- lists:sublist(X, C, 4)], lists:sublist(V, C, 4)),
    lists:sum([lists:foldl(fun({B, _}, P) when B =/= A -> P * (U - B) / (A - B); (_, P) -> P end, W * math:pow((1 - Y) * (1 + math:exp(A)), 4), S) || {A, W} <- S]).

%% a_s(mu^2) = alpha_s / (2 pi) from alpha_s at one scale M0 in GeV: exact solution of the renormalization group equation of the first or second order; flavours as
%% in evolve/2, continuous at the thresholds; the number at M0 itself is that above a threshold
-spec strong({float(), float()}, 1..2, 3..5 | {variable, float(), float()}) -> fun((float()) -> float()).
strong({Al, M0}, Order, Nf) ->
    Cuts = case Nf of {variable, Mc, Mb} -> [{Mc * Mc, 3}, {Mb * Mb, 4}]; _ -> [] end, N0 = case Nf of {variable, C, B} -> 3 + length([1 || M <- [C, B], M =< M0]); _ -> Nf end,
    fun(S) -> run(Al / 2 / ?PI, M0 * M0, S, N0, Cuts, Order) end.

run(A, S0, S, N, Cuts, Order) ->
    Up = [C || {C, K} <- Cuts, K =:= N, C < S], Down = [C || {C, K} <- Cuts, K =:= N - 1, C > S],
    case {Up, Down} of
        {[C], _} when C >= S0 -> run(step(A, math:log(C / S0), N, Order), C, S, N + 1, Cuts, Order);
        {_, [C]} when C =< S0 -> run(step(A, math:log(C / S0), N, Order), C, S, N - 1, Cuts, Order);
        _ -> step(A, math:log(S / S0), N, Order) end.

%% d a / d L = - b0 a^2 - b1 a^3: 1 / a + b log(a / (1 + b a)) = b0 L + constant, b = b1 / b0
step(A, L, N, 1) -> A / (1 + (11 - 2 * N / 3) / 2 * A * L);
step(A, L, N, 2) ->
    B0 = (11 - 2 * N / 3) / 2, B = (102 - 38 * N / 3) / 4 / B0, G = fun(X) -> 1 / X + B * math:log(X / (1 + B * X)) end, Goal = G(A) + B0 * L,
    lists:foldl(fun(_, X) -> X + (G(X) - Goal) * X * X * (1 + B * X) end, step(A, L, N, 1), lists:seq(1, 40)).

%% Densities: #{x => nodes, 1..5, -1..-5, gluon, photon => [x f]} with d = 1, u = 2, s = 3, c = 4, b = 5. Options: from, to in GeV; strong, electromagnetic: a_s and
%% a as functions of mu^2 (strong/2 also gets the number of flavours); flavours: 3..5 or {variable, mc, mb}; order, colour, leptons, steps per unit of log mu^2
-spec evolve(map(), map()) -> map().
evolve(D, O) ->
    #{from := M0, to := M1, strong := As, electromagnetic := Al, flavours := Nf} = P = maps:merge(#{flavours => 4, order => 2, colour => 3.0, leptons => 3.0, steps => 8}, O),
    Parts = case Nf of
        {variable, Mc, Mb} -> Cuts = [M0] ++ [M || M <- [Mc, Mb], M > M0, M < M1] ++ [M1], [{A, B, 3 + length([M || M <- [Mc, Mb], M =< A])} || {A, B} <- lists:zip(lists:droplast(Cuts), tl(Cuts))];
        _ -> [{M0, M1, Nf}] end,
    lists:foldl(fun(Part, F) -> part(Part, F, P, As, Al) end, D, Parts).

part({A, B, Nf}, #{x := X} = F, #{order := Or, colour := C, leptons := L, steps := N0}, As, Al) ->
    Qs = lists:seq(1, Nf), T0 = 2 * math:log(A), T1 = 2 * math:log(B), N = max(1, ceil((T1 - T0) * N0)), H = (T1 - T0) / N, Keys = Qs ++ [-Q || Q <- Qs] ++ [gluon, photon], Zero = [0.0 || _ <- X],
    Cs = fun(T) -> S = math:exp(T), {case is_function(As, 2) of true -> As(S, Nf); false -> As(S) end, Al(S)} end,
    {ok, R} = pq_nif:dglap_evolve({[case Q rem 2 of 0 -> 4 / 9; 1 -> 1 / 9 end || Q <- Qs], Or, float(C), float(L)}, X, [maps:get(K, F, Zero) || K <- Keys], [{H, [Cs(T0 + (J + D) * H) || D <- [0, 0.5, 1]]} || J <- lists:seq(0, N - 1)]),
    maps:merge(F, maps:from_list(lists:zip(Keys, R))).

%% the nine combinations of the paper
-spec combine(map()) -> #{atom() => [float()]}.
combine(#{x := X} = F) ->
    Z = [0.0 || _ <- X], G = fun(K) -> maps:get(K, F, Z) end, Sum = fun(L) -> lists:foldl(fun({C, K}, S) -> [A + C * B || {A, B} <- lists:zip(S, G(K))] end, Z, L) end,
    Q = fun(C, K) -> [{C, K}, {C, -K}] end,
    #{delta => Sum(lists:append([Q(1, 2), Q(1, 4), Q(-1, 1), Q(-1, 3), Q(-1, 5)])), singlet => Sum(lists:append([Q(1, K) || K <- [1, 2, 3, 4, 5]])), gluon => G(gluon), photon => G(photon),
      dv => Sum([{1, 1}, {-1, -1}]), uv => Sum([{1, 2}, {-1, -2}]), deltads => Sum(Q(1, 1) ++ Q(-1, 3)), deltauc => Sum(Q(1, 2) ++ Q(-1, 4)), deltasb => Sum(Q(1, 3) ++ Q(-1, 5))}.

%% the densities at 2 GeV and the couplings of the paper's comparison with partonevolution
-spec toy([float()]) -> map().
toy(X) ->
    F = fun(G) -> [G(Y) || Y <- X] end, Sea = F(fun(Y) -> 0.673345 / 6 * math:pow(Y, -0.2) * math:pow(1 - Y, 7) end), V = fun(N, P) -> F(fun(Y) -> N * math:sqrt(Y) * math:pow(1 - Y, P) end) end,
    Add = fun(A) -> [B + C || {B, C} <- lists:zip(A, Sea)] end,
    #{x => X, 1 => Add(V(315 / 256, 4)), 2 => Add(V(35 / 16, 3)), 3 => Sea, -1 => Sea, -2 => Sea, -3 => Sea, gluon => F(fun(Y) -> 1.90836 * math:pow(Y, -0.2) * math:pow(1 - Y, 5) end)}.

-spec toy_couplings() -> #{strong := fun((float()) -> float()), electromagnetic := fun((float()) -> float())}.
toy_couplings() ->
    {B0, B1} = {25 / 6, 77 / 6}, A = 1 / 133.4 / 2 / ?PI,
    #{strong => fun(S) -> L = math:log(S / 0.0625), (1 - B1 / B0 / B0 * math:log(L) / L) / B0 / L end, electromagnetic => fun(S) -> A / (1 - 38 / 9 * A * math:log(S / 1.777 / 1.777)) end}.

%% the densities at 2 GeV^2 of the benchmark tables in https://arxiv.org/abs/hep-ph/0204316, where alpha_s is 0.35
-spec benchmark([float()]) -> map().
benchmark(X) ->
    F = fun(G) -> [G(Y) || Y <- X] end, D = F(fun(Y) -> 0.1939875 * math:pow(Y, -0.1) * math:pow(1 - Y, 6) end), U = [(1 - Y) * V || {Y, V} <- lists:zip(X, D)], S = [0.2 * (A + B) || {A, B} <- lists:zip(U, D)],
    V = fun(N, P, Sea) -> [N * math:pow(Y, 0.8) * math:pow(1 - Y, P) + Z || {Y, Z} <- lists:zip(X, Sea)] end,
    #{x => X, 1 => V(3.06432, 4, D), 2 => V(5.1072, 3, U), 3 => S, -1 => D, -2 => U, -3 => S, gluon => F(fun(Y) -> 1.7 * math:pow(Y, -0.1) * math:pow(1 - Y, 5) end)}.
