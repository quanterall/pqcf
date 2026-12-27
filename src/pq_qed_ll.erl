%% Higher-order initial-state QED radiation in the leading logarithmic approximation: electron structure functions D(x) folded
%% with a cross section that depends on the reduced energy only,
%%   sigma = int dx1 dx2 D(x1) D(x2) sigma0(x1 x2 s) = int dz (D * D)(z) sigma0(z s),   * the Mellin convolution.
%% With the splitting function P = [(1 + x^2)/(1 - x)]_+ and the singlet kernel R = P_eg * P_ge,
%%   R(x) = (1 - x)(4 + 7 x + 4 x^2)/(3 x) + 2 (1 + x) log x,
%% the orders of D * D are (E. A. Kuraev, V. S. Fadin, Sov. J. Nucl. Phys. 41, 466; A. Arbuzov, https://arxiv.org/abs/hep-ph/9908361),
%% l = alpha/(2 pi) (L - 1) for photons and alpha/(2 pi) L for pairs,
%%   photons, order n   l^n 2^n / n! P^n
%%   pairs, order 2     l^2 (2/3 P + R)
%%   pairs, order 3     l^3 (4/3 P^2 + 8/27 P + 5/3 P R + 2 c R).
%% The powers are convolutions. c is the coefficient of R in one structure function. With one running coupling for all of D the evolution
%% equations give c = -1/9 (vacuum polarisation of the exchanged photon) + 1/3 (running) = 2/9; https://arxiv.org/abs/2105.11708
%% prints -1/9. singlet/0 gives 2/9, the option singlet takes another value.
%%
%% Instead of convolving distributions, their transposed operators act on f(y) = sigma0(y s)/sigma0(s), from the threshold y0 to 1:
%%   (P f)(y) = int_(y0/y)^1 dx (1 + x^2)/(1 - x) (f(x y) - f(y)) - f(y) int_0^(y0/y) dx (1 + x^2)/(1 - x),
%% and the correction is the result at y = 1: no cut between soft and hard photons is needed. Functions are kept as polynomials in v,
%% y = y0^(1 - v^2), which is regular at a threshold and even for 1/y.
-module(pq_qed_ll).
-export([moments/3, corrections/2, log_factor/3, singlet/0]).
-export_type([moments/0]).

-type moments() :: #{photons := [float()], pr := float(), r := float()}.
-define(PI, 3.141592653589793).

-spec singlet() -> float().
singlet() -> 2 / 9.

%% alpha/(2 pi) (log(Q^2/m^2) - Shift)
-spec log_factor(float(), float(), number()) -> float().
log_factor(Alpha, Ratio, Shift) -> Alpha / (2 * ?PI) * (math:log(Ratio) - Shift).

%% P f, P^2 f, .. to the given order, R f and P R f at y = 1; F(y) for y0 =< y =< 1; options: nodes (default 64), gauss (default 48)
-spec moments(fun((float()) -> float()), float(), #{order => pos_integer(), nodes => pos_integer(), gauss => pos_integer()}) -> moments().
moments(F, Y0, Opts) when Y0 > 0, Y0 < 1 ->
    N = maps:get(nodes, Opts, 64), Order = maps:get(order, Opts, 4), L0 = math:log(Y0), G = gauss(maps:get(gauss, Opts, 48)),
    Nodes = [{(1 - math:cos(?PI * J / N)) / 2, case J of 0 -> 0.5; N -> 0.5; _ -> 1.0 end * (1 - 2 * (J band 1))} || J <- lists:seq(0, N)],
    Ys = [{V, math:exp(L0 * (1 - V * V))} || {V, _} <- Nodes],
    % the operators as matrices on the values of y f(y) at the nodes
    Rows = pmap(fun({V, _}) -> row(V, L0, Nodes, G) end, Ys),
    H0 = [Y * F(Y) || {_, Y} <- Ys],
    Pn = tl(lists:reverse(lists:foldl(fun(_, [H | _] = Acc) -> [apply_rows(Rows, 1, H) | Acc] end, [H0], lists:seq(1, Order)))),
    Rh = apply_rows(Rows, 2, H0),
    #{photons => [lists:last(H) || H <- Pn], r => lists:last(Rh), pr => lists:last(apply_rows(Rows, 1, Rh))}.

%% the relative corrections; options: photon (l of photons), pair (l of pairs, an additional pair of leptons is another call), singlet
-spec corrections(moments(), #{photon => float(), pair => {float(), float()} | float(), singlet => float()}) ->
          #{photons := [float()], pairs := [float()]}.
corrections(#{photons := Ps, r := R, pr := Pr}, Opts) ->
    L = maps:get(photon, Opts, 0.0), C = maps:get(singlet, Opts, singlet()),
    {L2, L3} = case maps:get(pair, Opts, 0.0) of {_, _} = T -> T; X -> {X * X, X * X * X} end,
    {Photons, _} = lists:mapfoldl(fun(P, {N, K}) -> K1 = K * 2 * L / N, {K1 * P, {N + 1, K1}} end, {1, 1.0}, Ps),
    [P1, P2 | _] = Ps,
    #{photons => Photons, pairs => [L2 * (2 / 3 * P1 + R), L3 * (4 / 3 * P2 + 8 / 27 * P1 + 5 / 3 * Pr + 2 * C * R)]}.

%% (P f)(y) y and (R f)(y) y as linear forms in the node values of y f
row(V, L0, Nodes, G) ->
    case V == 0 of
        true -> {[0.0 || _ <- Nodes], [0.0 || _ <- Nodes]};
        false ->
            % A = y0/y, the integral over x < A is Edge = - int_0^A (1 + x^2)/(1 - x)
            Zero = [0.0 || _ <- Nodes], A = math:exp(L0 * V * V), Own = weights(V, Nodes), Edge = 2 * math:log(1 - A) + A + A * A / 2,
            {P, R, Sub} =
                lists:foldl(
                  fun({U, Wt}, {Pa, Ra, Sa}) ->
                          W = V * U, Lx = L0 * (V * V - W * W), X = math:exp(Lx), Jac = Wt * V * X * (-2 * W * L0),
                          Kp = Jac * (1 + X * X) / one_minus(Lx), B = weights(W, Nodes),
                          Kr = Jac * ((1 - X) * (4 + 7 * X + 4 * X * X) / (3 * X) + 2 * (1 + X) * Lx),
                          {axpy(Kp / X, B, Pa), axpy(Kr / X, B, Ra), Sa + Kp}
                  end, {Zero, Zero, 0.0}, G),
            {axpy(Edge - Sub, Own, P), R}
    end.

one_minus(L) when L > -1.0e-3 -> -L * (1 + L / 2 * (1 + L / 3 * (1 + L / 4)));
one_minus(L) -> 1 - math:exp(L).

axpy(A, X, Y) -> lists:zipwith(fun(P, Q) -> A * P + Q end, X, Y).
apply_rows(Rows, I, H) -> [lists:sum(lists:zipwith(fun(A, B) -> A * B end, element(I, R), H)) || R <- Rows].

%% barycentric interpolation at V
weights(V, Nodes) ->
    case [X || {X, _} <- Nodes, X == V] of
        [_ | _] -> [case X == V of true -> 1.0; false -> 0.0 end || {X, _} <- Nodes];
        [] -> Ws = [W / (V - X) || {X, W} <- Nodes], S = lists:sum(Ws), [W / S || W <- Ws]
    end.

%% nodes and weights on (0, 1)
gauss(N) ->
    [begin
         X = lists:foldl(fun(_, Z) -> {P, D} = legendre(N, Z), Z - P / D end, math:cos(?PI * (I - 0.25) / (N + 0.5)), [1, 2, 3, 4, 5, 6]),
         {_, D} = legendre(N, X),
         {(1 + X) / 2, 1 / ((1 - X * X) * D * D)}
     end || I <- lists:seq(1, N)].
legendre(N, X) ->
    {P, Q} = lists:foldl(fun(K, {A, B}) -> {((2 * K - 1) * X * A - (K - 1) * B) / K, A} end, {1.0, 0.0}, lists:seq(1, N)),
    {P, N * (X * P - Q) / (X * X - 1)}.

pmap(F, L) ->
    Me = self(), Ps = [spawn_link(fun() -> Me ! {self(), F(X)} end) || X <- L],
    [receive {P, V} -> V end || P <- Ps].
