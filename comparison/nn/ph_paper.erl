%% arXiv:1909.02702 (port-Hamiltonian training of networks) recalculated: ph_paper:main(DataDir), about 10 s.
%% Report: docs/reports/neural/arXiv_1909.02702_port_hamiltonian.md. Data: the points of the figures' curves, read from
%% the PDF, and the dataset of Fig. 3, made from the authors' seeds (data/arXiv_1909.02702_*).
%%
%% theta = (w11, w12, b1, w21, w22, b2), e = W u + b - label. Two equations, both theta'' + D theta' + K g = 0,
%% g = grad |e|^2 / 2 + beta theta:
%%   printed:  K = 1, D = B,   theta' = omega          (eqs. (9), (10), with the sign of the gradient corrected)
%%   code:     K = 4, D = 2 B, theta' = 2 omega        (the authors' program: J* without the factor 1/2 of eq. (10))
-module(ph_paper).
-export([main/1]).

main(Dir) ->
    {ok, Curves} = file:consult(filename:join(Dir, "arXiv_1909.02702_curves.term")),
    {ok, Points} = file:consult(filename:join(Dir, "arXiv_1909.02702_points.term")),
    D = maps:from_list(Curves ++ Points),
    Me = self(),
    Fs = [fun fig5/1, fun fig6/1, fun fig7/1, fun duffing/1],
    [receive {P, Text} -> io:put_chars(Text) end || P <- [spawn_link(fun() -> Me ! {self(), F(D)} end) || F <- Fs]],
    ok.

f(F, A) -> io_lib:format(F, A).

%% the authors' start (01_linear_boundary.ipynb; the paper prints it rounded, with 0.2 for 0.07)
start() -> {[0.63248614, -2.28817298, -0.09513922, -1.08199499, -1.23973685, 0.3197053],
            [-1.21213162, 0.29433111, 0.07164353, 1.57434972, -0.36218658, 1.60029132]}.
rounded(V3) -> {[0.6, -2.3, -0.1, -1.1, -1.2, 0.3], [-1.2, 0.3, V3, 1.6, -0.4, 1.6]}.

eq(printed, B) -> {1, float(B), 1};
eq(code, B) -> {4, 2.0 * B, 2}.

grad([W11, W12, B1, W21, W22, B2], {U1, U2, L1, L2}, Be) ->
    R1 = W11 * U1 + W12 * U2 + B1 - L1, R2 = W21 * U1 + W22 * U2 + B2 - L2,
    [R1 * U1 + Be * W11, R1 * U2 + Be * W12, R1 + Be * B1, R2 * U1 + Be * W21, R2 * U2 + Be * W22, R2 + Be * B2].
out([W11, W12, B1, W21, W22, B2], {U1, U2, _, _}) -> {W11 * U1 + W12 * U2 + B1, W21 * U1 + W22 * U2 + B2}.
err(Q, {_, _, L1, L2} = S) -> {Y1, Y2} = out(Q, S), (L1 - Y1) * (L1 - Y1) + (L2 - Y2) * (L2 - Y2).
sq(V) -> lists:sum([X * X || X <- V]).
norm(V) -> math:sqrt(sq(V)).

%% {theta, theta'} after T, by pq_integrators
flow({K, D, Sc}, {Q0, W0}, S, Be, T) ->
    F = fun(_, Y) -> {Q, V} = lists:split(6, Y), V ++ [-K * G - D * X || {G, X} <- lists:zip(grad(Q, S, Be), V)] end,
    {ok, Y, _} = pq_integrators:dopri5(F, 0.0, Q0 ++ [Sc * W || W <- W0], T, #{}),
    lists:split(6, Y).

most(C, F) -> lists:max([abs(F(X) - Y) || {X, Y} <- C]).

%% y1, y2 and J* = |e|^2 + |omega|^2 for one sample
fig5(#{fig5_y1 := Y1, fig5_y2 := Y2, fig5_j := J}) ->
    S = {0.6, 0.6, 1.0, 0.0},
    ["Fig. 5, one sample: largest difference from the curves\n" |
     [begin
          {_, _, Sc} = Eq = eq(E, B),
          At = fun(G) -> fun(T) -> G(flow(Eq, start(), S, 0.0, T)) end end,
          f("  ~-8w B = ~.1f: y1 ~.4f  y2 ~.4f  J* ~.4f~n",
            [E, B, most(Y1, At(fun({Q, _}) -> element(1, out(Q, S)) end)), most(Y2, At(fun({Q, _}) -> element(2, out(Q, S)) end)),
             most(J, At(fun({Q, V}) -> err(Q, S) + sq(V) / (Sc * Sc) end))])
      end || {E, B} <- [{printed, 1.0}, {code, 0.5}, {code, 1.0}, {code, 1.5}, {code, 2.0}]]].

%% e_r and |theta| at t = 5 against beta
fig6(#{fig6_er := Er, fig6_norm := N}) ->
    S = {0.6, 0.6, 1.0, 0.0},
    End = fun(Eq, B) -> element(1, flow(Eq, rounded(0.2), S, B, 5.0)) end,
    ["Fig. 6, sweep of beta: largest difference from the curves (all beta; beta >= 1)\n" |
     [f("  ~-8w B = ~.1f: e_r ~.4f ~.4f  |theta| ~.4f ~.4f~n",
        [E, B | [most([P || {X, _} = P <- C, X >= Lo], fun(X) -> F(End(eq(E, B), X)) end)
                 || {F, C} <- [{fun(Q) -> err(Q, S) end, Er}, {fun norm/1, N}], Lo <- [0, 0.999]]])
      || {E, B} <- [{printed, 1.0}, {code, 1.0}, {code, 1.5}, {code, 3.0}]]]
        ++ [f("  beta ~.1f: e_r ~.4f, exact limit ~.4f, |theta| ~.4f~n", [B, err(Q, S), math:pow(B / (B + 1.72), 2), norm(Q)])
            || B <- [0.0, 0.5, 1.0, 2.0, 3.0], Q <- [End(eq(code, 3.0), B)]]
        ++ [f("  curves: beta ~.2f e_r ~.4f |theta| ~.4f~n", [B, Y, Z]) || {{B, Y}, {_, Z}} <- lists:zip(lists:sublist(Er, 13), lists:sublist(N, 13)), Z > 0].

%% sequential training: B = 100, beta = 0.001, 0.1 for each of 1500 samples, 100 epochs. The curve is J* of the last
%% sample at the end of each epoch.
fig7(#{fig7_j := C, train := Train, test := Test}) ->
    Last = lists:last(Train),
    ["Fig. 7, sequential training\n" |
     [begin
          {_, _, Sc} = Eq = eq(E, 100.0),
          {Q0, W0} = rounded(0.1),
          Tab = [{S, coefficients(S, Eq, 0.001)} || S <- Train],
          {{Q, _}, {Up, Bad, _}, Es} = lists:foldl(
              fun(_, {A, Cnt, L}) ->
                      {{Qe, Ve} = A1, Cnt1} = lists:foldl(fun(X, Acc) -> sample(X, Eq, Acc) end, {A, Cnt}, Tab),
                      {A1, Cnt1, [{err(Qe, Last) + sq(Ve) / (Sc * Sc) + 0.001 * sq(Qe), mean(Qe, Train)} | L]}
              end, {{Q0, [Sc * W || W <- W0]}, {0, 0, none}, []}, lists:seq(1, 100)),
          R = list_to_tuple(lists:reverse(Es)),
          Logs = [abs(math:log10(element(1, element(max(1, round(X)), R))) - Y) || {X, Y} <- C, X > 0.5, X < 100],
          Ls = least_squares(Train),
          %% the exact step against pq_integrators for the first sample
          {Qa, _} = flow(Eq, {Q0, W0}, hd(Train), 0.001, 0.1),
          {{Qb, _}, _} = sample(hd(Tab), Eq, {{Q0, [Sc * W || W <- W0]}, {0, 0, none}}),
          f("  ~w: J* of the last sample at epochs 3, 12, 24, 99: ~.4f ~.4f ~.4f ~.4f; largest |log10 J* - curve| ~.4f~n"
            "    mean |e|^2 at 3, 12, 24, 100: ~.4f ~.4f ~.4f ~.4f (least squares ~.4f); test points right: ~b of 500 (least squares ~b)~n"
            "    wrong: ~ts~n"
            "    H rose at ~.1f % of the changes of sample, in ~b of the 150000 intervals; exact step against dopri5: ~.2e~n",
            [E] ++ [element(1, element(K, R)) || K <- [3, 12, 24, 99]] ++ [lists:max(Logs)]
            ++ [element(2, element(K, R)) || K <- [3, 12, 24, 100]] ++ [mean(Ls, Train), right(Q, Test), right(Ls, Test), wrong(Q, Test), 100 * Up / 149999, Bad,
                lists:max([abs(X - Y) || {X, Y} <- lists:zip(Qa, Qb)]) + 1.0e-99])
      end || E <- [printed, code]]]
        ++ [f("  curve at 3, 12, 24, 100: ~.4f ~.4f ~.4f ~.4f~n",
              [math:pow(10, element(2, hd(lists:sort(fun({A, _}, {B, _}) -> abs(A - X) =< abs(B - X) end, C)))) || X <- [3, 12, 24, 100]])].

mean(Q, Set) -> lists:sum([err(Q, S) || S <- Set]) / length(Set).
wrong(Q, Set) -> [f("point (~.4f, ~.4f) of class ~w, y1 - y2 = ~.4f; ", [U1, U2, 2 - round(L1), Y1 - Y2])
                  || {U1, U2, L1, _} = S <- Set, {Y1, Y2} <- [out(Q, S)], (Y1 > Y2) =/= (L1 > 0.5)].
right(Q, Set) -> length([1 || {_, _, L1, _} = S <- Set, {Y1, Y2} <- [out(Q, S)], (Y1 > Y2) =:= (L1 > 0.5)]).

%% For one sample the equation is linear: along a = (u, 1) with rate K (|a|^2 + beta), across it with K beta, both
%% overdamped. {position, velocity} after 0.1 from x (from the limit) and v: a 2 x 2 matrix.
coefficients({U1, U2, L1, L2}, {K, D, _}, Be) ->
    N = U1 * U1 + U2 * U2 + 1,
    {{U1, U2, 1.0}, N, {L1 / (N + Be), L2 / (N + Be)}, matrix(K * (N + Be), D), matrix(K * Be, D)}.
matrix(K, D) ->
    R = math:sqrt(D * D - 4 * K), P = -2 * K / (D + R), M = -(D + R) / 2,         % P without cancellation
    Ep = math:exp(P * 0.1), Em = math:exp(M * 0.1),
    {(P * Em - M * Ep) / (P - M), (Ep - Em) / (P - M), P * M * (Em - Ep) / (P - M), (P * Ep - M * Em) / (P - M)}.

%% H = K (|e|^2 + beta |theta|^2) / 2 + |theta'|^2 / 2 with this sample
sample({S, {A, N, {T1, T2}, Along, Across}}, {K, _, _}, {{[Q1, Q2, Q3, Q4, Q5, Q6], [V1, V2, V3, V4, V5, V6]}, {Up, Bad, Hprev}}) ->
    H = fun(Q, V) -> (K * (err(Q, S) + 0.001 * sq(Q)) + sq(V)) / 2 end,
    H0 = H([Q1, Q2, Q3, Q4, Q5, Q6], [V1, V2, V3, V4, V5, V6]),
    {Qa, Va} = row({Q1, Q2, Q3}, {V1, V2, V3}, A, N, T1, Along, Across),
    {Qb, Vb} = row({Q4, Q5, Q6}, {V4, V5, V6}, A, N, T2, Along, Across),
    H1 = H(Qa ++ Qb, Va ++ Vb),
    {{Qa ++ Qb, Va ++ Vb}, {Up + one(is_float(Hprev) andalso H0 > Hprev), Bad + one(H1 > H0 * (1 + 1.0e-12)), H1}}.
one(true) -> 1; one(false) -> 0.

row({Q1, Q2, Q3}, {V1, V2, V3}, {A1, A2, A3}, N, T, {C, S, Cd, Sd}, {Co, So, Cdo, Sdo}) ->
    X = (Q1 * A1 + Q2 * A2 + Q3 * A3) / N, V = (V1 * A1 + V2 * A2 + V3 * A3) / N,
    X1 = T + C * (X - T) + S * V, Vn = Cd * (X - T) + Sd * V,
    L = [{Q1 - X * A1, V1 - V * A1, A1}, {Q2 - X * A2, V2 - V * A2, A2}, {Q3 - X * A3, V3 - V * A3, A3}],
    {[X1 * A + Co * Q + So * W || {Q, W, A} <- L], [Vn * A + Cdo * Q + Sdo * W || {Q, W, A} <- L]}.

%% the least-squares classifier with beta = 0.001, by Cramer's rule
least_squares(Train) ->
    Av = fun(F) -> lists:sum([F(S) || S <- Train]) / length(Train) end,
    [A, B, C, D, E] = [Av(F) || F <- [fun({X, _, _, _}) -> X * X end, fun({X, Y, _, _}) -> X * Y end, fun({X, _, _, _}) -> X end,
                                      fun({_, Y, _, _}) -> Y * Y end, fun({_, Y, _, _}) -> Y end]],
    M = [[A + 0.001, B, C], [B, D + 0.001, E], [C, E, 1.001]],
    lists:append([begin
                      V = [Av(fun(S) -> element(K, S) * element(1, S) end), Av(fun(S) -> element(K, S) * element(2, S) end), Av(fun(S) -> element(K, S) end)],
                      [det([[case J of I -> Vr; _ -> X end || {J, X} <- lists:enumerate(Row)] || {Row, Vr} <- lists:zip(M, V)]) / det(M) || I <- [1, 2, 3]]
                  end || K <- [3, 4]]).
det([[A, B, C], [D, E, F], [G, H, I]]) -> A * (E * I - F * H) - B * (D * I - F * G) + C * (D * H - E * G).

%% Section V.B with the settings of 02_nonlinear_vector_field.ipynb: J = mean of the squares over both columns,
%% theta'' + 2 B theta' + 2 grad J = 0, B = 0.5, to t = 100; weights and biases uniform in +-1/sqrt(inputs) (PyTorch's
%% default start, not the N(0, 1) of the text), omega uniform on [0, 1); the error on the 20 x 20 grid over the
%% trajectory's range. pq_nn's gradient, splitting steps of 0.05; the start is random, so 10 seeds.
duffing(_) ->
    Phi = fun(_, [A, B]) -> [B, -A - 0.5 * B - A * A * A] end,           % the notebook's; the text has -A - B - 0.5 A^3
    PhiT = fun(_, [A, B]) -> [B, -A - B - 0.5 * A * A * A] end,
    Me = self(),
    {ok, Net} = pq_nn:new(#{sizes => [2, 16, 16, 2], activation => {softplus, 10}}),
    One = fun(F, Seed) ->
        Ts = 0.02, H = 0.05,
        {Us, _} = lists:mapfoldl(fun(_, X) -> {ok, Y, _} = pq_integrators:dopri5(F, 0.0, X, Ts, #{}), {X, Y} end, [1.5, 1.0], lists:seq(1, 400)),
        Ys = [[(B - A) / Ts || {A, B} <- lists:zip(U, V)] || {U, V} <- lists:zip(lists:droplast(Us), tl(Us))],
        LG = pq_nn:loss(Net, fun(#{x := X, y := Y}) -> pq_nn:mse(pq_nn:apply(Net, X), Y) end,
                        #{x => pq_ad:rmat(lists:droplast(Us)), y => pq_ad:rmat(Ys)}),
        _ = rand:seed(exsss, Seed),
        U = fun(N, L) -> [L * (2 * rand:uniform() - 1) || _ <- lists:seq(1, N)] end,
        Q0 = U(48, 1 / math:sqrt(2)) ++ U(272, 0.25) ++ U(34, 0.25),
        W0 = [2 * rand:uniform() || _ <- Q0],
        G = fun(Q) -> {ok, _, Gr} = LG(Q), [2 * X || X <- Gr] end,
        Path = ph_flow:split(G, {Q0, W0}, 1.0, H, 2000),
        J = fun(K) -> {ok, L, _} = LG(element(1, lists:nth(K + 1, Path))), L end,

        Rng = fun(I) -> C = [lists:nth(I, X) || X <- Us], Lo = lists:min(C), Hi = lists:max(C), [Lo + (Hi - Lo) * K / 19 || K <- lists:seq(0, 19)] end,
        Grid = [[X, Y] || X <- Rng(1), Y <- Rng(2)],
        {ok, Out} = pq_nn:eval(Net, element(1, lists:last(Path)), Grid),
        Es = lists:sort([norm([P - Q || {P, Q} <- lists:zip(O, F(0, X))]) || {O, X} <- lists:zip(Out, Grid)]),
        {J(0), J(600), J(2000), lists:nth(200, Es), lists:last(Es)}
    end,
    ["Section V.B, the vector field, 10 random starts: medians (least-largest)\n" |
     [begin
          Rs = [receive {P, R} -> R end || P <- [spawn_link(fun() -> Me ! {self(), One(F, Sd)} end) || Sd <- lists:seq(1, 10)]],
          M = fun(I) -> L = lists:sort([element(I, R) || R <- Rs]), [lists:nth(5, L), hd(L), lists:last(L)] end,
          f("  ~s: loss at t = 0 ~.2f (~.2f-~.2f), 30: ~.2e (~.2e-~.2e), 100: ~.2e (~.2e-~.2e); field error, median ~.3f (~.3f-~.3f), largest ~.2f (~.2f-~.2f)~n",
            [Name | lists:append([M(I) || I <- [1, 2, 3, 4, 5]])])
      end || {Name, F} <- [{"equation in the notebook", Phi}, {"equation in the text", PhiT}]]].
