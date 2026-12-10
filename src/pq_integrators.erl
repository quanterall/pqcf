%% Integrators for user ODEs and splitting methods (request from satellite-swarm-eagents, math inventory area 6;
%% phase M1): classical RK4 (float and pq_mp), adaptive Dormand-Prince 5(4) with step control, the kick-drift-kick
%% (leapfrog / Wisdom-Holman) step and Yoshida's fourth-order composition of it, with user drift and kick functions.
%%
%% States are lists of numbers (floats, or pq_mp for rk4_mp). F(T, Y) -> dY/dT. Drift(State, H, T) -> State after H of
%% the unperturbed motion (e.g. exact Kepler motion); Kick(State, H, T) -> State after an impulse of H of the
%% perturbation. The tableaux are exported as exact rationals (tableau/1), so that their order conditions can be
%% checked in Lean (examples/lean/certificates/integrators.lean).
%% References: J. R. Dormand, P. J. Prince, J. Comput. Appl. Math. 6 (1980) 19; H. Yoshida, Phys. Lett. A 150 (1990)
%% 262; J. Wisdom, M. Holman, Astron. J. 102 (1991) 1528.
-module(pq_integrators).
-export([rk4/4, rk4_mp/5, dopri5/5, kdk/5, yoshida4/5, yoshida_weights/0, tableau/1]).

%%% RK4

rk4(F, T, Y, H) ->
    K1 = F(T, Y),
    K2 = F(T + H / 2, axpy(H / 2, K1, Y)),
    K3 = F(T + H / 2, axpy(H / 2, K2, Y)),
    K4 = F(T + H, axpy(H, K3, Y)),
    [Yi + H / 6 * (A + 2 * B + 2 * C + D) || {Yi, A, B, C, D} <- zip5(Y, K1, K2, K3, K4)].

%% the same at P bits: F(T, Y) receives and returns pq_mp lists
rk4_mp(F, T0, Y0, H0, P) ->
    T = pq_mp:from(T0, P), H = pq_mp:from(H0, P), Y = [pq_mp:from(V, P) || V <- Y0],
    Half = pq_mp:divide(H, pq_mp:from(2, P), P),
    Ax = fun(S, K, Yy) -> [pq_mp:add(Yi, pq_mp:mul(S, Ki, P), P) || {Yi, Ki} <- lists:zip(Yy, K)] end,
    K1 = F(T, Y),
    K2 = F(pq_mp:add(T, Half, P), Ax(Half, K1, Y)),
    K3 = F(pq_mp:add(T, Half, P), Ax(Half, K2, Y)),
    K4 = F(pq_mp:add(T, H, P), Ax(H, K3, Y)),
    Six = pq_mp:divide(H, pq_mp:from(6, P), P),
    Two = pq_mp:from(2, P),
    [pq_mp:add(Yi, pq_mp:mul(Six, pq_mp:add(pq_mp:add(A, pq_mp:mul(Two, B, P), P), pq_mp:add(pq_mp:mul(Two, C, P), D, P), P), P), P)
     || {Yi, A, B, C, D} <- zip5(Y, K1, K2, K3, K4)].

%%% Dormand-Prince 5(4), adaptive

%% integrate from T0 to T1: {ok, Y1, #{steps, rejected}} | {error, Why}. Opts: rtol (1e-10), atol (1e-12), h0 (from
%% the interval), max_steps (100000), hmin (1e-12 of the interval).
dopri5(F, T0, Y0, T1, Opts) ->
    Rtol = maps:get(rtol, Opts, 1.0e-10), Atol = maps:get(atol, Opts, 1.0e-12),
    Span = T1 - T0,
    Dir = case Span >= 0 of true -> 1; false -> -1 end,
    H0 = maps:get(h0, Opts, Span / 100),
    {A, B, Bs, C} = float_tableau(),
    dp_loop(F, T0, Y0, T1, H0, Dir, A, B, Bs, C, Rtol, Atol, maps:get(max_steps, Opts, 100000),
            abs(Span) * 1.0e-12, 0, 0).

dp_loop(_, T, Y, T1, _, Dir, _, _, _, _, _, _, _, _, Steps, Rej) when Dir * (T1 - T) =< 0 ->
    _ = T, {ok, Y, #{steps => Steps, rejected => Rej}};
dp_loop(_, _, _, _, _, _, _, _, _, _, _, _, Max, _, Steps, _) when Steps >= Max -> {error, max_steps};
dp_loop(F, T, Y, T1, H0, Dir, A, B, Bs, C, Rtol, Atol, Max, Hmin, Steps, Rej) ->
    H = case Dir * (T + H0 - T1) > 0 of true -> T1 - T; false -> H0 end,
    Ks = stages(F, T, Y, H, A, C),
    Y5 = combine(Y, Ks, B, H),
    Y4 = combine(Y, Ks, Bs, H),
    Err = math:sqrt(lists:sum([math:pow((Yh - Yl) / (Atol + Rtol * max(abs(Yi), abs(Yh))), 2)
                               || {Yi, Yh, Yl} <- lists:zip3(Y, Y5, Y4)]) / length(Y)),
    Fac = case Err == 0 of true -> 5.0; false -> min(5.0, max(0.2, 0.9 * math:pow(Err, -0.2))) end,
    case Err =< 1.0 of
        true -> dp_loop(F, T + H, Y5, T1, H * Fac, Dir, A, B, Bs, C, Rtol, Atol, Max, Hmin, Steps + 1, Rej);
        false when abs(H) < Hmin -> {error, {step_too_small, T}};
        false -> dp_loop(F, T, Y, T1, H * Fac, Dir, A, B, Bs, C, Rtol, Atol, Max, Hmin, Steps, Rej + 1)
    end.

%% the stage derivatives K_1 .. K_s in order (built reversed, then turned)
stages(F, T, Y, H, A, C) ->
    Rev = lists:foldl(fun({Ci, Ai}, Ks) ->
                              Yi = lists:foldl(fun({Aij, Kj}, Acc) -> axpy(H * Aij, Kj, Acc) end, Y, lists:zip(Ai, lists:sublist(lists:reverse(Ks), length(Ai)))),
                              [F(T + Ci * H, Yi) | Ks]
                      end, [], lists:zip(C, A)),
    lists:reverse(Rev).
combine(Y, Ks, Bw, H) -> lists:foldl(fun({Bj, Kj}, Acc) -> axpy(H * Bj, Kj, Acc) end, Y, lists:zip(Bw, Ks)).

%%% Splitting

%% one kick-drift-kick step of length H at time T
kdk(Drift, Kick, S, H, T) ->
    S1 = Kick(S, H / 2, T),
    S2 = Drift(S1, H, T),
    Kick(S2, H / 2, T + H).

%% Yoshida's fourth-order composition: kdk steps of w1 H, w0 H, w1 H
yoshida4(Drift, Kick, S, H, T) ->
    {W0, W1} = yoshida_weights(),
    {S3, _} = lists:foldl(fun(W, {Acc, Ti}) -> {kdk(Drift, Kick, Acc, W * H, Ti), Ti + W * H} end, {S, T}, [W1, W0, W1]),
    S3.

%% w1 = 1 / (2 - 2^(1/3)), w0 = -2^(1/3) / (2 - 2^(1/3)): w0 + 2 w1 = 1, w0^3 + 2 w1^3 = 0
yoshida_weights() ->
    C = math:pow(2.0, 1 / 3),
    {-C / (2 - C), 1 / (2 - C)}.

%%% Tableaux as exact rationals {A (rows below the diagonal), B, Bstar (or none), C}

tableau(rk4) ->
    {[[], [{1, 2}], [{0, 1}, {1, 2}], [{0, 1}, {0, 1}, {1, 1}]],
     [{1, 6}, {1, 3}, {1, 3}, {1, 6}], none, [{0, 1}, {1, 2}, {1, 2}, {1, 1}]};
tableau(dopri5) ->
    {[[],
      [{1, 5}],
      [{3, 40}, {9, 40}],
      [{44, 45}, {-56, 15}, {32, 9}],
      [{19372, 6561}, {-25360, 2187}, {64448, 6561}, {-212, 729}],
      [{9017, 3168}, {-355, 33}, {46732, 5247}, {49, 176}, {-5103, 18656}],
      [{35, 384}, {0, 1}, {500, 1113}, {125, 192}, {-2187, 6784}, {11, 84}]],
     [{35, 384}, {0, 1}, {500, 1113}, {125, 192}, {-2187, 6784}, {11, 84}, {0, 1}],
     [{5179, 57600}, {0, 1}, {7571, 16695}, {393, 640}, {-92097, 339200}, {187, 2100}, {1, 40}],
     [{0, 1}, {1, 5}, {3, 10}, {4, 5}, {8, 9}, {1, 1}, {1, 1}]}.

float_tableau() ->
    {A, B, Bs, C} = tableau(dopri5),
    Fl = fun({P, Q}) -> P / Q end,
    {[[Fl(X) || X <- Row] || Row <- A], [Fl(X) || X <- B], [Fl(X) || X <- Bs], [Fl(X) || X <- C]}.

axpy(A, X, Y) -> [Yi + A * Xi || {Xi, Yi} <- lists:zip(X, Y)].
zip5([A | As], [B | Bs], [C | Cs], [D | Ds], [E | Es]) -> [{A, B, C, D, E} | zip5(As, Bs, Cs, Ds, Es)];
zip5([], [], [], [], []) -> [].
