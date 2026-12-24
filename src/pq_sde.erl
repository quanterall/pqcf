%% Stochastic differential equations, one step at a time (request from radiation-monitor: Lagrangian
%% particle transport, where each particle is advected by a wind field and diffused by turbulence):
%%
%%   dY = a(t, Y) dt + b(t, Y) dW,   Y a list of floats, the noise diagonal (one Wiener increment per
%%   component: b(t, Y) returns a list as long as Y)
%%
%%   euler_maruyama/6  Y + a h + b sqrt(h) xi: strong order 1/2, weak order 1 (Kloeden & Platen,
%%                     Numerical Solution of Stochastic Differential Equations, 1992, sections 9.1, 10.2)
%%   split_step/6      the drift by pq_integrators:rk4 over h, then the noise b(t, Y) sqrt(h) xi at the
%%                     step's start: strong order 1 for additive noise (b independent of Y), the drift's
%%                     error O(h^4); for multiplicative noise as Euler-Maruyama
%%   path/7            Steps steps of split_step from (T0, Y0), returning the points and the stream after
%%
%% xi is a list of independent standard normals, one per component, taken from a stream:
%%   stream/1          a seeded stream: rand's exsss algorithm (Xorshift116**), pure Erlang, so it needs
%%                     no NIF and gives the same numbers on every node for the same seed and OTP release
%%                     (the algorithm is fixed by name; it is not the ChaCha8 stream of pq_nif, GT-R01)
%%   normals/2         the next N standard normals (rand:normal_s/1) and the stream after them
%%
%% A result is a pure function of the seed and the arguments, so a Monte Carlo run split into pq_task tasks
%% with their own seeds gives the same answer however it is spread (D1).
-module(pq_sde).

-export([stream/1, normals/2, euler_maruyama/6, split_step/6, path/7]).

-export_type([stream/0]).

-opaque stream() :: rand:state().

%% A stream from an integer or a tuple of three integers.
-spec stream(integer() | {integer(), integer(), integer()}) -> stream().
stream(Seed) when is_integer(Seed) -> rand:seed_s(exsss, Seed);
stream({A, B, C} = Seed) when is_integer(A), is_integer(B), is_integer(C) -> rand:seed_s(exsss, Seed).

%% The next N standard normals, in order, and the stream after them.
-spec normals(non_neg_integer(), stream()) -> {[float()], stream()}.
normals(N, S) -> normals(N, S, []).

normals(0, S, Acc) -> {lists:reverse(Acc), S};
normals(N, S, Acc) ->
    {X, S1} = rand:normal_s(S),
    normals(N - 1, S1, [X | Acc]).

%% One Euler-Maruyama step of length H from (T, Y) with the normals Xi.
-spec euler_maruyama(fun((number(), [float()]) -> [float()]), fun((number(), [float()]) -> [float()]),
                     number(), [float()], number(), [float()]) -> [float()].
euler_maruyama(A, B, T, Y, H, Xi) ->
    Sq = math:sqrt(H),
    [Yi + Ai * H + Bi * Sq * X || {Yi, Ai, Bi, X} <- zip4(Y, A(T, Y), B(T, Y), Xi)].

%% One step: the drift integrated by RK4 (pq_integrators:rk4/4), then the noise.
-spec split_step(fun((number(), [float()]) -> [float()]), fun((number(), [float()]) -> [float()]),
                 number(), [float()], number(), [float()]) -> [float()].
split_step(A, B, T, Y, H, Xi) ->
    Sq = math:sqrt(H),
    Drifted = pq_integrators:rk4(A, T, Y, H),
    [Yd + Bi * Sq * X || {Yd, Bi, X} <- lists:zip3(Drifted, B(T, Y), Xi)].

%% Steps split steps of length H from (T0, Y0): {[{T, Y}] from T0 + H on, the stream after}.
-spec path(fun((number(), [float()]) -> [float()]), fun((number(), [float()]) -> [float()]),
           number(), [float()], number(), non_neg_integer(), stream()) -> {[{number(), [float()]}], stream()}.
path(A, B, T0, Y0, H, Steps, S0) ->
    N = length(Y0),
    {Pts, _, _, S} = lists:foldl(fun(_, {Acc, T, Y, S1}) ->
        {Xi, S2} = normals(N, S1),
        Y1 = split_step(A, B, T, Y, H, Xi),
        {[{T + H, Y1} | Acc], T + H, Y1, S2}
    end, {[], T0, Y0, S0}, lists:seq(1, Steps)),
    {lists:reverse(Pts), S}.

zip4([A | As], [B | Bs], [C | Cs], [D | Ds]) -> [{A, B, C, D} | zip4(As, Bs, Cs, Ds)];
zip4([], [], [], []) -> [].
