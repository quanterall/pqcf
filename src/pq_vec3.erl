%% 3-vectors and 3x3 matrices (request from satellite-swarm-eagents, math inventory area 1; phase M1), in floats and in
%% pq_mp at P bits (the *_mp functions). Vectors are {X, Y, Z}; matrices are rows {{..}, {..}, {..}} (pq_frames'
%% rotations and products use the same form).
%%
%% angle(A, B) is the angle between two vectors (atan2 of |a x b| and a . b, accurate at 0 and pi); clamp(X) limits to
%% [-1, 1]; mod2pi(X) is X - 2 pi floor(X / 2 pi), in [0, 2 pi).
-module(pq_vec3).
-export([add/2, sub/2, scale/2, neg/1, dot/2, cross/2, norm/1, norm2/1, unit/1, angle/2, clamp/1, mod2pi/1,
         mmul/2, mvec/2, transpose/1, identity/0, outer/2, madd/2, mscale/2,
         add_mp/3, sub_mp/3, scale_mp/3, dot_mp/3, cross_mp/3, norm_mp/2, unit_mp/2, mod2pi_mp/2]).

add({A, B, C}, {D, E, F}) -> {A + D, B + E, C + F}.
sub({A, B, C}, {D, E, F}) -> {A - D, B - E, C - F}.
scale(K, {A, B, C}) -> {K * A, K * B, K * C}.
neg({A, B, C}) -> {-A, -B, -C}.
dot({A, B, C}, {D, E, F}) -> A * D + B * E + C * F.
cross({A, B, C}, {D, E, F}) -> {B * F - C * E, C * D - A * F, A * E - B * D}.
norm2(V) -> dot(V, V).
norm(V) -> math:sqrt(dot(V, V)).
unit(V) -> scale(1 / norm(V), V).
angle(A, B) -> math:atan2(norm(cross(A, B)), dot(A, B)).
clamp(X) when X > 1 -> 1.0;
clamp(X) when X < -1 -> -1.0;
clamp(X) -> X.
mod2pi(X) ->
    T = 2 * math:pi(),
    Y = X - T * math:floor(X / T),
    case Y >= T of true -> Y - T; false -> Y end.

mmul(A, B) -> pq_frames:mmul(A, B).
mvec(M, V) -> pq_frames:mvec(M, V).
transpose(M) -> pq_frames:transpose(M).
identity() -> {{1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0}}.
outer({A, B, C}, {D, E, F}) -> {{A * D, A * E, A * F}, {B * D, B * E, B * F}, {C * D, C * E, C * F}}.
madd(M, N) -> list_to_tuple([add(element(I, M), element(I, N)) || I <- [1, 2, 3]]).
mscale(K, M) -> list_to_tuple([scale(K, element(I, M)) || I <- [1, 2, 3]]).

%%% pq_mp at P bits (inputs may be numbers or pq_mp values)

m(X, P) -> pq_mp:from(X, P).
add_mp({A, B, C}, {D, E, F}, P) -> {pq_mp:add(m(A, P), m(D, P), P), pq_mp:add(m(B, P), m(E, P), P), pq_mp:add(m(C, P), m(F, P), P)}.
sub_mp({A, B, C}, {D, E, F}, P) -> {pq_mp:sub(m(A, P), m(D, P), P), pq_mp:sub(m(B, P), m(E, P), P), pq_mp:sub(m(C, P), m(F, P), P)}.
scale_mp(K, {A, B, C}, P) -> Km = m(K, P), {pq_mp:mul(Km, m(A, P), P), pq_mp:mul(Km, m(B, P), P), pq_mp:mul(Km, m(C, P), P)}.
dot_mp({A, B, C}, {D, E, F}, P) ->
    pq_mp:add(pq_mp:add(pq_mp:mul(m(A, P), m(D, P), P), pq_mp:mul(m(B, P), m(E, P), P), P), pq_mp:mul(m(C, P), m(F, P), P), P).
cross_mp({A, B, C}, {D, E, F}, P) ->
    X = fun(U, V, W, Z) -> pq_mp:sub(pq_mp:mul(m(U, P), m(V, P), P), pq_mp:mul(m(W, P), m(Z, P), P), P) end,
    {X(B, F, C, E), X(C, D, A, F), X(A, E, B, D)}.
norm_mp(V, P) -> pq_mp:sqrt(dot_mp(V, V, P), P).
unit_mp(V, P) -> scale_mp(pq_mp:divide(m(1, P), norm_mp(V, P), P), V, P).
mod2pi_mp(X0, P) ->
    X = m(X0, P), T = pq_mp:mul(m(2, P), pq_mp:pi(P), P),
    K = floor(pq_mp:to_float(pq_mp:divide(X, T, P))),
    Y = pq_mp:sub(X, pq_mp:mul(m(K, P), T, P), P),
    % the float floor may be one off at the edges
    case {pq_mp:cmp(Y, m(0, P)), pq_mp:cmp(Y, T)} of
        {-1, _} -> pq_mp:add(Y, T, P);
        {_, C} when C >= 0 -> pq_mp:sub(Y, T, P);
        _ -> Y
    end.
