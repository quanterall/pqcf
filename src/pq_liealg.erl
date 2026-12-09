%% Simple Lie algebras from their Cartan matrices (plan "brane theory and M-theory", BR3): every type A_n, B_n, C_n,
%% D_n, E6, E7, E8, F4, G2. Roots, Weyl's dimension formula, the weights of minuscule representations, and the power
%% sums sum_mu (mu, x)^k over a representation's weights, which are the traces tr_R F^k on the Cartan subalgebra: the
%% trace identities behind anomaly cancellation are polynomial identities between them.
%%
%% Conventions (Bourbaki's numbering of the simple roots): the Cartan matrix A_ij = <alpha_i, alpha_j^vee> =
%% 2 (alpha_i, alpha_j) / (alpha_j, alpha_j). Roots are given by their coefficients on the simple roots, weights by
%% their Dynkin labels (on the fundamental weights); the pairing of a weight mu with a Cartan element
%% x = sum x_j alpha_j^vee is sum mu_j x_j, so a power sum is a polynomial in x_1 .. x_rank (pq_sym_gcd's form).
%% Exact throughout (integers and rationals).
-module(pq_liealg).
-export([cartan/2, rank/1, positive_roots/2, dimension/1, dimension/3, weyl_orbit/3, adjoint_weights/2,
         representation_weights/3, power_sum/3, inner/4]).

%% the Cartan matrix of a simple type, rows and columns in Bourbaki's order
cartan(a, N) when N >= 1 -> tri(N, fun(_, _) -> -1 end);
cartan(b, N) when N >= 2 -> set(tri(N, fun(_, _) -> -1 end), N - 1, N, -2);    % alpha_n short
cartan(c, N) when N >= 2 -> set(tri(N, fun(_, _) -> -1 end), N, N - 1, -2);    % alpha_n long
cartan(d, N) when N >= 3 ->
    % alpha_(n-2) joined to both alpha_(n-1) and alpha_n
    M0 = tri(N - 1, fun(_, _) -> -1 end),
    M1 = [R ++ [0] || R <- M0] ++ [lists:duplicate(N, 0)],
    M2 = set(set(M1, N, N, 2), N - 2, N, -1),
    set(M2, N, N - 2, -1);
cartan(e, N) when N >= 6, N =< 8 ->
    % 1-3-4-5-6(-7-8), 2 joined to 4
    Edges = [{1, 3}, {3, 4}, {4, 5}, {5, 6}, {2, 4}] ++ [{6, 7} || N >= 7] ++ [{7, 8} || N >= 8],
    [[case {I, J} of
          {I, I} -> 2;
          _ -> case lists:member({I, J}, Edges) orelse lists:member({J, I}, Edges) of true -> -1; false -> 0 end
      end || J <- lists:seq(1, N)] || I <- lists:seq(1, N)];
cartan(f, 4) -> [[2, -1, 0, 0], [-1, 2, -2, 0], [0, -1, 2, -1], [0, 0, -1, 2]];
cartan(g, 2) -> [[2, -1], [-3, 2]].

tri(N, Off) ->
    [[if I =:= J -> 2; abs(I - J) =:= 1 -> Off(I, J); true -> 0 end || J <- lists:seq(1, N)] || I <- lists:seq(1, N)].

set(M, I, J, V) ->
    [case R of I -> [case C of J -> V; _ -> X end || {C, X} <- lists:enumerate(Row)]; _ -> Row end
     || {R, Row} <- lists:enumerate(M)].

rank(A) -> length(A).

at(A, I, J) -> lists:nth(J, lists:nth(I, A)).

%% half the squared lengths d_i of the simple roots, the longest 1: (alpha_i, alpha_j) = A_ij d_j is symmetric,
%% A_ij d_j = A_ji d_i
lengths(A) ->
    N = rank(A),
    % propagate along the Dynkin diagram from root 1
    D0 = #{1 => {1, 1}},
    D = grow(A, N, D0, [1]),
    Max = lists:foldl(fun(Q, M) -> qmax(Q, M) end, {0, 1}, maps:values(D)),
    [qdiv(maps:get(I, D), Max) || I <- lists:seq(1, N)].

grow(_, _, D, []) -> D;
grow(A, N, D, [I | Rest]) ->
    {D2, New} = lists:foldl(fun(J, {Acc, Nw}) ->
                                    case at(A, I, J) =/= 0 andalso not maps:is_key(J, Acc) of
                                        % d_j = d_i A_ji / A_ij
                                        true -> {Acc#{J => qmul(maps:get(I, Acc), {at(A, J, I), at(A, I, J)})}, [J | Nw]};
                                        false -> {Acc, Nw}
                                    end
                            end, {D, []}, lists:seq(1, N)),
    grow(A, N, D2, Rest ++ New).

%% (alpha_i, alpha_j) = A_ij d_j (with (alpha_j, alpha_j) = 2 d_j)
inner_simple(A, Ds, I, J) -> qmul({at(A, I, J), 1}, lists:nth(J, Ds)).

%% (mu, nu) for two vectors of coefficients on the simple roots
inner(A, Ds, Mu, Nu) ->
    N = rank(A),
    lists:foldl(fun({I, J}, S) -> qadd(S, qmul({lists:nth(I, Mu) * lists:nth(J, Nu), 1}, inner_simple(A, Ds, I, J))) end,
                {0, 1}, [{I, J} || I <- lists:seq(1, N), J <- lists:seq(1, N)]).

%% the positive roots, as coefficient vectors on the simple roots, by height: beta + alpha_i is a root exactly when
%% p > 0 in the alpha_i-string through beta, p = q - <beta, alpha_i^vee>, q the largest k with beta - k alpha_i a root
positive_roots(Type, N) ->
    A = cartan(Type, N),
    Simple = [unit(I, N) || I <- lists:seq(1, N)],
    roots_by_height(A, N, Simple, sets:from_list(Simple), Simple).

roots_by_height(_, _, [], All, _) -> lists:sort(fun(X, Y) -> {lists:sum(X), X} =< {lists:sum(Y), Y} end, sets:to_list(All));
roots_by_height(A, N, Level, All, Simple) ->
    Next = lists:usort([vadd(B, unit(I, N))
                        || B <- Level, I <- lists:seq(1, N),
                           begin
                               Q = qlen(B, I, N, All),
                               Pair = lists:sum([lists:nth(J, B) * at(A, J, I) || J <- lists:seq(1, N)]),
                               Q - Pair > 0
                           end]),
    New = [R || R <- Next, not sets:is_element(R, All)],
    roots_by_height(A, N, New, sets:union(All, sets:from_list(New)), Simple).

qlen(B, I, N, All) ->
    Down = vsub(B, unit(I, N)),
    case lists:all(fun(X) -> X >= 0 end, Down) andalso sets:is_element(Down, All) of
        true -> 1 + qlen(Down, I, N, All);
        false -> 0
    end.

unit(I, N) -> [case J of I -> 1; _ -> 0 end || J <- lists:seq(1, N)].
vadd(X, Y) -> [A + B || {A, B} <- lists:zip(X, Y)].
vsub(X, Y) -> [A - B || {A, B} <- lists:zip(X, Y)].

%% the dimension of the algebra: rank + 2 |positive roots|
dimension({Type, N}) -> N + 2 * length(positive_roots(Type, N)).

%% Weyl's dimension formula for the irreducible representation of highest weight Lambda (Dynkin labels):
%% prod over positive roots of (Lambda + rho, alpha^vee) / (rho, alpha^vee); with alpha = sum c_i alpha_i,
%% (mu, alpha^vee) = sum_i c_i d_i mu_i / d_alpha, d_alpha = (alpha, alpha)/2
dimension(Type, N, Lambda) ->
    A = cartan(Type, N),
    Ds = lengths(A),
    Rho = lists:duplicate(N, 1),
    Num = fun(Mu, Alpha) ->
                  Da = qdiv(inner(A, Ds, Alpha, Alpha), {2, 1}),
                  qdiv(lists:foldl(fun({I, C}, S) -> qadd(S, qmul({C * lists:nth(I, Mu), 1}, lists:nth(I, Ds))) end,
                                   {0, 1}, lists:enumerate(Alpha)), Da)
          end,
    R = lists:foldl(fun(Alpha, P) -> qmul(P, qdiv(Num(vadd(Lambda, Rho), Alpha), Num(Rho, Alpha))) end,
                    {1, 1}, positive_roots(Type, N)),
    {D, 1} = R,
    D.

%% the Weyl orbit of a weight (Dynkin labels): simple reflections s_i(mu)_j = mu_j - mu_i A_ij
weyl_orbit(Type, N, Mu) ->
    A = cartan(Type, N),
    orbit(A, N, [Mu], sets:from_list([Mu])).

orbit(_, _, [], Seen) -> lists:sort(sets:to_list(Seen));
orbit(A, N, [Mu | Rest], Seen) ->
    New = [Nu || I <- lists:seq(1, N), lists:nth(I, Mu) =/= 0,
                 Nu <- [[lists:nth(J, Mu) - lists:nth(I, Mu) * at(A, I, J) || J <- lists:seq(1, N)]],
                 not sets:is_element(Nu, Seen)],
    U = lists:usort(New),
    orbit(A, N, Rest ++ U, sets:union(Seen, sets:from_list(U))).

%% the weights of the adjoint representation with multiplicity: the roots (Dynkin labels) and rank zeros
adjoint_weights(Type, N) ->
    A = cartan(Type, N),
    Pos = [[lists:sum([lists:nth(I, C) * at(A, I, J) || I <- lists:seq(1, N)]) || J <- lists:seq(1, N)]
           || C <- positive_roots(Type, N)],
    Pos ++ [[-X || X <- W] || W <- Pos] ++ lists:duplicate(N, lists:duplicate(N, 0)).

%% the weights of a minuscule representation (every weight in the orbit of the highest, multiplicity 1): the vector
%% of so(2n) is {d, N, [1, 0, .., 0]}, the fundamental of su(n+1) {a, N, [1, 0, ..]}, the 27 of e6 {e, 6, [1, 0, ..]},
%% the 56 of e7 {e, 7, [0, .., 0, 1]}. Checked against Weyl's dimension formula (a minuscule weight's orbit is the
%% whole representation).
representation_weights(Type, N, Lambda) ->
    Ws = weyl_orbit(Type, N, Lambda),
    length(Ws) =:= dimension(Type, N, Lambda) orelse throw({liealg, not_minuscule}),
    Ws.

%% sum over the weights of (mu, x)^K, (mu, x) = sum_j mu_j x_j: a polynomial in x_1 .. x_rank (pq_sym_gcd's form)
power_sum(Weights, N, K) ->
    lists:foldl(fun(Mu, Acc) -> padd(Acc, ppow(lin(Mu, N), K, N)) end, #{}, Weights).

lin(Mu, N) -> maps:from_list([{[case J of I -> 1; _ -> 0 end || J <- lists:seq(1, N)], C} || {I, C} <- lists:enumerate(Mu), C =/= 0]).

ppow(_, 0, N) -> #{lists:duplicate(N, 0) => 1};
ppow(P, K, N) -> pq_sym_gcd:mul(P, ppow(P, K - 1, N)).

padd(A, B) ->
    maps:filter(fun(_, C) -> C =/= 0 end, maps:fold(fun(K, V, Acc) -> Acc#{K => maps:get(K, Acc, 0) + V} end, A, B)).

%%% Rationals

qn({A, B}) when B < 0 -> qn({-A, -B});
qn({A, B}) -> G = max(1, gcd(abs(A), B)), {A div G, B div G}.
qadd({A, B}, {C, D}) -> qn({A * D + C * B, B * D}).
qmul({A, B}, {C, D}) -> qn({A * C, B * D}).
qdiv({A, B}, {C, D}) -> qn({A * D, B * C}).
qmax({A, B} = X, {C, D} = Y) -> case A * D >= C * B of true -> X; false -> Y end.
gcd(A, 0) -> A;
gcd(A, B) -> gcd(B, A rem B).
