%% Laurent series in eps, d = 4 - 2 eps, for one-loop amplitudes: {Lowest power, [Coefficient]}, eight coefficients kept, and the
%% values at a rational point of the coefficients that pq_ibp's reduction gives (pq_ee_qed, pq_ee_weak). Also Re Li_2.
-module(pq_eps).
-export([coefficient/4, re_pow/2, li2/1, from/2, plus/2, times/2, inverse/1]).
-export_type([series/0, polynomial/0]).

-type series() :: {integer(), [float()]}.
%% [{Coefficient, {power of d, of s, of t, ..}}]
-type polynomial() :: [{integer(), tuple()}].

-define(PI, 3.141592653589793).
-define(TOP, 7).                                                        % terms kept in eps

%% N/D at s = S/Q, t = T/Q, .. for Values = [S, T, ..]; both are exact integers, times the same power of Q, until the last division
-spec coefficient(polynomial(), polynomial(), [integer()], pos_integer()) -> series().
coefficient(N, D, Values, Q) ->
    Deg = lists:max([lists:sum(tl(tuple_to_list(X))) || {_, X} <- N ++ D]), P = fun(L) -> polynomial(L, Values, Q, Deg) end,
    {Low, Dn} = strip(0, P(D)), {Ln, Nm} = strip(0, P(N)), [D0 | _] = Dn,
    times({Ln, [ratio(X, D0) || X <- Nm]}, inverse({Low, [ratio(X, D0) || X <- Dn]})).

ratio(A, B) -> Sh = 1 bsl 200, (A * Sh div B) / Sh.

strip(K, [0 | L]) -> strip(K + 1, L);
strip(K, L) -> {K, L}.

polynomial(L, Values, Q, Deg) ->
    Byd = lists:foldl(fun({C, X}, M) ->
                              [A | Es] = tuple_to_list(X),
                              V = lists:foldl(fun({Y, E}, Acc) -> Acc * ipow(Y, E) end, C * ipow(Q, Deg - lists:sum(Es)), lists:zip(Values, Es)),
                              maps:update_with(A, fun(W) -> W + V end, V, M)
                      end, #{}, L),
    % d^A = (4 - 2 eps)^A
    [lists:sum([V * binomial(A, K) * ipow(4, A - K) * ipow(-2, K) || {A, V} <- maps:to_list(Byd), K =< A])
     || K <- lists:seq(0, lists:max(maps:keys(Byd)))].

ipow(_, 0) -> 1;
ipow(X, N) -> X * ipow(X, N - 1).

binomial(_, 0) -> 1;
binomial(N, K) -> binomial(N, K - 1) * (N - K + 1) div K.

%% Re exp(-eps (L - i N pi))
-spec re_pow(float(), integer()) -> series().
re_pow(L, N) ->
    {_, _, Cs} = lists:foldl(fun(K, {Re, Im, A}) ->
                                     % (Re + i Im) (-(L - i N pi)) / K
                                     W = N * ?PI, {(-Re * L - Im * W) / K, (Re * W - Im * L) / K, [Re | A]}
                             end, {1.0, 0.0, []}, lists:seq(1, ?TOP + 1)),
    {0, lists:reverse(Cs)}.

%% Re Li_2
-spec li2(float()) -> float().
li2(X) when X > 1 -> L = math:log(X), ?PI * ?PI / 3 - L * L / 2 - li2(1 / X);
li2(X) when X < -1 -> L = math:log(-X), -?PI * ?PI / 6 - L * L / 2 - li2(1 / X);
li2(X) when X == 1 -> ?PI * ?PI / 6;
li2(X) when X > 0.5 -> ?PI * ?PI / 6 - math:log(X) * math:log(1 - X) - li2(1 - X);
li2(X) when X < -0.5 -> L = math:log(1 - X), -L * L / 2 - li2(X / (X - 1));
li2(X) -> lists:foldl(fun(K, A) -> X * A + 1 / (K * K) end, 0.0, lists:seq(60, 1, -1)) * X.

%% the coefficients from the power L on, at least three
-spec from(integer(), series()) -> [float()].
from(L, {L, C}) -> C ++ lists:duplicate(max(0, 3 - length(C)), 0.0);
from(L, {K, C}) when K > L -> from(L, {K - 1, [0.0 | C]}).

plus({K, A}, {L, B}) when K > L -> plus({L, B}, {K, A});
plus({K, A}, {L, B}) -> {K, add_lists(A, lists:duplicate(L - K, 0.0) ++ B)}.

add_lists([X | A], [Y | B]) -> [X + Y | add_lists(A, B)];
add_lists([], B) -> B;
add_lists(A, []) -> A.

times({K, A}, {L, B}) ->
    {K + L, lists:sublist(lists:foldr(fun(X, Acc) -> add_lists([X * Y || Y <- B], [0.0 | Acc]) end, [], A), ?TOP + 1)}.

%% 1 / series; the lowest coefficient is not zero
inverse({K, [A | Rest]}) ->
    {-K, lists:reverse(lists:foldl(fun(_, Rev) -> [-dot(Rest, Rev) / A | Rev] end, [1 / A], lists:seq(1, ?TOP)))}.

dot([X | A], [Y | B]) -> X * Y + dot(A, B);
dot(_, _) -> 0.0.
