%% Exact arithmetic over a tower of radicals (decision record Q4; method M3 of the Lean certification plan).
%%
%% A number such as 1 - sqrt 2 or sqrt(3/sqrt 2 - 2) is written as a polynomial with rational coefficients in a few
%% variables, each bound by a relation x_k^d_k = R_k, where R_k has lower degree in x_k and may use the variables
%% before it: for KLM's NS gate, s^4 = 2 (s = 2^(1/4), so sqrt 2 = s^2 and 2^(-1/4) = s^3/2) and
%% t^2 = (3/2) s^2 - 2 (t = sqrt(3/sqrt 2 - 2)). Reduction modulo the relations brings any polynomial to its normal
%% form and records the cofactors: P = Σ C_k (x_k^d_k - R_k) + Rem. An identity L = R holds for every choice of the
%% variables that satisfies the relations exactly when L - R reduces to zero, and then the cofactors are what
%% `pq_lean:radical_identity/5` hands Lean, as the coefficients of a `linear_combination` of the relations.
%%
%% A polynomial is #{Exponents => Rational}, Exponents a tuple with one entry per variable of the tower, in order.
-module(pq_radical).
-export([const/2, var/2, add/2, sub/2, mul/2, scale/2, sum/2, product/2, is_zero/1, reduce/2, normal/2,
         permanent/2, to_expr/2]).
-export_type([poly/0, tower/0]).

-type rational() :: pq_sym_exact:rational().
-type poly() :: #{tuple() => rational()}.
-type tower() :: [{pos_integer(), poly()} | free].            % {d_k, R_k} or free, for each variable in order

%%% Polynomials

-spec const(rational() | integer(), non_neg_integer()) -> poly().
const(Q, N) -> clean(#{zero(N) => q(Q)}).

-spec var(pos_integer(), non_neg_integer()) -> poly().
var(K, N) when K >= 1, K =< N -> #{setelement(K, zero(N), 1) => {1, 1}}.

zero(N) -> list_to_tuple(lists:duplicate(N, 0)).

q(N) when is_integer(N) -> {N, 1};
q({_, _} = Q) -> Q.

-spec add(poly(), poly()) -> poly().
add(A, B) ->
    clean(maps:fold(fun(E, C, Acc) -> maps:update_with(E, fun(X) -> pq_sym_exact:radd(X, C) end, C, Acc) end, A, B)).

-spec sub(poly(), poly()) -> poly().
sub(A, B) -> add(A, scale(B, {-1, 1})).

-spec scale(poly(), rational() | integer()) -> poly().
scale(P, Q) -> clean(maps:map(fun(_, C) -> pq_sym_exact:rmul(C, q(Q)) end, P)).

-spec mul(poly(), poly()) -> poly().
mul(A, B) ->
    clean(maps:fold(fun(Ea, Ca, Acc) ->
                            maps:fold(fun(Eb, Cb, In) ->
                                              E = list_to_tuple([X + Y || {X, Y} <- lists:zip(tuple_to_list(Ea),
                                                                                              tuple_to_list(Eb))]),
                                              C = pq_sym_exact:rmul(Ca, Cb),
                                              maps:update_with(E, fun(X) -> pq_sym_exact:radd(X, C) end, C, In)
                                      end, Acc, B)
                    end, #{}, A)).

-spec sum([poly()], non_neg_integer()) -> poly().
sum(Ps, N) -> lists:foldl(fun add/2, const(0, N), Ps).

-spec product([poly()], non_neg_integer()) -> poly().
product(Ps, N) -> lists:foldl(fun mul/2, const(1, N), Ps).

clean(P) -> maps:filter(fun(_, {0, _}) -> false; (_, _) -> true end, P).

-spec is_zero(poly()) -> boolean().
is_zero(P) -> map_size(P) =:= 0.

%%% Reduction modulo the tower

%% {Remainder, Cofactors}: P = Σ C_k (x_k^d_k - R_k) + Remainder, the remainder of degree below d_k in every x_k.
%% The highest variable is reduced first; its relation only brings in lower ones, so this terminates.
-spec reduce(poly(), tower()) -> {poly(), [poly()]}.
reduce(P, Tower) ->
    N = length(Tower),
    reduce(P, Tower, N, lists:duplicate(N, #{})).

reduce(P, Tower, N, Cs) ->
    case first_reducible(P, Tower, N) of
        none -> {P, Cs};
        {E, K} ->
            {D, R} = lists:nth(K, Tower),
            C = maps:get(E, P),
            Lower = setelement(K, E, element(K, E) - D),
            T = #{Lower => C},
            Relation = sub(var_pow(K, D, N), R),
            reduce(sub(P, mul(T, Relation)), Tower, N,
                   lists:sublist(Cs, K - 1) ++ [add(lists:nth(K, Cs), T)] ++ lists:nthtail(K, Cs))
    end.

%% a monomial with x_k at or above d_k, the highest such k first
first_reducible(P, Tower, N) ->
    Hits = [{K, E} || E <- maps:keys(P), {K, {D, _}} <- lists:zip(lists:seq(1, N), Tower), element(K, E) >= D],
    % a free variable never reduces; the comprehension skips it, since `free` does not match {D, _}
    case Hits of
        [] -> none;
        _ -> {K, E} = lists:max(Hits), {E, K}
    end.

var_pow(K, D, N) -> #{setelement(K, zero(N), D) => {1, 1}}.

%% the normal form alone
-spec normal(poly(), tower()) -> poly().
normal(P, Tower) -> element(1, reduce(P, Tower)).

%%% Linear optics

%% the permanent of a square matrix of polynomials (a list of rows), reduced as it goes
-spec permanent([[poly()]], tower()) -> poly().
permanent([], Tower) -> const(1, length(Tower));
permanent(Rows, Tower) ->
    N = length(Tower),
    Cols = lists:seq(1, length(Rows)),
    normal(sum([product([lists:nth(C, R) || {R, C} <- lists:zip(Rows, Perm)], N) || Perm <- perms(Cols)], N), Tower).

perms([]) -> [[]];
perms(L) -> [[H | T] || H <- L, T <- perms(L -- [H])].

%%% Output

%% a polynomial as a canonical expression in the named variables
-spec to_expr(poly(), [atom()]) -> pq_symbolic:sym_expr().
to_expr(P, _) when map_size(P) =:= 0 -> 0;
to_expr(P, Names) ->
    {add, [{mul, [num(C) | [mono(X, V) || {X, V} <- lists:zip(tuple_to_list(E), Names), X > 0]]}
           || {E, C} <- lists:sort(maps:to_list(P))]}.

num({N, 1}) -> N;
num({N, D}) -> {rat, N, D}.

mono(1, V) -> {sym, V};
mono(K, V) -> {pow, {sym, V}, K}.
