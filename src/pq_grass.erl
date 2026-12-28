%% Exact Grassmann algebra, in Rust (native/pq_nif/src/grass.rs; decision GR1): polynomials in up to four commuting variables
%% x1 .. x4, cut off at a total degree, with up to 48 anticommuting generators (numbered from 0) and coefficients in Q(i).
%% For graded brackets, BRST charges and supersymmetry variations, where products of long sums are most of the work.
%%
%%   new(Terms, Degree[, Kernel])   Terms: [{Generators, Exponents, Coefficient}], a product of the generators in the order
%%                                  given (a repeated one gives 0) times x1^E1 x2^E2 ..; a Coefficient is R or {complex, Re, Im},
%%                                  R an integer or {N, D}. Terms beyond the Degree (at most 15) are dropped
%%   terms(A)                       [{Generators, [E1, E2, E3, E4], {complex, {N, D}, {N, D}}}], generators ascending, sorted
%%   add sub neg mul                the degree of a result is the smaller one of its arguments
%%   scale(Coefficient, A)
%%   sum(As), dot(As, Bs)           sum of the A_i B_i, reduced once: prefer it to a loop of mul and add
%%   diff(A, J)                     d/dx_J; the result is exact only to one degree less than A's
%%   coeff(A, Generators, Side)     the coefficient of the product of the Generators, which stands left | right of it: with it,
%%                                  the derivative by a generator from that side
%%   inv(A)                         of an element with a number in it, by the (finite) geometric series
%%   is_zero(A), equal(A, B)
%% Kernel: rust | erlang (rust where the library is built). erlang is the fallback and the check on the other one. The two do
%% not mix in one operation.
-module(pq_grass).
-export([new/2, new/3, terms/1, add/2, sub/2, neg/1, mul/2, scale/2, sum/1, dot/2, diff/2, coeff/3, inv/1, is_zero/1, equal/2]).
-export_type([grass/0, coefficient/0]).
-type rat() :: integer() | {integer(), pos_integer()}.
-type coefficient() :: rat() | {complex, rat(), rat()}.
-type key() :: non_neg_integer().
-opaque grass() :: reference() | {grass, 0..15, #{key() => {integer(), integer(), pos_integer()}}}.

-spec new([{[0..47], [non_neg_integer()], coefficient()}], 0..15) -> grass().
new(Terms, Deg) -> new(Terms, Deg, default()).

-spec new([{[0..47], [non_neg_integer()], coefficient()}], 0..15, rust | erlang) -> grass().
new(Terms, Deg, Kernel) when is_integer(Deg), Deg >= 0, Deg =< 15 ->
    L = [{K, S, C} || {Gs, Es, C} <- Terms, {K, S} <- key(Gs, Es, Deg)],
    Rs = [{K, S * Nr * Di, S * Ni * Dr, Dr * Di} || {K, S, C} <- L, {{Nr, Dr}, {Ni, Di}} <- [parts(C)]],
    case Kernel of
        rust ->
            Den = lists:foldl(fun({_, _, _, D}, A) -> A div gcd(A, D) * D end, 1, Rs),
            pq_nif:grass_new(Deg, Den, [{K, X * (Den div D), Y * (Den div D)} || {K, X, Y, D} <- Rs]);
        erlang ->
            {grass, Deg, lists:foldl(fun({K, X, Y, D}, M) -> put_term(K, reduce(X, Y, D), M) end, #{}, Rs)}
    end.

-spec terms(grass()) -> [{[0..47], [0..15], {complex, {integer(), pos_integer()}, {integer(), pos_integer()}}}].
terms({grass, _, M}) -> [term(K, X, Y, D) || {K, {X, Y, D}} <- lists:sort(maps:to_list(M))];
terms(A) -> {_, D, L} = pq_nif:grass_terms(A), [term(K, X, Y, D) || {K, X, Y} <- L].

-spec add(grass(), grass()) -> grass().
add(A, B) -> sum([A, B]).

-spec sub(grass(), grass()) -> grass().
sub(A, B) -> dot([number(1, A), number(-1, B)], [A, B]).

-spec neg(grass()) -> grass().
neg(A) -> scale(-1, A).

-spec mul(grass(), grass()) -> grass().
mul(A, B) -> dot([A], [B]).

-spec scale(coefficient(), grass()) -> grass().
scale(C, A) -> dot([number(C, A)], [A]).

-spec sum([grass()]) -> grass().
sum([]) -> new([], 15);
sum([A | _] = As) -> One = number(1, A), dot([One || _ <- As], As).

-spec dot([grass()], [grass()]) -> grass().
dot([], []) -> new([], 15);
dot([{grass, _, _} | _] = As, Bs) ->
    Ps = lists:zip(As, Bs), Deg = lists:min([min(D, E) || {{grass, D, _}, {grass, E, _}} <- Ps]),
    {grass, Deg, lists:foldl(fun({{grass, _, A}, {grass, _, B}}, M) -> mul_into(A, maps:to_list(B), Deg, M) end, #{}, Ps)};
dot(As, Bs) -> pq_nif:grass_dot(As, Bs).

-spec diff(grass(), 1..4) -> grass().
diff({grass, Deg, M}, J) when J >= 1, J =< 4 ->
    Sh = 4 * (4 - J),
    {grass, Deg, maps:from_list([{K - (1 bsl Sh), reduce(E * X, E * Y, D)} || {K, {X, Y, D}} <- maps:to_list(M), E <- [(K bsr Sh) band 15], E > 0])};
diff(A, J) when is_reference(A) -> pq_nif:grass_diff(A, J).

-spec coeff(grass(), [0..47], left | right) -> grass().
coeff(A, Gens, Side) ->
    case key(Gens, [], 0) of
        [] -> error({pq_grass, {repeated_generator, Gens}});
        [{K, S}] -> B = part(A, K bsr 16, Side), case S of 1 -> B; -1 -> neg(B) end
    end.
part({grass, Deg, M}, G, Side) ->
    {grass, Deg, maps:from_list([begin
        R = (K bsr 16) band bnot G, S = case Side of left -> sign(G, R); right -> sign(R, G) end,
        {(R bsl 16) bor (K band 16#ffff), {S * X, S * Y, D}}
    end || {K, {X, Y, D}} <- maps:to_list(M), (K bsr 16) band G =:= G])};
part(A, G, Side) -> pq_nif:grass_part(A, G, Side =:= right).

%% 1/A = B (1 + U + U^2 + ..), B the inverse of A's number, U = 1 - A B: nilpotent under the cut-off
-spec inv(grass()) -> grass().
inv(A) ->
    case [C || {[], [0, 0, 0, 0], C} <- terms(A)] of
        [] -> error({pq_grass, not_invertible});
        [{complex, {X, D}, {Y, E}}] ->
            N = X * X * E * E + Y * Y * D * D,
            B = {complex, ratio(X * D * E * E, N), ratio(-Y * E * D * D, N)}, U = sub(number(1, A), scale(B, A)),
            scale(B, series(U, U, number(1, A)))
    end.
series(U, P, S) -> case is_zero(P) of true -> S; false -> series(U, mul(P, U), add(S, P)) end.

-spec is_zero(grass()) -> boolean().
is_zero({grass, _, M}) -> map_size(M) =:= 0;
is_zero(A) -> pq_nif:grass_is_zero(A).

%% up to the smaller degree of the two
-spec equal(grass(), grass()) -> boolean().
equal(A, B) -> is_zero(sub(A, B)).

%%% internal
default() -> case persistent_term:get({?MODULE, kernel}, undefined) of
    undefined -> K = try pq_nif:nif_version() of _ -> rust catch error:_ -> erlang end, persistent_term:put({?MODULE, kernel}, K), K;
    K -> K
end.

%% a number in the kernel of A; its degree 15 does not cut anything
number(C, {grass, _, _}) -> new([{[], [], C}], 15, erlang);
number(C, _) -> new([{[], [], C}], 15, rust).

%% [{Key, Sign}], or [] for a product that is 0 or beyond the degree; generators from bit 16, four bits for each exponent
key(Gs, Es, Deg) ->
    true = lists:all(fun(G) -> is_integer(G) andalso G >= 0 andalso G < 48 end, Gs) andalso length(Es) =< 4
        andalso lists:all(fun(E) -> is_integer(E) andalso E >= 0 end, Es) orelse error({pq_grass, {bad_term, Gs, Es}}),
    {Mask, S} = lists:foldl(fun(G, {M, S}) -> case M band (1 bsl G) of 0 -> {M bor (1 bsl G), S * sign(M, 1 bsl G)}; _ -> {M, 0} end end, {0, 1}, Gs),
    case S =:= 0 orelse lists:sum(Es) > Deg of
        true -> [];
        false -> [{lists:foldl(fun(E, K) -> K * 16 + E end, Mask, Es ++ lists:duplicate(4 - length(Es), 0)), S}]
    end.

term(K, X, Y, D) ->
    {[G || G <- lists:seq(0, 47), (K bsr (16 + G)) band 1 =:= 1], [(K bsr S) band 15 || S <- [12, 8, 4, 0]], {complex, ratio(X, D), ratio(Y, D)}}.

parts({complex, R, I}) -> {rat(R), rat(I)};
parts(R) -> {rat(R), {0, 1}}.
rat({N, D}) when is_integer(N), is_integer(D), D > 0 -> {N, D};
rat(N) when is_integer(N) -> {N, 1}.
ratio(N, D) -> G = gcd(N, D), {N div G, D div G}.
reduce(X, Y, D) -> G = gcd(gcd(X, Y), D), {X div G, Y div G, D div G}.
gcd(A, 0) -> abs(A);
gcd(A, B) -> gcd(B, A rem B).

put_term(K, {X, Y, D} = V, M) ->
    case M of
        #{K := {P, Q, E}} -> case reduce(X * E + P * D, Y * E + Q * D, D * E) of {0, 0, _} -> maps:remove(K, M); W -> M#{K := W} end;
        _ when X =:= 0, Y =:= 0 -> M;
        _ -> M#{K => V}
    end.

mul_into(A, Bs, Deg, M0) ->
    maps:fold(fun(Ka, {X, Y, D}, M1) ->
        lists:foldl(fun({Kb, {P, Q, E}}, M) ->
            case (Ka bsr 16) band (Kb bsr 16) =:= 0 andalso degree(Ka) + degree(Kb) =< Deg of
                false -> M;
                true -> S = sign(Ka bsr 16, Kb bsr 16), put_term(Ka + Kb, reduce(S * (X * P - Y * Q), S * (X * Q + Y * P), D * E), M)
            end
        end, M1, Bs)
    end, M0, A).
degree(K) -> ((K bsr 12) band 15) + ((K bsr 8) band 15) + ((K bsr 4) band 15) + (K band 15).

%% the sign that sorts the product of the sorted products A and B
sign(A, B) -> sign(A bsr 1, B, 0).
sign(0, _, N) -> 1 - 2 * (N band 1);
sign(A, B, N) -> sign(A bsr 1, B, N + ones(A band B)).
ones(0) -> 0;
ones(N) -> 1 + ones(N band (N - 1)).
