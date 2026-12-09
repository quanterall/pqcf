%% Rational functions with radicals (plan "brane theory and M-theory", BR1): the elements of Q(x)(p_1^(1/q_1), ...),
%% the p_i irreducible polynomials, in a normal form in which equal elements are equal terms. Brane backgrounds need
%% them: H^(-2/3) and H^(1/3) for the M2-brane, sqrt(1 - x^2) for a sphere's volume in x = cos(theta).
%%
%% An element is a map #{Key => R}: R a rational function (pq_sym_ratfun's normal form) and Key the sorted list
%% [{P, {A, B}}] of irreducible polynomials P (primitive, integer coefficients, positive leading coefficient) with
%% exponents A/B strictly between 0 and 1: the element is sum over keys of R * prod P^(A/B). Integer parts of
%% exponents are carried into R. Zero is the empty map.
%%
%% The normal form is canonical: for distinct irreducible polynomials over Q(x), the products prod p_i^(f_i) with
%% exponents in [0, 1) are linearly independent over Q(x) (Kummer theory: no product of them with a non-integer
%% exponent is a rational function, because each p_i occurs in a rational function to an integer power), so an element
%% is zero exactly when every R is zero.
%%
%% Real radicals: each irreducible P is taken with the sign that makes it positive where the expressions are used: at a
%% reference point (set_point/2: values of the variables), or, without one, with a positive constant term (1 - x, not
%% x - 1), else a positive leading coefficient. A radical of a negative constant is refused. Division is by elements with one key (radical monomials); dividing by a sum of different radicals throws
%% {radfun, division_by_radical_sum}. Polynomials are pq_sym_gcd's #{Exps => Coef} over a fixed list of variables.
-module(pq_radfun).
-export([from_ast/2, set_point/1, set_point/2, clear_point/0, to_ast/2, zero/1, one/1, const/2, add/2, sub/2, neg/1, mul/2, inv/1, divide/2, pow/2,
         deriv/2, is_zero/1, is_rational/1, equal/2]).

-type ratfun() :: {pq_sym_gcd:poly(), pq_sym_gcd:poly()}.
-type radfun() :: #{[{pq_sym_gcd:poly(), {pos_integer(), pos_integer()}}] => ratfun()}.
-export_type([radfun/0]).

%%% Construction

%% the element of a canonical expression over the symbols Vars: numbers, symbols, sums, products, integer and
%% rational powers; throws {symbolic_unsupported, radical} for anything else
-spec from_ast(term(), [atom()]) -> radfun().
from_ast(Ast, Vars) ->
    % the variables of this element, for the reference point's lookup by name (orient/1)
    put({?MODULE, vars}, Vars),
    rd(Ast, Vars).

rd(K, Vars) when is_integer(K) -> const(K, length(Vars));
rd({rat, A, B}, Vars) -> const({A, B}, length(Vars));
rd({sym, _} = S, Vars) -> rat(pq_sym_ratfun:from_ast(S, Vars));
rd({add, Ts}, Vars) -> lists:foldl(fun(T, Acc) -> add(Acc, rd(T, Vars)) end, zero(length(Vars)), Ts);
rd({mul, Fs}, Vars) -> lists:foldl(fun(F, Acc) -> mul(Acc, rd(F, Vars)) end, one(length(Vars)), Fs);
rd({pow, B, K}, Vars) when is_integer(K) -> pow(rd(B, Vars), {K, 1});
rd({pow, B, {rat, N, D}}, Vars) -> pow(rd(B, Vars), {N, D});
rd(_, _) -> throw({symbolic_unsupported, radical}).

%% the point at which every radicand is positive: #{Var => integer() | {integer(), pos_integer()}}, for this process
%% (by variable name, for whatever variables the expressions read later have; set_point/2 also fixes the variables)
-spec set_point(#{atom() => integer() | {integer(), pos_integer()}}) -> ok.
set_point(Point) ->
    put({?MODULE, point}, maps:map(fun(_, X) -> qq(X) end, Point)),
    ok.

-spec set_point(#{atom() => integer() | {integer(), pos_integer()}}, [atom()]) -> ok.
set_point(Point, Vars) ->
    put({?MODULE, vars}, Vars),
    set_point(Point).

clear_point() -> erase({?MODULE, point}), ok.

%% an irreducible factor with the sign that is positive at the point: {Sign, P'} with P = Sign * P'
orient(P) ->
    Z = lists:duplicate(length(hd(maps:keys(P))), 0),
    S = case get({?MODULE, point}) of
            PtMap when is_map(PtMap), map_size(PtMap) > 0 ->
                Vs = case get({?MODULE, vars}) of undefined -> []; V0 -> V0 end,
                Pt = case length(Vs) =:= length(Z) of
                         true -> [maps:get(V, PtMap, undefined) || V <- Vs];
                         false -> lists:duplicate(length(Z), undefined)
                     end,
                case peval(P, Pt) of
                    undefined -> heuristic(P, Z);
                    {0, _} -> heuristic(P, Z);
                    {A, _} when A > 0 -> 1;
                    _ -> -1
                end;
            _ -> heuristic(P, Z)
        end,
    {S, case S of 1 -> P; -1 -> pneg(P) end}.

heuristic(P, Z) ->
    case maps:find(Z, P) of
        {ok, C} -> case qq(C) of {A, _} when A > 0 -> 1; _ -> -1 end;
        error -> 1
    end.

peval(P, Pt) ->
    % a variable without a value is fine if P does not contain it
    Needed = lists:usort([I || E <- maps:keys(P), {I, K} <- lists:enumerate(E), K > 0]),
    case lists:any(fun(I) -> lists:nth(I, Pt) =:= undefined end, Needed) of
        true -> undefined;
        false -> maps:fold(fun(E, C, Acc) ->
                                   qadd(Acc, qmul(qq(C), lists:foldl(fun({_, 0}, M) -> M; ({X, K}, M) -> qmul(M, qpow(X, K)) end, {1, 1}, lists:zip(Pt, E))))
                           end, {0, 1}, P)
    end.

-spec zero(non_neg_integer()) -> radfun().
zero(_N) -> #{}.

-spec one(non_neg_integer()) -> radfun().
one(N) -> const(1, N).

%% a rational number
-spec const(integer() | {integer(), pos_integer()}, non_neg_integer()) -> radfun().
const(0, _) -> #{};
const({0, _}, _) -> #{};
const(C, N) -> #{[] => {#{lists:duplicate(N, 0) => cnorm(C)}, #{lists:duplicate(N, 0) => 1}}}.

rat({Num, _}) when map_size(Num) =:= 0 -> #{};
rat(R) -> #{[] => R}.

%%% Arithmetic

-spec add(radfun(), radfun()) -> radfun().
add(A, B) ->
    maps:fold(fun(K, R, Acc) ->
                      case maps:find(K, Acc) of
                          {ok, R0} ->
                              S = pq_sym_ratfun:add(R0, R),
                              case rzero(S) of true -> maps:remove(K, Acc); false -> Acc#{K => S} end;
                          error -> Acc#{K => R}
                      end
              end, A, B).

-spec neg(radfun()) -> radfun().
neg(A) -> maps:map(fun(_, R) -> rscale(R, -1) end, A).

-spec sub(radfun(), radfun()) -> radfun().
sub(A, B) -> add(A, neg(B)).

-spec mul(radfun(), radfun()) -> radfun().
mul(A, B) ->
    lists:foldl(fun({K1, R1}, Acc) ->
                        lists:foldl(fun({K2, R2}, Acc2) ->
                                            {K, Carry} = kmul(K1, K2, nv(R1)),
                                            add(Acc2, rat_key(pq_sym_ratfun:mul(pq_sym_ratfun:mul(R1, R2), Carry), K))
                                    end, Acc, maps:to_list(B))
                end, #{}, maps:to_list(A)).

rat_key({Num, _}, _) when map_size(Num) =:= 0 -> #{};
rat_key(R, K) -> #{K => R}.

%% the product of two keys: exponents added per polynomial, integer parts carried as a rational function
kmul(K1, K2, NV) ->
    M = lists:foldl(fun({P, E}, Acc) -> Acc#{P => qadd(maps:get(P, Acc, {0, 1}), E)} end, maps:from_list(K1), K2),
    split(M, NV).

%% #{P => Exponent} -> {Key with exponents in (0, 1), the rational function prod P^floor}
split(M, NV) ->
    {Key, Carry} = maps:fold(fun(P, {A, B}, {Ks, C}) ->
                                     Fl = floor_div(A, B),
                                     Fr = qnorm({A - Fl * B, B}),
                                     Ks2 = case Fr of {0, 1} -> Ks; _ -> [{P, Fr} | Ks] end,
                                     {Ks2, pq_sym_ratfun:mul(C, ppow(P, Fl))}
                             end, {[], rone(NV)}, M),
    {lists:sort(Key), Carry}.

rone(NV) -> {#{lists:duplicate(NV, 0) => 1}, #{lists:duplicate(NV, 0) => 1}}.

%% the number of variables of a rational function
nv({_, D}) -> length(hd(maps:keys(D))).

%% P^K as a rational function (K any integer)
ppow(P, K) ->
    N = length(hd(maps:keys(P))),
    One = #{lists:duplicate(N, 0) => 1},
    Pk = lists:foldl(fun(_, Acc) -> pq_sym_gcd:mul(Acc, P) end, One, lists:seq(1, abs(K))),
    case K >= 0 of
        true -> {Pk, One};
        false -> {One, Pk}
    end.

%% 1 / A, A with a single key
-spec inv(radfun()) -> radfun().
inv(A) ->
    case maps:to_list(A) of
        [] -> throw({radfun, division_by_zero});
        [{K, R}] ->
            {K2, Carry} = split(maps:from_list([{P, qneg(E)} || {P, E} <- K]), nv(R)),
            rat_key(pq_sym_ratfun:mul(pq_sym_ratfun:inv(R), Carry), K2);
        _ -> throw({radfun, division_by_radical_sum})
    end.

-spec divide(radfun(), radfun()) -> radfun().
divide(A, B) -> mul(A, inv(B)).

%% A^(N/D), A with a single key (or any A for a non-negative integer power)
-spec pow(radfun(), {integer(), pos_integer()}) -> radfun().
pow(A, {K, 1}) when K >= 0 ->
    case map_size(A) of
        0 when K =:= 0 -> throw({radfun, zero_to_the_zero});
        0 -> #{};
        _ -> lists:foldl(fun(_, Acc) -> mul(Acc, A) end, unit(A), lists:seq(1, K))
    end;
pow(A, {K, 1}) -> inv(pow(A, {-K, 1}));
pow(A, {N, D}) ->
    case maps:to_list(A) of
        [] when N > 0 -> #{};
        [] -> throw({radfun, division_by_zero});
        [{Key, {Num, Den}}] ->
            % R = C * prod F^m (numerator over denominator), each factor's exponent times N/D
            {Cn, Fn0} = pq_sym_factor:factor(Num),
            {Cd, Fd0} = pq_sym_factor:factor(Den),
            % each factor oriented to be positive at the point; the signs go into the constant
            Or = fun(Fs) -> lists:mapfoldl(fun({F, M}, Sg) -> {S1, F1} = orient(F), {{F1, M}, Sg * ipow(S1, M)} end, 1, Fs) end,
            {Fn, Sn} = Or(Fn0), {Fd, Sd} = Or(Fd0),
            C = qmul(qdiv(qq(Cn), qq(Cd)), {Sn * Sd, 1}),
            Exps = lists:foldl(fun({P, E}, Acc) -> Acc#{P => qadd(maps:get(P, Acc, {0, 1}), E)} end, #{},
                               [{F, qmul({M, 1}, {N, D})} || {F, M} <- Fn] ++
                               [{F, qmul({-M, 1}, {N, D})} || {F, M} <- Fd] ++
                               [{P, qmul(E, {N, D})} || {P, E} <- Key]),
            NV = length(hd(maps:keys(Den))),
            {K2, Carry} = split(Exps, NV),
            Cr = const_root(C, {N, D}),
            rat_key(pq_sym_ratfun:mul({#{lists:duplicate(NV, 0) => Cr}, #{lists:duplicate(NV, 0) => 1}},
                                      Carry), K2);
        _ -> throw({radfun, radical_of_a_sum_of_radicals})
    end.

unit(A) ->
    [{_, {_, D}} | _] = maps:to_list(A),
    one(length(hd(maps:keys(D)))).

%% C^(N/D) for a rational C: it must be rational (and C > 0 when D is even)
const_root(C, {N, D}) ->
    {A, B} = C,
    (A < 0 andalso D rem 2 =:= 0) andalso throw({radfun, root_of_a_negative_constant}),
    Ra = iroot(abs(A), D), Rb = iroot(B, D),
    (Ra =:= none orelse Rb =:= none) andalso throw({radfun, irrational_constant}),
    S = case A < 0 of true -> -1; false -> 1 end,
    Base = {S * Ra, Rb},
    cnorm(qpow(Base, N)).

iroot(0, _) -> 0;
iroot(X, D) ->
    R = round(math:pow(X, 1 / D)),
    case [Y || Y <- [R - 1, R, R + 1], Y > 0, ipow(Y, D) =:= X] of
        [Y | _] -> Y;
        [] -> none
    end.
ipow(X, K) -> lists:foldl(fun(_, Acc) -> Acc * X end, 1, lists:seq(1, K)).
qpow({A, B}, N) when N >= 0 -> {ipow(A, N), ipow(B, N)};
qpow({A, B}, N) -> qnorm({ipow(B, -N) * sgn(A, -N), ipow(abs(A), -N)}).
sgn(A, N) when A < 0, N rem 2 =:= 1 -> -1;
sgn(_, _) -> 1.

%% d/dx_I: for R * prod P^f, (R' + R sum f P'/P) prod P^f; the key does not change
-spec deriv(radfun(), pos_integer()) -> radfun().
deriv(A, I) ->
    maps:fold(fun(K, R, Acc) ->
                      NV = length(hd(maps:keys(element(2, R)))),
                      One = #{lists:duplicate(NV, 0) => 1},
                      Log = lists:foldl(fun({P, F}, S) ->
                                                pq_sym_ratfun:add(S, pq_sym_ratfun:mul({#{lists:duplicate(NV, 0) => cnorm(F)}, One},
                                                                                       {pq_sym_gcd:derivative(P, I), P}))
                                        end, {#{}, One}, K),
                      D = pq_sym_ratfun:add(rderiv(R, I), pq_sym_ratfun:mul(R, Log)),
                      add(Acc, rat_key(D, K))
              end, #{}, A).

rderiv({N, _}, _) when map_size(N) =:= 0 -> {N, #{}};
rderiv({N, D}, I) ->
    Dn = pq_sym_gcd:derivative(N, I),
    Dd = pq_sym_gcd:derivative(D, I),
    One = #{lists:duplicate(length(hd(maps:keys(D))), 0) => 1},
    Num = padd(pq_sym_gcd:mul(Dn, D), pneg(pq_sym_gcd:mul(N, Dd))),
    case map_size(Num) of
        0 -> {#{}, One};
        _ -> pq_sym_ratfun:mul({Num, One}, pq_sym_ratfun:inv({pq_sym_gcd:mul(D, D), One}))
    end.

-spec is_zero(radfun()) -> boolean().
is_zero(A) -> map_size(A) =:= 0.

%% free of radicals?
-spec is_rational(radfun()) -> boolean().
is_rational(A) -> maps:keys(A) -- [[]] =:= [].

-spec equal(radfun(), radfun()) -> boolean().
equal(A, B) -> is_zero(sub(A, B)).

%% an expression (canonical) of the element
-spec to_ast(radfun(), [atom()]) -> term().
to_ast(A, Vars) ->
    Terms = [{mul, [pq_sym_ratfun:to_ast(R, Vars) |
                    [{pow, pq_sym_gcd:to_ast(P, Vars), {rat, X, Y}} || {P, {X, Y}} <- K]]}
             || {K, R} <- lists:sort(maps:to_list(A))],
    {ok, C} = pq_symbolic:canonicalise({add, [0 | Terms]}),
    C.

%%% Rationals and polynomials

rzero({N, _}) -> map_size(N) =:= 0.
rscale({N, D}, K) -> {maps:map(fun(_, C) -> cnorm(qmul(qq(C), {K, 1})) end, N), D}.

qq(A) when is_integer(A) -> {A, 1};
qq(Q) -> Q.
qnorm({A, B}) when B < 0 -> qnorm({-A, -B});
qnorm({A, B}) -> G = max(1, gcd(abs(A), B)), {A div G, B div G}.
qadd({A, B}, {C, D}) -> qnorm({A * D + C * B, B * D}).
qmul({A, B}, {C, D}) -> qnorm({A * C, B * D}).
qneg({A, B}) -> {-A, B}.
qdiv({A, B}, {C, D}) -> qnorm({A * D, B * C}).
cnorm(A) when is_integer(A) -> A;
cnorm({A, B}) -> case qnorm({A, B}) of {X, 1} -> X; Q -> Q end.
gcd(A, 0) -> A;
gcd(A, B) -> gcd(B, A rem B).
floor_div(A, B) when A >= 0 -> A div B;
floor_div(A, B) -> -((-A + B - 1) div B).

padd(A, B) ->
    maps:filter(fun(_, C) -> C =/= 0 end,
                maps:fold(fun(K, V, Acc) -> Acc#{K => cnorm(qadd(qq(maps:get(K, Acc, 0)), qq(V)))} end, A, B)).
pneg(A) -> maps:map(fun(_, C) -> cnorm(qneg(qq(C))) end, A).
