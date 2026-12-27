%% Expressions over the reals at arbitrary precision, their values and their integrals, in Rust (native/pq_nif/src/mpreal.rs;
%% decision MP1). For integrands that pq_quad would call thousands of times, and for long formulas.
%%
%% An expression is a tree:
%%   a number          anything pq_mp:from/2 takes: an integer, {N, D}, a float, {mp, M, E}
%%   {v, Name}         a variable, its value in Env (a map Name => number)
%%   pi
%%   {Op, A, B}        Op: '+' '-' '*' '/' '^'
%%   {neg, A}
%%   {f, F, [Args]}    sqrt exp log sin cos tan cot sec csc atan; the elliptic integrals 'K' 'E' (parameter m = k^2) and
%%                     'Pi' (n, m); 'Kc' 'Ec' 'Pic' the same with 1 - m for m, exact near m = 1; hyp2f1 (a, b, c, z), |z| < 1
%%   {'let', Name, A, B}   B with the value of A as Name, computed once
%%
%%   eval(Tree, Env, P)                            its value, each operation at P bits: the result is as good as the
%%                                                 formula allows; take P larger where it cancels
%%   integrate(Tree, Name, Env, Lo, Hi, Breaks, P[, Opts])   int_Lo^Hi over the variable Name, tanh-sinh as in pq_quad
%%                                                 (x^-1/2 at the ends allowed, breakpoints at the singular points)
%% Opts: threads (default 1; the sum does not depend on it), max_level (14), cancel (a token of pq_nif:cancel_token_new/0),
%% kernel => rust | erlang. erlang is pq_mp and pq_quad: the default where the library is not built, and the check on it.
%% Errors: error({pq_mpk, {domain, Function}}), error({pq_mpk, no_convergence}), error({pq_mpk, {unbound, Name}}).
-module(pq_mpk).
-export([eval/3, eval/4, integrate/7, integrate/8]).
-export_type([tree/0]).
-type num() :: integer() | {integer(), pos_integer()} | float() | pq_mp:mp().
-type tree() :: num() | pi | {v, term()} | {neg, tree()} | {'+' | '-' | '*' | '/' | '^', tree(), tree()}
              | {f, atom(), [tree()]} | {'let', term(), tree(), tree()}.
-type opts() :: #{threads => pos_integer(), max_level => 1..24, cancel => reference(), kernel => rust | erlang}.

-spec eval(tree(), #{term() => num()}, pos_integer()) -> pq_mp:mp().
eval(T, Env, P) -> eval(T, Env, P, #{}).

-spec eval(tree(), #{term() => num()}, pos_integer(), opts()) -> pq_mp:mp().
eval(T, Env, P, Opts) ->
    case kernel(Opts) of
        erlang -> ev(T, numbers(Env, P), P);
        rust ->
            {Prog, Slots} = compile(T, Env, [], P),
            result(pq_nif:mp_eval(Prog, Slots, P))
    end.

-spec integrate(tree(), term(), #{term() => num()}, num(), num(), [num()], pos_integer()) -> pq_mp:mp().
integrate(T, X, Env, Lo, Hi, Breaks, P) -> integrate(T, X, Env, Lo, Hi, Breaks, P, #{}).

-spec integrate(tree(), term(), #{term() => num()}, num(), num(), [num()], pos_integer(), opts()) -> pq_mp:mp().
integrate(T, X, Env, Lo0, Hi0, Breaks, P, Opts) ->
    W = pq_quad:bits(P),
    Lo = pq_mp:from(Lo0, W), Hi = pq_mp:from(Hi0, W), Lv = maps:get(max_level, Opts, 14),
    case {pq_mp:cmp(Lo, Hi), kernel(Opts)} of
        {0, _} -> {mp, 0, 0};
        {1, _} -> pq_mp:neg(integrate(T, X, Env, Hi, Lo, Breaks, P, Opts));
        {_, erlang} ->
            E = numbers(Env, W + 64),
            try pq_quad:integrate(fun(V) -> ev(T, E#{X => V}, W) end, Lo, Hi, Breaks, P, #{max_level => Lv}) of
                {Re, _} -> Re
            catch error:{pq_quad, no_convergence} -> error({pq_mpk, no_convergence}) end;
        {_, rust} ->
            Inside = lists:usort(fun(A, B) -> pq_mp:cmp(A, B) =< 0 end,
                                 [B || B0 <- Breaks, B <- [pq_mp:from(B0, W)], pq_mp:cmp(B, Lo) > 0, pq_mp:cmp(B, Hi) < 0]),
            {Prog, Slots} = compile(T, maps:remove(X, Env), [X], W + 64),
            result(pq_nif:mp_integrate(Prog, Slots, [raw(B) || B <- [Lo | Inside] ++ [Hi]], P, Lv, maps:with([threads, cancel], Opts)))
    end.

result({ok, {M, E}}) -> {mp, M, E};
result({error, {domain, F}}) -> error({pq_mpk, {domain, binary_to_list(F)}});
result({error, R}) -> error({pq_mpk, R}).

kernel(#{kernel := K}) -> K;
kernel(_) ->
    case persistent_term:get(?MODULE, none) of
        none ->
            K = try pq_nif:nif_version() of _ -> rust catch error:nif_not_loaded -> erlang end,
            persistent_term:put(?MODULE, K), K;
        K -> K
    end.

raw({mp, M, E}) -> {M, E}.
numbers(Env, P) -> maps:map(fun(_, V) -> pq_mp:from(V, P) end, Env).

%%% To the kernel's program: postfix operations {Code, Integer, Integer} (mp_program in native/pq_nif/src/lib.rs)

%% First: the variables of the first slots (the one integrated over), whose values the kernel sets
compile(T, Env, First, P) ->
    Names = maps:keys(Env),
    Slots = maps:from_list(lists:zip(First ++ Names, lists:seq(0, length(First) + length(Names) - 1))),
    {Code, N} = code(T, Slots, {[], map_size(Slots)}),
    Values = [{0, 0} || _ <- First] ++ [raw(pq_mp:from(maps:get(K, Env), P)) || K <- Names],
    {lists:reverse(Code), Values ++ lists:duplicate(N - length(Values), {0, 0})}.

code(N, _, A) when is_integer(N) -> op(0, N, 0, A);
code(F, _, A) when is_float(F) -> {mp, M, E} = pq_mp:from(F, 53), op(0, M, E, A);
code({mp, M, E}, _, A) -> op(0, M, E, A);
code({N, D}, _, A) when is_integer(N), is_integer(D), D > 0 -> op(1, N, D, A);
code(pi, _, A) -> op(15, 0, 0, A);
code({v, X}, S, A) -> case S of #{X := I} -> op(2, I, 0, A); _ -> error({pq_mpk, {unbound, X}}) end;
code({neg, X}, S, A) -> op(9, 0, 0, code(X, S, A));
code({'let', X, V, B}, S, A) ->
    {C, N} = code(V, S, A),
    code(B, S#{X => N}, {[{3, N, 0} | C], N + 1});
code({f, F, Args}, S, A) ->
    case expand(F, Args) of
        {f, _, _} -> op(fcode(F, length(Args)), 0, 0, lists:foldl(fun(X, B) -> code(X, S, B) end, A, Args));
        T -> code(T, S, A)
    end;
code({O, X, Y}, S, A) -> op(ocode(O), 0, 0, code(Y, S, code(X, S, A)));
code(T, _, _) -> error(badarg, [T]).

op(C, M, E, {L, N}) -> {[{C, M, E} | L], N}.

ocode('+') -> 4;
ocode('-') -> 5;
ocode('*') -> 6;
ocode('/') -> 7;
ocode('^') -> 8;
ocode(O) -> error(badarg, [O]).

fcode(sqrt, 1) -> 10;
fcode(exp, 1) -> 11;
fcode(log, 1) -> 12;
fcode(sin, 1) -> 13;
fcode(cos, 1) -> 14;
fcode('K', 1) -> 16;
fcode('E', 1) -> 17;
fcode('Pi', 2) -> 18;
fcode('Kc', 1) -> 19;
fcode('Ec', 1) -> 20;
fcode('Pic', 2) -> 21;
fcode(hyp2f1, 4) -> 22;
fcode(atan, 1) -> 23;
fcode(F, _) -> error(badarg, [F]).

expand(tan, [X]) -> {'/', {f, sin, [X]}, {f, cos, [X]}};
expand(cot, [X]) -> {'/', {f, cos, [X]}, {f, sin, [X]}};
expand(sec, [X]) -> {'/', 1, {f, cos, [X]}};
expand(csc, [X]) -> {'/', 1, {f, sin, [X]}};
expand(F, As) -> {f, F, As}.

%%% The same in Erlang

ev(pi, _, P) -> pq_mp:pi(P);
ev({v, X}, E, _) -> case E of #{X := V} -> V; _ -> error({pq_mpk, {unbound, X}}) end;
ev({neg, X}, E, P) -> pq_mp:neg(ev(X, E, P));
ev({'let', X, V, B}, E, P) -> ev(B, E#{X => ev(V, E, P)}, P);
ev({f, F, As}, E, P) ->
    case expand(F, As) of
        {f, _, _} -> fn(F, [ev(A, E, P) || A <- As], P);
        T -> ev(T, E, P)
    end;
ev({mp, _, _} = N, _, P) -> pq_mp:from(N, P);
ev({'+', A, B}, E, P) -> pq_mp:add(ev(A, E, P), ev(B, E, P), P);
ev({'-', A, B}, E, P) -> pq_mp:sub(ev(A, E, P), ev(B, E, P), P);
ev({'*', A, B}, E, P) -> pq_mp:mul(ev(A, E, P), ev(B, E, P), P);
ev({'/', A, B}, E, P) -> D = ev(B, E, P), domain(D =/= {mp, 0, 0}, divide), pq_mp:divide(ev(A, E, P), D, P);
ev({'^', A, B}, E, P) -> pow(ev(A, E, P), ev(B, E, P), P);
ev(N, _, P) -> pq_mp:from(N, P).

fn(sqrt, [X], P) -> domain(sgn(X) >= 0, sqrt), pq_mp:sqrt(X, P);
fn(exp, [X], P) -> pq_mp:exp(X, P);
fn(log, [X], P) -> domain(sgn(X) > 0, log), pq_mp:log(X, P);
fn(sin, [X], P) -> pq_mp:sin(X, P);
fn(cos, [X], P) -> pq_mp:cos(X, P);
fn(atan, [X], P) -> pq_mp:atan(X, P);
fn('K', [M], P) -> elliptic(fun() -> pq_elliptic:ellipk(M, P) end);
fn('E', [M], P) -> elliptic(fun() -> pq_elliptic:ellipe(M, P) end);
fn('Pi', [N, M], P) -> elliptic(fun() -> pq_elliptic:ellippi(N, M, P) end);
fn('Kc', [M], P) -> elliptic(fun() -> pq_elliptic:ellipk({co, M}, P) end);
fn('Ec', [M], P) -> elliptic(fun() -> pq_elliptic:ellipe({co, M}, P) end);
fn('Pic', [N, M], P) -> elliptic(fun() -> pq_elliptic:ellippi(N, {co, M}, P) end);
fn(hyp2f1, [A, B, C, Z], P) -> domain(abs(pq_mp:to_float(Z)) < 1, hyp2f1), pq_mp:hyp2f1(A, B, C, Z, P);
fn(F, _, _) -> error(badarg, [F]).

elliptic(F) -> try F() catch error:badarg -> error({pq_mpk, {domain, "elliptic"}}) end.
domain(true, _) -> ok;
domain(false, F) -> error({pq_mpk, {domain, atom_to_list(F)}}).
sgn({mp, M, _}) -> if M > 0 -> 1; M < 0 -> -1; true -> 0 end.

%% integer and half-integer exponents up to 512 without logarithms, as the kernel does
pow(X, Y, P) ->
    {mp, M, E} = T = pq_mp:ldexp(Y, 1), G = P + 16,
    case abs(pq_mp:to_float(T)) =< 1024 andalso (E >= 0 orelse M band ((1 bsl -E) - 1) =:= 0) of
        true ->
            N = case E >= 0 of true -> M bsl E; false -> M bsr -E end,
            domain(N band 1 =:= 0 orelse sgn(X) >= 0, sqrt),
            {B, K} = case N band 1 of 0 -> {X, N div 2}; 1 -> {pq_mp:sqrt(X, G), N} end,
            A = ipow(B, abs(K), {mp, 1, 0}, G),
            domain(K >= 0 orelse sgn(A) =/= 0, divide),
            case K < 0 of true -> pq_mp:divide({mp, 1, 0}, A, P); false -> pq_mp:from(A, P) end;
        false ->
            case {sgn(X), sgn(Y)} of
                {0, 1} -> {mp, 0, 0};
                {S, _} -> domain(S > 0, log), W = P + 64, pq_mp:exp(pq_mp:mul(Y, pq_mp:log(X, W), W), P)
            end
    end.
ipow(_, 0, A, _) -> A;
ipow(B, K, A, G) -> ipow(pq_mp:mul(B, B, G), K bsr 1, case K band 1 of 1 -> pq_mp:mul(A, B, G); 0 -> A end, G).
