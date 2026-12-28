%% Exact algebra for the tensionless superbranes: polynomials of second order in sigma^1, sigma^2 (or tau, sigma), whose coefficients are elements of a Grassmann algebra over the complex
%% rational numbers, with PQCF's pq_grass (in Rust); graded Poisson brackets of functionals; the real 16 x 16 sigma-matrices of ten dimensions; harmonic variables (u, v) with rational components.
%% Generators 0 and 1 mark an infinitesimal change (0: odd, 0 and 1 together: even), generator 2 a second odd one.
-module(superalg).
-compile([export_all, nowarn_export_all]).

%%% the ring
new(L) -> pq_grass:new(L, 2).
z() -> memo(z, fun() -> new([]) end).
c(X) -> c(X, 0).
c(R, I) -> memo({c, R, I}, fun() -> new([{[], [], {complex, R, I}}]) end).
i() -> c(0, 1).
gen(I) -> memo({gen, I}, fun() -> new([{[I], [], 1}]) end).
s1() -> memo(s1, fun() -> new([{[], [1], 1}]) end).
s2() -> memo(s2, fun() -> new([{[], [0, 1], 1}]) end).
memo(K, F) -> case get(K) of undefined -> V = F(), put(K, V), V; V -> V end.
add(A, B) -> pq_grass:add(A, B).
neg(A) -> mul(c(-1), A).
sub(A, B) -> dot([c(1), c(-1)], [A, B]).
sum([]) -> z();
sum(L) -> pq_grass:sum(L).
mul(A, B) -> pq_grass:mul(A, B).
dot([], []) -> z();
dot(A, B) -> pq_grass:dot(A, B).
zero(A) -> pq_grass:is_zero(A).
prod(L) -> lists:foldl(fun(X, A) -> mul(A, X) end, c(1), L).
sc(X, A) -> mul(c(X), A).
gcd(A, 0) -> A;
gcd(A, B) -> gcd(B, A rem B).
%% d/ds^J
d(J, A) -> pq_grass:diff(A, J).
%% the value at s = 0; the integral over s2 from 0
at0(A) -> new([T || {_, [0, 0, 0, 0], _} = T <- pq_grass:terms(A)]).
int2(A) -> new([{G, [E1, E2 + 1], {complex, {X, D * (E2 + 1)}, {Y, F * (E2 + 1)}}} || {G, [E1, E2 | _], {complex, {X, D}, {Y, F}}} <- pq_grass:terms(A)]).
body(A) -> case pq_grass:terms(at0(A)) of [{[], _, {complex, {X, D}, {Y, F}}} | _] -> {X * F, Y * D, D * F}; _ -> {0, 0, 1} end.
%% even elements with a number in front: 1/A, sqrt(A) by their series
inv(A) -> pq_grass:inv(A).
root(A) -> {X, 0, D} = body(A), {P, Q} = {isq(X * D), D}, U = sub(sc({D, X}, A), c(1)), sc({P, Q}, bin(U, c(1), 1, c(1))).
bin(U, P, N, S) -> Q = sc({3 - 2 * N, 2 * N}, mul(P, U)), case zero(Q) of true -> S; _ -> bin(U, Q, N + 1, add(S, Q)) end.
isq(N) -> R = isq(N, N), R = case R * R of N -> R; _ -> error({not_a_square, N}) end.
isq(N, X) -> Y = (X + N div max(X, 1)) div 2, case Y >= X of true -> X; false -> isq(N, Y) end.
pow(A, {N, 2}) -> pow(root(A), N);
pow(A, N) when N < 0 -> pow(inv(A), -N);
pow(_, 0) -> c(1);
pow(A, N) -> mul(A, pow(A, N - 1)).
%% one number from an element: a fixed linear combination of all coefficients at s = 0
num(A) -> lists:foldl(fun({G, _, {complex, {X, D}, {Y, F}}}, S) -> {W, V} = {3 + erlang:phash2({re, G}, 23), 3 + erlang:phash2({im, G}, 23)}, radd(S, {X * F * V + Y * D * W, D * F * W * V}) end, {0, 1}, pq_grass:terms(at0(A))).
radd({A, B}, {C, D}) -> G = gcd(abs(A * D + C * B), B * D), {(A * D + C * B) div max(G, 1), B * D div max(G, 1)}.
%% a tree of a printed formula, the factors in their order
ev({v, "i"}, _) -> i();
ev({v, N}, E) -> case E of #{N := X} -> X; _ -> error({unbound, N}) end;
ev(N, _) when is_integer(N) -> c(N);
ev({'+', A, B}, E) -> add(ev(A, E), ev(B, E));
ev({'-', A, B}, E) -> sub(ev(A, E), ev(B, E));
ev({'*', A, B}, E) -> mul(ev(A, E), ev(B, E));
ev({'/', A, B}, E) -> mul(ev(A, E), inv(ev(B, E)));
ev({f, sqrt, [A]}, E) -> root(ev(A, E));
ev({'^', A, B}, E) -> pow(ev(A, E), ex(B)).
ex(N) when is_integer(N) -> N;
ex({'/', A, 2}) -> {ex(A), 2};
ex({'-', 0, A}) -> case ex(A) of {N, 2} -> {-N, 2}; N -> -N end.

%%% deterministic test data: small rational numbers from a key
rn(K) -> N = erlang:phash2(K, 13) - 6, {case N >= 0 of true -> N + 1; false -> N end, 1 + erlang:phash2({d, K}, 2)}.
%% a polynomial of second order in s: a number at each power (even), or a combination of the generators L (odd)
even(K) -> sum([mul(c(rn({K, E})), mono(E)) || E <- [{0, 0}, {1, 0}, {0, 1}, {1, 1}, {2, 0}, {0, 2}]]).
odd(K, L) -> sum([prod([c(rn({K, E, G})), mono(E), gen(G)]) || E <- [{0, 0}, {1, 0}, {0, 1}], G <- L]).
mono({A, B}) -> prod(lists:duplicate(A, s1()) ++ lists:duplicate(B, s2())).

%% the same with three variables s1, s2, s3
even3(K) -> sum([mul(c(rn({K, E})), mono3(E)) || E <- [{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}, {2, 0, 0}, {0, 2, 0}, {0, 0, 2}, {1, 1, 0}, {1, 0, 1}, {0, 1, 1}]]).
odd3(K, L) -> sum([prod([c(rn({K, E, G})), mono3(E), gen(G)]) || E <- [{0, 0, 0}, {1, 0, 0}, {0, 1, 0}, {0, 0, 1}], G <- L]).
mono3({A, B, C}) -> new([{[], [A, B, C], 1}]).
%% f(X, Y) for a polynomial f(s1, s2)
subst(A, X, Y) -> sum([prod([new([{G, [], V}]) | lists:duplicate(E1, X) ++ lists:duplicate(E2, Y)]) || {G, [E1, E2 | _], V} <- pq_grass:terms(A)]).

%%% sigma-matrices as lists of rows [{Column, Sign}]: 1 and S_1 .. S_9, real, symmetric, S_i S_j + S_j S_i = 2 delta_ij
kron(A, B) -> N = length(B), [[{N * Ca + Cb, X * Y} || {Ca, X} <- Ra, {Cb, Y} <- Rb] || Ra <- A, Rb <- B].
gam(0) -> U = [[{0, 1}], [{1, 1}]], kron(U, kron(U, kron(U, U)));
gam(8) -> tens("x111");
gam(9) -> tens("z111");
gam(I) -> tens(lists:nth(I, ["eeee", "e1xe", "e1ze", "exe1", "eze1", "ee1x", "ee1z"])).
tens(L) -> [H | T] = [case C of $1 -> [[{0, 1}], [{1, 1}]]; $x -> [[{1, 1}], [{0, 1}]]; $z -> [[{0, 1}], [{1, -1}]]; $e -> [[{1, 1}], [{0, -1}]] end || C <- L], lists:foldl(fun(X, A) -> kron(A, X) end, H, T).
%% (sigma^mu)_{alpha beta} = (1, S_i), (sigma^mu)^{alpha beta} = Sg (1, -S_i): sigma^mu sigma^nu + sigma^nu sigma^mu = -2 Sg eta^{mu nu}
sig(low, Mu) -> memo({sig, Mu}, fun() -> [{A, X} || [{A, X}] <- gam(Mu)] end);
sig(up, 0) -> [{A, get(sg) * X} || {A, X} <- sig(low, 0)];
sig(up, I) -> [{A, -get(sg) * X} || {A, X} <- sig(low, I)].
eta(0) -> -1;
eta(_) -> 1.
%% sigma^mu w for a spinor w (a list of 16 elements); P-slash w = P_mu sigma^mu w, P with lower index
app(H, Mu, W) -> T = list_to_tuple(W), [case X of 1 -> element(A + 1, T); -1 -> neg(element(A + 1, T)) end || {A, X} <- sig(H, Mu)].
slash(H, P, W) -> Ps = [{Mu, Pm} || {Mu, Pm} <- lists:zip(lists:seq(0, 9), P), not zero(Pm)], Q = [X || {_, X} <- Ps], case Q of [] -> [z() || _ <- W]; _ -> [dot(Q, Col) || Col <- tr([app(H, Mu, W) || {Mu, _} <- Ps])] end.
vadd(A, B) -> [add(X, Y) || {X, Y} <- lists:zip(A, B)].
vsc(X, A) -> [mul(X, Y) || Y <- A].
vec(F) -> [F(Mu) || Mu <- lists:seq(0, 9)].
up(P) -> [case Mu of 0 -> neg(X); _ -> X end || {Mu, X} <- lists:zip(lists:seq(0, 9), P)].
ldot(P, Q) -> dot(P, up(Q)).

%%% harmonics: v^+, v^-, u^a with lower index, from the standard ones by rational rotations and a boost
harmonics() ->
    E = fun(L) -> [c(proplists:get_value(I, L, 0)) || I <- lists:seq(0, 15)] end, {Vp, Vm} = {E([{0, 1}]), E([{8, {1, 2}}, {11, {1, 2}}])},
    Ops = [{{4, 5}, {3, 5}, 1, 4}, {{12, 13}, {5, 13}, 2, 9}, {{4, 5}, {3, 5}, 3, 7}, {{3, 5}, {4, 5}, 5, 9}, {{15, 17}, {8, 17}, 6, 1}, {{4, 5}, {-3, 5}, 8, 2}, {{5, 4}, {3, 4}, 9, 0}, {{4, 5}, {3, 5}, 3, 9}, {{5, 4}, {3, 4}, 5, 0}, {{12, 13}, {5, 13}, 4, 6}],
    F = fun(W) -> lists:foldl(fun({A, B, I, J}, X) -> Y = app(low, I, case J of 0 -> X; _ -> app(low, J, X) end), vadd(vsc(c(A), X), vsc(c(B), Y)) end, W, Ops) end,
    Id = [E([{K, 1}]) || K <- lists:seq(0, 15)], Sc = [F(X) || X <- Id],                                   % the columns of the spin matrix
    Ua = fun(A) -> M = [begin W = app(low, A, Rw), lists:foldl(fun({X, Cl}, S) -> vadd(S, vsc(X, Cl)) end, E([]), lists:zip(W, Sc)) end || Rw <- tr(Sc)],
                   vec(fun(Mu) -> sc({1, 16}, sum([lists:nth(K + 1, app(low, Mu, Rw)) || {K, Rw} <- lists:zip(lists:seq(0, 15), M)])) end) end,
    #{vp => F(Vp), vm => F(Vm), ua => [Ua(A) || A <- lists:seq(1, 8)]}.
tr_dot(V, Rows) -> [dot(V, Y) || Y <- tr(Rows)].
tr([[] | _]) -> [];
tr(L) -> [[hd(X) || X <- L] | tr([tl(X) || X <- L])].
%% u^{+-}_mu = v sigma_mu v
null(V) -> vec(fun(Mu) -> sc(eta(Mu), dot(V, app(up, Mu, V))) end).

%%% functionals. The fields Z: a map Name => element; Pairs: [{Name, Conjugate, Sign}] with {Name, Conjugate} = 1 and {Conjugate, Name} = Sign: -1 for an even pair, 1 for an odd one,
%%% and {Name, Name, Number} for a field that is its own conjugate. {F, z} for F = int eps f(Z), f a density with first derivatives
mark(odd) -> gen(0);
mark(even) -> mul(gen(0), gen(1)).
gens(odd) -> [0];
gens(even) -> [0, 1].
part(Par, A) -> pq_grass:coeff(A, gens(Par), left).
%% the functional derivative from the right by the field K; a global variable has no derivatives
fder(F, Eps, Z, K, Par) ->
    W = fun(H) -> pq_grass:coeff(F(Z#{K => add(maps:get(K, Z), mul(mark(Par), H))}), gens(Par), right) end, A = W(c(1)),
    case get(glob) =:= true orelse is_glob(K) of
        true -> A;
        false -> lists:foldl(fun({J, S}, X) -> B = sub(W(S), mul(A, S)), sub(X, d(J, mul(Eps, B))) end, mul(Eps, A), [{1, s1()}, {2, s2()}])
    end.
is_glob(K) -> lists:member(element(1, K), [u, pu, v, pv, gh, gP]).
%% {F, z} for the fields z in Names
flow(F, Eps, Z, Pairs) ->
    maps:from_list(lists:append(pmap(fun({A, A, X}) -> [{A, mul(fder(F, Eps, Z, A, odd), X)}]; ({Q, P, S}) -> Par = case S of -1 -> even; 1 -> odd end, [{Q, sc(S, fder(F, Eps, Z, P, Par))}, {P, fder(F, Eps, Z, Q, Par)}];
        ({Q, P, S, W}) -> Par = case S of -1 -> even; 1 -> odd end, [{Q, sc(W, sc(S, fder(F, Eps, Z, P, Par)))}, {P, sc(W, fder(F, Eps, Z, Q, Par))}] end, Pairs))).
%% {F, g} for a function g of the fields; ParF: the parity of F
brk(F, ParF, Eps, G, Z, Pairs) -> var(G, ParF, flow(F, Eps, Z, Pairs), Z).
var(G, ParF, Dz, Z) -> part(ParF, G(maps:merge(Z, maps:map(fun(K, X) -> add(maps:get(K, Z), mul(mark(ParF), X)) end, Dz)))).
pmap(F, L) ->
    Self = self(), Pd = [{K, get(K)} || K <- [sg, harm, susy, glob, tab, id]], N = (length(L) + 11) div 12,
    Rs = [begin R = make_ref(), spawn_link(fun() -> [put(K, V) || {K, V} <- Pd], Self ! {R, [F(X) || X <- P]} end), R end || P <- chunks(L, N)], lists:append([receive {R, X} -> X end || R <- Rs]).
chunks([], _) -> [];
chunks(L, N) when length(L) =< N -> [L];
chunks(L, N) -> {A, B} = lists:split(N, L), [A | chunks(B, N)].
