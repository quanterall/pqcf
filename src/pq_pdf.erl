%% Parton densities from a grid file in the format lhagrid1 of LHAPDF 6, https://arxiv.org/abs/1412.7420, and the luminosities of quark pairs.
%% The grids themselves are not part of PQCF; they are published at https://lhapdfsets.web.cern.ch/current/
%%
%% Interpolation: cubic Hermite polynomials in log x and log Q^2 with the slopes from differences between neighbours, as in LHAPDF's default.
-module(pq_pdf).
-export([load/1, xf/4, luminosity/5]).
-export_type([set/0]).

%% subgrids in Q: {logarithms of x, logarithms of Q^2, #{flavour => values by x, then Q}}
-type set() :: [{tuple(), tuple(), #{integer() => tuple()}}].

%% the member file, e.g. cteq6l1_0000.dat
-spec load(file:name_all()) -> set().
load(File) ->
    {ok, Text} = file:read_file(File), [_Head | Blocks] = re:split(Text, "(?m)^\\s*---\\s*$", [{return, binary}]),
    case [grid(B) || B <- Blocks, string:trim(B) =/= <<>>] of [] -> error({?MODULE, {no_grid, File}}); G -> G end.

grid(B) ->
    [Xs, Qs, Fs | Rows] = [string:lexemes(L, " \t\r") || L <- string:split(string:trim(B), "\n", all)], F = [binary_to_integer(X) || X <- Fs],
    Lx = [math:log(num(X)) || X <- Xs], Lq = [2 * math:log(num(Q)) || Q <- Qs], V = [list_to_tuple([num(X) || X <- R]) || R <- Rows],
    length(V) =:= length(Lx) * length(Lq) orelse error({?MODULE, {bad_grid, length(V)}}), T = list_to_tuple(V),
    {list_to_tuple(Lx), list_to_tuple(Lq), maps:from_list([{Id, list_to_tuple([element(J, R) || R <- tuple_to_list(T)])} || {J, Id} <- lists:enumerate(F)])}.
num(X) -> try binary_to_float(X) catch error:badarg -> case binary:split(X, [<<"e">>, <<"E">>]) of [M, E] -> binary_to_float(<<M/binary, ".0e", E/binary>>); [M] -> float(binary_to_integer(M)) end end.

%% x f(x, Q); flavour: 1..5 = d u s c b, negative: antiquarks, 21: gluon
-spec xf(integer(), float(), float(), set()) -> float().
xf(Id, X, Q, Set) ->
    Lx = math:log(X), Lq = 2 * math:log(Q), {Xs, Qs, F} = pick(Lq, Set), Nq = tuple_size(Qs),
    Lx >= element(1, Xs) andalso Lx =< 1.0e-12 orelse error({?MODULE, {outside_grid, X, Q}}),
    I = cell(Lx, Xs), V = maps:get(Id, F), At = fun(Ix, Iq) -> element((Ix - 1) * Nq + Iq, V) end,
    J = cell(Lq, Qs), hermite(Lq, J, Qs, fun(Iq) -> hermite(Lx, I, Xs, fun(Ix) -> At(Ix, Iq) end) end).

pick(Lq, [{_, Qs, _} = G | R]) ->
    Lq >= element(1, Qs) - 1.0e-12 orelse error({?MODULE, {outside_grid, Lq}}),
    case Lq =< element(tuple_size(Qs), Qs) of true -> G; false when R =:= [] -> error({?MODULE, {outside_grid, Lq}}); false -> pick(Lq, R) end.
%% the interval with K(I) =< X
cell(X, K) -> cell(X, K, 1, tuple_size(K)).
cell(_, _, A, B) when B - A =< 1 -> A;
cell(X, K, A, B) -> M = (A + B) div 2, case element(M, K) =< X of true -> cell(X, K, M, B); false -> cell(X, K, A, M) end.

hermite(X, I, K, F) ->
    N = tuple_size(K), {A, B} = {element(I, K), element(I + 1, K)}, H = B - A, T = (X - A) / H, {Fa, Fb} = {F(I), F(I + 1)}, S = (Fb - Fa) / H,
    Da = if I =:= 1 -> S; true -> (S + (Fa - F(I - 1)) / (A - element(I - 1, K))) / 2 end, Db = if I + 1 =:= N -> S; true -> (S + (F(I + 2) - Fb) / (element(I + 2, K) - B)) / 2 end,
    T2 = T * T, T3 = T2 * T, (2 * T3 - 3 * T2 + 1) * Fa + (T3 - 2 * T2 + T) * H * Da + (3 * T2 - 2 * T3) * Fb + (T3 - T2) * H * Db.

%% tau d L / d tau = integral over the pair's rapidity of x1 f_A(x1) x2 f_B(x2) + (A <-> B) for two protons, tau = x1 x2
-spec luminosity(integer(), integer(), float(), float(), set()) -> float().
luminosity(A, B, Tau, Q, Set) ->
    Y = -math:log(Tau) / 2, N = pq_top_gluon:legendre(16), P = 4,
    lists:sum([begin
                   Yy = Y * ((2 * K + 1 + X) / P - 1), {X1, X2} = {math:sqrt(Tau) * math:exp(Yy), math:sqrt(Tau) * math:exp(-Yy)},
                   W * Y / P * (xf(A, X1, Q, Set) * xf(B, X2, Q, Set) + xf(B, X1, Q, Set) * xf(A, X2, Q, Set))
               end || K <- lists:seq(0, P - 1), {X, W} <- N]).
