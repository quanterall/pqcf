%% pq_elliptic against mpmath 1.3 at 60 digits (test/oracle/gt_elliptic.py, test/fixtures/gt_elliptic.json), every value to
%% 48 digits; Legendre's relation; the reductions of F1 that examples/lean/certificates/elliptic.lean proves; the domain.
-module(pq_elliptic_tests).
-include_lib("eunit/include/eunit.hrl").

-define(P, 180).   % bits: 54 digits

fixture() ->
    Dir = filename:dirname(code:which(?MODULE)),
    [F | _] = [F || D <- [filename:join(Dir, ".."), filename:join([Dir, "..", "..", "..", ".."]), "."],
                    F <- [filename:join([D, "test", "fixtures", "gt_elliptic.json"])], filelib:is_regular(F)],
    {ok, B} = file:read_file(F),
    json:decode(B).

close(G, W) -> close(G, W, 1.0e-48).
close(G, W, Tol) -> abs(pq_mp:to_float(pq_mp:divide(pq_mp:sub(G, W, ?P + 40), W, ?P + 40))) < Tol.

values_test_() ->
    #{<<"values">> := Vs} = fixture(),
    [{binary_to_list(F) ++ lists:flatten(io_lib:format("~w", [As])),
      {timeout, 60, fun() ->
              Got = apply(pq_elliptic, binary_to_existing_atom(F), [{N, D} || [N, D] <- As] ++ [?P]),
              ?assert(close(Got, pq_mp:from_string(binary_to_list(V), ?P + 40)), {got, pq_mp:to_string(Got, 52), want, V})
      end}} || #{<<"f">> := F, <<"args">> := As, <<"value">> := V} <- Vs].

%% E K' + E' K - K K' = pi/2, also with m so near 1 that 1 - m is lost at the working precision
legendre_test() ->
    W = ?P + 40,
    [begin
         [K, E, K1, E1] = [pq_elliptic:F(A, W) || {F, A} <- [{ellipk, M1}, {ellipe, M1}, {ellipk, {co, M1}}, {ellipe, {co, M1}}]],
         L = pq_mp:sub(pq_mp:add(pq_mp:mul(E, K1, W), pq_mp:mul(E1, K, W), W), pq_mp:mul(K, K1, W), W),
         ?assert(close(L, pq_mp:ldexp(pq_mp:pi(W), -1)))
     end || M1 <- [{1, 3}, {9, 10}, {1, 1 bsl 400}]].

%% F1(1/2; s/2, -j; 1; x, y) = (e E(x) + k K(x))/pi: the theorems F1p_1, F1p_2, F1m_1, F1m_2 of the certificate
reductions_test_() ->
    W = ?P + 40, F = fun(Q) -> pq_mp:from(Q, W) end,
    {timeout, 60, fun() -> [begin
         V = pq_mp:divide(pq_mp:add(pq_mp:mul(F(E), pq_elliptic:ellipe(X, W), W), pq_mp:mul(F(K), pq_elliptic:ellipk(X, W), W), W), pq_mp:pi(W), W),
         ?assert(close(pq_elliptic:appell_f1({1, 2}, {S, 2}, -J, 1, X, Y, ?P), V), {S, J, X, Y})
     end || X = {A, B} <- [{7, 10}, {1, 5}], Y = {C, D} <- [{-2, 5}, {-13, 4}, {3, 4}], {S, J, E, K} <- reductions(A, B, C, D)] end}.

%% exact, x = a/b, y = c/d, over a common denominator
reductions(A, B, C, D) ->
    X = A * D, Y = C * B, N = B * D,                    % x = X/N, y = Y/N
    [{1, 1, q(2 * Y, X), q(2 * (X - Y), X)},
     {-1, 1, q(2 * (Y * N + 3 * X * N - 2 * X * Y), 3 * X * N), q(2 * Y * (X - N), 3 * X * N)},
     {1, 2, q(4 * Y * (3 * X * N - Y * N - X * Y), 3 * X * X * N),
      q(2 * (3 * X * X * N - 6 * X * Y * N + 2 * Y * Y * N + X * Y * Y), 3 * X * X * N)},
     {-1, 2, q(2 * (10 * X * Y * N * N - 3 * X * Y * Y * N - 2 * Y * Y * N * N + 15 * X * X * N * N - 20 * Y * X * X * N + 8 * X * X * Y * Y),
               15 * X * X * N * N),
      q(-4 * Y * (X - N) * (Y * N - 5 * X * N + 2 * X * Y), 15 * X * X * N * N)}].
q(N, D) -> {N, D}.

symmetry_test_() -> {timeout, 60, fun symmetry/0}.
symmetry() ->
    A = pq_elliptic:appell_f1({1, 3}, {2, 5}, {3, 7}, {9, 4}, {-3, 1}, {1, 2}, ?P),
    B = pq_elliptic:appell_f1({1, 3}, {3, 7}, {2, 5}, {9, 4}, {1, 2}, {-3, 1}, ?P),
    ?assert(close(A, B)).

domain_test() ->
    [?assertError(badarg, F()) || F <- [fun() -> pq_elliptic:ellipk(1, 64) end, fun() -> pq_elliptic:ellipk(2, 64) end,
                                        fun() -> pq_elliptic:ellipe({3, 2}, 64) end, fun() -> pq_elliptic:ellippi(1, {1, 2}, 64) end,
                                        fun() -> pq_elliptic:appell_f1(1, 1, 1, 2, 1, 0, 64) end,
                                        fun() -> pq_elliptic:appell_f1(1, 1, 1, -2, {1, 2}, 0, 64) end]],
    ?assertEqual({mp, 1, 0}, pq_elliptic:ellipe(1, 64)).
