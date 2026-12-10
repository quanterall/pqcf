%% Estimation (request from satellite-swarm-eagents, math inventory area 9; phase M3): linear least squares by
%% Householder QR (as swarm_navfilter:lsq/1: the same results and the same singularity rule), triangular solves, the
%% covariance s^2 (R'R)^-1, an exact least-squares solution over the rationals (for per-result Lean certificates of the
%% normal equations A'A x = A'b), Gauss-Newton and Levenberg-Marquardt for nonlinear fits, covariance propagation
%% Phi P Phi', and reproducible normal deviates.
%%
%% Matrices are lists of rows; vectors lists. Rows of a problem: [{ARow, B}].
-module(pq_linalg).
-export([lsq/1, householder/3, upper_solve/2, rtr_inv/1, covariance/2, lsq_exact/1, gauss_newton/3,
         levenberg_marquardt/3, propagate_cov/2, transpose/1, mat_mul/2, normal_draw/2]).

%% min |A x - b| by Householder QR of [A | b]: {ok, X, R} | singular (a diagonal entry of R negligible against its
%% column's size: |R_ii| =< 1e-12 |A_i|)
lsq([{A0, _} | _] = Rows) ->
    N = length(A0),
    Cols0 = transpose([A ++ [B] || {A, B} <- Rows]),
    Cols = householder(Cols0, 1, N),
    R = [[lists:nth(I, C) || C <- lists:sublist(Cols, N)] || I <- lists:seq(1, N)],
    Qb = lists:sublist(lists:last(Cols), N),
    Sizes = [norm(C) || C <- lists:sublist(Cols0, N)],
    case lists:any(fun({I, Ri}) -> abs(lists:nth(I, Ri)) =< 1.0e-12 * lists:nth(I, Sizes) end, lists:enumerate(R)) of
        true -> singular;
        false -> {ok, upper_solve(R, Qb), R}
    end.

%% column K's reflection applied to columns K.. (each column a list over all rows)
householder(Cols, K, N) when K > N -> Cols;
householder(Cols, K, N) ->
    {Done, [Ck | Rest]} = lists:split(K - 1, Cols),
    {Top, X} = lists:split(K - 1, Ck),
    Alpha = case hd(X) >= 0 of true -> -norm(X); false -> norm(X) end,
    V = [hd(X) - Alpha | tl(X)],
    Vv = dot(V, V),
    Reflect = fun(C) ->
                      {Ct, Cb} = lists:split(K - 1, C),
                      S = 2 * dot(V, Cb) / Vv,
                      Ct ++ [Ci - S * Vi || {Ci, Vi} <- lists:zip(Cb, V)]
              end,
    case Vv == 0 of
        true -> householder(Cols, K + 1, N);
        false -> householder(Done ++ [Top ++ [Alpha | [0.0 || _ <- tl(X)]] | [Reflect(C) || C <- Rest]], K + 1, N)
    end.

%% R x = B, R upper triangular (rows)
upper_solve(R, B) ->
    N = length(R),
    lists:foldl(fun(I, Xs) ->
                        Ri = lists:nth(I, R),
                        S = lists:sum([lists:nth(J, Ri) * X || {J, X} <- lists:zip(lists:seq(I + 1, N), Xs)]),
                        [(lists:nth(I, B) - S) / lists:nth(I, Ri) | Xs]
                end, [], lists:seq(N, 1, -1)).

%% (R'R)^-1 = R^-1 R^-T
rtr_inv(R) ->
    N = length(R),
    Inv = transpose([upper_solve(R, [case J of I -> 1.0; _ -> 0.0 end || J <- lists:seq(1, N)]) || I <- lists:seq(1, N)]),
    [[dot(Ri, Rj) || Rj <- Inv] || Ri <- Inv].

%% the covariance of the least-squares estimate: s^2 (R'R)^-1, s^2 = |residual|^2 / (m - n)
covariance(Rows, X) ->
    {ok, _, R} = lsq(Rows),
    M = length(Rows), N = length(X),
    S2 = lists:sum([math:pow(dot(A, X) - B, 2) || {A, B} <- Rows]) / max(1, M - N),
    [[S2 * V || V <- Row] || Row <- rtr_inv(R)].

%% the exact least-squares solution over the rationals (entries integers or {P, Q}): the normal equations A'A x = A'b
%% solved by Gauss-Jordan elimination in exact arithmetic: {ok, X} | singular
lsq_exact(Rows) ->
    A = [Ar || {Ar, _} <- Rows], B = [Bv || {_, Bv} <- Rows],
    At = transpose(A),
    N = [[qsum([qmul(X, Y) || {X, Y} <- lists:zip(Ci, Cj)]) || Cj <- At] || Ci <- At],
    Rhs = [qsum([qmul(X, Y) || {X, Y} <- lists:zip(Ci, B)]) || Ci <- At],
    gauss_jordan([Row ++ [R] || {Row, R} <- lists:zip(N, Rhs)], 1).

gauss_jordan(M, K) when K > length(M) -> {ok, [cn(lists:last(Row)) || Row <- M]};
gauss_jordan(M, K) ->
    case [I || I <- lists:seq(K, length(M)), not qzero(lists:nth(K, lists:nth(I, M)))] of
        [] -> singular;
        [P | _] ->
            Mp = swap(M, K, P),
            Piv = lists:nth(K, Mp),
            Pv = lists:nth(K, Piv),
            PivN = [qdiv(X, Pv) || X <- Piv],
            M2 = [case I of K -> PivN; _ ->
                      F = lists:nth(K, Row),
                      [qsub(X, qmul(F, Y)) || {X, Y} <- lists:zip(Row, PivN)]
                  end || {I, Row} <- lists:enumerate(Mp)],
            gauss_jordan(M2, K + 1)
    end.

swap(M, K, K) -> M;
swap(M, K, P) ->
    Mk = lists:nth(K, M), Mp = lists:nth(P, M),
    [case I of K -> Mp; P -> Mk; _ -> R end || {I, R} <- lists:enumerate(M)].

%% Gauss-Newton: minimise |Resid(X)|^2 from X0, the Jacobian by differences (Opts h => [steps] or a scalar relative
%% step; difference => central (default) | forward, as swarm_navfilter:gauss_newton/3 with fixed steps), stopping when
%% the step is small (default: |dx| =< tol max(1, |x|); Opts stop => [S_i]: every |dx_i| < S_i),
%% {ok, X, Rms} | singular. Opts: iter (default 20), tol (default 1e-12 relative step)
gauss_newton(Resid, X0, Opts) -> lm(Resid, X0, Opts#{lambda => 0.0}).

%% Levenberg-Marquardt: the same with the damping lambda (Opts lambda, default 1e-3), adapted per step
levenberg_marquardt(Resid, X0, Opts) -> lm(Resid, X0, maps:merge(#{lambda => 1.0e-3}, Opts)).

lm(Resid, X0, Opts) ->
    Iter = maps:get(iter, Opts, 20), Tol = maps:get(tol, Opts, 1.0e-12),
    lm_loop(Resid, X0, maps:get(lambda, Opts), Opts, Iter, Tol).

lm_loop(Resid, X, _, _, 0, _) -> {ok, X, rms(Resid(X))};
lm_loop(Resid, X, Lam, Opts, K, Tol) ->
    R0 = Resid(X),
    H = case maps:get(h, Opts, 1.0e-6) of L when is_list(L) -> L; S -> [S * max(1.0, abs(Xi)) || Xi <- X] end,
    Jt = case maps:get(difference, Opts, central) of
             central -> [[(Rp - Rm) / (2 * Hi) || {Rp, Rm} <- lists:zip(Resid(bump(X, I, Hi)), Resid(bump(X, I, -Hi)))]
                         || {I, Hi} <- lists:enumerate(H)];
             forward -> [[(Rp - Ri) / Hi || {Rp, Ri} <- lists:zip(Resid(bump(X, I, Hi)), R0)] || {I, Hi} <- lists:enumerate(H)]
         end,
    J = transpose(Jt),
    % (J'J + lam diag(J'J)) dx = -J'r, by least squares on the stacked system [J; sqrt(lam) D] dx = [-r; 0]
    Diag = [math:sqrt(Lam * dot(C, C)) || C <- Jt],
    Rows = [{Row, -Ri} || {Row, Ri} <- lists:zip(J, R0)] ++
           [{[case I of Jj -> Dj; _ -> 0.0 end || I <- lists:seq(1, length(X))], 0.0} || {Jj, Dj} <- lists:enumerate(Diag), Dj > 0],
    case lsq(Rows) of
        singular -> singular;
        {ok, Dx, _} ->
            X1 = [Xi + Di || {Xi, Di} <- lists:zip(X, Dx)],
            Better = rms(Resid(X1)) =< rms(R0),
            {Xn, Lam1} = case {Better, Lam > 0} of
                             {true, true} -> {X1, Lam / 10};
                             {false, true} -> {X, Lam * 10};
                             {_, false} -> {X1, 0.0}
                         end,
            Small = case maps:get(stop, Opts, none) of
                        Ss when is_list(Ss) -> lists:all(fun({D, Si}) -> abs(D) < Si end, lists:zip(Dx, Ss));
                        none -> norm(Dx) =< Tol * max(1.0, norm(X))
                    end,
            case Small andalso (Better orelse Lam == 0) of
                true -> {ok, Xn, rms(Resid(Xn))};
                false -> lm_loop(Resid, Xn, Lam1, Opts, K - 1, Tol)
            end
    end.

bump(X, I, H) -> [case J of I -> Xj + H; _ -> Xj end || {J, Xj} <- lists:enumerate(X)].
rms(R) -> math:sqrt(lists:sum([E * E || E <- R]) / max(1, length(R))).

%% Phi P Phi' (the covariance along a state transition)
propagate_cov(Phi, P) -> mat_mul(mat_mul(Phi, P), transpose(Phi)).

transpose([[] | _]) -> [];
transpose(M) -> [[hd(R) || R <- M] | transpose([tl(R) || R <- M])].
mat_mul(A, B) -> Bt = transpose(B), [[dot(Ra, Cb) || Cb <- Bt] || Ra <- A].
dot(A, B) -> lists:sum([X * Y || {X, Y} <- lists:zip(A, B)]).
norm(X) -> math:sqrt(dot(X, X)).

%% N standard normal values fixed by Key (the stream of swarm_nav:draw/1: exsss seeded by phash2 of Key)
normal_draw(Key, N) ->
    S0 = rand:seed_s(exsss, {erlang:phash2(Key), erlang:phash2({Key, 1}), erlang:phash2({Key, 2})}),
    {L, _} = lists:foldl(fun(_, {Acc, S}) -> {X, S1} = rand:normal_s(S), {[X | Acc], S1} end, {[], S0}, lists:seq(1, N)),
    L.

%%% rationals

qq(A) when is_integer(A) -> {A, 1};
qq(Q) -> Q.
cn(X) -> case qq(X) of {A, 1} -> A; Q -> Q end.
qn({A, B}) when B < 0 -> qn({-A, -B});
qn({A, B}) -> G = max(1, gcd(abs(A), B)), {A div G, B div G}.
qadd(X, Y) -> {A, B} = qq(X), {C, D} = qq(Y), qn({A * D + C * B, B * D}).
qsub(X, Y) -> {C, D} = qq(Y), qadd(X, {-C, D}).
qmul(X, Y) -> {A, B} = qq(X), {C, D} = qq(Y), qn({A * C, B * D}).
qdiv(X, Y) -> {A, B} = qq(X), {C, D} = qq(Y), qn({A * D, B * C}).
qsum(L) -> lists:foldl(fun(X, Acc) -> qadd(Acc, X) end, {0, 1}, L).
qzero(X) -> element(1, qq(X)) =:= 0.
gcd(A, 0) -> A;
gcd(A, B) -> gcd(B, A rem B).
