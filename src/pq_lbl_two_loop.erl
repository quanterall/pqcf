%% gamma gamma -> gamma gamma at two loops: a photon or gluon exchanged inside the loop of a massless fermion, after Bern,
%% De Freitas, Dixon, Ghinculov and Wong (https://arxiv.org/abs/hep-ph/0109079, appendix A). Double precision.
%%
%% The amplitudes M(2) are finite and need no loop integrals beyond Li2, Li3 and Li4 of real arguments below 1. They enter as
%%   F(QCD) = 4 (N^2 - 1) Q^4 alpha^2 alpha_s/pi M(2),   F(QED) = 8 N Q^6 alpha^2 alpha/pi M(2)
%% next to the one-loop F = 8 N Q^4 alpha^2 M(1) of pq_lbl, whose phases and helicities they share. The paper's t is
%% (k1 - k4)^2; here, as in pq_lbl, t = (k1 - k3)^2, so its M(+--+) is pmpm at the same t.
-module(pq_lbl_two_loop).
-export([amplitudes/2, amplitudes/3, li/2]).

-import(pq_loop64, [cadd/2, cscale/2, cmul/2, csum/1]).

-define(PI, 3.141592653589793).
-define(Z3, 1.2020569031595942).
-define(P2, 9.869604401089358).
-define(P4, 97.40909103400244).

%% M(2) by helicities, at s > 0, t < 0, u = -s - t < 0
-spec amplitudes(number(), number()) -> #{atom() => pq_loop64:cx()}.
amplitudes(S, T) when S > 0, T < 0, S + T > 0 ->
    A = arg(T / S), B = arg(-1 - T / S),
    #{pppp => cadd(pppp(A, B), pppp(B, A)), pmpm => pmmp(A, B), pmmp => pmmp(B, A),
      pppm => cadd(mppp(A, B), mppp(B, A)), ppmm => {-1.5, 0.0}};
amplitudes(S, T) -> error({pq_lbl_two_loop, {not_physical, S, T}}).

%% the sum over massless fermions {mass (not used), colours, |charge|}: alpha_s for the gluon, alpha_v for the photon in the loop
-spec amplitudes(number(), number(), #{alpha := float(), alpha_s := float(), alpha_v := float(),
                                       fermions := [{number(), pos_integer(), float()}]}) -> #{atom() => pq_loop64:cx()}.
amplitudes(S, T, #{alpha := Al, alpha_s := As, alpha_v := Av, fermions := Fs}) ->
    K = Al * Al / ?PI * lists:sum([4 * (N * N - 1) * math:pow(Q, 4) * As + 8 * N * math:pow(Q, 6) * Av || {_, N, Q} <- Fs]),
    maps:map(fun(_, M) -> cscale(K, M) end, amplitudes(S, T)).

%% x = t/s with its logarithm and the polylogarithms of -x
arg(X) -> {X, math:log(-X), li(2, -X), li(3, -X), li(4, -X)}.

%% (X + i pi)^2 + pi^2 and (X - Y)^2 + pi^2
sq(X) -> {X * X, 2 * ?PI * X}.
dq(X, Y) -> {(X - Y) * (X - Y) + ?P2, 0.0}.
re(R) -> {float(R), 0.0}.
im(R) -> {0.0, float(R)}.

mppp({X, Lx, _, _, _}, {Y, Ly, _, _, _}) ->
    cscale(1 / 8, csum([cscale((X * X + 1) / (Y * Y), sq(Lx)), cscale((X * X + Y * Y) / 2, dq(Lx, Ly)),
                        cscale(-4 * (1 / Y - X), {Lx, ?PI})])).

pppp({X, Lx, L2x, L3x, L4x}, {Y, Ly, _, L3y, L4y}) ->
    D = Lx - Ly, Lp = {Lx, ?PI}, R = X / Y,
    csum([cscale(-2 * X * X,
                 csum([re(L4x + L4y), cscale(-(L3x + L3y), Lp),
                       re(math:pow(Lx, 4) / 12 - Lx * Lx * Lx * Ly / 3 + ?P2 / 12 * Lx * Ly - 4 / 90 * ?P4),
                       im(?PI / 6 * Lx * (Lx * Lx - 3 * Lx * Ly + ?P2))])),
          re(-(X - Y) * (li(4, -R) - ?P2 / 6 * L2x)),
          cscale(-X, csum([re(2 * L3x - li(3, -R) - 3 * ?Z3), cscale(-2 * L2x, Lp), re(D * (li(2, -R) + Lx * Lx)),
                           cscale((D * D + ?P2) / 12, {5 * D, 18 * ?PI}),
                           re(-2 / 3 * Lx * (Lx * Lx + ?P2)), im(-?PI * (Ly * Ly + ?P2))])),
          cscale((1 - 2 * X * X) / (4 * Y * Y), sq(Lx)), cscale(-(2 * X * Y + 3) / 8, dq(Lx, Ly)), re(?P2 / 12),
          cscale(1 / (2 * Y) + X, Lp), re(-0.25)]).

pmmp({X, Lx, L2x, L3x, L4x}, {Y, Ly, _, L3y, L4y}) ->
    Lp = {Lx, ?PI}, Lq = {Ly, ?PI}, X2 = Lx * Lx, Y2 = Ly * Ly,
    csum([cscale(-2 * (X * X + 1) / (Y * Y),
                 csum([re(li(4, -X / Y) - L4y), cscale((L3x - ?Z3) / 2, {Lx - 2 * Ly, -?PI}),
                       cscale(1 / 24, {X2 * X2 - 4 * Lx * Y2 * Ly + Y2 * Y2 + 2 * ?P2 * Y2, 2 * ?PI * X2 * Lx}),
                       re(7 / 360 * ?P4)])),
          cscale(-2 * (X - 1) / Y,
                 csum([re(L4x - ?P4 / 90), cscale(-(L3x - ?Z3) / 2, Lp),
                       re(?P2 / 6 * (L2x - ?P2 / 6 - X2 / 2) - X2 * X2 / 48)])),
          cscale(2 * X / Y - 1,
                 csum([re(L3x), cscale(-L2x, Lp), re(?Z3 - X2 * Lx / 6 - ?P2 / 3 * (Lx + Ly))])),
          cscale(2 * (2 * X / Y + 1),
                 csum([re(L3y), cscale(L2x, Lq), re(-?Z3 + Lx * (2 * Y2 + ?P2) / 4), cscale(-X2 / 8, {Lx, 3 * ?PI})])),
          cscale(-(2 * X * X - Y * Y) / 4, dq(Lx, Ly)), cscale(-(3 + 2 * X / (Y * Y)) / 4, sq(Lx)),
          cscale(-(2 - Y * Y) / (4 * X * X), sq(Ly)), re(?P2 / 6),
          cscale((2 * X + Y * Y) / 2, cadd(cscale(1 / Y, Lp), cscale(1 / X, Lq))), re(-0.5)]).

%%% Li_n(z), n = 2, 3, 4, real z =< 1

-spec li(2 | 3 | 4, float()) -> float().
li(N, Z) when Z == 1 -> zeta(N);
li(N, Z) when Z >= -0.5, Z =< 0.5 -> series(N, Z, Z, 1, 0.0);
li(N, Z) when Z > 0, Z < 1 ->
    % in mu = log z: sum of zeta(n - k) mu^k / k!, with the logarithm at k = n - 1
    Mu = math:log(Z),
    H = lists:sum([1 / K || K <- lists:seq(1, N - 1)]),
    {Sum, _} = lists:foldl(fun(K, {Acc, P}) ->
                                   C = case K =:= N - 1 of true -> H - math:log(-Mu); false -> zeta(N - K) end,
                                   {Acc + C * P, P * Mu / (K + 1)}
                           end, {0.0, 1.0}, lists:seq(0, 22)),
    Sum;
li(N, Z) when Z >= -1, Z < 0 -> math:pow(2, 1 - N) * li(N, Z * Z) - li(N, -Z);
li(N, Z) when Z < -1 ->
    L = math:log(-Z), L2 = L * L,
    case N of
        2 -> -?P2 / 6 - L2 / 2 - li(2, 1 / Z);
        3 -> -?P2 / 6 * L - L2 * L / 6 + li(3, 1 / Z);
        4 -> -7 * ?P4 / 360 - ?P2 / 12 * L2 - L2 * L2 / 24 - li(4, 1 / Z)
    end.

series(N, Z, P, K, Acc) ->
    T = P / math:pow(K, N),
    case abs(T) < 1.0e-18 of true -> Acc + T; false -> series(N, Z, P * Z, K + 1, Acc + T) end.

%% zeta at 4, 3, 2 and at 0, -1, -2, .. (zeta(1) is never asked for)
zeta(4) -> ?P4 / 90;
zeta(3) -> ?Z3;
zeta(2) -> ?P2 / 6;
zeta(0) -> -0.5;
zeta(M) when M rem 2 =:= 0 -> 0.0;
zeta(M) ->
    maps:get(-M, #{1 => -1 / 12, 3 => 1 / 120, 5 => -1 / 252, 7 => 1 / 240, 9 => -1 / 132, 11 => 691 / 32760, 13 => -1 / 12,
                   15 => 3617 / 8160, 17 => -43867 / 14364, 19 => 174611 / 6600, 21 => -77683 / 276}).
