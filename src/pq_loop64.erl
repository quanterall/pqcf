%% One-loop integrals in double precision for a loop of one mass m, massless external photons and at most one massive
%% external leg of squared mass P2: B0(v), C0(0, 0, v), C0(0, P2, v) and D0(0, 0, 0, P2; s, t), all propagators m. Made for
%% integrands evaluated many times (pq_lbl); pq_oneloop has general kinematics at arbitrary precision and is the
%% reference these are tested against. Also the complex arithmetic they need.
%%
%% With b(v) = sqrt(1 - 4 m^2/v), m^2 -> m^2 - i eps, and L(v) = log((b + 1)/(b - 1)):
%%   B0(v) = 2 - log m^2 - b L (finite part, mu = 1),   C0(0, 0, v) = L(v)^2 / (2 v),
%%   C0(0, P2, v) = (L(v)^2 - L(P2)^2) / (2 (v - P2)),
%%   D0 = (I(s) + I(t) - I(P2)) / (s t),  I(v) = int_0^1 dx log(1 - v x(1 - x)/m^2) / (x(1 - x) + m^2 u/(s t)),
%% u = P2 - s - t (Davydychev, https://arxiv.org/abs/hep-ph/9307323, for P2 = 0; Glover and van der Bij, Nucl. Phys. B 313,
%% 237 (1989), for one massive leg). With q = sqrt(1 + 4 m^2 u/(s t)) >= 1 in the physical region,
%%   I(v) = (2/q) sum_(c = b, -b) [log(-(1 - c)/(1 + c)) log((1 + q)/(q + c)) + Li2(-(1 - c)/(q + c)) - Li2((1 + c)/(q + c))].
%%
%% For a light loop 1 - b and q - b lose every digit (an electron at 300 GeV: 4 m^2/s = 1e-11), so they are computed as
%% exact quotients:
%%   1 - b = (4 m^2/v)/(1 + b),   q - b = (q^2 - b^2)/(q + b),
%%   q^2 - b^2 = 4 m^2 (P2 - s)/(s t), 4 m^2 (P2 - t)/(s t), 4 m^2 (P2 - s)(P2 - t)/(s t P2)  for v = s, t, P2
%% (examples/lean/certificates/light_by_light_z.lean). The infinitesimal eps is carried in the imaginary part, which
%% rounding never mixes with the real one.
-module(pq_loop64).
-export([b0/2, c0/2, c0/3, d0/3, d0/4, lin/1,
         cadd/2, csub/2, cneg/1, conj/1, cscale/2, cmul/2, cdiv/2, csum/1, clog/1, csqrt/1, li2/1]).
-export_type([cx/0]).

-type cx() :: {float(), float()}.

-define(EPS, 1.0e-40).
-define(PI, 3.141592653589793).

%% the finite part at mu = 1
-spec b0(number(), number()) -> cx().
b0(V, M2) -> csub({2 - math:log(M2), 0.0}, cmul(beta(V, M2), big_l(V, M2))).

%% C0(0, 0, v)
-spec c0(number(), number()) -> cx().
c0(V, M2) -> L = big_l(V, M2), cscale(1 / (2 * V), cmul(L, L)).

%% C0(0, P2, v), P2 >= 0
-spec c0(number(), number(), number()) -> cx().
c0(V, P2, M2) when P2 == 0 -> c0(V, M2);
c0(V, P2, M2) ->
    L = big_l(V, M2), Lp = big_l(P2, M2),
    % L^2 - Lp^2 as a product
    cscale(1 / (2 * (V - P2)), cmul(csub(L, Lp), cadd(L, Lp))).

d0(S, T, M2) -> d0(S, T, 0, M2).

%% D0(0, 0, 0, P2; s, t) = D0 with s and t exchanged, in the physical region: s and t of opposite signs with
%% u = P2 - s - t < 0, or both negative
-spec d0(number(), number(), number(), number()) -> cx().
d0(S, T, P2, M2) ->
    U = P2 - S - T,
    (S * T < 0 andalso U < 0) orelse (S < 0 andalso T < 0) orelse error({pq_loop64, {not_physical, S, T, P2}}),
    K = 4 * M2 / (S * T),
    Q = math:sqrt(1 + K * U),
    Is = i_v(S, K * (P2 - S), Q, M2),
    It = i_v(T, K * (P2 - T), Q, M2),
    Sum = case P2 == 0 of
              true -> cadd(Is, It);
              false -> csub(cadd(Is, It), i_v(P2, K * (P2 - S) * (P2 - T) / P2, Q, M2))
          end,
    cscale(2 / (S * T * Q), Sum).

%% q I(v) / 2; Diff = q^2 - b^2. q is real, without eps: the integration then stays on one side of the cut that
%% log((x - x0)/(y - x0)), x0 = (1 - q)/2, has where y < x0.
i_v(V, Diff, Q, M2) ->
    {Rb, Ib} = B = beta(V, M2),
    Bp = {1 + Rb, Ib}, Bm = cdiv(ratio(V, M2), Bp),         % 1 + b, 1 - b
    Qp = {Q + Rb, Ib},                                      % q + b, q - b
    Qm = case Rb > 0.5 of true -> {Diff / (Q + Rb), -Ib}; false -> csub({Q, 0.0}, B) end,
    Q1 = {Q + 1, 0.0},
    Part = fun(Cp, Cm, Qc) ->                               % c = b: 1 + c, 1 - c, q + c
                   csum([cmul(clog(cneg(cdiv(Cm, Cp))), clog(cdiv(Q1, Qc))), li2(cneg(cdiv(Cm, Qc))),
                         cneg(li2(cdiv(Cp, Qc)))])
           end,
    cadd(Part(Bp, Bm, Qp), Part(Bm, Bp, Qm)).

%% X (1 - i eps), for X proportional to m^2
eps(X) -> {float(X), -X * ?EPS}.
ratio(V, M2) -> eps(4 * M2 / V).
beta(V, M2) -> csqrt(csub({1.0, 0.0}, ratio(V, M2))).
%% log((b + 1)/(b - 1)) = log(-(b + 1)^2 / x)
big_l(V, M2) -> B1 = cadd(beta(V, M2), {1.0, 0.0}), clog(cneg(cdiv(cmul(B1, B1), ratio(V, M2)))).

%% the sum of K Z over [{K, Z}], K real; a real term is {K, one}
-spec lin([{number(), cx() | one}]) -> cx().
lin(Terms) ->
    lists:foldl(fun({K, one}, {A, B}) -> {A + K, B}; ({K, {R, I}}, {A, B}) -> {A + K * R, B + K * I} end, {0.0, 0.0}, Terms).

%%% Complex numbers {Re, Im}. The parts are never mixed by rounding, so an infinitesimal imaginary part survives.

cadd({A, B}, {C, D}) -> {A + C, B + D}.
csub({A, B}, {C, D}) -> {A - C, B - D}.
cneg({A, B}) -> {-A, -B}.
conj({A, B}) -> {A, -B}.
cscale(K, {A, B}) -> {K * A, K * B}.
cmul({A, B}, {C, D}) -> {A * C - B * D, A * D + B * C}.
cdiv({A, B}, {C, D}) -> N = C * C + D * D, {(A * C + B * D) / N, (B * C - A * D) / N}.
csum(L) -> lists:foldl(fun cadd/2, {0.0, 0.0}, L).
clog({A, B}) -> {0.5 * math:log(A * A + B * B), math:atan2(B, A)}.
%% the principal root, its smaller part from the larger
csqrt({A, B}) ->
    R = math:sqrt((abs(A) + math:sqrt(A * A + B * B)) / 2),
    case A >= 0 of
        true -> {R, B / (2 * R)};
        false when B < 0 -> {-B / (2 * R), -R};
        false -> {B / (2 * R), R}
    end.

%% the dilogarithm: to |z| =< 1 and Re z =< 1/2, then the Bernoulli series in -log(1 - z)
li2({A, B} = Z) ->
    Zeta2 = ?PI * ?PI / 6,
    One = {1.0, 0.0},
    case {A * A + B * B > 1, A > 0.5} of
        {true, _} -> L = clog(cneg(Z)), csub(cscale(-0.5, cmul(L, L)), cadd({Zeta2, 0.0}, li2_series(cdiv(One, Z))));
        {false, true} ->
            W = csub(One, Z),
            case W of
                {Re, _} when Re == 0 -> {Zeta2, 0.0};
                _ -> csub(csub({Zeta2, 0.0}, cmul(clog(Z), clog(W))), li2_series(W))
            end;
        _ -> li2_series(Z)
    end.
li2_series({A, _} = Z) when A > 0.5 -> li2(Z);
li2_series(Z) ->
    U = cneg(log1m(Z)), U2 = cmul(U, U),
    {Sum, _} = lists:foldl(fun(B, {S, T}) -> T1 = cmul(T, U2), {cadd(S, cscale(B, T1)), T1} end,
                           {csub(U, cscale(0.25, U2)), U},
                           % B_2k / (2k + 1)!
                           [1 / 36, -1 / 3600, 1 / 211680, -1 / 10886400, 1 / 526901760, -4.0647616451442255e-11,
                            8.921691020456453e-13, -1.9939295860721076e-14, 4.518980029619918e-16, -1.0356517612181247e-17]),
    Sum.
%% log(1 - z), to full precision for small z
log1m({A, B}) when A * A + B * B < 1.0e-4 ->
    Z = {A, B},
    {S, _} = lists:foldl(fun(K, {S0, P}) -> P1 = cmul(P, Z), {csub(S0, cscale(1 / K, P1)), P1} end,
                         {{0.0, 0.0}, {1.0, 0.0}}, lists:seq(1, 9)),
    S;
log1m({A, B}) -> clog({1 - A, -B}).
