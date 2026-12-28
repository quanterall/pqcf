%% Complex scalar integrals above threshold for e- e+ -> f fbar with a massless electron, as {re, im}, and arithmetic with such pairs.
%%
%% Triangles and boxes with two equal bosons in the s channel are one integral over a complex path: with w = z (1 - z) and A = M^2 - s w
%%   C0 = - int_0^1 dz g(1, 1),  D0 = int_0^1 dz g(M^2, mf^2 - t),  g(a, t) = int_0^oo u du / ((a u + t) (A u^2 + C u + B)), closed form.
%% The path w = x / 4 + i h x (1 - x) stays away from the thresholds. The others are pq_oneloop's, with exact arguments.
-module(pq_ee_int).
-export([add/2, sub/2, mul/2, sc/2, dv/2, sum/1, c0s/4, d0s/5, ir/3, ee/2, soft/4, ct/4, c0/2, b0/3, cut/3]).

-define(PI, 3.141592653589793).

add({A, B}, {C, D}) -> {A + C, B + D}.
sub({A, B}, {C, D}) -> {A - C, B - D}.
mul({A, B}, {C, D}) -> {A * C - B * D, A * D + B * C}.
sc(X, {A, B}) -> {X * A, X * B}.
dv({A, B}, {C, D}) -> N = C * C + D * D, {(A * C + B * D) / N, (B * C - A * D) / N}.
ln({A, B}) -> {0.5 * math:log(A * A + B * B), math:atan2(B, A)}.
sq({A, B}) -> R = math:sqrt(A * A + B * B), X = math:sqrt(max(0.0, (R + abs(A)) / 2)), if X == 0 -> {0.0, 0.0}; A >= 0 -> {X, B / (2 * X)}; true -> Y = if B >= 0 -> X; true -> -X end, {B / (2 * Y), Y} end.
sum(L) -> lists:foldl(fun add/2, {0.0, 0.0}, L).
%% - sum of residues times log(-u)
g(Al, Ta, A, C, B) when B == 0.0 ->   % int du / ((Al u + Ta)(A u + C))
        %% [log(Al/Ta) - log(A/C)] / (Al C - A Ta); C - i0
        D = sub(sc(Al, C), sc(Ta, A)), dv(sub({math:log(Al / Ta), 0.0}, sub(ln(A), ln(C))), D);
g(Al, Ta, A, C, B) ->
        Ds = sq(sub(mul(C, C), sc(4 * B, A))), S = case mul(C, {element(1, Ds), -element(2, Ds)}) of {X, _} when X < 0 -> sc(-1, Ds); _ -> Ds end,
        Q = sc(-0.5, add(C, S)), U1 = dv(Q, A), U2 = dv({B, 0.0}, Q), U0 = {-Ta / Al, 0.0},
        R1 = dv(U1, mul(sc(Al, sub(U1, U0)), mul(A, sub(U1, U2)))), R2 = dv(U2, mul(sc(Al, sub(U2, U0)), mul(A, sub(U2, U1)))),
        R0 = dv(sc(1 / Al, U0), mul(A, mul(sub(U0, U1), sub(U0, U2)))),
        sc(-1, sum([mul(R1, ln(sc(-1, U1))), mul(R2, ln(sc(-1, U2))), mul(R0, {math:log(Ta / Al), 0.0})])).
%% int_0^1 dz G(z(1-z)): w = 1/4 (1 - y^2), z = (1 - y)/2; path y = sqrt(1 - 4 w); double exponential in x of w = x/4 + i h x (1 - x)
path(S, M2, F) ->
        H = 0.35, St = 1 / 64,
        sum([begin T = K * St, E = math:pi() / 2 * math:sinh(T), X = 1 / (1 + math:exp(-2 * E)), X1 = 1 / (1 + math:exp(2 * E)), J = St * math:pi() * math:cosh(T) * X * X1,
                    W = {X / 4, H * X * X1}, Dw = {0.25, H * (X1 - X)},
                    %% 1 - 4 w = X1 (1 - 4 i H X)
                    Y = sq(sc(X1, {1.0, -4 * H * X})), A = sub({M2, 0.0}, sc(S, W)),
                    sc(J, mul(dv(sc(2.0, Dw), Y), F(A))) end || K <- lists:seq(-290, 290)]).
%% C0(p,p,s; M,m,M) with p = P2: masses squared
c0s(P2, S, M2, Mf2) -> C = {M2 + Mf2 - P2, -1.0e-300}, sc(-1, path(S, M2, fun(A) -> g(1.0, 1.0, A, C, float(Mf2)) end)).
%% D0(0,0,p,p; s,t; M,0,M,m)
d0s(P2, S, T, M2, Mf2) -> C = {M2 + Mf2 - P2, -1.0e-300}, path(S, M2, fun(A) -> g(float(M2), Mf2 - T, A, C, float(Mf2)) end).
%% C0(m^2, m^2, s; la, m, m) above threshold for a small photon mass^2 la, closed form with x = (1 - b) / (1 + b)
ir(T, S, La) ->
    X = (1 - math:sqrt(1 - 4 * T / S)) / (1 + math:sqrt(1 - 4 * T / S)), Lx = {math:log(X), math:pi()}, X2 = X * X, Z2 = math:pi() * math:pi() / 6,
    % Li2(1 + x - i0)
    L2 = sub({Z2 - pq_eps:li2(-X), 0.0}, sc(math:log(1 + X), Lx)),
    sc(-X / (T * (1 - X2)), sum([mul(Lx, add(sc(-0.5, Lx), {2 * math:log(1 - X2) + math:log(T / La), 0.0})), {pq_eps:li2(X2) - Z2, 0.0}, sc(2.0, L2)])).
%% C0(me^2, me^2, s; 0, me, 0) for a small me: two photons and an electron on its mass shell
ee(S, Me2) -> L = {math:log(S / Me2), -math:pi()}, sc(1 / S, add(sc(0.5, mul(L, L)), {2 * math:pi() * math:pi() / 3, 0.0})).
%% C0(me^2, m^2, v; 0, me, m) with the photon's mass^2 la between an electron and f, v < m^2
soft(V, Mt, Me2, La) ->
    D = Mt - V, Lx = math:log(math:sqrt(Me2 * Mt) / D), {(Lx * (-0.5 * Lx + math:log(math:sqrt(Me2 * Mt) / La)) + 0.125 * math:pow(math:log(Me2 / Mt), 2) + pq_eps:li2(1 - Mt / D)) / D, 0.0}.
%% C0(0, m^2, v; 0, M, mi): electron, boson, inner fermion, v < mi^2: one integral over x of g(1, 1) with A = x M^2 and C = A + mi^2 - x m^2 - (1 - x) v,
%% in pieces between the points where the inner fermion and the boson can be on their mass shells together
ct(V, Mf, M2, Mi) ->
    Al = M2 - Mf + V, Be = Mi - V, P = Al * Be - 2 * M2 * Mi, D = P * P - Al * Al * Be * Be,
    Xs = lists:sort([X || D > 0, Al /= 0, Sg <- [1, -1], X <- [(-P + Sg * math:sqrt(D)) / (Al * Al)], X > 1.0e-9, X < 1 - 1.0e-9]),
    F = fun(X) -> g(1.0, 1.0, {X * M2, 0.0}, {X * Al + Be, -1.0e-300}, float(Mi)) end,
    sc(-1, sum([sum([begin
                         T = K / 24, E = ?PI * math:sinh(T), Y = 1 / (1 + math:exp(-E)), Y1 = 1 / (1 + math:exp(E)), X = if K < 0 -> A + (B - A) * Y; true -> B - (B - A) * Y1 end,
                         if X =< A; X >= B -> {0.0, 0.0}; true -> sc((B - A) / 24 * ?PI * math:cosh(T) * Y * Y1, F(X)) end
                     end || K <- lists:seq(-90, 90)]) || {A, B} <- lists:zip([0.0 | Xs], Xs ++ [1.0])])).
%% exact rationals or floats: pq_oneloop at a number of digits
c0(L, Dg) -> Q = fun pq_cc_oneloop:q/1, {A, B} = apply(pq_oneloop, c0, [Q(X) || X <- L] ++ [Dg]), {pq_mp:to_float(A), pq_mp:to_float(B)}.
%% {pole, {re, im}}
b0(P, A, B) -> Q = fun pq_cc_oneloop:q/1, {X, Y} = pq_oneloop:b0(Q(P), Q(A), Q(B), 70), {1.0, {pq_mp:to_float(X), pq_mp:to_float(Y)}}.
%% the imaginary part of B0(k; a, b)
cut(K, A, B) -> X = math:sqrt(A) + math:sqrt(B), if K > X * X -> math:pi() * math:sqrt((K - A - B) * (K - A - B) - 4 * A * B) / K; true -> 0.0 end.
