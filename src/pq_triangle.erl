%% One-loop triangles, and the box with a heavy boson, in double precision: what pq_oneloop has for any precision, in microseconds. For
%% corrections that need them at hundreds of phase space points, with small fermion masses. Signs and order of the arguments are LoopTools',
%% squared masses and invariants; real parts.
%%
%% c0/6: D = a x^2 + b y^2 + c x y + d x + e y + f - i eps over 0 < y < x < 1 ('t Hooft and Veltman; pq_oneloop has the coefficients). With
%% y -> y + al x, b al^2 + c al + a = 0, D is linear in x, and
%%   C0 = - 1 / (c + 2 al b) [I1 - I2 + I3],  I = int_0^1 dt (log D(t) - log D(t0)) / (t - t0) = sum_r Li2(- t0 / (r - t0)) - Li2((1 - t0) / (r - t0))
%% over the zeros r of three quadratics. Each order of the lines loses other digits when a mass is small: the median of six orders is taken.
%%
%% photon/4: a massless line g between a line m on its mass shell and a line w off its shell. The Feynman parameter of g is linear, so
%%   C0 = - int_0^1 dx log(A / B) / (A - B),  A = x^2 w + (1-x)^2 m + x (1-x) (m + w - p),  B = x (w - s).
%% Next to s = w the closed form is multiplied by 1 / (s - w), which would turn its rounding errors into noise; here nothing cancels.
%%
%% soft/4: a photon of mass^2 la -> 0 between two lines on their shells (Beenakker and Denner, Nucl. Phys. B338 (1990) 349).
%%
%% heavy_box/5: boson v, heavy line, boson of mass 1, massless light line on its shell. The light line's Feynman parameter is linear, thus
%%   D0 = int 1 / (A G) over the simplex of the other three, A linear and G the quadratic form of their triangle.
%% That is for a decay. crossed_box/5 is the same function for any S and P, for scattering: the invariants x become x + i eta |x|, where nothing
%% is singular, and eta -> 0 is an extrapolation by a polynomial through 18 values. Six digits or more.
-module(pq_triangle).
-export([c0/6, photon/4, soft/4, heavy_box/5, crossed_box/5, li2/1]).

-define(PI, 3.141592653589793).
-define(EPS, 1.0e-300).
-type complex() :: {float(), float()}.

-spec c0(number(), number(), number(), number(), number(), number()) -> float().
c0(P1, P2, P3, M1, M2, M3) ->
    L = lists:sort(lists:append([ordered(A) || A <- [{P1, P2, P3, M1, M2, M3}, {P3, P1, P2, M3, M1, M2}, {P2, P3, P1, M2, M3, M1},
                                                     {P3, P2, P1, M1, M3, M2}, {P1, P3, P2, M2, M1, M3}, {P2, P1, P3, M3, M2, M1}]])),
    N = length(L), N > 0 orelse error({pq_triangle, {c0, {P1, P2, P3, M1, M2, M3}}}),
    (lists:nth((N + 1) div 2, L) + lists:nth(N div 2 + 1, L)) / 2.

%% an order whose second side is massless, or whose variable change is singular, is left out
ordered({_, B, _, _, _, _}) when B == 0 -> [];
ordered({A, B, P3, F, M2, M3}) ->
    C = P3 - A - B, La = C * C - 4 * A * B,
    case La > 0 of
        false -> [];
        true ->
            Q = -0.5 * (C + if C < 0 -> -math:sqrt(La); true -> math:sqrt(La) end), Al = case Q / B of X when X == 0; X == 1 -> A / Q; X -> X end,
            N = C + 2 * Al * B, Y0 = -(M2 - F - A + (M3 - M2 + A - P3) * Al) / N,
            try
                {R, _} = add(sub(piece({B, M3 - M2 - B, M2}, Y0 + Al), if Al == 1 -> {0.0, 0.0}; true -> piece({P3, M3 - F - P3, F}, Y0 / (1 - Al)) end),
                             if Al == 0 -> {0.0, 0.0}; true -> piece({A, M2 - F - A, F}, -Y0 / Al) end),
                [-R / N]
            catch error:badarith -> []
            end
    end.

piece({A, B, C}, T0) -> sum([sub(li2(quot({-T0, 0.0}, sub(R, {T0, 0.0}))), li2(quot({1 - T0, 0.0}, sub(R, {T0, 0.0})))) || R <- zeros(A, B, C)]).

%% the zeros of a t^2 + b t + c - i eps
zeros(A, B, _) when A == 0, B == 0 -> [];
zeros(A, B, C) when A == 0 -> [{-C / B, if B > 0 -> ?EPS; true -> -?EPS end}];
zeros(A, B, C) ->
    D = B * B - 4 * A * C,
    case D >= 0 of
        true ->
            Q = -0.5 * (B + if B < 0 -> -math:sqrt(D); true -> math:sqrt(D) end), R1 = Q / A, R2 = if Q == 0 -> 0.0; true -> C / Q end,
            E = if A * (R1 - R2) > 0 -> ?EPS; true -> -?EPS end, [{R1, E}, {R2, -E}];
        false -> I = math:sqrt(-D) / (2 * A), [{-B / (2 * A), I}, {-B / (2 * A), -I}]
    end.

%% m, w: the lines next to the massless one; p: the invariant between m and w; s: that between the massless line and w
-spec photon(number(), number(), number(), number()) -> float().
photon(M, W, P, S) ->
    F = fun(T) ->
                X = 1 / (1 + math:exp(-T)), Y = 1 / (1 + math:exp(T)), A = X * X * W + Y * Y * M + X * Y * (M + W - P), B = X * (W - S), D = Y * Y * M + X * Y * (M - P) + X * S,
                R = D / B, L = if A == 0 -> 0.0; abs(R) < 0.5 -> log1p(R); true -> math:log(abs(A / B)) end,
                X * Y * if D == 0 -> 1 / B; true -> L / D end
        end,
    H = M + W - P, D = H * H - 4 * M * W,
    case H < 0 andalso D > 0 of
        false -> -0.125 * lists:sum([F(K / 8) || K <- lists:seq(-640, 320)]);   % the trapezoidal rule in t = log(x / (1 - x))
        true ->                                                                 % A has two zeros: logarithms there
            Q = (math:sqrt(D) - H) / 2, {T1, T2} = {math:log(M / Q), math:log(Q / W)}, T = (T1 + T2) / 2,
            -lists:sum([towards(F, A, B) || {A, B} <- [{T1, T1 - 40}, {T1, T}, {T2, T}, {T2, T2 + 40}]])
    end.

%% from a logarithm at A to B, double exponential
towards(F, A, B) ->
    abs(B - A) / 16 * lists:sum([begin
                                     T = K / 16, U = ?PI / 2 * math:sinh(T), X = 1 / (1 + math:exp(-2 * U)), W = ?PI * math:cosh(T) * X / (1 + math:exp(2 * U)), Y = A + (B - A) * X,
                                     if Y == A; W < 1.0e-18 -> 0.0; true -> W * F(Y) end
                                 end || K <- lists:seq(-56, 56)]).

log1p(X) when abs(X) > 1.0e-4 -> Y = 1 + X, math:log(Y) * X / (Y - 1);
log1p(X) -> X - X * X / 2 + X * X * X / 3 - X * X * X * X / 4.

%% s: the invariant between the lines a and b
-spec soft(number(), number(), number(), number()) -> float().
soft(S, A, B, La) ->
    {Ma, Mb} = {math:sqrt(A), math:sqrt(B)}, X = S - (Ma - Mb) * (Ma - Mb), One = {1.0, 0.0},
    R = root({1 - 4 * Ma * Mb / X, if X > 0 -> ?EPS; true -> 0.0 end}), P = add(One, R),
    % x_s = - (1 - r) / (1 + r) without the difference; above the threshold it is negative, with + i eps
    {Re, Im} = quot({-4 * Ma * Mb / X, 0.0}, prod(P, P)), Neg = Re < 0 andalso abs(Im) < 1.0e-200, Xs = if Neg -> {Re, ?EPS}; true -> {Re, Im} end,
    L = if Neg -> {math:log(-Re), ?PI}; true -> ln(Xs) end, X2 = prod(Xs, Xs),
    Br = sum([prod(L, sum([scale(-0.5, L), scale(2, ln(sub(One, X2))), {math:log(Ma * Mb / La), 0.0}])), {math:pow(math:log(Ma / Mb), 2) / 2 - ?PI * ?PI / 6, 0.0},
              li2(X2), li2(sub(One, scale(Ma / Mb, Xs))), li2(sub(One, scale(Mb / Ma, Xs)))]),
    element(1, prod(quot(Xs, scale(Ma * Mb, sub(One, X2))), Br)).

%% top: a heavy line t that comes in on its shell and a massless particle out of it; bottom: a massless line that ends in the heavy particle.
%% S is the invariant of the boson of mass 1, P that of heavy and light line; all in units of its mass. S below (sqrt(v) + 1)^2, P below t
-spec heavy_box(top | bottom, float(), float(), float(), float()) -> float().
heavy_box(bottom, V, T, S, P) ->
    Z0 = (T - 1) / (V + T - 1), G = gauss(40),
    lists:sum([begin
                   X = 1 - Z, A = V * Z + X, H = V * Z + (1 - T) * X, Q = V * Z * Z + X * X + Z * X * (V + 1 - S), W * math:log(abs(A * H / (P * Q))) / (A * H + P * Q)
               end || {Z, W} <- [{Z0 - Z0 * X * X * X * X, Z0 * 4 * X * X * X * W} || {X, W} <- G] ++ [{Z0 + (1 - Z0) * X * X * X * X, (1 - Z0) * 4 * X * X * X * W} || {X, W} <- G]]);
heavy_box(top, V, T, S, P) ->
    G = gauss(40),
    lists:sum([begin
                   X = 1 - Z, A = V * Z + X, H = V * Z + (T + 1) * X, Q = V * Z * Z + X * X + Z * X * (V + 1 - S),
                   W * lists:sum([begin Y = U / (1 - U), Wu / ((1 - U) * (1 - U)) / ((A + (T - P) * Y) * (Q + H * Y + T * Y * Y)) end || {U, Wu} <- G])
               end || {Z, W} <- G]).

-spec crossed_box(top | bottom, float(), float(), float(), float()) -> float().
crossed_box(Heavy, V, T, S, P) ->
    N = 18, Es = [0.425 + 0.375 * math:cos(?PI * (2 * J - 1) / (2 * N)) || J <- lists:seq(1, N)],
    lists:sum([rotated_box(Heavy, V, T, S, P, E) * lists:foldl(fun(E1, A) when E1 == E -> A; (E1, A) -> A * E1 / (E1 - E) end, 1.0, Es) || E <- Es]).

%% the trapezoidal rule in log(z / (1 - z)); int_0^infinity dy 1 / ((A + B y) (Q + C y [+ T y^2])) from the logarithms at its poles
rotated_box(Heavy, V, T, S, P, E) ->
    R = fun(X) -> {X, abs(X) * E} end, {Sc, Pc, H} = {R(S), R(P), 0.02}, Real = fun(X) -> {X, 0.0} end,
    H * lists:sum([begin
                       Z = 1 / (1 + math:exp(-H * J)), X = 1 / (1 + math:exp(H * J)), A = Real(V * Z + X), Q = sub(Real(V * Z * Z + X * X + Z * X * (V + 1)), scale(Z * X, Sc)),
                       Z * X * element(1, case Heavy of
                                              bottom -> {B, C} = {scale(-1, Pc), sub(A, scale(X, R(T)))}, quot(sub(add(ln(A), ln(C)), add(ln(B), ln(Q))), sub(prod(A, C), prod(B, Q)));
                                              top ->
                                                  {B, C} = {sub(Real(T), Pc), V * Z + (T + 1) * X}, {Dr, Di} = root(sub(Real(C * C), scale(4 * T, Q))), Y1 = {-(C + Dr) / (2 * T), -Di / (2 * T)},
                                                  Y2 = scale(1 / T, quot(Q, Y1)), Y0 = scale(-1, quot(A, B)), L = fun(Y) -> ln(scale(-1, Y)) end, O = fun(Ya, Yb, Yc) -> quot(L(Ya), prod(sub(Ya, Yb), sub(Ya, Yc))) end,
                                                  scale(-1 / T, quot(sum([O(Y0, Y1, Y2), O(Y1, Y0, Y2), O(Y2, Y0, Y1)]), B))
                                          end)
                   end || J <- lists:seq(-1700, 1700)]).

gauss(N) -> case get({?MODULE, N}) of undefined -> R = [{(1 + X) / 2, W / 2} || {X, W} <- pq_top_gluon:legendre(N)], put({?MODULE, N}, R), R; R -> R end.

%%% Complex numbers

-spec li2(complex()) -> complex().
li2({A, B}) when A == 0, B == 0 -> {0.0, 0.0};
li2({A, B} = Z) ->
    N = A * A + B * B, Z2 = ?PI * ?PI / 6,
    if (1 - A) * (1 - A) + B * B < 1.0e-30 -> {Z2, 0.0};
       N > 1.0000001 -> L = ln({-A, -B}), sub(scale(-1, li2(quot({1.0, 0.0}, Z))), add({Z2, 0.0}, scale(0.5, prod(L, L))));
       A > 0.5 -> W = {1 - A, -B}, sub({Z2, 0.0}, add(prod(ln(Z), ln(W)), li2(W)));
       true ->
            U = scale(-1, ln({1 - A, -B})), U2 = prod(U, U),
            {_, R} = lists:foldl(fun(C, {P, S}) -> Q = prod(P, U2), {Q, add(S, scale(C, Q))} end, {U, sub(U, scale(0.25, U2))},
                                 % B_2k / (2k + 1)!
                                 [1 / 36, -1 / 3600, 1 / 211680, -1 / 10886400, 1 / 526901760, -4.0647616451442255e-11, 8.921691020456452e-13, -1.9939295860721076e-14, 4.518980029619918e-16]),
            R
    end.
ln({A, B}) -> {math:log(A * A + B * B) / 2, math:atan2(B, A)}.
root({A, B}) -> R = math:sqrt(A * A + B * B), Y = math:sqrt(max(0.0, (R - A) / 2)), {math:sqrt(max(0.0, (R + A) / 2)), if B < 0 -> -Y; true -> Y end}.
add({A, B}, {C, D}) -> {A + C, B + D}.
sub({A, B}, {C, D}) -> {A - C, B - D}.
prod({A, B}, {C, D}) -> {A * C - B * D, A * D + B * C}.
quot({A, B}, {C, D}) -> N = C * C + D * D, {(A * C + B * D) / N, (B * C - A * D) / N}.
scale(K, {A, B}) -> {K * A, K * B}.
sum(L) -> lists:foldl(fun add/2, {0.0, 0.0}, L).
