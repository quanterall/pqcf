%% Real parts of the scalar integrals of a massless fermion line, a Z boson and a Higgs boson, for any sign of the invariants: the annihilation
%% e- e+ -> Z H with a Higgs boson of any mass and the decay H -> f fbar Z, where t and u are above the threshold of a fermion and a boson.
%%
%% Each is one integral over a Feynman parameter, with - i 0 in every denominator. Where two logarithms or a logarithm and a pole are
%% above their thresholds together, the product of the imaginary parts (- pi^2) is in the real part. Squared masses; order of the lines and the legs between them:
%%   box_w     lines 0, 1, 1, 1   legs 0, z, h, 0   s across the massive lines, t across the massless one
%%   box_z     lines 0, 0, 1, 1   z between the massless lines, h between the massive ones, t and u across
%%   corner    lines 0, 1, 1      legs 0, k, t (k between the massive lines)
%%   opposite  lines 0, 0, 1      legs z, 0, t (z between the massless lines)
%%   triangle  lines m1, m2, m3   legs s (between 1 and 2), z (2, 3), h (3, 1); cut: its imaginary part
-module(pq_zh_int).
-export([box_w/4, box_z/4, corner/2, opposite/2, triangle/1, cut/1, quad/2]).

-define(PI, 3.141592653589793).
-define(O, {0.0, 0.0}).

-spec box_w(float(), float(), float(), float()) -> float().
box_w(S, T, Z, H) ->
    Q = {S, fun(Y) -> -S * (1 - Y) - Y * (H - Z) end, fun(Y) -> 1 - Y * (1 - Y) * Z end, fun(Y) -> 1 - Y * (1 - Y) * H end},
    Cs = singular(Q), J = fun(Y, At) -> inner(Y, At, Q) end,
    if T > 1 ->
           % the pole of 1 / (1 - y t - i 0) is subtracted: its integral is (- log(t - 1) + i pi) / t
           Y0 = 1 / T, {Jr, Ji} = J(Y0, fun(P) -> Y0 - P end),
           Near = quad(fun(Y, At) -> E = -T * At(Y0), if abs(E) < 1.0e-9 -> 0.0; true -> (element(1, J(Y, At)) - Jr) / E end end, lists:usort([Y0 | Cs])),
           Near - Jr * math:log(T - 1) / T - Ji * ?PI / T;
       true -> quad(fun(Y, At) -> element(1, J(Y, At)) / (1 - Y * T) end, Cs)
    end.

%% int_0^1 dx [log a + log b - log c - log(-z)] / (a b + z c), a = 1 - (1 - x) u, b = 1 - x t, c = 1 - x (1 - x) h
-spec box_z(float(), float(), float(), float()) -> float().
box_z(T, U, Z, H) ->
    A = fun(X) -> 1 - (1 - X) * U end, B = fun(X) -> 1 - X * T end, C = fun(X) -> 1 - X * (1 - X) * H end, D = fun(X) -> A(X) * B(X) + Z * C(X) end,
    Rs = roots(D), Cs = cuts([1 / T, 1 - 1 / U] ++ roots(C) ++ Rs),
    Main = quad(fun(X) -> P = A(X) * B(X), W = Z * C(X), log_over(P, W) end, Cs),
    % 0 = a b + z c with a, b > 0 > c: the logarithms add up to 2 pi i there
    Main - lists:sum([2 * ?PI * ?PI / slope(D, X) || X <- Rs, X > 0, X < 1, A(X) > 0, B(X) > 0]).

%% log|p / w| / (p + w)
log_over(P, W) -> E = P + W, if abs(E) < 1.0e-7 * abs(W) -> -(1 + E / (2 * W)) / W; W == 0; P == 0 -> 0.0; true -> math:log(abs(P / W)) / E end.
slope(D, X) -> E = 1.0e-4, abs(D(X + E) - D(X - E)) / (2 * E).

-spec corner(float(), float()) -> float().
corner(T, K) ->
    -quad(fun(X) -> log_over(1 - K * X * (1 - X), T * X - 1) end, cuts([1 / T] ++ roots(fun(X) -> 1 - K * X * (1 - X) end) ++ [1 - T / K || K /= 0])).

-spec opposite(float(), float()) -> float().
opposite(T, Z) ->
    F = fun(X) ->
                N = (1 + X) * (1 - X * Z), B = 1 + X * (1 - T), D = N - B,           % = x (t - z - x z)
                if abs(D) < 1.0e-8 * abs(B) -> (1 - D / (2 * B)) / B; N == 0; B == 0 -> 0.0; true -> math:log(abs(N / B)) / D end
        end,
    Ps = lists:usort([P || P <- [1 / Z, (T - Z) / Z] ++ [1 / (T - 1) || T > 1], P > 1.0e-12]), M = 2 * lists:last(Ps),
    -quad(F, [0.0 | Ps] ++ [M]) - quad(fun(Y) -> F(1 / Y) / (Y * Y) end, [0.0, 1 / M]).

-type six() :: {float(), float(), float(), float(), float(), float()}.
-spec triangle(six()) -> float().
triangle(X) -> Q = lines(X), -quad(fun(Y, At) -> element(1, inner(Y, At, Q)) end, singular(Q)).
-spec cut(six()) -> float().
cut(X) -> Q = lines(X), -quad(fun(Y, At) -> element(2, inner(Y, At, Q)) end, singular(Q)).

%% the denominator s x^2 + e x + c for 0 < x < 1 - y, and its value at the upper end
lines({S, Z, H, M1, M2, M3}) ->
    {S, fun(Y) -> M1 - M2 - (1 - Y) * S - Y * (H - Z) end, fun(Y) -> Y * M3 + (1 - Y) * M2 - Y * (1 - Y) * Z end, fun(Y) -> Y * M3 + (1 - Y) * M1 - Y * (1 - Y) * H end}.
singular({S, E, C, F}) -> cuts(roots(disc(S, E, C)) ++ roots(C) ++ roots(F)).
disc(S, E, C) -> fun(Y) -> E(Y) * E(Y) - 4 * S * C(Y) end.

%% int_0^(1 - y) dx / (s x^2 + e x + c - i 0)
inner(Y, At, {S, E0, C0, _}) ->
    % the discriminant is taken from the distances to its zeros, where the integrand is as 1 / sqrt
    X = 1 - Y, E = E0(Y), C = C0(Y), G = disc(S, E0, C0), D = case roots(G) of [Y1, Y2] -> 2 * (G(0.0) + G(1.0) - 2 * G(0.5)) * At(Y1) * At(Y2); _ -> G(Y) end, R = math:sqrt(max(1.0e-30, abs(D))),
    if D =< 0 -> {2 / R * (math:atan((2 * S * X + E) / R) - math:atan(E / R)), 0.0};
       true ->
           Q = if E >= 0 -> -(E + R) / 2; true -> (R - E) / 2 end, Big = Q / S, Small = C / Q,
           {R1, R2} = if E >= 0 -> {Small, Big}; true -> {Big, Small} end, L = fun(W) -> math:log(max(1.0e-300, abs(X - W)) / max(1.0e-300, abs(W))) end,
           {(L(R1) - L(R2)) / R, length([W || W <- [R1, R2], W > 0, W < X]) * ?PI / R}
    end.

%% real roots of a polynomial of the second degree
roots(F) ->
    F0 = F(0.0), F1 = F(1.0), A = 2 * (F0 + F1 - 2 * F(0.5)), B = F1 - F0 - A, D = B * B - 4 * A * F0,
    if D < 0 -> []; abs(A) < 1.0e-13 * (abs(B) + abs(F0)) -> [-F0 / B || B /= 0];
       true -> Q = -(if B >= 0 -> B + math:sqrt(D); true -> B - math:sqrt(D) end) / 2, [Q / A] ++ [F0 / Q || Q /= 0] end.
cuts(L) -> lists:usort([0.0, 1.0] ++ [X || X <- L, X > 1.0e-12, X < 1 - 1.0e-12]).

%% tanh-sinh quadrature between neighbouring points; a function of two arguments also gets the distance to any point, exact next to the ends
-spec quad(fun((float()) -> float()) | fun((float(), fun((float()) -> float())) -> float()), [float()]) -> float().
quad(F, L) when is_function(F, 1) -> quad(fun(X, At) -> case lists:any(fun(P) -> At(P) == 0 orelse X == P end, L) of true -> 0.0; false -> F(X) end end, L);
quad(F, [A, B | L]) when B - A < 1.0e-13 -> quad(F, [A | L]);
quad(F, [A, B | L]) ->
    St = 0.0625,
    lists:sum([begin
                   U = K * St, Sh = ?PI / 2 * math:sinh(U), Q = 1 / (1 + math:exp(2 * abs(Sh))), W = St * ?PI * math:cosh(U) * Q * (1 - Q), Dl = (B - A) * Q, X = if U < 0 -> A + Dl; true -> B - Dl end,
                   if W < 1.0e-30 -> 0.0;
                      true -> W * (B - A) * F(X, fun(P) -> if U < 0, P == A -> Dl; U >= 0, P == B -> -Dl; true -> X - P end end) end
               end || K <- lists:seq(-64, 64)]) + quad(F, [B | L]);
quad(_, [_]) -> 0.0.
