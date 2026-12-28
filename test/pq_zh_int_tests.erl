%% The integrals of a massless line, a Z and a Higgs boson (pq_zh_int) against pq_oneloop at 30 digits, a deformed contour, and each other
-module(pq_zh_int_tests).
-include_lib("eunit/include/eunit.hrl").

near(A, B, Eps) -> ?assert(abs(A - B) < Eps).

%% legs and masses^2 {s, z, h, m1, m2, m3}, real and imaginary part: thresholds in one, two or all legs
triangle_test_() ->
    [fun() -> {S, Z, H, A, B, C} = X, {R, I} = pq_ee_int:c0([S, Z, H, A, B, C], 30), near(pq_zh_int:triangle(X), R, 1.0e-8), near(pq_zh_int:cut(X), I, 1.0e-8) end
     || X <- [{12.3, 1.286, 99.0, 1.0, 1.0, 1.0}, {1.5e-4, 1.286, 2.6, 1.0, 1.0, 1.0}, {0.22, 1.286, 2.6, 0.0034, 0.0034, 0.0034}, {30.0, 1.286, 14.0, 3.0, 3.0, 3.0}, {38.6, 1.286, 2.4, 1.286, 2.4, 1.286}]].

%% above and below the threshold t = 1
corner_test_() -> [fun() -> {R, _} = pq_ee_int:c0([0, K, T, 0, 1, 1], 30), near(pq_zh_int:corner(T, K), R, 1.0e-8) end || {T, K} <- [{1.5, 2.6}, {2.2, 1.286}, {-4.0, 99.0}, {-4.0, 2.4}]].
opposite_test_() -> [fun() -> {R, _} = pq_ee_int:c0([Z, 0, T, 0, 0, 1], 30), near(pq_zh_int:opposite(T, Z), R, 1.0e-8) end || {T, Z} <- [{1.5, 1.0}, {2.0, 1.286}, {-4.0, 1.0}]].

%% real parts from an integration over all Feynman parameters on a deformed contour
contour_test() ->
    Z = 1.28473, H = 2.41407, T = (173.8 / 80.4515) * (173.8 / 80.4515),
    [near(pq_zh_int:triangle(A), X, 2.0e-5) || {A, X} <- [{{38.62, Z, H, 1.0, 1.0, 1.0}, 0.107395}, {{38.62, Z, H, T, T, T}, -0.082151}, {{38.62, Z, H, Z, H, Z}, 0.037136}, {{38.62, Z, H, H, Z, H}, 0.003370}, {{154.5, Z, H, T, T, T}, 0.009149}]],
    [near(pq_zh_int:box_w(S, U, Z, H), X, 2.0e-5) || {S, U, X} <- [{9.7, -2.0, -0.043429}, {9.7, -0.8, -0.003346}, {38.0, -20.0, -0.028361}]].

%% with two equal legs, or below all thresholds, they are the boxes of Z Z, there by other formulas
box_limit_test() ->
    near(pq_zh_int:box_w(9.7, -2.0, 1.28473, 1.28473), pq_ee_weak_zz:integral(box_w, {9.7, -2.0, 1.28473, 1.0}), 1.0e-7),
    near(pq_zh_int:box_z(-3.1, 0.0 - 5.494, 1.286, 2.42), pq_ee_weak_zz:integral(box_m, {-3.1, -5.494, 1.286, 2.42}), 1.0e-10).

%% both boxes above their thresholds against a direct sum over the last two parameters at complex masses, extrapolated to real ones: the change with
%% the masses' imaginary part e is linear, so 2 f(e) - f(2 e)
complex_mass_test_() ->
    [{timeout, 60, fun() -> F = fun(E) -> direct(B, E) end, near(value(B), 2 * F(0.01) - F(0.02), Eps) end} || {B, Eps} <- [{{z, 1.6, 1.9, 1.0, 2.0}, 4.0e-3}, {{z, -3.0, -4.0, 1.286, 9.0}, 4.0e-3}, {{w, 0.05, 1.5, 1.286, 2.6}, 4.0e-3}]].
value({z, T, U, Z, H}) -> pq_zh_int:box_z(T, U, Z, H);
value({w, S, T, Z, H}) -> pq_zh_int:box_w(S, T, Z, H).

%% the integrals over all but one parameter are elementary at complex masses 1 - i e too; the last one over x here with 20000 points
direct({z, T, U, Z, H}, E) ->
    sum(fun(X) -> A = {1 - (1 - X) * U, -E}, B = {1 - X * T, -E}, C = {1 - X * (1 - X) * H, -E},
                  L = add(add(ln(A), ln(B)), neg(add(ln(C), {math:log(Z), -math:pi()}))), element(1, pq_ee_int:dv(L, add(pq_ee_int:mul(A, B), pq_ee_int:sc(Z, C)))) end);
direct({w, S, T, Z, H}, E) ->
    sum(fun(Y) ->
                X = 1 - Y, B = -S * X - Y * (H - Z), C = {1 - Y * (1 - Y) * Z, -E}, D = root(add({B * B, 0.0}, pq_ee_int:sc(-4 * S, C))),
                R1 = pq_ee_int:sc(1 / (2 * S), add({-B, 0.0}, D)), R2 = pq_ee_int:sc(1 / (2 * S), add({-B, 0.0}, neg(D))),
                G = fun(R) -> add(ln(add({X, 0.0}, neg(R))), neg(ln(neg(R)))) end, element(1, pq_ee_int:dv(add(G(R1), neg(G(R2))), pq_ee_int:mul(D, {1 - Y * T, -E * Y}))) end).
sum(F) -> N = 20000, lists:sum([F((K - 0.5) / N) || K <- lists:seq(1, N)]) / N.
add({A, B}, {C, D}) -> {A + C, B + D}.
neg({A, B}) -> {-A, -B}.
ln({A, B}) -> {math:log(A * A + B * B) / 2, math:atan2(B, A)}.
root({A, B}) -> R = math:pow(A * A + B * B, 0.25), P = math:atan2(B, A) / 2, {R * math:cos(P), R * math:sin(P)}.
