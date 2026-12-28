%% Decays into two quarks and t -> b W with a gluon (pq_qcd_pair) against closed forms and arXiv:hep-ph/0610268
-module(pq_qcd_pair_tests).
-include_lib("eunit/include/eunit.hrl").

near(A, B, Eps) -> ?assert(abs(A - B) < Eps).
unit() -> 0.107 * 4 / 3 / math:pi().
%% in units of CF alpha_s / pi
d(C, M, A, B) -> d(C, M, A, B, #{}).
d(C, M, A, B, O) -> pq_qcd_pair:delta(C, O#{mass => M, m1 => A, m2 => B, alpha_s => 0.107}) / unit().

massless_test() -> near(d([{v, 1}], 91.1876, 0.01, 0.02), 0.75, 1.0e-5), near(d([{a, 1}], 91.1876, 0.01, 0.02), 0.75, 1.0e-5).
scalar_test() -> [near(d([{K, 1}], 120.0, 0.05, 0.05), 2.25 + 3 * math:log(0.05 / 120), 2.0e-4) || K <- [s, p]].

%% J. Schwinger's interpolation is good to 1 %; the first mass term 12 m^2 / M^2 of the vector current is exact
vector_mass_test() -> M = 2.0, Y = M * M / 1.0e4, near((d([{v, 1}], 100.0, M, M) / 0.75 - 1) / Y, 12.0, 0.15).

%% the current of two different quarks: v and a differ by the sign of one mass, and the quarks can be exchanged
exchange_test() -> [near(d([{K, 1}], 10.0, 1.0, 3.0), d([{K, 1}], 10.0, 3.0, 1.0), 1.0e-6) || K <- [v, a, s, p]].

cut_test() -> [near(d([{K, 1}], 91.1876, 1.5, 4.7, #{cut => 1.0e-5}), d([{K, 1}], 91.1876, 1.5, 4.7, #{cut => 1.0e-7}), 1.0e-4) || K <- [v, a, s]].

table_test() ->
    Sw = 1 - math:pow(80.425 / 91.1876, 2), V = -0.5 + 2 / 3 * Sw,
    near(100 * unit() * d([{v, 1}, {a, 1}], 80.425, 1.5, 0.15), 3.44, 0.005), near(100 * unit() * d([{v, V * V}, {a, 0.25}], 91.1876, 4.7, 4.7), 3.88, 0.005).

%% M. Jezabek and J. H. Kuehn: 5/4 - pi^2/3 for a light W
top_test() -> near(pq_qcd_pair:top(178.0, 0.01, 0.5), 1.25 - math:pi() * math:pi() / 3, 5.0e-4), near(100 * unit() * pq_qcd_pair:top(178.0, 4.7, 80.425), -8.462, 0.002),
    % no logarithm of a light b quark's mass is left
    near(pq_qcd_pair:top(178.0, 0.001, 80.425), pq_qcd_pair:top(178.0, 0.01, 80.425), 2.0e-4).

%% virtual and soft part for light quarks, also of quarks in the initial state
soft_virtual_test() ->
    [begin L = math:log(S / A / B), {V, So, _} = pq_qcd_pair:parts(v, S, A, B, E, 24), near(V + So, math:log(4 * E * E / S) * (L - 1) + 1.5 * L - 2 + math:pi() * math:pi() / 3, 3.0e-4) end
     || {S, A, B, E} <- [{8315.18, 0.062, 0.062, 0.01}, {6468.18, 0.01, 0.1, 0.001}]].

width_test() -> near(pq_qcd_pair:width([{v, 1}, {a, 1}], #{mass => 80.0, m1 => 1.0e-3, m2 => 1.0e-3, colours => 1}), 80.0 / 6 / math:pi(), 1.0e-6).

threshold_test() -> ?assertError({pq_qcd_pair, {below_threshold, _}}, d([{v, 1}], 8.0, 4.7, 4.7)).
