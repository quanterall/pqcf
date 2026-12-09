%% pq_mirror (plan "brane theory and M-theory", BR6): mirror symmetry for the quintic threefold, exactly, against
%% P. Candelas, X. C. de la Ossa, P. S. Green, L. Parkes, Nucl. Phys. B 359 (1991) 21 (the instanton numbers n_1 ..
%% n_5 there; n_1 = 2875 lines, Schubert; n_2 = 609250 conics, Katz; n_3 = 317206375, Ellingsrud and Strømme) and
%% the OEIS (A076912).
-module(pq_mirror_tests).
-include_lib("eunit/include/eunit.hrl").

periods_test() ->
    {A, _} = P = pq_mirror:quintic_periods(12),
    ?assertEqual([1, 120, 113400, 168168000], lists:sublist(A, 4)),
    % the Picard-Fuchs operator kills the fundamental and the logarithmic period, coefficient by coefficient
    ?assertEqual(lists:duplicate(12, 0), pq_mirror:picard_fuchs_residual(w0, P)),
    ?assertEqual(lists:duplicate(12, 0), pq_mirror:picard_fuchs_residual(w1, P)),
    % with a wrong logarithmic part (b_n = a_n (H_(5n) - H_n), without the 5) it does not
    {_, B} = P,
    ?assertNotEqual(lists:duplicate(12, 0), pq_mirror:picard_fuchs_residual(w1, {A, [divide5(X) || X <- B]})).

divide5(X) when is_integer(X) -> {X, 5};
divide5({N, D}) -> {N, 5 * D}.

mirror_map_test() ->
    % q = z + 770 z^2 + 1014275 z^3 + ..
    ?assertEqual([1, 770, 1014275, 1703916750], lists:sublist(pq_mirror:mirror_map(6), 4)),
    % inverting twice gives the mirror map back
    Qz = pq_mirror:mirror_map(8),
    ?assertEqual(Qz, pq_mirror:inverse_series(pq_mirror:inverse_series(Qz, 8), 8)).

instanton_numbers_test() ->
    % integers, although every step is over the rationals
    ?assertEqual([2875, 609250, 317206375, 242467530000, 229305888887625, 248249742118022000, 295091050570845659250],
                 pq_mirror:instanton_numbers(8)),
    % the Yukawa coupling starts with the classical triple intersection 5
    ?assertEqual(5, hd(pq_mirror:yukawa(4))).
