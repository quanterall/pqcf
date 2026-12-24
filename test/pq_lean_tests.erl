%% pq_lean: the Lean statements PQCF writes for its results (no Lean needed; lean-check's own tests and the
%% integration run inside the lean-check image check them with Lean).
-module(pq_lean_tests).
-include_lib("eunit/include/eunit.hrl").

src(R) -> {ok, #{source := S}} = R, S.

to_lean_test() ->
    ?assertEqual(<<"((x ^ 2) + (-1))">>, unicode:characters_to_binary(pq_lean:to_lean({add, [{pow, {sym, x}, 2}, -1]}))),
    ?assertEqual(<<"(((3 : ℚ) / 4) * «end»)"/utf8>>, unicode:characters_to_binary(pq_lean:to_lean({mul, [{rat, 3, 4}, {sym, 'end'}]}))),
    ?assertError({pq_lean, {not_a_polynomial, _}}, pq_lean:to_lean({pow, {sym, x}, -1})).

factor_test() ->
    {ok, E} = pq_symbolic:parse(<<"x^2 - y^2">>),
    % integer coefficients: a reflective certificate (PqcfCert, decided by the kernel)
    S = src(pq_lean:factor(E, #{checker => none})),
    ?assertMatch({_, _}, binary:match(S, <<"-- variables: v 0 = x, v 1 = y">>)),
    ?assertMatch({_, _}, binary:match(S, <<"theorem pqcf_factor : ∀ ρ : ℕ → ℚ,"/utf8>>)),
    ?assertMatch({_, _}, binary:match(S, <<"PqcfCert.cert _ _ (by decide +kernel)">>)),
    % on request, the statement over ℚ with ring
    T = src(pq_lean:factor(E, #{checker => none, method => tactic})),
    ?assertMatch({_, _}, binary:match(T, <<"theorem pqcf_factor (x y : ℚ) :"/utf8>>)),
    ?assertMatch({_, _}, binary:match(T, <<":= by\n  ring">>)).

%% the E terms: balanced trees of sums and products
cert_term_test() ->
    I = #{x => 0, y => 1},
    ?assertEqual(<<".add (.add (.v 0) (.c 2)) (.add (.mul (.c (-3)) (.v 1)) (.pow (.v 0) 4))">>,
                 iolist_to_binary(pq_lean:cert_term({add, [{sym, x}, 2, {mul, [-3, {sym, y}]}, {pow, {sym, x}, 4}]}, I))).

gcd_test() ->
    {ok, A} = pq_symbolic:parse(<<"x^2 - 1">>),
    {ok, B} = pq_symbolic:parse(<<"x^2 + 2*x + 1">>),
    S = src(pq_lean:gcd(A, B, #{checker => none})),
    ?assertMatch({_, _}, binary:match(S, <<"theorem pqcf_gcd : ∀ ρ : ℕ → ℚ,"/utf8>>)),
    % two identities, two certificates
    ?assertMatch({_, _}, binary:match(S, <<"⟨PqcfCert.cert _ _ (by decide +kernel) ρ, PqcfCert.cert _ _ (by decide +kernel) ρ⟩"/utf8>>)).

linear_test() ->
    % 2 x + y = 3, x - y = 0: x = y = 1
    S = src(pq_lean:linear([{[2, 1], 3}, {[1, -1], 0}], [1, 1], #{checker => none})),
    ?assertEqual(<<"set_option maxHeartbeats 0 in\ntheorem pqcf_linear :\n    (((2 * 1) + (1 * 1)) : ℚ) = 3 ∧ (((1 * 1) + ((-1) * 1)) : ℚ) = 0 := by\n  norm_num\n"/utf8>>, S).

%% the detector statistics of an error model (pq_qec, decision record Q1)
detector_rate_test() ->
    S = src(pq_lean:detector_rate([{1, 100}, {1, 50}], #{checker => none})),
    ?assertEqual(<<"set_option maxHeartbeats 0 in\ntheorem pqcf_detector_rate :\n    "
                   "((((1 : \x{211a}) / 2) * (1 + ((-1) * ((1 + ((-2) * ((1 : \x{211a}) / 100))) * "
                   "(1 + ((-2) * ((1 : \x{211a}) / 50))))))) : \x{211a}) = ((37 : \x{211a}) / 1250) := by\n  norm_num\n"/utf8>>, S),
    % the value is pq_qec's, so a wrong statement cannot be written by hand here: both come from the same model
    {ok, M} = pq_qec:from_dem(<<"error(0.01) D0\nerror(0.02) D0\n">>),
    ?assertEqual({37, 1250}, maps:get(0, pq_qec:detector_rates(M))).

detector_total_test() ->
    S = src(pq_lean:detector_total([{1, 100}, {37, 1250}], #{checker => none})),
    ?assertMatch({_, _}, binary:match(S, <<"theorem pqcf_detector_total :"/utf8>>)),
    ?assertMatch({_, _}, binary:match(S, <<"= ((99 : \x{211a}) / 2500) := by\n  norm_num"/utf8>>)),
    % integers stay integers
    T = src(pq_lean:detector_total([{1, 2}, {1, 2}], #{checker => none})),
    ?assertMatch({_, _}, binary:match(T, <<"= 1 := by"/utf8>>)).

%% a plain identity: integer coefficients take the reflective path, a name and a tactic can be asked for
identity_test() ->
    S = src(pq_lean:identity({add, [{pow, {sym, x}, 2}, 1]}, {add, [1, {pow, {sym, x}, 2}]}, #{checker => none})),
    ?assertMatch({_, _}, binary:match(S, <<"theorem pqcf_identity : ∀ ρ : ℕ → ℚ,"/utf8>>)),
    T = src(pq_lean:identity({mul, [{rat, 1, 2}, 2]}, 1, #{checker => none})),
    ?assertMatch({_, _}, binary:match(T, <<":= by\n  norm_num">>)),
    U = src(pq_lean:identity({sym, x}, {sym, x}, #{checker => none, name => <<"pqcf_trivial">>,
                                                   method => tactic})),
    ?assertMatch({_, _}, binary:match(U, <<"theorem pqcf_trivial (x : ℚ)"/utf8>>)),
    ?assertMatch({_, _}, binary:match(U, <<":= by\n  ring">>)).

%% the repetition code: the enumeration over the 2^d patterns against the binomial closed form, for every p
repetition_failure_test() ->
    S = src(pq_lean:repetition_failure(3, #{checker => none})),
    ?assertMatch({_, _}, binary:match(S, <<"-- variables: v 0 = p">>)),
    ?assertMatch({_, _}, binary:match(S, <<"theorem pqcf_repetition_failure : ∀ ρ : ℕ → ℚ,"/utf8>>)),
    ?assertMatch({_, _}, binary:match(S, <<"PqcfCert.cert _ _ (by decide +kernel)">>)),
    % the statement grows with the enumeration, not with the closed form
    ?assert(byte_size(src(pq_lean:repetition_failure(9, #{checker => none}))) > 10 * byte_size(S)).

%% the p-value of a two-sided binomial test at P = 1/2, as the sum of exact point probabilities
binomial_test_test() ->
    S = src(pq_lean:binomial_test(3, 10, #{checker => none})),
    ?assertEqual(<<"set_option maxHeartbeats 0 in\ntheorem pqcf_binomial_test :\n    "
                   "((2 * (((1 : \x{211a}) / 1024) + ((5 : \x{211a}) / 512) + ((45 : \x{211a}) / 1024) + "
                   "((15 : \x{211a}) / 128))) : \x{211a}) = ((11 : \x{211a}) / 32) := by\n  norm_num\n"/utf8>>, S),
    % PQCF's p-value is that value capped at 1
    ?assertEqual({11, 32}, pq_mc:binomial_test_half(3, 10)),
    ?assertEqual({1, 1}, pq_mc:binomial_test_half(5, 10)).
